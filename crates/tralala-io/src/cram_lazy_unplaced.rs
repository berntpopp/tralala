//! Parallel batched unplaced-record streaming for [`CramIndexedReader`].

use std::io::Seek as _;

use md5::{Digest as _, Md5};
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};

use super::super::{CramIndexedReader, NmWindow, RawContainer, synthetic_offset};
use super::DECODE_BATCH;
use crate::IoError;
use crate::bam::BamRecord;
use crate::cram_lite::{DecodeFilter, DecodeLevel, LiteRecords};

/// `MD5` of `bases` with lowercase letters made uppercase and bytes outside `!`..=`~` left out
/// (`SAM` specification §1.3.2), using a 4 KiB stack chunk with zero heap allocation.
pub(crate) fn normalized_md5(bases: &[u8]) -> [u8; 16] {
    crate::io_stats::add_cram_md5_bytes(bases.len());
    let mut hasher = Md5::new();
    let mut chunk = [0_u8; 4096];
    let mut n = 0_usize;
    for &b in bases {
        if b.is_ascii_graphic() {
            chunk[n] = b.to_ascii_uppercase();
            n += 1;
            if n == chunk.len() {
                hasher.update(chunk);
                n = 0;
            }
        }
    }
    if n > 0 {
        hasher.update(&chunk[..n]);
    }
    hasher.finalize().into()
}

/// Predicate naming unplaced records that must be decoded at `DecodeLevel::Full`.
pub(super) type WholePred<'a> = &'a (dyn Fn(&[u8]) -> bool + Sync);

impl CramIndexedReader {
    /// Streams unplaced records in parallel [`DECODE_BATCH`]-container batches in exact file
    /// order; when `whole` is `Some`, decodes at `DecodeLevel::Light` and upgrades only records
    /// accepted by `whole` to `DecodeLevel::Full`.
    pub(in crate::cram) fn for_each_unplaced_batched<F>(
        &mut self,
        whole: Option<WholePred<'_>>,
        mut on_record: F,
    ) -> Result<u64, IoError>
    where
        F: FnMut(&BamRecord) -> Result<(), IoError>,
    {
        let first = self
            .shared
            .index
            .crai
            .iter()
            .find_map(|r| r.reference_sequence_id().is_none().then_some(r.offset()));
        let Some(first) = first else {
            return Ok(0);
        };
        // Unmapped records need no reference sequence.
        self.current = None;
        self.shared.reference.clear();
        self.last = None;
        crate::io_stats::add_fetch(1);
        self.inner.get_mut().set_fill_end(None);
        self.inner.get_mut().seek(std::io::SeekFrom::Start(first))?;
        let batch_size = DECODE_BATCH.max(rayon::current_num_threads());
        let mut n = 0_u64;
        let mut eof = false;
        while !eof {
            let mut batch = Vec::with_capacity(batch_size);
            while batch.len() < batch_size {
                if let Some(raw) = self.read_next_container()? {
                    batch.push(raw);
                } else {
                    eof = true;
                    break;
                }
            }
            if batch.is_empty() {
                break;
            }
            let decoded: Vec<Vec<BamRecord>> = batch
                .par_iter()
                .map(|raw| self.decode_unplaced_container(raw, whole))
                .collect::<Result<_, IoError>>()?;
            for recs in decoded {
                for rec in recs {
                    n += 1;
                    on_record(&rec)?;
                }
            }
        }
        crate::io_stats::add_records(None, usize::try_from(n).unwrap_or(usize::MAX));
        Ok(n)
    }

    fn decode_unplaced_container(
        &self,
        raw: &RawContainer,
        whole: Option<WholePred<'_>>,
    ) -> Result<Vec<BamRecord>, IoError> {
        crate::io_stats::add_cram_unplaced_container();
        if let Some(whole_fn) = whole
            && self.own_codecs
            && let Some(lite) = self.decode_cram_lite(raw, DecodeLevel::Light, None)?
        {
            return self.unplaced_from_lite(raw, &lite, whole_fn);
        }
        if whole.is_some() {
            crate::io_stats::add_cram_unplaced_upgrade();
        }
        let container = self.decode_full(raw)?;
        let mut out = Vec::new();
        // As the `BAM` sweep: a placed unmapped read belongs to its contig's fetches.
        self.for_each_hit(
            &container,
            |id, _| id.is_none(),
            |_, rec| {
                out.push(rec);
                Ok(())
            },
        )?;
        Ok(out)
    }

    fn unplaced_from_lite(
        &self,
        raw: &RawContainer,
        lite: &LiteRecords,
        whole: WholePred<'_>,
    ) -> Result<Vec<BamRecord>, IoError> {
        let keep: FxHashSet<usize> = lite
            .recs
            .iter()
            .enumerate()
            .filter(|&(k, r)| r.ref_id.is_none() && whole(lite.name(k)))
            .map(|(k, _)| k)
            .collect();
        let mut full = FxHashMap::default();
        if !keep.is_empty() {
            crate::io_stats::add_cram_unplaced_upgrade();
            if let Some(direct) =
                self.decode_cram_lite(raw, DecodeLevel::Full, Some(DecodeFilter::Indices(&keep)))?
            {
                let mut nm = NmWindow::default();
                for i in keep {
                    full.insert(i, self.direct_full_record(&direct, i, &mut nm)?);
                }
            } else {
                full = self.decode_records(raw, &keep)?;
            }
        }
        let missing = || IoError::InvalidBam("light record out of range".to_owned());
        let mut out = Vec::new();
        for (k, r) in lite.recs.iter().enumerate() {
            if r.ref_id.is_some() {
                continue;
            }
            if let Some(rec) = full.remove(&k) {
                out.push(rec);
            } else {
                let mut rec = BamRecord::default();
                lite.fill_record(k, &mut rec).ok_or_else(missing)?;
                rec.virtual_offset = synthetic_offset(&rec);
                out.push(rec);
            }
        }
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use std::path::Path;
    use std::sync::Arc;

    use super::*;
    use crate::bam::BamIndexedReader;

    #[test]
    fn bam_and_cram_for_each_unplaced_lite_match_full_and_upgrade_wanted() -> Result<(), IoError> {
        let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/lazy");
        let (bam_p, cram_p, fa_p) = (dir.join("reads.bam"), dir.join("v0.cram"), dir.join("r.fa"));
        let mut bam_full_r = BamIndexedReader::open(&bam_p)?;
        let mut bam_lite_r = BamIndexedReader::open(&bam_p)?;
        let mut cram_lite_r = CramIndexedReader::open(&cram_p, &fa_p)?;
        let full = bam_full_r.fetch_unplaced()?;
        assert_ne!(full.len(), 0);
        let want_q = full[0].qname.clone();
        let whole = |q: &[u8]| q == want_q.as_slice();
        let (mut bam_lite, mut cram_lite) = (Vec::new(), Vec::new());
        let nb = bam_lite_r.for_each_unplaced_lite(&whole, |r| {
            bam_lite.push(r.clone());
            Ok(())
        })?;
        let nc = cram_lite_r.for_each_unplaced_lite(&whole, |r| {
            cram_lite.push(r.clone());
            Ok(())
        })?;
        assert_eq!((nb, nc), (full.len() as u64, full.len() as u64));
        assert_eq!(
            bam_lite[0], full[0],
            "wanted BAM unplaced keeps full record"
        );
        for ((b, c), f) in bam_lite.iter().zip(&cram_lite).zip(&full) {
            assert_eq!(
                (&b.qname, b.flag, &b.seq, b.ref_id),
                (&f.qname, f.flag, &f.seq, f.ref_id)
            );
            assert_eq!(
                (&c.qname, c.flag, &c.seq, c.ref_id),
                (&f.qname, f.flag, &f.seq, f.ref_id)
            );
            if !whole(&f.qname) {
                assert!(b.qual.is_empty() && c.qual.is_empty());
            }
        }
        Ok(())
    }

    #[test]
    fn normalized_md5_stack_chunked_matches_reference_across_4k_boundaries() {
        for len in [0_usize, 1, 4095, 4096, 4097, 8192, 10_000] {
            let raw: Vec<u8> = (0..len)
                .map(|i| match i % 11 {
                    0 => b'\n',
                    1 => b' ',
                    2 => b'a',
                    3 => b'c',
                    4 => b'g',
                    5 => b't',
                    _ => b"ACGTN"[i % 5],
                })
                .collect();
            let norm: Vec<u8> = raw
                .iter()
                .filter(|b| b.is_ascii_graphic())
                .map(u8::to_ascii_uppercase)
                .collect();
            let want: [u8; 16] = Md5::digest(&norm).into();
            assert_eq!(normalized_md5(&raw), want, "len={len}");
        }
    }

    #[test]
    fn open_reusing_shares_parsed_index_once_and_drains_cache() -> Result<(), IoError> {
        let src = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/lazy");
        let dir = std::env::temp_dir().join(format!("tralala_reuse_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir)?;
        for f in [
            "reads.bam",
            "reads.bam.bai",
            "v0.cram",
            "v0.cram.crai",
            "r.fa",
            "r.fa.fai",
        ] {
            std::fs::copy(src.join(f), dir.join(f))?;
        }
        let (bam_p, cram_p, fa_p) = (dir.join("reads.bam"), dir.join("v0.cram"), dir.join("r.fa"));
        let b1 = BamIndexedReader::open(&bam_p)?;
        let b2 = BamIndexedReader::open_reusing(&bam_p)?;
        assert!(Arc::ptr_eq(&b1.index_arc(), &b2.index_arc()));
        let b3 = BamIndexedReader::open_reusing(&bam_p)?;
        assert!(!Arc::ptr_eq(&b1.index_arc(), &b3.index_arc()));
        let c1 = CramIndexedReader::open(&cram_p, &fa_p)?;
        let c2 = CramIndexedReader::open_reusing(&cram_p, &fa_p)?;
        assert!(Arc::ptr_eq(&c1.shared.index, &c2.shared.index));
        let c3 = CramIndexedReader::open_reusing(&cram_p, &fa_p)?;
        assert!(!Arc::ptr_eq(&c1.shared.index, &c3.shared.index));
        let _ = std::fs::remove_dir_all(&dir);
        Ok(())
    }

    /// Step 3 (`DecodeFilter::Indices`): upgrading a single record in a multi-slice or attached-mate
    /// (`NF`) container (including 3-record `NF` chains & `lossy_names=1`) matches unfiltered
    /// `DecodeLevel::Full` bit-for-bit on `tlen`, mate coords/flags, `qname`, `seq`, `qual`, and tags.
    #[test]
    fn indices_filter_full_upgrade_preserves_multislice_and_nf_tlen_parity() -> Result<(), IoError>
    {
        let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/lazy");
        for (cram_name, fa_name) in [
            ("v0.cram", "r.fa"),
            ("v1.cram", "r.fa"),
            ("v2.cram", "r.fa"),
            ("multi.cram", "multi.fa"),
        ] {
            let mut rdr = CramIndexedReader::open(&dir.join(cram_name), &dir.join(fa_name))?;
            let offsets =
                super::super::super::container_offsets(&rdr.shared.index.crai, 0, &[(0, 30_000)]);
            let raw = rdr.read_raw_batch(&[(offsets[0], None)])?.remove(0);
            let full = rdr
                .decode_cram_lite(&raw, DecodeLevel::Full, None)?
                .ok_or_else(|| IoError::InvalidBam(format!("{cram_name}: expected cram_lite")))?;
            let n = full.recs.len();
            assert_ne!(n, 0, "{cram_name}");
            // Probe every position in small containers (multi.cram) or first/mid/last + mate pairs.
            let step = if n <= 64 { 1 } else { n.div_euclid(12).max(1) };
            for idx in (0..n).step_by(step) {
                let mut keep = FxHashSet::default();
                keep.insert(idx);
                let filtered = rdr
                    .decode_cram_lite(&raw, DecodeLevel::Full, Some(DecodeFilter::Indices(&keep)))?
                    .ok_or_else(|| IoError::InvalidBam("filtered".to_owned()))?;
                assert_eq!(filtered.recs.len(), n, "{cram_name} len");
                let mut nm_a = NmWindow::default();
                let mut nm_b = NmWindow::default();
                let got = rdr.direct_full_record(&filtered, idx, &mut nm_a)?;
                let want = rdr.direct_full_record(&full, idx, &mut nm_b)?;
                assert_eq!(got, want, "{cram_name} idx={idx}");
            }
        }
        Ok(())
    }
}
