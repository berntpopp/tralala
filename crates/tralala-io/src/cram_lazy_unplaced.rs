//! Parallel batched unplaced-record streaming for [`CramIndexedReader`].

use std::io::Seek as _;

use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};

use super::super::{CramIndexedReader, NmWindow, RawContainer, synthetic_offset};
use super::DECODE_BATCH;
use crate::IoError;
use crate::bam::BamRecord;
use crate::cram_lite::{DecodeLevel, LiteRecords};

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
        let mut n = 0_u64;
        let mut eof = false;
        while !eof {
            let mut batch = Vec::with_capacity(DECODE_BATCH);
            while batch.len() < DECODE_BATCH {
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
            if let Some(direct) = self.decode_cram_lite(raw, DecodeLevel::Full, None)? {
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
