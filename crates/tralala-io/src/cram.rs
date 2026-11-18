//! Indexed `CRAM` input (`.crai`, design §4.7) adapted to [`BamRecord`].
//!
//! Each record is decoded by `noodles-cram` against the `-f` reference, re-encoded as a raw
//! `BAM` record and parsed by the same decoder as `BAM` input, so tags, flags and qualities
//! follow one code path. `CRAI` has no per-contig read counts: sex inference falls back.
//!
//! A fetch is one sorted pass over the `CRAI`: each container overlapping a requested interval
//! is read (through a large buffer) and decoded once, and a reader and its siblings share the
//! decoded reference and boundary containers ([`CramSiblings`]): a contig is read from the
//! `FASTA` once, not once per reader.

use std::hash::{Hash, Hasher};
use std::io::{Seek, SeekFrom};
use std::path::{Path, PathBuf};
use std::sync::Arc;

use noodles_cram as cram;
use noodles_sam as sam;
use noodles_sam::alignment::io::Write as _;
use rustc_hash::{FxHashSet, FxHasher};

use crate::IoError;
use crate::bam::{BamContig, BamHeader, BamRecord, encode_bam_header};
use crate::bgzf::VirtualOffset;
use tralala_core::num::u64_to_f64;

#[path = "cram_io.rs"]
pub(crate) mod cram_io;
use cram_io::{
    ContainerCache, CramReference, Decoded, DecodedContainer, SeekBuf, container_offsets,
    cram_version,
};

/// Indexed `CRAM` reader yielding decoded [`BamRecord`]s.
pub struct CramIndexedReader {
    inner: cram::io::IndexedReader<SeekBuf>,
    sam_header: sam::Header,
    header: BamHeader,
    shared: CramSiblings,
    /// Placed `CRAI` slices as `(ref_id, start0, end, slice bytes)`, sorted, and the widest span.
    slices: (Vec<(usize, u64, u64, u64)>, u64),
    /// The last container this reader used: its consecutive runs of one contig share their
    /// boundary container, which is then decoded once.
    last: Option<Decoded>,
    /// Distinct `CRAI` container offsets, sorted: where each container ends.
    starts: Vec<u64>,
    /// CRAM 3.1 or later: our block decoders (rANS Nx16, tok3 exist only from 3.1) get the raw
    /// container bytes. A 3.0 file captures nothing and goes straight to `noodles`.
    own_codecs: bool,
}

/// Opens more readers of one `CRAM` file that share its decoded reference and boundary
/// containers ([`CramIndexedReader::siblings`]).
#[derive(Clone, Debug)]
pub struct CramSiblings {
    path: PathBuf,
    reference: CramReference,
    containers: ContainerCache,
}

impl CramSiblings {
    /// Another reader of the file.
    pub fn open(&self) -> Result<CramIndexedReader, IoError> {
        CramIndexedReader::open_shared(self.clone())
    }
}

impl std::fmt::Debug for CramIndexedReader {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("CramIndexedReader")
            .field("contigs", &self.header.contigs().len())
            .finish_non_exhaustive()
    }
}

impl CramIndexedReader {
    /// Opens `<cram_path>` with `<cram_path>.crai`, decoding against the indexed `fasta_path`.
    pub fn open(cram_path: &Path, fasta_path: &Path) -> Result<Self, IoError> {
        Self::open_shared(CramSiblings {
            path: cram_path.to_owned(),
            reference: CramReference::open(fasta_path)?,
            containers: ContainerCache::default(),
        })
    }

    /// The opener of more readers of this file, sharing this reader's caches.
    #[must_use]
    pub fn siblings(&self) -> CramSiblings {
        self.shared.clone()
    }

    fn open_shared(shared: CramSiblings) -> Result<Self, IoError> {
        let cram_path = shared.path.as_path();
        let mut inner = cram::io::indexed_reader::Builder::default()
            .set_reference_sequence_repository(shared.reference.repo.clone())
            .set_index(cram::fs::read_associated_index(cram_path)?)
            .build_from_reader(SeekBuf::open(cram_path)?)?;
        let sam_header = inner.read_header()?;
        let header = bam_header_from_sam(&sam_header)?;
        let slices = placed_slices(inner.index());
        let own_codecs = cram_version(cram_path)? >= (3, 1);
        let mut starts: Vec<u64> = inner
            .index()
            .iter()
            .map(cram::crai::Record::offset)
            .collect();
        starts.sort_unstable();
        starts.dedup();
        Ok(Self {
            inner,
            sam_header,
            header,
            shared,
            slices,
            last: None,
            starts,
            own_codecs,
        })
    }

    /// Compressed bytes of `[start0, end)` on `ref_id`: each overlapping slice's size times the
    /// share of its span the interval covers (a pileup slice is short, so it counts whole).
    #[must_use]
    pub fn estimate_bytes(&self, ref_id: usize, (start0, end): (u64, u64)) -> f64 {
        let (slices, widest) = &self.slices;
        let lo = slices.partition_point(|x| (x.0, x.1) < (ref_id, start0.saturating_sub(*widest)));
        let hi = slices.partition_point(|x| (x.0, x.1) < (ref_id, end));
        let share = |&(_, s, e, bytes): &(usize, u64, u64, u64)| {
            let cover = e.min(end).saturating_sub(s.max(start0));
            u64_to_f64(bytes) * u64_to_f64(cover) / u64_to_f64(e.saturating_sub(s).max(1))
        };
        slices
            .get(lo..hi)
            .unwrap_or_default()
            .iter()
            .map(share)
            .sum()
    }

    /// Parsed header in the [`BamHeader`] shape every harvest path uses.
    #[must_use]
    pub fn header(&self) -> &BamHeader {
        &self.header
    }

    /// Fetches all records overlapping any interval on `ref_id`, once each, in file order.
    pub fn fetch_intervals_by_id(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
    ) -> Result<Vec<BamRecord>, IoError> {
        self.fetch_intervals_map(ref_id, intervals, &BamRecord::clone)
    }

    /// [`Self::fetch_intervals_by_id`], keeping `map` of each record instead of the record.
    pub fn fetch_intervals_map<T: Send>(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
        map: &(impl Fn(&BamRecord) -> T + Sync),
    ) -> Result<Vec<T>, IoError> {
        let len = self
            .header
            .contigs()
            .get(ref_id)
            .map(|c| c.len)
            .ok_or_else(|| IoError::MissingContig(format!("ref_id={ref_id}")))?;
        self.shared.reference.enter(ref_id, len);
        let exact = crate::harvest::coalesce_genomic_intervals(intervals, 0);
        let mut seen = FxHashSet::default();
        let mut out = crate::bam::MapBatch::new(map);
        let mut decoded = 0_usize;
        let offsets = container_offsets(self.inner.index(), ref_id, &exact);
        let ends = self.run_ends(&offsets);
        for (i, (&offset, &end)) in offsets.iter().zip(&ends).enumerate() {
            // Only a fetch's first and last containers can be another reader's too.
            let edge = i == 0 || i + 1 == offsets.len();
            decoded += usize::from(self.use_container((offset, end), edge)?);
            let Some((_, container)) = &self.last else {
                continue;
            };
            // Records of a sorted file in file order: equal to per-interval queries merged.
            for (id, span, body) in &container.recs {
                if *id != Some(ref_id) || !span.is_some_and(|s| overlaps_any(s, &exact)) {
                    continue;
                }
                let bam = bam_from_body(container.bam.get(body.clone()).unwrap_or_default())?;
                if seen.insert(bam.virtual_offset) {
                    out.push(&bam);
                }
            }
        }
        // The containers decoded stand in for the `BAM` path's index chunks.
        crate::io_stats::add_fetch(decoded);
        let out = out.finish();
        crate::io_stats::add_records(None, out.len());
        Ok(out)
    }

    /// For each of the sorted container `offsets`, the file end of its run of back-to-back
    /// containers in `offsets` (`None` after the last indexed container): what one read covers.
    fn run_ends(&self, offsets: &[u64]) -> Vec<Option<u64>> {
        let next = |o: u64| {
            self.starts
                .get(self.starts.partition_point(|&s| s <= o))
                .copied()
        };
        let (mut ends, mut later, mut carry) = (Vec::with_capacity(offsets.len()), None, None);
        for &o in offsets.iter().rev() {
            let end = next(o);
            // Back to back with the next one: the run ends where that one's run does.
            carry = if end.is_some() && end == later {
                carry
            } else {
                end
            };
            ends.push(carry);
            later = Some(o);
        }
        ends.reverse();
        ends
    }

    /// Makes the container at `offset` this reader's last one, decoding it unless this reader
    /// or a sibling just did (`true` when decoded); a decode reads at most up to `end`. An
    /// `edge` container is offered to siblings.
    fn use_container(
        &mut self,
        (offset, end): (u64, Option<u64>),
        edge: bool,
    ) -> Result<bool, IoError> {
        if self.last.as_ref().is_some_and(|l| l.0 == offset) {
            return Ok(false);
        }
        self.last = None;
        if let Some(records) = self.shared.containers.get(offset) {
            self.last = Some((offset, records));
            return Ok(false);
        }
        self.inner.get_mut().set_fill_end(end);
        let decoded = (offset, Arc::from(self.decode_container(offset)?));
        if edge {
            self.shared.containers.put(&decoded);
        }
        self.last = Some(decoded);
        Ok(true)
    }

    /// Reads the container at `offset` and decodes every slice of it, each record straight to
    /// raw `BAM` (no owned `RecordBuf` in between).
    fn decode_container(&mut self, offset: u64) -> Result<DecodedContainer, IoError> {
        self.inner.get_mut().seek(SeekFrom::Start(offset))?;
        Ok(self.decode_next_container()?.unwrap_or_default())
    }

    /// Reads and decodes the container at the file position (`None` at the end of the file).
    fn decode_next_container(&mut self) -> Result<Option<DecodedContainer>, IoError> {
        let mut container = cram::io::reader::Container::default();
        let mut out = DecodedContainer::default();
        if self.own_codecs {
            self.inner.get_mut().start_capture();
        }
        let len = self.inner.read_container(&mut container)?;
        let raw = self.inner.get_mut().take_capture();
        if len == 0 {
            return Ok(None);
        }
        let body = raw.get(raw.len().saturating_sub(len)..).unwrap_or_default();
        let landmarks = container.header().landmarks();
        let compression_header = container.compression_header()?;
        let header = &self.sam_header;
        let mut bam = noodles_bam::io::Writer::from(Vec::new());
        for (i, slice) in container.slices().enumerate() {
            let slice = slice?;
            let (core, external) = if self.own_codecs {
                slice_blocks(|| slice.decode_blocks(), body, landmarks, i)?
            } else {
                slice.decode_blocks()?
            };
            let repo = self.shared.reference.repo.clone();
            for rec in slice.records(repo, header, &compression_header, &core, &external)? {
                let body = bam.get_ref().len() + 4;
                bam.write_alignment_record(header, &rec)?;
                let ref_id = sam::alignment::Record::reference_sequence_id(&rec, header);
                let span = closed_span(&rec)?;
                out.recs
                    .push((ref_id.transpose()?, span, body..bam.get_ref().len()));
            }
        }
        out.bam = std::mem::take(bam.get_mut());
        Ok(Some(out))
    }

    /// Streams every unplaced record: the unmapped records of every container from the first
    /// unplaced `CRAI` slice to the end of the file (`noodles`' `query_unmapped`), decoded one
    /// container at a time, as the placed path decodes them.
    pub fn for_each_unplaced<F>(&mut self, mut on_record: F) -> Result<u64, IoError>
    where
        F: FnMut(&BamRecord) -> Result<(), IoError>,
    {
        let first = self
            .inner
            .index()
            .iter()
            .find_map(|r| r.reference_sequence_id().is_none().then_some(r.offset()));
        let Some(first) = first else {
            return Ok(0);
        };
        // Unmapped records need no reference sequence.
        self.shared.reference.clear();
        self.last = None;
        crate::io_stats::add_fetch(1);
        self.inner.get_mut().set_fill_end(None);
        self.inner.get_mut().seek(SeekFrom::Start(first))?;
        let mut n = 0_u64;
        while let Some(container) = self.decode_next_container()? {
            for (_, _, body) in &container.recs {
                let bam = bam_from_body(container.bam.get(body.clone()).unwrap_or_default())?;
                if bam.is_unmapped() {
                    on_record(&bam)?;
                    n += 1;
                }
            }
        }
        crate::io_stats::add_records(None, usize::try_from(n).unwrap_or(usize::MAX));
        Ok(n)
    }
}

/// Slice `i`'s decoded blocks: our decoders on its raw bytes in the container `body`, or
/// `noodles`' own decode for a slice with another codec.
fn slice_blocks<'c>(
    fallback: impl FnOnce() -> std::io::Result<crate::cram_blocks::SliceBlocks<'c>>,
    body: &'c [u8],
    landmarks: &[usize],
    i: usize,
) -> std::io::Result<crate::cram_blocks::SliceBlocks<'c>> {
    let start = landmarks.get(i).copied().unwrap_or(body.len());
    let end = landmarks.get(i + 1).copied().unwrap_or(body.len());
    match body.get(start..end).map(crate::cram_blocks::decode_slice) {
        Some(Ok(Some(blocks))) => Ok(blocks),
        _ => fallback(),
    }
}

/// Decodes the raw `BAM` record `body` (after its length word) with the `BAM` parser. The
/// synthetic virtual offset hashes (ref, pos, flag, name): unique per alignment record, stable
/// across fetches, so per-locus deduplication behaves as for `BAM`.
fn bam_from_body(body: &[u8]) -> Result<BamRecord, IoError> {
    let mut out = BamRecord::default();
    out.decode_from_block(body, VirtualOffset(0))?;
    let mut h = FxHasher::default();
    (out.ref_id, out.pos0, out.flag, &out.qname).hash(&mut h);
    out.virtual_offset = VirtualOffset(h.finish());
    Ok(out)
}

/// The closed 1-based reference span of `rec` as `RecordBuf::alignment_end` computes it: the
/// reference-consuming `CIGAR` length, a record without one ending where it starts.
fn closed_span(rec: &dyn sam::alignment::Record) -> std::io::Result<Option<(u64, u64)>> {
    let Some(start) = rec.alignment_start().transpose()? else {
        return Ok(None);
    };
    let mut span = 0_usize;
    for op in rec.cigar().iter() {
        let op = op?;
        span += if op.kind().consumes_reference() {
            op.len()
        } else {
            0
        };
    }
    let start = usize::from(start);
    let end = start + span.saturating_sub(1);
    Ok(u64::try_from(start).ok().zip(u64::try_from(end).ok()))
}

/// `noodles` query semantics against sorted disjoint 0-based half-open `ivs`: the closed 1-based
/// alignment span `[start, end]` intersects some `[s0 + 1, e]`.
fn overlaps_any((start, end): (u64, u64), ivs: &[(u64, u64)]) -> bool {
    let i = ivs.partition_point(|&(_, e)| e < start);
    ivs.get(i).is_some_and(|&(s0, _)| s0 < end)
}

fn placed_slices(index: &cram::crai::Index) -> (Vec<(usize, u64, u64, u64)>, u64) {
    let mut slices: Vec<(usize, u64, u64, u64)> = index
        .iter()
        .filter_map(|r| {
            let id = r.reference_sequence_id()?;
            let start0 = u64::try_from(usize::from(r.alignment_start()?))
                .ok()?
                .saturating_sub(1);
            let span = u64::try_from(r.alignment_span()).ok()?;
            Some((id, start0, start0.saturating_add(span), r.slice_length()))
        })
        .collect();
    slices.sort_unstable();
    let widest = slices.iter().map(|x| x.2 - x.1).max().unwrap_or(0);
    (slices, widest)
}

fn bam_header_from_sam(h: &sam::Header) -> Result<BamHeader, IoError> {
    let mut text = sam::io::Writer::new(Vec::new());
    text.write_header(h)?;
    let sam_text = String::from_utf8_lossy(text.get_ref()).into_owned();
    let contigs: Vec<BamContig> = h
        .reference_sequences()
        .iter()
        .map(|(name, rs)| BamContig {
            name: String::from_utf8_lossy(name).into_owned(),
            len: u64::try_from(rs.length().get()).unwrap_or(0),
        })
        .collect();
    let mut buf = Vec::new();
    encode_bam_header(&mut buf, &sam_text, &contigs)?;
    BamHeader::read_from(&mut buf.as_slice())
}

#[cfg(test)]
mod tests {
    use std::fmt::Write as _;
    use std::path::PathBuf;
    use std::process::Command;

    use noodles_core::{Position, Region};
    use noodles_sam::alignment::RecordBuf;

    use super::*;

    const CONTIG_LEN: usize = 300_000;

    fn samtools(args: &[&str]) -> bool {
        Command::new("samtools")
            .args(args)
            .output()
            .is_ok_and(|o| o.status.success())
    }

    /// Two-contig indexed `CRAM` with 50 bp reads every 97 bp, some spanning a 30 bp deletion.
    fn write_two_contig_cram(dir: &Path, view_opts: &[&str]) -> Option<(PathBuf, PathBuf)> {
        std::fs::create_dir_all(dir).ok()?;
        let (fa, sam, cram) = (dir.join("r.fa"), dir.join("r.sam"), dir.join("r.cram"));
        let mut fa_txt = String::new();
        let mut sam_txt = String::from("@HD\tVN:1.6\tSO:coordinate\n");
        let mut x = 0x2545_f491_u64;
        let names = ["c1", "c2"];
        let seqs: Vec<Vec<u8>> = names
            .iter()
            .map(|_| {
                (0..CONTIG_LEN)
                    .map(|_| {
                        x ^= x << 13;
                        x ^= x >> 7;
                        x ^= x << 17;
                        b"ACGT"[usize::try_from(x % 4).unwrap_or(0)]
                    })
                    .collect()
            })
            .collect();
        for (n, s) in names.iter().zip(&seqs) {
            let _ = writeln!(fa_txt, ">{n}\n{}", String::from_utf8_lossy(s));
            let _ = writeln!(sam_txt, "@SQ\tSN:{n}\tLN:{CONTIG_LEN}");
        }
        for (n, s) in names.iter().zip(&seqs) {
            for (i, p0) in (100..CONTIG_LEN - 200).step_by(97).enumerate() {
                let (cigar, read) = if i % 5 == 0 {
                    (
                        "25M30D25M",
                        [&s[p0..p0 + 25], &s[p0 + 55..p0 + 80]].concat(),
                    )
                } else {
                    ("50M", s[p0..p0 + 50].to_vec())
                };
                let r = String::from_utf8_lossy(&read).into_owned();
                // Odd reads carry varied qualities and a tag, so every field round-trips.
                let (q, tag) = if i % 2 == 1 {
                    (quals(read.len(), i), "\tNM:i:1")
                } else {
                    ("*".to_owned(), "")
                };
                let _ = writeln!(
                    sam_txt,
                    "{n}_{i}\t0\t{n}\t{}\t60\t{cigar}\t*\t0\t0\t{r}\t{q}{tag}",
                    p0 + 1
                );
            }
        }
        // An unplaced tail after the placed records.
        for i in 0..UNPLACED {
            let r = String::from_utf8_lossy(&seqs[0][i * 50..i * 50 + 40]).into_owned();
            let q = quals(40, i);
            let _ = writeln!(sam_txt, "u_{i}\t4\t*\t0\t0\t*\t*\t0\t0\t{r}\t{q}");
        }
        std::fs::write(&fa, fa_txt).ok()?;
        std::fs::write(&sam, sam_txt).ok()?;
        let (fa_s, sam_s, cram_s) = (fa.to_str()?, sam.to_str()?, cram.to_str()?);
        samtools_index_cram((fa_s, sam_s, cram_s), view_opts).then_some((cram, fa))
    }

    /// `faidx` the `FASTA`, write the `SAM` as an indexed `CRAM` (`view_opts` added to `view`).
    fn samtools_index_cram((fa, sam, cram): (&str, &str, &str), view_opts: &[&str]) -> bool {
        let view = [&["view", "-C", "-T", fa, "-o", cram], view_opts, &[sam]].concat();
        samtools(&["faidx", fa]) && samtools(&view) && samtools(&["index", cram])
    }

    const UNPLACED: usize = 30;

    /// `len` Phred+33 qualities varying with `i` and position.
    fn quals(len: usize, i: usize) -> String {
        (0..len)
            .map(|j| char::from(b'#' + u8::try_from((i * 7 + j * 3) % 39).unwrap_or(0)))
            .collect()
    }

    /// The pre-`ws-5z` path: an owned `RecordBuf`, re-encoded as `BAM` and parsed.
    fn via_record_buf(header: &sam::Header, rec: &RecordBuf) -> Result<BamRecord, IoError> {
        let mut w = noodles_bam::io::Writer::from(Vec::new());
        w.write_alignment_record(header, rec)?;
        bam_from_body(w.get_ref().get(4..).unwrap_or_default())
    }

    #[test]
    fn direct_bam_encoding_matches_the_record_buf_path() -> TestResult {
        let dir = std::env::temp_dir().join(format!("tralala_cram_direct_{}", std::process::id()));
        let Some((cram, fa)) = write_two_contig_cram(&dir, &["--output-fmt", "cram,version=3.0"])
        else {
            return Ok(()); // samtools unavailable
        };
        let mut rdr = CramIndexedReader::open(&cram, &fa)?;
        // 3.0: no raw-byte capture, `noodles` decodes every slice.
        assert_eq!(cram_version(&cram)?, (3, 0));
        assert!(!rdr.own_codecs);
        let whole = u64::try_from(CONTIG_LEN)?;
        let ours = rdr.fetch_intervals_by_id(1, &[(0, whole)])?;
        let header = rdr.sam_header.clone();
        let region = Region::new("c2", ..);
        let theirs = rdr.inner.query(&header, &region)?.records();
        let theirs: Vec<BamRecord> = theirs
            .map(|r| via_record_buf(&header, &r?))
            .collect::<Result<_, IoError>>()?;
        assert!(ours.len() > 3_000);
        assert_eq!(ours, theirs);
        let mut unplaced = Vec::new();
        let n = rdr.for_each_unplaced(|r| {
            unplaced.push(r.clone());
            Ok(())
        })?;
        let theirs: Vec<BamRecord> = rdr
            .inner
            .query_unmapped(&header)?
            .map(|r| via_record_buf(&header, &r?))
            .collect::<Result<_, IoError>>()?;
        assert_eq!((n, unplaced.len()), (u64::try_from(UNPLACED)?, UNPLACED));
        assert_eq!(unplaced, theirs);
        let _ = std::fs::remove_dir_all(&dir);
        Ok(())
    }

    fn to_position(one_based: u64) -> Option<Position> {
        usize::try_from(one_based).ok().and_then(Position::new)
    }

    fn names(recs: &[BamRecord]) -> Vec<Vec<u8>> {
        recs.iter().map(|r| r.qname.clone()).collect()
    }

    #[test]
    fn one_pass_fetch_matches_per_interval_queries_and_decodes_each_container_once() -> TestResult {
        let dir = std::env::temp_dir().join(format!("tralala_cram_unit_{}", std::process::id()));
        let Some((cram, fa)) = write_two_contig_cram(&dir, &[]) else {
            return Ok(()); // samtools unavailable
        };
        let start = crate::io_stats::thread_counts();
        let mut rdr = CramIndexedReader::open(&cram, &fa)?;
        // Two contigs do not fit, so entering the second evicts the first.
        rdr.shared.reference.budget_bp = 400_000;
        // Every interval lies in c1's single container, which is decoded once. One interval
        // ends inside a deletion; (1_217, ..) starts right after read c1_11's last base and
        // (.., 1_265) ends on read c1_12's first base (off-by-one guards).
        let ivs = [
            (1_000, 1_100),
            (1_217, 1_230),
            (1_250, 1_265),
            (5_000, 5_050),
            (105_000, 105_400),
        ];
        let together = rdr.fetch_intervals_by_id(0, &ivs)?;
        let after_c1 = crate::io_stats::thread_counts();
        assert_eq!(after_c1[1] - start[1], 1, "containers decoded");
        // Reference: the pre-coalescing path, one raw noodles query per exact interval.
        let mut separate: Vec<Vec<u8>> = Vec::new();
        for (s0, e) in ivs {
            let (Some(lo), Some(hi)) = (to_position(s0 + 1), to_position(e)) else {
                continue;
            };
            let region = Region::new("c1", lo..=hi);
            for rec in rdr.inner.query(&rdr.sam_header, &region)?.records() {
                let r = via_record_buf(&rdr.sam_header, &rec?)?;
                if !separate.contains(&r.qname) {
                    separate.push(r.qname);
                }
            }
        }
        assert!(together.len() >= 6, "{}", together.len());
        assert!(!separate.contains(&b"c1_11".to_vec()));
        assert_eq!(names(&together), separate);
        assert_eq!(rdr.inner.reference_sequence_repository().len(), 1);
        let before = crate::io_stats::thread_counts();
        let c2 = rdr.fetch_intervals_by_id(1, &[(2_000, 2_100)])?;
        // The fetch is charged as on the `BAM` path: this thread's exact deltas, so parallel
        // tests charging the process-wide counters (or switching their source) cannot interfere.
        let after = crate::io_stats::thread_counts();
        let d: Vec<u64> = after.iter().zip(before).map(|(a, b)| a - b).collect();
        let n = u64::try_from(c2.len())?;
        assert_eq!((d[0], d[1], d[4]), (1, 1, n), "{d:?}");
        // The whole small file is one buffered read or two, header included.
        let reads = (after[2] - start[2], after[3] - start[3]);
        assert!(reads.0 <= 3 && reads.1 > 0, "{reads:?}");
        assert!(c2.iter().all(|r| r.ref_id == 1) && !c2.is_empty());
        assert_eq!(rdr.inner.reference_sequence_repository().len(), 1);
        // A sibling takes the boundary container the first reader published, decoding nothing.
        let mut sib = rdr.siblings().open()?;
        let before = crate::io_stats::thread_counts();
        let again = sib.fetch_intervals_by_id(1, &[(2_050, 2_100)])?;
        assert_eq!(crate::io_stats::thread_counts()[1], before[1], "decoded");
        assert!(names(&c2).ends_with(&names(&again)) && !again.is_empty());
        // Uniform depth: a 2 kb window gets about 2 kb / 300 kb of the contig's slice bytes.
        let (all, win) = (
            rdr.estimate_bytes(0, (0, 300_000)),
            rdr.estimate_bytes(0, (1_000, 3_000)),
        );
        assert!(
            all > 100.0 && (50.0..300.0).contains(&(all / win)),
            "{all} {win}"
        );
        let _ = std::fs::remove_dir_all(&dir);
        Ok(())
    }

    /// Sweep plan: one fetch over sorted windows (several sharing a container) hands each window
    /// exactly the records its own fetch returns, decodes each container once, and a far seek
    /// reads that container run's bytes, not a whole read buffer.
    #[test]
    fn merged_fetch_gives_each_window_its_own_records_and_reads_only_its_containers() -> TestResult
    {
        let dir = std::env::temp_dir().join(format!("tralala_cram_plan_{}", std::process::id()));
        let opts = ["--output-fmt", "cram,version=3.1,seqs_per_slice=100"];
        let Some((cram, fa)) = write_two_contig_cram(&dir, &opts) else {
            return Ok(()); // samtools unavailable
        };
        let wins = [
            (1_000, 1_100),
            (1_150, 1_400),
            (2_000, 2_050),
            (150_000, 150_300),
        ];
        let mut rdr = CramIndexedReader::open(&cram, &fa)?;
        assert!(rdr.own_codecs, "3.1 decodes with our codecs");
        let offsets = container_offsets(rdr.inner.index(), 0, &wins);
        assert!(
            offsets.len() >= 2 && offsets.len() < wins.len(),
            "{offsets:?}"
        );
        let before = crate::io_stats::thread_counts();
        let merged = rdr.fetch_intervals_by_id(0, &wins)?;
        let after = crate::io_stats::thread_counts();
        assert_eq!(
            after[1] - before[1],
            u64::try_from(offsets.len())?,
            "containers decoded"
        );
        let size = |o: &u64| rdr.run_ends(&[*o])[0].map_or(u64::MAX, |e| e - o);
        let needed: u64 = offsets.iter().map(size).sum();
        assert!(
            after[3] - before[3] <= needed,
            "{} > {needed}",
            after[3] - before[3]
        );
        for w in wins {
            let mut own = CramIndexedReader::open(&cram, &fa)?;
            let alone = own.fetch_intervals_by_id(0, &[w])?;
            let handed: Vec<BamRecord> = merged
                .iter()
                .filter(|r| {
                    u64::try_from(r.pos0).is_ok_and(|p| p < w.1) && r.reference_end0() > w.0
                })
                .cloned()
                .collect();
            assert_ne!(alone.len(), 0);
            assert_eq!(handed, alone, "{w:?}");
        }
        let _ = std::fs::remove_dir_all(&dir);
        Ok(())
    }

    type TestResult = Result<(), Box<dyn std::error::Error>>;
}
