//! Indexed `CRAM` input (`.crai`, design §4.7) adapted to [`BamRecord`].
//!
//! Each record is decoded by `noodles-cram` against the `-f` reference, re-encoded as a raw
//! `BAM` record and parsed by the same decoder as `BAM` input, so tags, flags and qualities
//! follow one code path. `CRAI` has no per-contig read counts: sex inference falls back.

use std::fs::File;
use std::hash::{Hash, Hasher};
use std::io::{Read, Seek, SeekFrom};
use std::path::Path;

use noodles_core::{Position, Region};
use noodles_cram as cram;
use noodles_fasta as fasta;
use noodles_sam as sam;
use noodles_sam::alignment::io::Write as _;
use rustc_hash::{FxHashSet, FxHasher};

use crate::IoError;
use crate::bam::{BamContig, BamHeader, BamRecord, encode_bam_header};
use crate::bgzf::VirtualOffset;
use tralala_core::num::u64_to_f64;

/// Indexed `CRAM` reader yielding decoded [`BamRecord`]s.
pub struct CramIndexedReader {
    inner: cram::io::IndexedReader<CountedFile>,
    sam_header: sam::Header,
    header: BamHeader,
    bam_buf: noodles_bam::io::Writer<Vec<u8>>,
    /// Contig of the previous fetch; switching contigs evicts the cached `FASTA` sequences.
    last_ref_id: Option<usize>,
    /// Placed `CRAI` slices as `(ref_id, start0, end, slice bytes)`, sorted, and the widest span.
    slices: (Vec<(usize, u64, u64, u64)>, u64),
}

/// Exact query intervals closer than this share one `.crai` query, so a container holding
/// several loci is decoded once; records are then filtered back to the exact intervals.
const CRAM_QUERY_GAP_BP: u64 = 65_536;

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
        let fa = fasta::io::indexed_reader::Builder::default().build_from_path(fasta_path)?;
        let repo = fasta::Repository::new(fasta::repository::adapters::IndexedReader::new(fa));
        let mut inner = cram::io::indexed_reader::Builder::default()
            .set_reference_sequence_repository(repo)
            .set_index(cram::fs::read_associated_index(cram_path)?)
            .build_from_reader(CountedFile(File::open(cram_path)?))?;
        let sam_header = inner.read_header()?;
        let header = bam_header_from_sam(&sam_header)?;
        let slices = placed_slices(inner.index());
        Ok(Self {
            inner,
            sam_header,
            header,
            bam_buf: noodles_bam::io::Writer::from(Vec::new()),
            last_ref_id: None,
            slices,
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
        let name = self
            .header
            .contigs()
            .get(ref_id)
            .map(|c| c.name.clone())
            .ok_or_else(|| IoError::MissingContig(format!("ref_id={ref_id}")))?;
        if self.last_ref_id.replace(ref_id) != Some(ref_id) {
            // Callers visit contigs in order: keep at most one decoded contig resident per reader.
            self.inner.reference_sequence_repository().clear();
        }
        let mut seen = FxHashSet::default();
        let mut out = crate::bam::MapBatch::new(map);
        let exact = crate::harvest::coalesce_genomic_intervals(intervals, 0);
        let groups = exact.chunk_by(|a, b| b.0 <= a.1.saturating_add(CRAM_QUERY_GAP_BP));
        // One `CRAI` query per group stands in for the `BAM` path's index chunks.
        crate::io_stats::add_fetch(groups.clone().count());
        for group in groups {
            let (Some(&(s0, _)), Some(&(_, e))) = (group.first(), group.last()) else {
                continue;
            };
            let (Some(lo), Some(hi)) = (to_position(s0 + 1), to_position(e.max(s0 + 1))) else {
                continue;
            };
            let region = Region::new(name.as_str(), lo..=hi);
            let Self {
                inner,
                sam_header,
                bam_buf,
                ..
            } = self;
            for rec in inner.query(sam_header, &region)?.records() {
                let rec = rec?;
                if !overlaps_any(&rec, group) {
                    continue;
                }
                let bam = decode_as_bam(bam_buf, sam_header, &rec)?;
                if seen.insert(bam.virtual_offset) {
                    out.push(&bam);
                }
            }
        }
        let out = out.finish();
        crate::io_stats::add_records(None, out.len());
        Ok(out)
    }

    /// Streams every unplaced (unmapped, no coordinate) record.
    pub fn for_each_unplaced<F>(&mut self, mut on_record: F) -> Result<u64, IoError>
    where
        F: FnMut(&BamRecord) -> Result<(), IoError>,
    {
        // noodles seeks to EOF and fails to read a container when CRAI has no unmapped slice.
        if self
            .inner
            .index()
            .iter()
            .all(|r| r.reference_sequence_id().is_some())
        {
            return Ok(0);
        }
        // Unmapped records need no reference sequence.
        self.inner.reference_sequence_repository().clear();
        self.last_ref_id = None;
        // Streamed one record at a time: a WGS unmapped tail can be millions of reads.
        let Self {
            inner,
            sam_header,
            bam_buf,
            ..
        } = self;
        crate::io_stats::add_fetch(1);
        let mut n = 0_u64;
        for rec in inner.query_unmapped(sam_header)? {
            on_record(&decode_as_bam(bam_buf, sam_header, &rec?)?)?;
            n += 1;
        }
        crate::io_stats::add_records(None, usize::try_from(n).unwrap_or(usize::MAX));
        Ok(n)
    }
}

/// The `CRAM` file, charging every read request to [`crate::io_stats`] as the `BAM` path does.
struct CountedFile(File);

impl Read for CountedFile {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let n = self.0.read(buf)?;
        crate::io_stats::add_read(n);
        Ok(n)
    }
}

impl Seek for CountedFile {
    fn seek(&mut self, pos: SeekFrom) -> std::io::Result<u64> {
        self.0.seek(pos)
    }
}

/// Re-encodes `rec` as a raw `BAM` record and decodes it with the `BAM` parser. The synthetic
/// virtual offset hashes (ref, pos, flag, name): unique per alignment record, stable across
/// fetches, so per-locus deduplication behaves as for `BAM`.
fn decode_as_bam(
    buf: &mut noodles_bam::io::Writer<Vec<u8>>,
    header: &sam::Header,
    rec: &sam::alignment::RecordBuf,
) -> Result<BamRecord, IoError> {
    buf.get_mut().clear();
    buf.write_alignment_record(header, rec)?;
    let body = buf
        .get_ref()
        .get(4..)
        .ok_or_else(|| IoError::InvalidBam("CRAM record re-encode was empty".to_owned()))?;
    let mut out = BamRecord::default();
    out.decode_from_block(body, VirtualOffset(0))?;
    let mut h = FxHasher::default();
    (out.ref_id, out.pos0, out.flag, &out.qname).hash(&mut h);
    out.virtual_offset = VirtualOffset(h.finish());
    Ok(out)
}

/// `noodles` query semantics against sorted disjoint 0-based half-open `ivs`: the closed 1-based
/// alignment span `[start, end]` intersects some `[s0 + 1, e]`.
fn overlaps_any(rec: &sam::alignment::RecordBuf, ivs: &[(u64, u64)]) -> bool {
    let (Some(start), Some(end)) = (rec.alignment_start(), rec.alignment_end()) else {
        return false;
    };
    let (Ok(start), Ok(end)) = (
        u64::try_from(usize::from(start)),
        u64::try_from(usize::from(end)),
    ) else {
        return false;
    };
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

fn to_position(one_based: u64) -> Option<Position> {
    usize::try_from(one_based).ok().and_then(Position::new)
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

    use super::*;

    const CONTIG_LEN: usize = 300_000;

    fn samtools(args: &[&str]) -> bool {
        Command::new("samtools")
            .args(args)
            .output()
            .is_ok_and(|o| o.status.success())
    }

    /// Two-contig indexed `CRAM` with 50 bp reads every 97 bp, some spanning a 30 bp deletion.
    fn write_two_contig_cram(dir: &Path) -> Option<(PathBuf, PathBuf)> {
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
                let _ = writeln!(
                    sam_txt,
                    "{n}_{i}\t0\t{n}\t{}\t60\t{cigar}\t*\t0\t0\t{r}\t*",
                    p0 + 1
                );
            }
        }
        std::fs::write(&fa, fa_txt).ok()?;
        std::fs::write(&sam, sam_txt).ok()?;
        let (fa_s, sam_s, cram_s) = (fa.to_str()?, sam.to_str()?, cram.to_str()?);
        (samtools(&["faidx", fa_s])
            && samtools(&["view", "-C", "-T", fa_s, "-o", cram_s, sam_s])
            && samtools(&["index", cram_s]))
        .then_some((cram, fa))
    }

    fn names(recs: &[BamRecord]) -> Vec<Vec<u8>> {
        recs.iter().map(|r| r.qname.clone()).collect()
    }

    #[test]
    fn coalesced_queries_match_per_interval_queries_and_evict_fasta_per_contig() -> TestResult {
        let dir = std::env::temp_dir().join(format!("tralala_cram_unit_{}", std::process::id()));
        let Some((cram, fa)) = write_two_contig_cram(&dir) else {
            return Ok(()); // samtools unavailable
        };
        let mut rdr = CramIndexedReader::open(&cram, &fa)?;
        // Close intervals share one query and the 100 kb jump starts a second group. One interval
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
        // Reference: the pre-coalescing path, one raw noodles query per exact interval.
        let mut separate: Vec<Vec<u8>> = Vec::new();
        for (s0, e) in ivs {
            let (Some(lo), Some(hi)) = (to_position(s0 + 1), to_position(e)) else {
                continue;
            };
            let region = Region::new("c1", lo..=hi);
            for rec in rdr.inner.query(&rdr.sam_header, &region)?.records() {
                let r = decode_as_bam(&mut rdr.bam_buf, &rdr.sam_header, &rec?)?;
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
        assert!(d[2] > 0 && d[3] > 0, "{d:?}");
        assert!(c2.iter().all(|r| r.ref_id == 1) && !c2.is_empty());
        assert_eq!(rdr.inner.reference_sequence_repository().len(), 1);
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

    type TestResult = Result<(), Box<dyn std::error::Error>>;
}
