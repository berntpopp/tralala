//! Indexed `CRAM` input (`.crai`, design §4.7) adapted to [`BamRecord`].
//!
//! Each record is decoded by `noodles-cram` against the `-f` reference, re-encoded as a raw
//! `BAM` record and parsed by the same decoder as `BAM` input, so tags, flags and qualities
//! follow one code path. `CRAI` has no per-contig read counts: sex inference falls back.

use std::fs::File;
use std::hash::{Hash, Hasher};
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

/// Indexed `CRAM` reader yielding decoded [`BamRecord`]s.
pub struct CramIndexedReader {
    inner: cram::io::IndexedReader<File>,
    sam_header: sam::Header,
    header: BamHeader,
    bam_buf: noodles_bam::io::Writer<Vec<u8>>,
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
        let fa = fasta::io::indexed_reader::Builder::default().build_from_path(fasta_path)?;
        let repo = fasta::Repository::new(fasta::repository::adapters::IndexedReader::new(fa));
        let mut inner = cram::io::indexed_reader::Builder::default()
            .set_reference_sequence_repository(repo)
            .build_from_path(cram_path)?;
        let sam_header = inner.read_header()?;
        let header = bam_header_from_sam(&sam_header)?;
        Ok(Self {
            inner,
            sam_header,
            header,
            bam_buf: noodles_bam::io::Writer::from(Vec::new()),
        })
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
        let name = self
            .header
            .contigs()
            .get(ref_id)
            .map(|c| c.name.clone())
            .ok_or_else(|| IoError::MissingContig(format!("ref_id={ref_id}")))?;
        let mut seen = FxHashSet::default();
        let mut out = Vec::new();
        for &(s0, e) in &crate::harvest::coalesce_genomic_intervals(intervals, 0) {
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
                let bam = decode_as_bam(bam_buf, sam_header, &rec?)?;
                if seen.insert(bam.virtual_offset) {
                    out.push(bam);
                }
            }
        }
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
        // Streamed one record at a time: a WGS unmapped tail can be millions of reads.
        let Self {
            inner,
            sam_header,
            bam_buf,
            ..
        } = self;
        let mut n = 0_u64;
        for rec in inner.query_unmapped(sam_header)? {
            on_record(&decode_as_bam(bam_buf, sam_header, &rec?)?)?;
            n += 1;
        }
        Ok(n)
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
