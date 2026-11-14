//! Streaming & indexed `BAM` readers and binary `BAM\x01` serializers.

use std::fs::File;
use std::io::{BufReader, Read, Write};
use std::path::Path;

use rustc_hash::FxHashSet;

use super::{BamContig, BamHeader, BamRecord, CigarKind, CigarOp, FIXED_RECORD_HEADER_BYTES};
use crate::bai::{BAI_DEPTH, BAI_MIN_SHIFT, BamIndex, reg2bin};
use crate::bgzf::{BgzfReader, VirtualOffset};
use crate::error::IoError;

/// Single-pass linear `BAM` stream reader reusing both `BGZF` and record buffers.
#[derive(Debug)]
pub struct BamStreamReader<R> {
    bgzf: BgzfReader<R>,
    header: BamHeader,
    raw_record_buf: Vec<u8>,
}

impl BamStreamReader<BufReader<File>> {
    /// Opens a `BAM` file from disk for sequential streaming.
    pub fn open(bam_path: impl AsRef<Path>) -> Result<Self, IoError> {
        let file = File::open(bam_path.as_ref())?;
        Self::new(BufReader::new(file))
    }
}

impl<R: Read> BamStreamReader<R> {
    /// Wraps any byte stream containing `BGZF`-compressed `BAM\x01` data.
    pub fn new(inner: R) -> Result<Self, IoError> {
        let mut bgzf = BgzfReader::new(inner);
        let header = BamHeader::read_from(&mut bgzf)?;
        Ok(Self {
            bgzf,
            header,
            raw_record_buf: Vec::with_capacity(1024),
        })
    }

    /// Parsed `BAM` header.
    #[inline]
    #[must_use]
    pub const fn header(&self) -> &BamHeader {
        &self.header
    }

    /// Reads the next record into `record`, returning `Ok(false)` at `EOF`.
    pub fn read_record(&mut self, record: &mut BamRecord) -> Result<bool, IoError> {
        let voff = self.bgzf.virtual_offset();
        let Some(block_size) = self.bgzf.read_u32_le_or_eof()? else {
            return Ok(false);
        };
        self.bgzf
            .read_exact_into(&mut self.raw_record_buf, block_size as usize)?;
        record.decode_from_block(&self.raw_record_buf, voff)?;
        Ok(true)
    }
}

struct RegionScanSpec<'a> {
    ref_id: usize,
    intervals: &'a [(u64, u64)],
    max_end: u64,
    chunk_beg: VirtualOffset,
    chunk_end: VirtualOffset,
}

/// Indexed `BAM` reader supporting coalesced region queries and `O(1)` unplaced `EOF` tail jumps.
#[derive(Debug)]
pub struct BamIndexedReader {
    bgzf: BgzfReader<BufReader<File>>,
    header: BamHeader,
    index: BamIndex,
    first_record_offset: VirtualOffset,
    raw_record_buf: Vec<u8>,
}

impl BamIndexedReader {
    /// Opens `<bam_path>` and auto-discovers its `.bai` or `.csi` index.
    pub fn open(bam_path: impl AsRef<Path>) -> Result<Self, IoError> {
        let path = bam_path.as_ref();
        let index = BamIndex::open_for_bam(path)?;
        let file = File::open(path)?;
        Self::from_parts(file, index)
    }

    /// Opens `<bam_path>` using an explicit `.bai` or `.csi` `index_path`.
    pub fn open_with_index(
        bam_path: impl AsRef<Path>,
        index_path: impl AsRef<Path>,
    ) -> Result<Self, IoError> {
        let index = BamIndex::open(index_path)?;
        let file = File::open(bam_path.as_ref())?;
        Self::from_parts(file, index)
    }

    /// Builds an indexed reader from an open `BAM` [`File`] and [`BamIndex`].
    pub fn from_parts(bam_file: File, index: BamIndex) -> Result<Self, IoError> {
        let mut bgzf = BgzfReader::new(BufReader::new(bam_file));
        let header = BamHeader::read_from(&mut bgzf)?;
        let _ = bgzf.fill_uncompressed_slice()?;
        let first_record_offset = bgzf.virtual_offset();
        Ok(Self {
            bgzf,
            header,
            index,
            first_record_offset,
            raw_record_buf: Vec::with_capacity(1024),
        })
    }

    /// Parsed `BAM` header.
    #[inline]
    #[must_use]
    pub const fn header(&self) -> &BamHeader {
        &self.header
    }

    /// Parsed `.bai` / `.csi` index.
    #[inline]
    #[must_use]
    pub const fn index(&self) -> &BamIndex {
        &self.index
    }

    /// Fetches all records overlapping `[start0, end)` on `chrom`, deduplicated and sorted
    /// deterministically by record start [`VirtualOffset`] (`Opus I9`).
    pub fn fetch_region(
        &mut self,
        chrom: &str,
        start0: u64,
        end: u64,
    ) -> Result<Vec<BamRecord>, IoError> {
        let ref_id = self
            .header
            .contig_id(chrom)
            .ok_or_else(|| IoError::MissingContig(chrom.to_owned()))?;
        self.fetch_intervals_by_id(ref_id, &[(start0, end)])
    }

    /// Fetches all records overlapping any interval in `intervals` on `ref_id`, deduplicated
    /// strictly by start [`VirtualOffset`] and sorted in ascending [`VirtualOffset`] order.
    pub fn fetch_intervals_by_id(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
    ) -> Result<Vec<BamRecord>, IoError> {
        if ref_id >= self.header.contigs().len() {
            return Err(IoError::MissingContig(format!("ref_id={ref_id}")));
        }
        let max_end = intervals.iter().map(|&(_, e)| e).max().unwrap_or(0);
        let chunks = self.index.query_intervals(ref_id, intervals);
        let mut seen = FxHashSet::default();
        let mut results = Vec::new();
        let mut scratch = BamRecord::default();

        for (chunk_beg, chunk_end) in chunks {
            let spec = RegionScanSpec {
                ref_id,
                intervals,
                max_end,
                chunk_beg,
                chunk_end,
            };
            self.scan_chunk(&spec, &mut seen, &mut scratch, &mut results)?;
        }
        results.sort_by_key(|r| r.virtual_offset);
        Ok(results)
    }

    fn scan_chunk(
        &mut self,
        spec: &RegionScanSpec<'_>,
        seen: &mut FxHashSet<VirtualOffset>,
        scratch: &mut BamRecord,
        results: &mut Vec<BamRecord>,
    ) -> Result<(), IoError> {
        self.bgzf.seek_virtual(spec.chunk_beg)?;
        while self.bgzf.virtual_offset() < spec.chunk_end {
            let rec_voff = self.bgzf.virtual_offset();
            let Some(block_size) = self.bgzf.read_u32_le_or_eof()? else {
                break;
            };
            self.bgzf
                .read_exact_into(&mut self.raw_record_buf, block_size as usize)?;
            scratch.decode_from_block(&self.raw_record_buf, rec_voff)?;

            let Ok(rid) = usize::try_from(scratch.ref_id) else {
                break;
            };
            if rid > spec.ref_id {
                break;
            }
            if rid < spec.ref_id {
                continue;
            }
            if u64::try_from(scratch.pos0).unwrap_or(0) >= spec.max_end {
                break;
            }
            if spec
                .intervals
                .iter()
                .any(|&(s0, e0)| scratch.overlaps(spec.ref_id, s0, e0))
                && seen.insert(rec_voff)
            {
                results.push(scratch.clone());
            }
        }
        Ok(())
    }

    /// Streams all unplaced (`ref_id == -1`) unmapped reads at the `BAM` tail (`Opus C5`),
    /// reusing a single scratch [`BamRecord`] with zero per-record heap allocation.
    pub fn for_each_unplaced<F>(&mut self, mut on_record: F) -> Result<u64, IoError>
    where
        F: FnMut(&BamRecord) -> Result<(), IoError>,
    {
        if self.index.unplaced_count() == Some(0) {
            return Ok(0);
        }
        let start_voff = self
            .index
            .unplaced_start_offset()
            .unwrap_or(self.first_record_offset);
        self.bgzf.seek_virtual(start_voff)?;

        let mut scratch = BamRecord::default();
        let mut visited = 0_u64;
        loop {
            let voff = self.bgzf.virtual_offset();
            let Some(block_size) = self.bgzf.read_u32_le_or_eof()? else {
                break;
            };
            self.bgzf
                .read_exact_into(&mut self.raw_record_buf, block_size as usize)?;
            scratch.decode_from_block(&self.raw_record_buf, voff)?;
            if scratch.ref_id == -1 {
                on_record(&scratch)?;
                visited += 1;
            }
        }
        Ok(visited)
    }

    /// Collects all unplaced (`ref_id == -1`) unmapped reads from the `BAM` tail.
    pub fn fetch_unplaced(&mut self) -> Result<Vec<BamRecord>, IoError> {
        let mut out = Vec::new();
        self.for_each_unplaced(|rec| {
            out.push(rec.clone());
            Ok(())
        })?;
        Ok(out)
    }
}

/// Serializes an uncompressed `BAM\x01` header (`SAM` text + binary reference table) into `out`.
pub fn encode_bam_header<W: Write>(
    out: &mut W,
    sam_text: &str,
    contigs: &[BamContig],
) -> Result<(), IoError> {
    out.write_all(b"BAM\x01")?;
    let l_text = i32::try_from(sam_text.len())
        .map_err(|_| IoError::InvalidBam("SAM header text too large".to_owned()))?;
    out.write_all(&l_text.to_le_bytes())?;
    out.write_all(sam_text.as_bytes())?;

    let n_ref = i32::try_from(contigs.len())
        .map_err(|_| IoError::InvalidBam("too many BAM contigs".to_owned()))?;
    out.write_all(&n_ref.to_le_bytes())?;
    for c in contigs {
        let l_name = u32::try_from(c.name.len() + 1)
            .map_err(|_| IoError::InvalidBam("contig name too long".to_owned()))?;
        let l_ref = u32::try_from(c.len)
            .map_err(|_| IoError::InvalidBam("contig length exceeds u32".to_owned()))?;
        out.write_all(&l_name.to_le_bytes())?;
        out.write_all(c.name.as_bytes())?;
        out.write_all(&[0])?;
        out.write_all(&l_ref.to_le_bytes())?;
    }
    Ok(())
}

fn prepare_encoded_cigar(rec: &BamRecord, l_seq: u32) -> Result<(Vec<CigarOp>, Vec<u8>), IoError> {
    if u16::try_from(rec.cigar.len()).is_ok() {
        return Ok((rec.cigar.clone(), Vec::new()));
    }
    let ref_span = u32::try_from(rec.cigar_ref_len())
        .map_err(|_| IoError::InvalidBam("ref span exceeds u32".to_owned()))?;
    let n_cg = u32::try_from(rec.cigar.len())
        .map_err(|_| IoError::InvalidBam("CG array length exceeds u32".to_owned()))?;
    let mut cg_aux = Vec::with_capacity(8 + rec.cigar.len() * 4);
    cg_aux.extend_from_slice(b"CGBI");
    cg_aux.extend_from_slice(&n_cg.to_le_bytes());
    for op in &rec.cigar {
        cg_aux.extend_from_slice(&op.raw().to_le_bytes());
    }
    let placeholder = vec![
        CigarOp::new(CigarKind::SoftClip, l_seq)?,
        CigarOp::new(CigarKind::RefSkip, ref_span)?,
    ];
    Ok((placeholder, cg_aux))
}

/// Serializes one binary `BAM` record (including `block_size` prefix and automatic `CG:B,I`
/// long-read `CIGAR` overflow promotion when `rec.cigar.len() > 65535`) with optional raw `aux`.
pub fn encode_bam_record<W: Write>(
    out: &mut W,
    rec: &BamRecord,
    raw_aux: &[u8],
) -> Result<(), IoError> {
    if !rec.qual.is_empty() && rec.qual.len() != rec.seq.len() {
        return Err(IoError::InvalidBam("seq/qual length mismatch".to_owned()));
    }
    let l_read_name = u8::try_from(rec.qname.len() + 1)
        .map_err(|_| IoError::InvalidBam("qname exceeds 254 bytes".to_owned()))?;
    let l_seq = u32::try_from(rec.seq.len())
        .map_err(|_| IoError::InvalidBam("seq length exceeds u32".to_owned()))?;
    let (header_cigar, cg_aux) = prepare_encoded_cigar(rec, l_seq)?;
    let packed_seq = pack_bam_seq(&rec.seq);
    let block_len = FIXED_RECORD_HEADER_BYTES
        + usize::from(l_read_name)
        + header_cigar.len() * 4
        + packed_seq.len()
        + rec.seq.len()
        + cg_aux.len()
        + raw_aux.len();
    let block_size = u32::try_from(block_len)
        .map_err(|_| IoError::InvalidBam("BAM record exceeds 4 GiB".to_owned()))?;

    #[expect(
        clippy::cast_possible_truncation,
        reason = "header_cigar.len() <= u16::MAX due to CG:B,I promotion"
    )]
    let n_cigar_u16 = header_cigar.len() as u16;
    let bin = compute_bam_bin(rec);

    out.write_all(&block_size.to_le_bytes())?;
    out.write_all(&rec.ref_id.to_le_bytes())?;
    out.write_all(&rec.pos0.to_le_bytes())?;
    out.write_all(&[l_read_name, rec.mapq])?;
    out.write_all(&bin.to_le_bytes())?;
    out.write_all(&n_cigar_u16.to_le_bytes())?;
    out.write_all(&rec.flag.to_le_bytes())?;
    out.write_all(&l_seq.to_le_bytes())?;
    out.write_all(&rec.next_ref_id.to_le_bytes())?;
    out.write_all(&rec.next_pos0.to_le_bytes())?;
    out.write_all(&rec.tlen.to_le_bytes())?;
    out.write_all(&rec.qname)?;
    out.write_all(&[0])?;
    for op in &header_cigar {
        out.write_all(&op.raw().to_le_bytes())?;
    }
    out.write_all(&packed_seq)?;
    if rec.qual.is_empty() && !rec.seq.is_empty() {
        out.write_all(&vec![0xFF_u8; rec.seq.len()])?;
    } else {
        out.write_all(&rec.qual)?;
    }
    out.write_all(&cg_aux)?;
    out.write_all(raw_aux)?;
    Ok(())
}

fn compute_bam_bin(rec: &BamRecord) -> u16 {
    if rec.ref_id < 0 || rec.pos0 < 0 {
        return 4680;
    }
    let start0 = u64::try_from(rec.pos0).unwrap_or(0);
    let end = if rec.is_unmapped() {
        start0 + 1
    } else {
        rec.reference_end0()
    };
    let bin = reg2bin(start0, end, BAI_MIN_SHIFT, BAI_DEPTH);
    u16::try_from(bin).unwrap_or(0)
}

fn pack_bam_seq(seq: &[u8]) -> Vec<u8> {
    let mut out = vec![0_u8; (seq.len() + 1) >> 1];
    for (idx, &b) in seq.iter().enumerate() {
        let nib: u8 = match b.to_ascii_uppercase() {
            b'A' => 1,
            b'C' => 2,
            b'G' => 4,
            b'T' | b'U' => 8,
            _ => 15,
        };
        if (idx & 1) == 0 {
            out[idx >> 1] |= nib << 4;
        } else {
            out[idx >> 1] |= nib;
        }
    }
    out
}
