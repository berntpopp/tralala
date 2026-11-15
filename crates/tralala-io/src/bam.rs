//! Binary `BAM\x01` header & record decoder, `Casava` optical parser, and indexed/stream readers.

mod aux;
mod reader;

use std::io::Read;

use rustc_hash::FxHashMap;

use crate::bgzf::VirtualOffset;
use crate::error::IoError;

pub use reader::{BamIndexedReader, BamStreamReader, encode_bam_header, encode_bam_record};

const BAM_NIBBLE_TO_ACGTN: [u8; 16] = *b"NACNGNNNTNNNNNNN";
pub(crate) const FIXED_RECORD_HEADER_BYTES: usize = 32;
/// Maximum accepted `BAM` record or `SAM` header block size (`256 MiB`) to prevent corrupt-file OOM.
pub const MAX_BAM_BLOCK_SIZE: u32 = 1 << 28;
const MAX_HEADER_PREALLOC: usize = 1 << 16;

/// Reference contig entry from the `BAM` binary reference dictionary.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BamContig {
    /// Reference contig name (`SN`).
    pub name: String,
    /// Reference contig length in bases (`LN`).
    pub len: u64,
}

/// Decoded `BAM\x01` file header (`SAM` header text + binary reference table).
#[derive(Debug, Clone)]
pub struct BamHeader {
    sam_text: String,
    sample_name: Option<String>,
    platform_hint: Option<&'static str>,
    contigs: Vec<BamContig>,
    by_name: FxHashMap<String, usize>,
}

impl BamHeader {
    /// Reads and parses a `BAM\x01` header from an uncompressed `BAM` byte stream.
    pub fn read_from<R: Read>(reader: &mut R) -> Result<Self, IoError> {
        let mut magic = [0_u8; 4];
        reader
            .read_exact(&mut magic)
            .map_err(|e| IoError::InvalidBam(format!("failed to read BAM magic: {e}")))?;
        if &magic != b"BAM\x01" {
            return Err(IoError::InvalidBam(format!(
                "invalid BAM magic {magic:02x?}"
            )));
        }
        let l_text = read_nonneg_len(reader, "BAM l_text")?;
        if l_text > MAX_BAM_BLOCK_SIZE as usize {
            return Err(IoError::InvalidBam(format!(
                "BAM l_text ({l_text}) exceeds maximum {MAX_BAM_BLOCK_SIZE}"
            )));
        }
        let mut raw_text = Vec::with_capacity(l_text.min(MAX_HEADER_PREALLOC));
        reader.take(l_text as u64).read_to_end(&mut raw_text)?;
        if raw_text.len() != l_text {
            return Err(IoError::InvalidBam(
                "unexpected EOF reading BAM SAM header text".to_owned(),
            ));
        }
        while raw_text.last() == Some(&0) {
            raw_text.pop();
        }
        let sam_text = String::from_utf8_lossy(&raw_text).into_owned();
        let sample_name = aux::parse_rg_sample_name(&sam_text);
        let platform_hint = aux::parse_platform_hint(&sam_text);

        let n_ref = read_nonneg_len(reader, "BAM n_ref")?;
        if n_ref > crate::MAX_INDEX_COUNT {
            return Err(IoError::InvalidBam(format!("BAM n_ref {n_ref} > limit")));
        }
        let mut contigs = Vec::with_capacity(n_ref.min(MAX_HEADER_PREALLOC));
        let mut by_name = FxHashMap::default();
        for idx in 0..n_ref {
            let contig = read_bam_contig(reader)?;
            by_name.insert(contig.name.clone(), idx);
            contigs.push(contig);
        }
        Ok(Self {
            sam_text,
            sample_name,
            platform_hint,
            contigs,
            by_name,
        })
    }

    /// Raw `SAM` header text.
    #[inline]
    #[must_use]
    pub fn sam_text(&self) -> &str {
        &self.sam_text
    }

    /// Sample name extracted from `@RG\t...\tSM:<sample>`, if present.
    #[inline]
    #[must_use]
    pub fn sample_name(&self) -> Option<&str> {
        self.sample_name.as_deref()
    }

    /// Sequencing platform hint (`"ont"`, `"hifi"`, `"pacbio"`, or `"sr"`) inferred from `@RG`/`@PG`.
    #[inline]
    #[must_use]
    pub const fn platform_hint(&self) -> Option<&'static str> {
        self.platform_hint
    }

    /// Ordered binary reference contigs.
    #[inline]
    #[must_use]
    pub fn contigs(&self) -> &[BamContig] {
        &self.contigs
    }

    /// Resolves `name` to its 0-based `BAM` `ref_id`.
    #[inline]
    #[must_use]
    pub fn contig_id(&self, name: &str) -> Option<usize> {
        self.by_name.get(name).copied()
    }

    /// Resolves `ref_id` (`>= 0`) to its contig name.
    #[inline]
    #[must_use]
    pub fn contig_name(&self, ref_id: i32) -> Option<&str> {
        let idx = usize::try_from(ref_id).ok()?;
        self.contigs.get(idx).map(|c| c.name.as_str())
    }

    /// Resolves `ref_id` (`>= 0`) to its contig length in bp.
    #[inline]
    #[must_use]
    pub fn contig_len(&self, ref_id: i32) -> Option<u64> {
        let idx = usize::try_from(ref_id).ok()?;
        self.contigs.get(idx).map(|c| c.len)
    }
}

fn read_nonneg_len<R: Read>(reader: &mut R, label: &str) -> Result<usize, IoError> {
    let mut b = [0_u8; 4];
    reader
        .read_exact(&mut b)
        .map_err(|e| IoError::InvalidBam(format!("unexpected EOF reading {label}: {e}")))?;
    let val = i32::from_le_bytes(b);
    usize::try_from(val).map_err(|_| IoError::InvalidBam(format!("negative {label}: {val}")))
}

fn read_bam_contig<R: Read>(reader: &mut R) -> Result<BamContig, IoError> {
    let l_name = read_nonneg_len(reader, "BAM l_name")?;
    if l_name == 0 || l_name > MAX_HEADER_PREALLOC {
        return Err(IoError::InvalidBam(format!(
            "invalid BAM contig name length {l_name}"
        )));
    }
    let mut name_buf = Vec::with_capacity(l_name);
    reader.take(l_name as u64).read_to_end(&mut name_buf)?;
    if name_buf.len() != l_name {
        return Err(IoError::InvalidBam(
            "unexpected EOF reading BAM contig name".to_owned(),
        ));
    }
    while name_buf.last() == Some(&0) {
        name_buf.pop();
    }
    let name = String::from_utf8(name_buf)
        .map_err(|e| IoError::InvalidBam(format!("invalid UTF-8 contig name: {e}")))?;
    let mut len_bytes = [0_u8; 4];
    reader.read_exact(&mut len_bytes)?;
    let len = u64::from(u32::from_le_bytes(len_bytes));
    Ok(BamContig { name, len })
}

/// `BAM` `CIGAR` operation kind (`MIDNSHP=X`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[repr(u8)]
pub enum CigarKind {
    /// `0` (`M`): alignment match (consumes query and reference).
    Match = 0,
    /// `1` (`I`): insertion to the reference (consumes query).
    Ins = 1,
    /// `2` (`D`): deletion from the reference (consumes reference).
    Del = 2,
    /// `3` (`N`): skipped region from the reference (consumes reference).
    RefSkip = 3,
    /// `4` (`S`): soft clipping (consumes query).
    SoftClip = 4,
    /// `5` (`H`): hard clipping (consumes neither).
    HardClip = 5,
    /// `6` (`P`): padding (consumes neither).
    Pad = 6,
    /// `7` (`=`): sequence match (consumes query and reference).
    SeqMatch = 7,
    /// `8` (`X`): sequence mismatch (consumes query and reference).
    SeqDiff = 8,
}

impl CigarKind {
    /// Decodes a 4-bit `BAM` `CIGAR` op code (`0..=8`).
    pub fn from_code(code: u32) -> Result<Self, IoError> {
        match code {
            0 => Ok(Self::Match),
            1 => Ok(Self::Ins),
            2 => Ok(Self::Del),
            3 => Ok(Self::RefSkip),
            4 => Ok(Self::SoftClip),
            5 => Ok(Self::HardClip),
            6 => Ok(Self::Pad),
            7 => Ok(Self::SeqMatch),
            8 => Ok(Self::SeqDiff),
            other => Err(IoError::InvalidBam(format!(
                "invalid CIGAR op code {other}"
            ))),
        }
    }

    /// Returns `true` if this operation advances the reference coordinate (`M`, `D`, `N`, `=`, `X`).
    #[inline]
    #[must_use]
    pub const fn consumes_ref(self) -> bool {
        matches!(
            self,
            Self::Match | Self::Del | Self::RefSkip | Self::SeqMatch | Self::SeqDiff
        )
    }

    /// Returns `true` if this operation advances the read sequence (`M`, `I`, `S`, `=`, `X`).
    #[inline]
    #[must_use]
    pub const fn consumes_query(self) -> bool {
        matches!(
            self,
            Self::Match | Self::Ins | Self::SoftClip | Self::SeqMatch | Self::SeqDiff
        )
    }
}

/// Compact 32-bit `BAM` `CIGAR` operation `(len << 4) | kind`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct CigarOp(u32);

impl CigarOp {
    /// Constructs a [`CigarOp`] from `kind` and operation length (`<= 2^28 - 1`).
    pub fn new(kind: CigarKind, len: u32) -> Result<Self, IoError> {
        if len >= (1_u32 << 28) {
            return Err(IoError::InvalidBam(format!("CIGAR length overflow: {len}")));
        }
        Ok(Self((len << 4) | (kind as u32)))
    }

    /// Validates and wraps a raw `BAM` `u32` `CIGAR` word.
    pub fn from_raw(raw: u32) -> Result<Self, IoError> {
        let _ = CigarKind::from_code(raw & 0xF)?;
        Ok(Self(raw))
    }

    /// Raw `BAM` `u32` `CIGAR` word.
    #[inline]
    #[must_use]
    pub const fn raw(self) -> u32 {
        self.0
    }

    /// Operation kind.
    #[inline]
    #[must_use]
    pub fn kind(self) -> CigarKind {
        CigarKind::from_code(self.0 & 0xF).unwrap_or(CigarKind::Match)
    }

    /// Operation length in bases.
    #[inline]
    #[must_use]
    pub const fn len(self) -> u32 {
        self.0 >> 4
    }

    /// Returns `true` if `len == 0`.
    #[inline]
    #[must_use]
    pub const fn is_empty(self) -> bool {
        (self.0 >> 4) == 0
    }

    /// Returns `true` if this operation consumes reference bases.
    #[inline]
    #[must_use]
    pub fn consumes_ref(self) -> bool {
        self.kind().consumes_ref()
    }

    /// Returns `true` if this operation consumes query bases.
    #[inline]
    #[must_use]
    pub fn consumes_query(self) -> bool {
        self.kind().consumes_query()
    }
}

/// Parsed Illumina / `Casava` 7-field patterned-flowcell optical coordinates.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct FlowcellCoords {
    /// Flowcell lane number.
    pub lane: u16,
    /// Tile identifier.
    pub tile: u32,
    /// Pixel X coordinate on tile.
    pub x: u32,
    /// Pixel Y coordinate on tile.
    pub y: u32,
}

impl FlowcellCoords {
    /// Returns squared Euclidean pixel distance when `self` and `other` share `(lane, tile)`.
    #[inline]
    #[must_use]
    pub const fn distance_sq(&self, other: &Self) -> Option<u64> {
        if self.lane != other.lane || self.tile != other.tile {
            return None;
        }
        let dx = self.x.abs_diff(other.x) as u64;
        let dy = self.y.abs_diff(other.y) as u64;
        Some(dx * dx + dy * dy)
    }
}

/// Zero-allocation strict 7-field `Casava` `inst:run:fc:lane:tile:x:y` parser (`Opus M5` & `M6`).
///
/// Rejects `tll:` simulator `QNAME`s and requires non-empty prefix fields plus strictly
/// numeric `lane`, `tile`, `x`, and `y` fields.
#[must_use]
pub fn parse_illumina_coords(qname: &[u8]) -> Option<FlowcellCoords> {
    if qname.starts_with(b"tll:") {
        return None;
    }
    let mut fields: [&[u8]; 7] = [&[]; 7];
    let mut count = 0_usize;
    for part in qname.split(|&b| b == b':') {
        if part.is_empty() || count >= 7 {
            return None;
        }
        fields[count] = part;
        count += 1;
    }
    if count != 7 {
        return None;
    }
    let lane_u32 = parse_strict_u32(fields[3])?;
    let lane = u16::try_from(lane_u32).ok()?;
    let tile = parse_strict_u32(fields[4])?;
    let x = parse_strict_u32(fields[5])?;
    let y = parse_strict_u32(fields[6])?;
    Some(FlowcellCoords { lane, tile, x, y })
}

fn parse_strict_u32(bytes: &[u8]) -> Option<u32> {
    if bytes.is_empty() {
        return None;
    }
    let mut acc = 0_u32;
    for &b in bytes {
        if !b.is_ascii_digit() {
            return None;
        }
        acc = acc.checked_mul(10)?.checked_add(u32::from(b - b'0'))?;
    }
    Some(acc)
}

/// Decoded `BAM` alignment record with reusable heap buffers.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct BamRecord {
    /// Start [`VirtualOffset`] of this record in the `BGZF` stream.
    pub virtual_offset: VirtualOffset,
    /// Reference contig ID (`-1` if unplaced).
    pub ref_id: i32,
    /// 0-based leftmost alignment coordinate (`-1` if unplaced).
    pub pos0: i32,
    /// Phred-scaled mapping quality (`255` = unavailable).
    pub mapq: u8,
    /// Bitwise `SAM` alignment flags.
    pub flag: u16,
    /// Mate reference contig ID (`-1` if unavailable/unplaced).
    pub next_ref_id: i32,
    /// 0-based leftmost mate coordinate (`-1` if unavailable/unplaced).
    pub next_pos0: i32,
    /// Signed observed template length (`TLEN`).
    pub tlen: i32,
    /// Read template name without trailing `NUL`.
    pub qname: Vec<u8>,
    /// `CIGAR` operations (with `CG:B,I` overflow automatically promoted).
    pub cigar: Vec<CigarOp>,
    /// Uppercase `ACGTN` read sequence decoded from 4-bit `BAM` nibbles.
    pub seq: Vec<u8>,
    /// Raw numeric Phred base qualities (`0..=93`, or `0xFF` if missing).
    pub qual: Vec<u8>,
    /// Haplotype phase tag (`HP:i` / `HP:C`), if present.
    pub hp: Option<u8>,
    /// `PacBio` `CCS` read quality (`rq:f`), if present.
    pub rq: Option<f32>,
    /// Edit distance to reference (`NM`), if present.
    pub nm: Option<u32>,
    /// `true` when split-alignment tag `SA:Z` is present.
    pub has_sa: bool,
    /// Raw `SA:Z` split-alignment string, if present.
    pub sa_tag: Option<String>,
    /// Optional `dx:i` duplex code (`1` = duplex, `0` = simplex, `-1` = simplex parent of duplex).
    pub dx: Option<i32>,
    /// Mean `CpG` 5mC modification probability in `[0.0, 1.0]` parsed from `MM`/`ML`.
    pub mean_cpg_methylation: Option<f32>,
    /// Reusable validated `MM` auxiliary string bytes for windowed `CpG` methylation queries.
    pub mm_raw: Vec<u8>,
    /// Reusable validated `ML` auxiliary probability bytes (`0..=255`) for windowed `CpG` queries.
    pub ml_raw: Vec<u8>,
}

impl BamRecord {
    /// Reference bases consumed by `self.cigar` (`M`, `D`, `N`, `=`, `X`).
    #[must_use]
    pub fn cigar_ref_len(&self) -> u64 {
        self.cigar
            .iter()
            .filter(|op| op.consumes_ref())
            .map(|op| u64::from(op.len()))
            .sum()
    }

    /// Exclusive 0-based reference end coordinate `pos0 as u64 + cigar_ref_len.max(1)` (`Opus I5`).
    ///
    /// Guarantees unmapped-but-placed anchored-IRR mates (`flag & 0x4 != 0`, empty `CIGAR`)
    /// placed at their anchor's `pos0` have span `1` and are retained by region overlap queries.
    #[inline]
    #[must_use]
    pub fn reference_end0(&self) -> u64 {
        let start = u64::try_from(self.pos0).unwrap_or(0);
        start + self.cigar_ref_len().max(1)
    }

    /// Returns `true` if this record is placed on `ref_id` and overlaps `[start0, end)`.
    #[inline]
    #[must_use]
    pub fn overlaps(&self, ref_id: usize, start0: u64, end: u64) -> bool {
        let Ok(rid) = usize::try_from(self.ref_id) else {
            return false;
        };
        let Ok(p0) = u64::try_from(self.pos0) else {
            return false;
        };
        rid == ref_id && p0 < end && self.reference_end0() > start0
    }

    /// Parses Illumina patterned-flowcell coordinates from `self.qname`, if formatted as `Casava`.
    #[inline]
    #[must_use]
    pub fn illumina_coords(&self) -> Option<FlowcellCoords> {
        parse_illumina_coords(&self.qname)
    }

    /// `0x1`: template having multiple segments in sequencing.
    #[inline]
    #[must_use]
    pub const fn is_paired(&self) -> bool {
        (self.flag & 0x1) != 0
    }

    /// `0x4`: segment unmapped.
    #[inline]
    #[must_use]
    pub const fn is_unmapped(&self) -> bool {
        (self.flag & 0x4) != 0
    }

    /// `0x8`: next segment in template unmapped.
    #[inline]
    #[must_use]
    pub const fn is_mate_unmapped(&self) -> bool {
        (self.flag & 0x8) != 0
    }

    /// `0x10`: `SEQ` being reverse complemented.
    #[inline]
    #[must_use]
    pub const fn is_reverse(&self) -> bool {
        (self.flag & 0x10) != 0
    }

    /// `0x100`: secondary alignment.
    #[inline]
    #[must_use]
    pub const fn is_secondary(&self) -> bool {
        (self.flag & 0x100) != 0
    }

    /// `0x400`: `PCR` or optical duplicate.
    #[inline]
    #[must_use]
    pub const fn is_duplicate(&self) -> bool {
        (self.flag & 0x400) != 0
    }

    /// `0x800`: supplementary alignment.
    #[inline]
    #[must_use]
    pub const fn is_supplementary(&self) -> bool {
        (self.flag & 0x800) != 0
    }

    /// Optional `dx:i` duplex tag (`1` = duplex, `0` = simplex, `-1` = simplex parent of duplex).
    #[inline]
    #[must_use]
    pub const fn duplex_code(&self) -> Option<i32> {
        self.dx
    }

    /// Mean `CpG` 5mC modification probability in `[0.0, 1.0]` across `[0, seq.len())`.
    #[inline]
    #[must_use]
    pub fn cpg_methylation_mean(&self) -> Option<f32> {
        self.cpg_methylation_in_query_range(0, self.seq.len())
            .map(|(mean, _)| mean)
    }

    /// Computes `(mean_5mc_prob, methylated_cpg_fraction_gt_0_5)` restricted to `CpG`s in `[q_start, q_end)`.
    #[must_use]
    pub fn cpg_methylation_in_query_range(
        &self,
        q_start: usize,
        q_end: usize,
    ) -> Option<(f32, f32)> {
        let clamped_end = q_end.min(self.seq.len());
        if !self.mm_raw.is_empty() {
            if q_start >= clamped_end {
                return None;
            }
            let mm_str = std::str::from_utf8(&self.mm_raw).ok()?;
            return aux::compute_cpg_methylation_in_range(
                &self.seq,
                self.is_reverse(),
                mm_str,
                &self.ml_raw,
                (q_start, clamped_end),
            );
        }
        if q_start == 0
            && q_end >= self.seq.len()
            && let Some(mean) = self.mean_cpg_methylation
        {
            let frac = if mean > 0.5 { 1.0 } else { 0.0 };
            return Some((mean, frac));
        }
        None
    }

    pub(crate) fn decode_from_block(
        &mut self,
        raw: &[u8],
        voff: VirtualOffset,
    ) -> Result<(), IoError> {
        if raw.len() < FIXED_RECORD_HEADER_BYTES {
            return Err(IoError::InvalidBam(format!(
                "BAM record block ({}) shorter than 32 bytes",
                raw.len()
            )));
        }
        self.virtual_offset = voff;
        self.ref_id = le_i32(raw, 0);
        self.pos0 = le_i32(raw, 4);
        let l_read_name = usize::from(raw[8]);
        if l_read_name == 0 {
            return Err(IoError::InvalidBam("BAM l_read_name is 0".to_owned()));
        }
        self.mapq = raw[9];
        let n_cigar_op = usize::from(u16::from_le_bytes([raw[12], raw[13]]));
        self.flag = u16::from_le_bytes([raw[14], raw[15]]);
        let l_seq_i32 = le_i32(raw, 16);
        let l_seq = usize::try_from(l_seq_i32)
            .map_err(|_| IoError::InvalidBam(format!("negative BAM l_seq {l_seq_i32}")))?;
        self.next_ref_id = le_i32(raw, 20);
        self.next_pos0 = le_i32(raw, 24);
        self.tlen = le_i32(raw, 28);

        let aux_start = decode_variable_fields(self, raw, l_read_name, n_cigar_op, l_seq)?;
        aux::decode_aux_block(&raw[aux_start..], self)
    }
}

fn decode_variable_fields(
    rec: &mut BamRecord,
    raw: &[u8],
    l_read_name: usize,
    n_cigar_op: usize,
    l_seq: usize,
) -> Result<usize, IoError> {
    let qname_end = FIXED_RECORD_HEADER_BYTES + l_read_name;
    let cigar_bytes = n_cigar_op * 4;
    let cigar_end = qname_end + cigar_bytes;
    let packed_seq_len = (l_seq + 1) >> 1;
    let seq_end = cigar_end + packed_seq_len;
    let qual_end = seq_end + l_seq;
    if qual_end > raw.len() {
        return Err(IoError::InvalidBam(format!(
            "BAM variable payload ({qual_end}) overflows record block ({})",
            raw.len()
        )));
    }

    rec.qname.clear();
    rec.qname
        .extend_from_slice(&raw[FIXED_RECORD_HEADER_BYTES..qname_end]);
    while rec.qname.last() == Some(&0) {
        rec.qname.pop();
    }

    rec.cigar.clear();
    rec.cigar.reserve(n_cigar_op);
    for &word in raw[qname_end..cigar_end].as_chunks::<4>().0 {
        rec.cigar.push(CigarOp::from_raw(u32::from_le_bytes(word))?);
    }

    decode_bam_seq(&raw[cigar_end..seq_end], l_seq, &mut rec.seq);
    rec.qual.clear();
    rec.qual.extend_from_slice(&raw[seq_end..qual_end]);
    Ok(qual_end)
}

fn decode_bam_seq(packed: &[u8], l_seq: usize, out: &mut Vec<u8>) {
    out.clear();
    out.reserve(l_seq);
    for (byte_idx, &byte) in packed.iter().enumerate() {
        let pos = byte_idx * 2;
        if pos < l_seq {
            out.push(BAM_NIBBLE_TO_ACGTN[usize::from(byte >> 4)]);
        }
        if pos + 1 < l_seq {
            out.push(BAM_NIBBLE_TO_ACGTN[usize::from(byte & 0xF)]);
        }
    }
}

#[inline]
pub(crate) fn le_i32(buf: &[u8], offset: usize) -> i32 {
    i32::from_le_bytes([
        buf[offset],
        buf[offset + 1],
        buf[offset + 2],
        buf[offset + 3],
    ])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_strict_casava_flowcell_coords_and_ignores_simulator_qnames() {
        let valid = parse_illumina_coords(b"LH00120:88:22G77LT3:2:1101:14520:28910").unwrap();
        assert_eq!(
            valid,
            FlowcellCoords {
                lane: 2,
                tile: 1101,
                x: 14_520,
                y: 28_910,
            }
        );
        let dup = FlowcellCoords {
            lane: 2,
            tile: 1101,
            x: 14_530,
            y: 28_910,
        };
        assert_eq!(valid.distance_sq(&dup), Some(100));

        assert!(parse_illumina_coords(b"tll:sim:fc:1:1101:100:200").is_none());
        assert!(parse_illumina_coords(b"m64011_190830/123/ccs").is_none());
        assert!(parse_illumina_coords(b"A:B:C:1:1101:100x:200").is_none());
        assert!(parse_illumina_coords(b"A:B:C:1:1101:100:200:EXTRA").is_none());
    }

    #[test]
    fn reference_end0_retains_span_one_for_unmapped_placed_irr_mate() {
        let mate = BamRecord {
            ref_id: 0,
            pos0: 3_074_876,
            flag: 0x1 | 0x4 | 0x80,
            cigar: Vec::new(),
            ..BamRecord::default()
        };
        assert_eq!(mate.cigar_ref_len(), 0);
        assert_eq!(mate.reference_end0(), 3_074_877);
        assert!(mate.overlaps(0, 3_074_800, 3_075_000));
        assert!(mate.overlaps(0, 3_074_876, 3_074_877));
        assert!(!mate.overlaps(0, 3_074_877, 3_074_900));
    }
}
