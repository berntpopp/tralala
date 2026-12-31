//! Binary `BAM\x01` header & record decoder and indexed/stream readers.

mod aux;
#[cfg(any(test, feature = "test-support"))]
mod encode;
mod header_text;
mod map_batch;
mod reader;
mod span_file;

use std::io::Read;

use rustc_hash::FxHashMap;

use crate::bgzf::VirtualOffset;
use crate::error::IoError;

#[cfg(feature = "cram")]
pub(crate) use aux::USED_AUX_TAGS;
#[cfg(any(test, feature = "test-support"))]
pub use encode::encode_bam_record;
pub(crate) use map_batch::MapBatch;
pub(crate) use reader::BamSiblings;
pub use reader::{BamIndexedReader, BamStreamReader, encode_bam_header};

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
    sample_names: Vec<String>,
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
        let sample_names = header_text::sample_names(&sam_text);
        let platform_hint = header_text::parse_platform_hint(&sam_text);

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
            sample_names,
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

    /// Sample name extracted from the first `@RG\t...\tSM:<sample>`, if present.
    #[inline]
    #[must_use]
    pub fn sample_name(&self) -> Option<&str> {
        self.sample_names.first().map(String::as_str)
    }

    /// Every distinct `@RG SM` sample name, in header order.
    #[inline]
    #[must_use]
    pub fn sample_names(&self) -> &[String] {
        &self.sample_names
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
    /// Phase set the haplotype tag belongs to (`PS:i`), if present.
    pub ps: Option<std::num::NonZeroU32>,
    /// `PacBio` `CCS` read quality (`rq:f`), if present.
    pub rq: Option<f32>,
    /// `true` when split-alignment tag `SA:Z` is present.
    pub has_sa: bool,
    /// Edit distance to the reference (`NM:i`, or counted from `CRAM` read features), if known.
    pub nm: Option<u32>,
    /// Optional `dx:i` duplex code (`1` = duplex, `0` = simplex, `-1` = simplex parent of duplex).
    pub dx: Option<i32>,
    /// Mean `CpG` 5mC modification probability in `[0.0, 1.0]` parsed from `MM`/`ML`.
    pub mean_cpg_methylation: Option<f32>,
    /// The validated `MM`/`ML` `CpG` 5mC calls behind `mean_cpg_methylation`, in walk order, for
    /// windowed `CpG` queries (empty without a mean): `(query index, ML byte)`.
    pub cpg_sites: Vec<(u32, u8)>,
}

impl BamRecord {
    /// `NM` against `refseq` (its contig, 0-based): mismatched aligned bases plus inserted and
    /// deleted bp. A non-`ACGT` reference base matches the read's `N`, as decoded bases do.
    /// `None`: unmapped, or the alignment runs past `refseq`.
    #[must_use]
    pub fn reference_edits(&self, refseq: &[u8]) -> Option<u32> {
        if self.is_unmapped() {
            return None;
        }
        let base = |b: u8| match b.to_ascii_uppercase() {
            c @ (b'A' | b'C' | b'G' | b'T') => c,
            _ => b'N',
        };
        let (mut rp, mut qp, mut edits) = (usize::try_from(self.pos0).ok()?, 0, 0);
        for op in &self.cigar {
            let n = op.len() as usize;
            match op.kind() {
                CigarKind::Match | CigarKind::SeqMatch | CigarKind::SeqDiff => {
                    let (r, q) = (refseq.get(rp..rp + n)?, self.seq.get(qp..qp + n)?);
                    edits += r.iter().zip(q).filter(|(r, q)| base(**r) != **q).count();
                    (rp, qp) = (rp + n, qp + n);
                }
                CigarKind::Ins => (qp, edits) = (qp + n, edits + n),
                CigarKind::Del => (rp, edits) = (rp + n, edits + n),
                CigarKind::SoftClip => qp += n,
                CigarKind::RefSkip => rp += n,
                CigarKind::HardClip | CigarKind::Pad => {}
            }
        }
        u32::try_from(edits).ok()
    }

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
    #[cfg(any(test, feature = "test-support"))]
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
    #[cfg(any(test, feature = "test-support"))]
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
        if !self.cpg_sites.is_empty() {
            if q_start >= clamped_end {
                return None;
            }
            return aux::cpg_stats(&self.cpg_sites, (q_start, clamped_end));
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

    /// Sets the tag-derived fields from the `BAM` auxiliary block `aux` alone.
    #[cfg(feature = "cram")]
    pub(crate) fn decode_aux(&mut self, aux: &[u8]) -> Result<(), IoError> {
        aux::decode_aux_block(aux, self, false)
    }

    pub(crate) fn decode_from_block(
        &mut self,
        raw: &[u8],
        voff: VirtualOffset,
    ) -> Result<(), IoError> {
        let (l_read_name, n_cigar_op, l_seq) = self.decode_fixed_header(raw, voff)?;
        let aux_start = decode_variable_fields(self, raw, (l_read_name, n_cigar_op, l_seq), true)?;
        aux::decode_aux_block(&raw[aux_start..], self, false)
    }

    /// Light decode for sink/probe sweeps: skips base qualities and non-`dx`/`NM` tag work
    /// (still promotes `CG:B,I` placeholders and validates `CIGAR` query length).
    pub(crate) fn decode_lite_from_block(
        &mut self,
        raw: &[u8],
        voff: VirtualOffset,
    ) -> Result<(), IoError> {
        let (l_read_name, n_cigar_op, l_seq) = self.decode_fixed_header(raw, voff)?;
        let aux_start = decode_variable_fields(self, raw, (l_read_name, n_cigar_op, l_seq), false)?;
        aux::decode_aux_block(&raw[aux_start..], self, true)
    }

    /// Header-only decode for fragment-geometry sweeps (`frag_gc`): fixed header fields plus a
    /// synthetic `CIGAR` span giving the exact `reference_end0()`, clearing name, bases, qualities
    /// and tag-derived fields so no stale state leaks from an earlier full decode.
    pub(crate) fn decode_header_from_block(
        &mut self,
        raw: &[u8],
        voff: VirtualOffset,
        ref_span: u32,
    ) -> Result<(), IoError> {
        let _ = self.decode_fixed_header(raw, voff)?;
        self.qname.clear();
        self.seq.clear();
        self.qual.clear();
        self.cigar.clear();
        (self.hp, self.ps, self.rq, self.dx) = (None, None, None, None);
        self.has_sa = false;
        self.nm = None;
        self.mean_cpg_methylation = None;
        self.cpg_sites.clear();
        if ref_span > 0 {
            self.cigar.push(CigarOp::new(CigarKind::Match, ref_span)?);
        }
        Ok(())
    }

    fn decode_fixed_header(
        &mut self,
        raw: &[u8],
        voff: VirtualOffset,
    ) -> Result<(usize, usize, usize), IoError> {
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
        Ok((l_read_name, n_cigar_op, l_seq))
    }
}

/// Raw `qname` slice (trailing NULs trimmed) straight from a raw `BAM` record block.
pub(super) fn raw_qname(raw: &[u8]) -> Option<&[u8]> {
    let len = usize::from(*raw.get(8)?);
    let mut name = raw.get(FIXED_RECORD_HEADER_BYTES..FIXED_RECORD_HEADER_BYTES + len)?;
    while let Some(rest) = name.strip_suffix(&[0]) {
        name = rest;
    }
    Some(name)
}

fn decode_variable_fields(
    rec: &mut BamRecord,
    raw: &[u8],
    (l_read_name, n_cigar_op, l_seq): (usize, usize, usize),
    with_qual: bool,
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
    if with_qual {
        rec.qual.extend_from_slice(&raw[seq_end..qual_end]);
    }
    Ok(qual_end)
}

fn decode_bam_seq(packed: &[u8], l_seq: usize, out: &mut Vec<u8>) {
    out.clear();
    out.resize(l_seq + (l_seq & 1), 0);
    for (pair, &byte) in out.as_chunks_mut::<2>().0.iter_mut().zip(packed) {
        *pair = [byte >> 4, byte & 0xF].map(|n| BAM_NIBBLE_TO_ACGTN[usize::from(n)]);
    }
    out.truncate(l_seq);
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
