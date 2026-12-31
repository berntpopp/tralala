//! Compact held form of a locus's harvested reads (#56): every read waits for genotyping as one
//! allocation with its sequence and qualities palette-packed, and is decoded back to a
//! [`RawReadRecord`] per use.

use std::collections::BTreeMap;
use std::num::NonZeroU32;

use super::LocusHarvestInput;
use super::types::RawReadRecord;
use crate::catalog::LocusSpec;
use crate::genotype::LocusRefContext;

/// A palette of at most this many values packs at 4 bits a value (at most 4: at 2 bits).
const MAX_PALETTE: usize = 16;

/// A palette: up to [`MAX_PALETTE`] distinct bytes, ascending, and how many (`0`: verbatim).
type Palette = ([u8; MAX_PALETTE], u8);

/// Default Phred quality substituted for missing (`0xFF` / length-mismatched) or `> MAX_PHRED` `BAM` qualities.
const DEFAULT_MISSING_QUAL: u8 = 30;

/// 16-entry 4-bit subset LUT (`A=1, C=2, G=4, T=8`) mapping any `ACGT` subset to its exact
/// ascending [`Palette`], preserving byte-exact `PartialEq` on `<= 3`-base STRs.
const DNA_PALETTE: [Palette; 16] = {
    const BASES: [u8; 4] = *b"ACGT";
    let mut table = [([0_u8; MAX_PALETTE], 0_u8); 16];
    let mut mask = 0_usize;
    while mask < 16 {
        let mut pal = [0_u8; MAX_PALETTE];
        let mut n = 0_usize;
        let mut bit = 0_usize;
        while bit < 4 {
            if (mask & (1 << bit)) != 0 {
                pal[n] = BASES[bit];
                n += 1;
            }
            bit += 1;
        }
        #[expect(clippy::cast_possible_truncation, reason = "n <= 4")]
        {
            table[mask] = (pal, n as u8);
        }
        mask += 1;
    }
    table
};

/// Fast palette for DNA sequences using [`DNA_PALETTE`], falling back to [`palette`] on non-`ACGT`.
fn dna_palette(v: &[u8]) -> Palette {
    let mut mask = 0_u8;
    for &b in v {
        match b {
            b'A' => mask |= 1,
            b'C' => mask |= 2,
            b'G' => mask |= 4,
            b'T' => mask |= 8,
            _ => return palette(v),
        }
    }
    DNA_PALETTE[usize::from(mask)]
}

#[inline]
const fn sanitize_qual_byte(q: u8) -> u8 {
    if q > super::types::MAX_PHRED {
        DEFAULT_MISSING_QUAL
    } else {
        q
    }
}

/// Palette of `v` after per-byte `BAM` quality sanitization (`> MAX_PHRED -> 30`).
fn sanitized_qual_palette(v: &[u8]) -> Palette {
    let mut seen = [false; 256];
    for &b in v {
        seen[usize::from(sanitize_qual_byte(b))] = true;
    }
    let (mut pal, mut n) = ([0_u8; MAX_PALETTE], 0_u8);
    for b in (0..=u8::MAX).filter(|&b| seen[usize::from(b)]) {
        let Some(slot) = pal.get_mut(usize::from(n)) else {
            return (pal, 0);
        };
        *slot = b;
        n += 1;
    }
    (pal, n)
}

/// Appends `v` after per-byte `BAM` quality sanitization, matching [`pack`] byte-for-byte.
fn pack_sanitized(v: &[u8], (pal, n): Palette, blob: &mut Vec<u8>) {
    let pal = &pal[..usize::from(n)];
    if pal.is_empty() {
        blob.extend(v.iter().map(|&b| sanitize_qual_byte(b)));
        return;
    }
    let mut index = [0_u8; 256];
    for (i, &b) in (0_u8..).zip(pal) {
        index[usize::from(b)] = i;
    }
    blob.extend_from_slice(pal);
    let at = |b: u8| index[usize::from(sanitize_qual_byte(b))];
    let byte = |chunk: &[u8]| {
        let shifts = (0..).step_by(width(pal.len()).0);
        (chunk.iter().zip(shifts)).fold(0, |acc, (&b, s)| acc | (at(b) << s))
    };
    let tail = if pal.len() <= 4 {
        let whole = v.as_chunks::<4>();
        blob.extend(
            (whole.0.iter()).map(|c| at(c[0]) | at(c[1]) << 2 | at(c[2]) << 4 | at(c[3]) << 6),
        );
        whole.1
    } else {
        let whole = v.as_chunks::<2>();
        blob.extend(whole.0.iter().map(|c| at(c[0]) | at(c[1]) << 4));
        whole.1
    };
    if !tail.is_empty() {
        blob.push(byte(tail));
    }
}

fn qual_palette_and_len(
    seq_len: usize,
    raw_qual: &[u8],
    sanitize_bam_qual: bool,
) -> (Palette, usize, bool) {
    let missing =
        sanitize_bam_qual && (raw_qual.len() != seq_len || raw_qual.first() == Some(&0xFF));
    if missing {
        let mut pal = [0_u8; MAX_PALETTE];
        let n = u8::from(seq_len > 0);
        if seq_len > 0 {
            pal[0] = DEFAULT_MISSING_QUAL;
        }
        return ((pal, n), seq_len, true);
    }
    let pal = if sanitize_bam_qual {
        sanitized_qual_palette(raw_qual)
    } else {
        palette(raw_qual)
    };
    (pal, raw_qual.len(), false)
}

/// The distinct bytes of `v`, or none (verbatim) when there are more than [`MAX_PALETTE`].
fn palette(v: &[u8]) -> Palette {
    let mut seen = [false; 256];
    for &b in v {
        seen[usize::from(b)] = true;
    }
    let (mut pal, mut n) = ([0_u8; MAX_PALETTE], 0_u8);
    for b in (0..=u8::MAX).filter(|&b| seen[usize::from(b)]) {
        let Some(slot) = pal.get_mut(usize::from(n)) else {
            return (pal, 0);
        };
        *slot = b;
        n += 1;
    }
    (pal, n)
}

/// `(bits a value, values a byte)` under a palette of `n` values.
const fn width(n: usize) -> (usize, usize) {
    if n <= 4 { (2, 4) } else { (4, 2) }
}

/// Held bytes of `len` values under a palette of `n` (`0`: verbatim).
const fn held_len(len: usize, n: usize) -> usize {
    if n == 0 {
        len
    } else {
        n + len.div_ceil(width(n).1)
    }
}

/// Appends `v`: its palette `pal`, then its palette indices packed low bits first; or `v`
/// verbatim (an empty palette).
fn pack(v: &[u8], (pal, n): Palette, blob: &mut Vec<u8>) {
    let pal = &pal[..usize::from(n)];
    if pal.is_empty() {
        blob.extend_from_slice(v);
        return;
    }
    let mut index = [0_u8; 256];
    for (i, &b) in (0_u8..).zip(pal) {
        index[usize::from(b)] = i;
    }
    blob.extend_from_slice(pal);
    // Whole packed bytes are packed as fixed arrays (no per-value shift bookkeeping); the
    // partial last byte, if any, packs the same way.
    let byte = |chunk: &[u8]| {
        let shifts = (0..).step_by(width(pal.len()).0);
        (chunk.iter().zip(shifts)).fold(0, |acc, (&b, s)| acc | (index[usize::from(b)] << s))
    };
    let at = |b: u8| index[usize::from(b)];
    let tail = if pal.len() <= 4 {
        let whole = v.as_chunks::<4>();
        blob.extend(
            (whole.0.iter()).map(|c| at(c[0]) | at(c[1]) << 2 | at(c[2]) << 4 | at(c[3]) << 6),
        );
        whole.1
    } else {
        let whole = v.as_chunks::<2>();
        blob.extend(whole.0.iter().map(|c| at(c[0]) | at(c[1]) << 4));
        whole.1
    };
    if !tail.is_empty() {
        blob.push(byte(tail));
    }
}

/// The `len` values [`pack`] held in `held` under a palette of `n`.
fn unpack(held: &[u8], n: usize, len: usize) -> Vec<u8> {
    if n == 0 {
        return held.to_vec();
    }
    let (pal, packed) = held.split_at(n);
    // The palette padded to 16: a masked index is in bounds, so the loops below are branch-free.
    let mut p = [0_u8; MAX_PALETTE];
    for (slot, &b) in p.iter_mut().zip(pal) {
        *slot = b;
    }
    let at = |i: u8| p[usize::from(i & 15)];
    let mut out = vec![0_u8; packed.len() * width(n).1];
    if n <= 4 {
        for (quad, &b) in out.as_chunks_mut::<4>().0.iter_mut().zip(packed) {
            *quad = [at(b & 3), at((b >> 2) & 3), at((b >> 4) & 3), at(b >> 6)];
        }
    } else {
        for (pair, &b) in out.as_chunks_mut::<2>().0.iter_mut().zip(packed) {
            *pair = [at(b & 15), at(b >> 4)];
        }
    }
    out.truncate(len);
    out
}

/// A held read's bytes: its own allocation, or one shared by the copies of a read held at
/// several loci. Only those pay the reference counts: a short read is held once, and 16 bytes
/// a read on a WGS harvest is 4-5 % of its peak memory.
#[derive(Debug, Clone)]
enum Blob {
    Own(Box<[u8]>),
    Shared(std::sync::Arc<[u8]>),
}

impl std::ops::Deref for Blob {
    type Target = [u8];
    fn deref(&self) -> &[u8] {
        match self {
            Self::Own(b) => b,
            Self::Shared(b) => b,
        }
    }
}

impl PartialEq for Blob {
    fn eq(&self, other: &Self) -> bool {
        **self == **other
    }
}

/// A length as held: `BAM` and `CRAM` cap a read at `i32::MAX` bases and a name far below.
fn len32(n: usize) -> u32 {
    debug_assert!(u32::try_from(n).is_ok(), "read or name of {n} bytes");
    u32::try_from(n).unwrap_or(u32::MAX)
}

/// A reference span as held: `BAM` and `CRAM` coordinates are `i32`, so `end0 - pos0` fits
/// (negative only for a read without a contig, whose `end0` is `-1`).
fn span32(pos0: i64, end0: i64) -> i32 {
    let span = end0.saturating_sub(pos0);
    debug_assert!(i32::try_from(span).is_ok(), "read spanning {span} bp");
    i32::try_from(span).unwrap_or(i32::MAX)
}

/// [`HeldRead::bits`]: split alignment (`SA:Z`).
const HAS_SA: u8 = 1;
/// [`HeldRead::bits`]: harvested off target.
const OFF_TARGET: u8 = 1 << 1;
/// [`HeldRead::bits`]: `hp`, `rq` or `cpg_meth` is present (else the field is a filler zero).
const HAS_HP: u8 = 1 << 2;
const HAS_RQ: u8 = 1 << 3;
const HAS_CPG: u8 = 1 << 4;

const fn bit(on: bool, mask: u8) -> u8 {
    if on { mask } else { 0 }
}

/// One held read: [`RawReadRecord`] scalars plus one blob of `qname | seq | qual | CIGAR`, with
/// `seq` and `qual` each packed by its own palette. 96 bytes: a short-read harvest holds
/// millions, so optional fields share one presence byte instead of an `Option` tag each.
#[derive(Debug, Clone, PartialEq)]
pub struct HeldRead {
    blob: Blob,
    qname_len: u32,
    seq_len: u32,
    qual_len: u32,
    /// `end0 - pos0` ([`span32`]).
    ref_span: i32,
    /// Palette lengths of `seq` and `qual` (`0`: held verbatim).
    seq_pal: u8,
    qual_pal: u8,
    bits: u8,
    mapq: u8,
    hp: u8,
    /// Phase set of `hp` (`PS`): haplotype numbers of two sets are unrelated.
    ps: Option<NonZeroU32>,
    flag: u16,
    ref_id: i32,
    next_ref_id: i32,
    tlen: i32,
    lead_soft_clip: u32,
    trail_soft_clip: u32,
    rq: f32,
    cpg_meth: f32,
    pos0: i64,
    next_pos0: i64,
}

impl HeldRead {
    /// Packs `r`; [`Self::decode`] gives it back exactly.
    #[must_use]
    pub fn new(r: RawReadRecord) -> Self {
        Self::from_slices(
            (&r.qname, &r.seq, &r.qual, false),
            (r.ref_id, r.pos0, r.end0, r.next_ref_id, r.next_pos0, r.tlen),
            (
                r.flag,
                r.mapq,
                r.has_sa,
                r.off_target,
                r.lead_soft_clip,
                r.trail_soft_clip,
            ),
            (r.hp, r.rq, r.cpg_meth),
            r.cigar_ops.into_iter(),
        )
    }

    /// Packs a read directly from borrowed slices without intermediate `Vec` allocations.
    ///
    /// When `slices.3` (`sanitize_bam_qual`) is `true`, `raw_qual` is sanitized on the fly with
    /// the `BAM` missing/`MAX_PHRED` rule (`30` fallback) so the packed bytes are identical to
    /// `HeldRead::new(bam_record_to_raw(rec))`.
    #[must_use]
    pub fn from_slices(
        (qname, seq, raw_qual, sanitize_bam_qual): (&[u8], &[u8], &[u8], bool),
        (ref_id, pos0, end0, next_ref_id, next_pos0, tlen): (i32, i64, i64, i32, i64, i32),
        (flag, mapq, has_sa, off_target, lead_soft_clip, trail_soft_clip): (
            u16,
            u8,
            bool,
            bool,
            u32,
            u32,
        ),
        (hp, rq, cpg_meth): (Option<u8>, Option<f32>, Option<f32>),
        cigar_ops: impl ExactSizeIterator<Item = u32>,
    ) -> Self {
        let seq_pal = dna_palette(seq);
        let (qual_pal, qual_len, missing_qual) =
            qual_palette_and_len(seq.len(), raw_qual, sanitize_bam_qual);
        let held = held_len(seq.len(), usize::from(seq_pal.1))
            + held_len(qual_len, usize::from(qual_pal.1));
        let mut blob = Vec::with_capacity(qname.len() + held + 4 * cigar_ops.len());
        blob.extend_from_slice(qname);
        pack(seq, seq_pal, &mut blob);
        if missing_qual {
            if !seq.is_empty() {
                blob.push(DEFAULT_MISSING_QUAL);
                blob.resize(blob.len() + seq.len().div_ceil(4), 0);
            }
        } else if sanitize_bam_qual {
            pack_sanitized(raw_qual, qual_pal, &mut blob);
        } else {
            pack(raw_qual, qual_pal, &mut blob);
        }
        blob.extend(cigar_ops.flat_map(u32::to_le_bytes));
        Self {
            blob: Blob::Own(blob.into_boxed_slice()),
            qname_len: len32(qname.len()),
            seq_len: len32(seq.len()),
            qual_len: len32(qual_len),
            ref_span: span32(pos0, end0),
            seq_pal: seq_pal.1,
            qual_pal: qual_pal.1,
            bits: bit(has_sa, HAS_SA)
                | bit(off_target, OFF_TARGET)
                | bit(hp.is_some(), HAS_HP)
                | bit(rq.is_some(), HAS_RQ)
                | bit(cpg_meth.is_some(), HAS_CPG),
            flag,
            mapq,
            hp: hp.unwrap_or(0),
            ps: None,
            ref_id,
            next_ref_id,
            tlen,
            lead_soft_clip,
            trail_soft_clip,
            rq: rq.unwrap_or(0.0),
            cpg_meth: cpg_meth.unwrap_or(0.0),
            pos0,
            next_pos0,
        }
    }

    const fn has(&self, mask: u8) -> bool {
        self.bits & mask != 0
    }

    /// `self` with the phase set (`PS`) its haplotype tag belongs to.
    #[must_use]
    pub const fn with_phase_set(mut self, ps: Option<NonZeroU32>) -> Self {
        self.ps = ps;
        self
    }

    /// `self` with its `cpg_meth` replaced.
    #[must_use]
    pub fn with_cpg_meth(mut self, cpg_meth: Option<f32>) -> Self {
        self.cpg_meth = cpg_meth.unwrap_or(0.0);
        self.bits = (self.bits & !HAS_CPG) | bit(cpg_meth.is_some(), HAS_CPG);
        self
    }

    /// `self` with its bytes shared by its clones: for a read held at several loci.
    #[must_use]
    pub fn shared(mut self) -> Self {
        if let Blob::Own(b) = self.blob {
            self.blob = Blob::Shared(b.into());
        }
        self
    }

    /// The read's name.
    #[must_use]
    pub fn qname(&self) -> &[u8] {
        &self.blob[..self.qname_len as usize]
    }

    /// `SAM` flags.
    #[must_use]
    pub const fn flag(&self) -> u16 {
        self.flag
    }

    /// Reference contig id (`-1` if unplaced).
    #[must_use]
    pub const fn ref_id(&self) -> i32 {
        self.ref_id
    }

    /// Mapping quality.
    #[must_use]
    pub const fn mapq(&self) -> u8 {
        self.mapq
    }

    /// Where the mate is placed: reference id and `0`-based start (`-1` without a place).
    #[must_use]
    pub const fn mate_place(&self) -> (i32, i64) {
        (self.next_ref_id, self.next_pos0)
    }

    /// `[pos0, end0)` on that contig (`(-1, -1)` if unplaced).
    #[must_use]
    pub fn ref_span(&self) -> (i64, i64) {
        (self.pos0, self.pos0 + i64::from(self.ref_span))
    }

    /// Whether the read was recruited off target ([`RawReadRecord::off_target`]).
    #[must_use]
    pub const fn is_off_target(&self) -> bool {
        self.has(OFF_TARGET)
    }

    /// The read's bases alone: qualities and `CIGAR` stay packed.
    #[must_use]
    pub fn seq(&self) -> Vec<u8> {
        let (pal, len) = (usize::from(self.seq_pal), self.seq_len as usize);
        let rest = &self.blob[self.qname_len as usize..];
        unpack(&rest[..held_len(len, pal)], pal, len)
    }

    /// The read as pushed.
    #[must_use]
    pub fn decode(&self) -> RawReadRecord {
        let (seq_pal, qual_pal) = (usize::from(self.seq_pal), usize::from(self.qual_pal));
        let seq_len = self.seq_len as usize;
        let rest = &self.blob[self.qname_len as usize..];
        let (seq, rest) = rest.split_at(held_len(seq_len, seq_pal));
        let qual_len = self.qual_len as usize;
        let (qual, cigar) = rest.split_at(held_len(qual_len, qual_pal));
        RawReadRecord {
            seq: unpack(seq, seq_pal, seq_len),
            qual: unpack(qual, qual_pal, qual_len),
            cigar_ops: cigar
                .as_chunks::<4>()
                .0
                .iter()
                .map(|&c| u32::from_le_bytes(c))
                .collect(),
            ..self.head()
        }
    }

    /// The read without its sequence, qualities and `CIGAR` (left empty): name, flags, placement.
    #[must_use]
    pub fn head(&self) -> RawReadRecord {
        RawReadRecord {
            qname: self.qname().to_vec(),
            seq: Vec::new(),
            qual: Vec::new(),
            ref_id: self.ref_id,
            pos0: self.pos0,
            end0: self.ref_span().1,
            mapq: self.mapq,
            flag: self.flag,
            next_ref_id: self.next_ref_id,
            next_pos0: self.next_pos0,
            tlen: self.tlen,
            hp: self.has(HAS_HP).then_some(self.hp),
            rq: self.has(HAS_RQ).then_some(self.rq),
            cpg_meth: self.has(HAS_CPG).then_some(self.cpg_meth),
            has_sa: self.has(HAS_SA),
            lead_soft_clip: self.lead_soft_clip,
            trail_soft_clip: self.trail_soft_clip,
            cigar_ops: Vec::new(),
            off_target: self.is_off_target(),
        }
    }
}

/// A locus's harvested reads, held compactly until genotyping (in push order).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct ReadBag(Vec<HeldRead>);

impl ReadBag {
    /// Holds `r` after the reads already in the bag.
    pub fn push(&mut self, r: RawReadRecord) {
        self.push_held(HeldRead::new(r));
    }

    /// Holds an already packed read after the reads already in the bag.
    pub fn push_held(&mut self, r: HeldRead) {
        // Grows by a quarter, not double: bags hold the harvest until genotyping, so the
        // spare capacity is resident at the peak.
        if self.0.len() == self.0.capacity() {
            self.0.reserve_exact((self.0.len() >> 2).max(8));
        }
        self.0.push(r);
    }

    /// Number of held reads.
    #[must_use]
    pub fn len(&self) -> usize {
        self.0.len()
    }

    /// `true` when no read is held.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    /// The held reads decoded, in push order, exactly as pushed but for haplotype tags of another
    /// phase set than most tagged reads have: `HP` 1 there may be either copy.
    #[must_use]
    pub fn to_records(&self) -> Vec<RawReadRecord> {
        let main = self.main_phase_set();
        let decode = |r: &HeldRead| {
            let mut rec = r.decode();
            rec.hp = rec.hp.filter(|_| r.ps == main);
            rec
        };
        self.0.iter().map(decode).collect()
    }

    /// The phase set of most haplotagged reads, the lowest on a tie (`None`: tags without `PS`).
    fn main_phase_set(&self) -> Option<NonZeroU32> {
        let mut n: BTreeMap<Option<NonZeroU32>, usize> = BTreeMap::new();
        for r in self.0.iter().filter(|r| r.has(HAS_HP)) {
            *n.entry(r.ps).or_default() += 1;
        }
        let best = n.into_iter().rev().max_by_key(|&(_, c)| c);
        best.and_then(|(ps, _)| ps)
    }

    /// `(SAM flag, sequence length, TLEN)` of every held read, in push order: nothing is unpacked.
    pub fn shapes(&self) -> impl Iterator<Item = (u16, usize, i32)> + '_ {
        self.0.iter().map(|r| (r.flag, r.seq_len as usize, r.tlen))
    }

    /// `(reads with HP 1 or 2, reads)` over the primary, mapped, on-target reads that span
    /// `[start0, end)`: nothing is unpacked.
    #[must_use]
    pub fn hp_spanning(&self, (start0, end): (i64, i64)) -> (u64, u64) {
        // Unmapped, secondary, QC-fail, supplementary.
        const SKIP: u16 = 0x4 | 0x100 | 0x200 | 0x800;
        let spanning = self.0.iter().filter(|r| {
            let (pos0, end0) = r.ref_span();
            r.flag & SKIP == 0 && !r.is_off_target() && pos0 <= start0 && end0 >= end
        });
        // An untagged read holds `hp` 0.
        spanning.fold((0, 0), |(t, n), r| {
            (t + u64::from(matches!(r.hp, 1 | 2)), n + 1)
        })
    }

    /// The held reads, in push order.
    pub fn iter(&self) -> std::slice::Iter<'_, HeldRead> {
        self.0.iter()
    }

    /// Every held read's [`HeldRead::head`], in push order: no sequence is unpacked.
    #[must_use]
    pub fn heads(&self) -> Vec<RawReadRecord> {
        self.0.iter().map(HeldRead::head).collect()
    }
}

impl<'a> IntoIterator for &'a ReadBag {
    type Item = &'a HeldRead;
    type IntoIter = std::slice::Iter<'a, HeldRead>;
    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

impl From<Vec<RawReadRecord>> for ReadBag {
    fn from(reads: Vec<RawReadRecord>) -> Self {
        Self(reads.into_iter().map(HeldRead::new).collect())
    }
}

/// A locus input the batch genotyper visits once per pass; a held locus decodes per visit.
pub trait LocusSource: Sync {
    /// The locus genotyped.
    fn locus(&self) -> &LocusSpec;
    /// The locus's reference window.
    fn ref_ctx(&self) -> &LocusRefContext;
    /// Runs `f` on the locus's [`LocusHarvestInput`].
    fn with_input<R>(&self, f: impl FnOnce(LocusHarvestInput<'_>) -> R) -> R;
}

impl LocusSource for LocusHarvestInput<'_> {
    fn locus(&self) -> &LocusSpec {
        self.locus
    }

    fn ref_ctx(&self) -> &LocusRefContext {
        self.ref_ctx
    }

    fn with_input<R>(&self, f: impl FnOnce(LocusHarvestInput<'_>) -> R) -> R {
        f(*self)
    }
}

/// A locus whose reads are held in a [`ReadBag`].
#[derive(Debug, Clone, Copy)]
pub struct HeldLocusInput<'a> {
    /// Target locus specification.
    pub locus: &'a LocusSpec,
    /// Reference window and unpatched `VCF` `REF` context.
    pub ref_ctx: &'a LocusRefContext,
    /// Harvested locus + paralog reads.
    pub reads: &'a ReadBag,
}

impl LocusSource for HeldLocusInput<'_> {
    fn locus(&self) -> &LocusSpec {
        self.locus
    }

    fn ref_ctx(&self) -> &LocusRefContext {
        self.ref_ctx
    }

    fn with_input<R>(&self, f: impl FnOnce(LocusHarvestInput<'_>) -> R) -> R {
        let reads = self.reads.to_records();
        f(LocusHarvestInput {
            locus: self.locus,
            ref_ctx: self.ref_ctx,
            reads: &reads,
        })
    }
}

#[cfg(test)]
#[path = "read_bag_tests.rs"]
mod tests;
