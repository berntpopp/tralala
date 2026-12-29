//! Light records of a container (`super`): bases and `CIGAR` built from the read features
//! (§10.6), mate resolution within a slice, and the [`BamRecord`] a light record stands for.

use std::io::Result;
use std::ops::Range;

use super::{DecodeFilter, DecodeLevel, Feat};
use crate::bam::{BamRecord, CigarKind, CigarOp};
use crate::rans_nx16::bad;

/// One light or full record: its strings and tags live in [`LiteRecords`]' flat arenas.
#[derive(Debug, Default, Clone, PartialEq)]
pub(crate) struct LiteRec {
    pub(crate) ref_id: Option<usize>,
    /// Closed 1-based reference span (`None` without a position), as the full decode gives.
    pub(crate) span: Option<(u64, u64)>,
    flag: u16,
    mapq: u8,
    next_ref_id: i32,
    next_pos0: i32,
    tlen: i32,
    dx: Option<i32>,
    nm: Option<u32>,
    name: Range<usize>,
    cigar: Range<usize>,
    seq: Range<usize>,
    qual: Range<usize>,
    aux: Range<usize>,
}

impl LiteRec {
    /// Raw `SAM` flags.
    #[inline]
    pub(crate) const fn flag(&self) -> u16 {
        self.flag
    }
}

/// The light or full records of a container, in file order.
#[derive(Debug, Default)]
pub(crate) struct LiteRecords {
    pub(crate) recs: Vec<LiteRec>,
    pub(super) names: Vec<u8>,
    cigar: Vec<CigarOp>,
    seq: Vec<u8>,
    pub(super) qual: Vec<u8>,
    pub(super) aux: Vec<u8>,
}

impl LiteRecords {
    /// Reserves `n` placeholder entries (`ref_id: None, span: None`) for a non-overlapping slice
    /// so container-wide record indices stay 1-to-1 with an unfiltered decode.
    pub(super) fn push_skipped(&mut self, n: usize) {
        self.recs.resize_with(self.recs.len() + n, LiteRec::default);
    }

    /// The name of record `i`.
    pub(crate) fn name(&self, i: usize) -> &[u8] {
        let r = self.recs.get(i).map(|r| r.name.clone()).unwrap_or_default();
        self.names.get(r).unwrap_or_default()
    }

    /// Populates reusable `dst` with light/header record `i` without reallocating its buffers
    /// (its virtual offset left for the caller).
    pub(crate) fn fill_record(&self, i: usize, dst: &mut BamRecord) -> Option<()> {
        let r = self.recs.get(i)?;
        let start = r.span.map(|s| s.0);
        dst.ref_id = r.ref_id.map_or(Some(-1), |id| i32::try_from(id).ok())?;
        dst.pos0 = start.map_or(Some(-1), |s| i32::try_from(s - 1).ok())?;
        dst.mapq = r.mapq;
        dst.flag = r.flag;
        dst.next_ref_id = -1;
        dst.next_pos0 = -1;
        dst.tlen = r.tlen;
        dst.qname.clear();
        dst.qname.extend_from_slice(self.names.get(r.name.clone())?);
        dst.cigar.clear();
        let cigar = self.cigar.get(r.cigar.clone())?;
        if cigar.is_empty()
            && r.flag & 0x4 == 0
            && let Some((s, e)) = r.span
        {
            let span = u32::try_from(e.saturating_sub(s) + 1).ok()?;
            dst.cigar.push(CigarOp::new(CigarKind::Match, span).ok()?);
        } else {
            dst.cigar.extend_from_slice(cigar);
        }
        dst.seq.clear();
        dst.seq.extend_from_slice(self.seq.get(r.seq.clone())?);
        dst.qual.clear();
        dst.hp = None;
        dst.rq = None;
        dst.dx = r.dx;
        dst.has_sa = false;
        dst.nm = r.nm;
        dst.mean_cpg_methylation = None;
        dst.cpg_sites.clear();
        Some(())
    }

    /// Record `i` decoded as a full [`BamRecord`] (qualities, mate fields, and aux tags).
    pub(crate) fn full_record(&self, i: usize) -> std::result::Result<BamRecord, crate::IoError> {
        let missing = || crate::IoError::InvalidBam("full CRAM record out of range".to_owned());
        let r = self.recs.get(i).ok_or_else(missing)?;
        let start = r.span.map(|s| s.0);
        let mut rec = BamRecord {
            ref_id: r
                .ref_id
                .map_or(Some(-1), |id| i32::try_from(id).ok())
                .ok_or_else(missing)?,
            pos0: start
                .map_or(Some(-1), |s| i32::try_from(s - 1).ok())
                .ok_or_else(missing)?,
            mapq: r.mapq,
            flag: r.flag,
            next_ref_id: r.next_ref_id,
            next_pos0: r.next_pos0,
            tlen: r.tlen,
            qname: self.names.get(r.name.clone()).ok_or_else(missing)?.to_vec(),
            cigar: self
                .cigar
                .get(r.cigar.clone())
                .ok_or_else(missing)?
                .to_vec(),
            seq: self.seq.get(r.seq.clone()).ok_or_else(missing)?.to_vec(),
            qual: self.qual.get(r.qual.clone()).ok_or_else(missing)?.to_vec(),
            nm: r.nm,
            ..BamRecord::default()
        };
        let aux = self.aux.get(r.aux.clone()).ok_or_else(missing)?;
        if !aux.is_empty() {
            rec.decode_aux(aux)?;
            if rec.nm.is_none() {
                rec.nm = r.nm;
            }
        }
        Ok(rec)
    }
}

/// Reference bases of a slice and the 1-based position of the first.
pub(super) type SliceRef<'r> = (Option<&'r [u8]>, u64);

/// Read-ahead window size for multi-reference slices: covers a locus's nearby reads in one read.
const MULTI_REF_WINDOW_BP: u64 = 65_536;

/// Reference provider for one slice: either the slice-wide bases of a single-reference slice or
/// an on-demand windowed cache for a multi-reference slice (`ref_id == -2`).
pub(super) enum RefCache<'a> {
    /// The slice's bases, and whether they come from the `FASTA` (not an embedded block).
    Fixed(SliceRef<'a>, bool),
    Multi {
        contig: super::Contig<'a>,
        required: bool,
        cached: Option<(usize, u64, std::sync::Arc<noodles_fasta::record::Sequence>)>,
    },
}

impl RefCache<'_> {
    const fn is_fasta(&self) -> bool {
        match self {
            Self::Fixed(_, fasta) => *fasta,
            Self::Multi { required, .. } => *required,
        }
    }

    fn bases_for(
        &mut self,
        ref_id: Option<usize>,
        start: Option<u64>,
        ref_len: u64,
    ) -> Result<SliceRef<'_>> {
        match self {
            Self::Fixed(r, _) => Ok(*r),
            Self::Multi {
                contig,
                required,
                cached,
            } => {
                if !*required {
                    return Ok((None, 1));
                }
                let Some(rid) = ref_id else {
                    return Ok((None, 1));
                };
                let start = start.ok_or_else(|| bad("no reference start"))?;
                let need_end = start.saturating_add(ref_len.max(1));
                let hit = cached.as_ref().is_some_and(|(c_rid, c_first, seq)| {
                    *c_rid == rid
                        && start >= *c_first
                        && need_end <= c_first.saturating_add(seq.len() as u64)
                });
                if !hit {
                    let fetch_span = ref_len.max(MULTI_REF_WINDOW_BP);
                    let (seq, first) = contig(rid, (start, fetch_span))?;
                    *cached = Some((rid, first, seq));
                }
                let Some((_, first, seq)) = cached.as_ref() else {
                    return Ok((None, 1));
                };
                Ok((Some(seq.as_ref().as_ref()), *first))
            }
        }
    }
}

/// A record while its slice is decoded.
#[derive(Default)]
pub(super) struct Pending {
    pub(super) ref_id: Option<usize>,
    pub(super) bf: u16,
    pub(super) cf: i32,
    pub(super) rl: usize,
    /// 1-based alignment start (`None`: no position).
    pub(super) start: Option<u64>,
    pub(super) name: Option<Range<usize>>,
    /// Records between this one and its mate further on in the slice.
    pub(super) nf: Option<usize>,
    pub(super) dx: Option<i32>,
    /// Mate contig (`-1`: none) and 0-based start (`-1`: none).
    pub(super) next_ref_id: i32,
    pub(super) next_pos0: i32,
    /// Detached (`TS`) or mate-resolved template length (`TLEN`).
    pub(super) tlen: i32,
    /// Exact edits to the reference ([`BamRecord::reference_edits`]) of a reference-based read.
    nm: Option<u32>,
    pub(super) mapq: u8,
    /// An unmapped read's stored bases.
    pub(super) bases: Option<Vec<u8>>,
    pub(super) qual: Range<usize>,
    pub(super) aux: Range<usize>,
    cigar: Range<usize>,
    seq: Range<usize>,
    pub(super) ref_len: u64,
}

/// Lookup table mapping any byte to its `BAM`-decoded base (`ACGT` in either case, else `N`).
const SEQ_BASE: [u8; 256] = {
    let mut t = [b'N'; 256];
    t[b'A' as usize] = b'A';
    t[b'a' as usize] = b'A';
    t[b'C' as usize] = b'C';
    t[b'c' as usize] = b'C';
    t[b'G' as usize] = b'G';
    t[b'g' as usize] = b'G';
    t[b'T' as usize] = b'T';
    t[b't' as usize] = b'T';
    t
};

/// A base as `BAM` stores and [`BamRecord`] decodes it: `ACGT` in either case, else `N`.
#[inline]
fn seq_base(b: u8) -> u8 {
    SEQ_BASE[usize::from(b)]
}

/// Appends decimal digits of `v` without `core::fmt` overhead (hot in `resolve_mates`).
#[inline]
fn push_u64(out: &mut Vec<u8>, mut v: u64) {
    let mut buf = [0_u8; 20];
    let mut i = buf.len();
    loop {
        i -= 1;
        buf[i] = b'0' + u8::try_from(v % 10).unwrap_or(0);
        v /= 10;
        if v == 0 {
            break;
        }
    }
    out.extend_from_slice(&buf[i..]);
}

/// Appends `kind` to the record's `CIGAR` (from `from`), merged into an equal last op.
fn push_op(cigar: &mut Vec<CigarOp>, from: usize, kind: CigarKind, len: usize) -> Result<()> {
    let len = u32::try_from(len).map_err(|_| bad("CIGAR length"))?;
    let merged = match cigar.last() {
        Some(last) if cigar.len() > from && last.kind() == kind => last.len() + len,
        _ => {
            cigar.push(CigarOp::new(kind, len).map_err(|_| bad("CIGAR length"))?);
            return Ok(());
        }
    };
    let op = CigarOp::new(kind, merged).map_err(|_| bad("CIGAR length"))?;
    cigar.pop();
    cigar.push(op);
    Ok(())
}

/// The `CIGAR` of a mapped read of `rl` bases from its features (gaps between them match).
fn build_cigar(feats: &[Feat<'_>], rl: usize, cigar: &mut Vec<CigarOp>) -> Result<()> {
    let from = cigar.len();
    let mut at = 1;
    for f in feats {
        if f.pos > at {
            push_op(cigar, from, CigarKind::Match, f.pos - at)?;
            at = f.pos;
        }
        let (kind, len, reads) = match f.code {
            b'X' => (CigarKind::Match, 1, true),
            b'I' => (CigarKind::Ins, f.len, true),
            b'i' => (CigarKind::Ins, 1, true),
            b'S' => (CigarKind::SoftClip, f.len, true),
            b'D' => (CigarKind::Del, f.len, false),
            b'N' => (CigarKind::RefSkip, f.len, false),
            b'P' => (CigarKind::Pad, f.len, false),
            b'H' => (CigarKind::HardClip, f.len, false),
            _ => continue,
        };
        at += if reads { len } else { 0 };
        push_op(cigar, from, kind, len)?;
    }
    if at <= rl {
        push_op(cigar, from, CigarKind::Match, rl - at + 1)?;
    }
    Ok(())
}

/// Reference-window miss error (`ErrorKind::NotFound`): signals `cram_lazy` that retrying
/// against the whole contig may resolve it (distinct from codec/corrupt-stream `InvalidData`).
pub(super) fn bad_ref(msg: &str) -> std::io::Error {
    std::io::Error::new(std::io::ErrorKind::NotFound, msg)
}

/// Appends reference bases `[at, at + n)` (1-based).
fn copy_ref(reference: &[u8], at: usize, n: usize, seq: &mut Vec<u8>) -> Result<()> {
    if n == 0 {
        return Ok(());
    }
    let bases = at
        .checked_sub(1)
        .and_then(|a| reference.get(a..a + n))
        .ok_or_else(|| bad_ref("read past the reference"))?;
    seq.extend(bases.iter().map(|&b| seq_base(b)));
    Ok(())
}

/// Appends `f`'s bases to `seq`, returning `(ref_consumed, query_consumed, ref_edits)`.
fn apply_seq_feat(
    f: &Feat<'_>,
    ref_at: usize,
    reference: &[u8],
    subst: &[[u8; 4]; 5],
    seq: &mut Vec<u8>,
) -> Result<(usize, usize, usize)> {
    Ok(match f.code {
        b'b' => {
            let mut edits = 0;
            for (k, &b) in f.bases.iter().enumerate() {
                let qb = seq_base(b);
                seq.push(qb);
                edits += usize::from(
                    reference
                        .get(ref_at.wrapping_sub(1) + k)
                        .is_some_and(|&rb| seq_base(rb) != qb),
                );
            }
            (f.len, f.len, edits)
        }
        b'I' | b'S' => {
            seq.extend(f.bases.iter().map(|&b| seq_base(b)));
            (0, f.len, if f.code == b'I' { f.len } else { 0 })
        }
        b'B' | b'i' => {
            let qb = seq_base(f.base);
            seq.push(qb);
            let edits = if f.code == b'i' {
                1
            } else {
                usize::from(
                    reference
                        .get(ref_at.wrapping_sub(1))
                        .is_some_and(|&rb| seq_base(rb) != qb),
                )
            };
            (usize::from(f.code == b'B'), 1, edits)
        }
        b'X' => {
            let r = reference
                .get(ref_at.wrapping_sub(1))
                .ok_or_else(|| bad_ref("subst"))?;
            let ri = b"ACGTN".iter().position(|&b| b == r.to_ascii_uppercase());
            let row = &subst[ri.unwrap_or(4)];
            let qb = seq_base(*row.get(usize::from(f.base)).ok_or_else(|| bad("subst"))?);
            seq.push(qb);
            (1, 1, usize::from(seq_base(*r) != qb))
        }
        b'D' => (f.len, 0, f.len),
        b'N' => (f.len, 0, 0),
        _ => (0, 0, 0),
    })
}

/// The bases of a mapped read starting at `start` from its features and `reference`, plus exact
/// reference edit count (`NM`, matching [`BamRecord::reference_edits`]).
fn build_seq(
    (feats, rl, start): (&[Feat<'_>], usize, usize),
    reference: &[u8],
    subst: &[[u8; 4]; 5],
    seq: &mut Vec<u8>,
) -> Result<u32> {
    let (mut ref_at, mut at, mut edits) = (start, 1, 0_usize);
    for f in feats.iter().filter(|f| f.code != b'q' && f.code != b'Q') {
        let gap = f.pos.checked_sub(at).ok_or_else(|| bad("feature order"))?;
        copy_ref(reference, ref_at, gap, seq)?;
        (ref_at, at) = (ref_at + gap, at + gap);
        let (r, q, e) = apply_seq_feat(f, ref_at, reference, subst, seq)?;
        (ref_at, at, edits) = (ref_at + r, at + q, edits + e);
    }
    if at <= rl {
        copy_ref(reference, ref_at, rl - at + 1, seq)?;
    }
    Ok(u32::try_from(edits).unwrap_or(u32::MAX))
}

/// Builds per-base qualities (`0xFF` default + `B`/`Q`/`q` overrides) when `CF & 0x1 == 0` in full mode.
fn store_feature_quals(
    feats: &[Feat<'_>],
    seq_len: usize,
    qual_out: &mut Vec<u8>,
) -> Result<Range<usize>> {
    if seq_len == 0 {
        return Ok(0..0);
    }
    let q0 = qual_out.len();
    qual_out.resize(q0 + seq_len, 0xff);
    let dst = &mut qual_out[q0..q0 + seq_len];
    for f in feats {
        let i = f.pos.checked_sub(1).ok_or_else(|| bad("qual pos"))?;
        match f.code {
            b'B' | b'Q' => *dst.get_mut(i).ok_or_else(|| bad("qual pos"))? = f.qual,
            b'q' => {
                let end = i + f.bases.len();
                dst.get_mut(i..end)
                    .ok_or_else(|| bad("qual pos"))?
                    .copy_from_slice(&f.bases);
            }
            _ => {}
        }
    }
    Ok(q0..q0 + seq_len)
}

/// Reference-consuming span of a mapped read straight from its features (matches [`build_cigar`]).
fn ref_len_from_feats(feats: &[Feat<'_>], rl: usize) -> u64 {
    let (mut at, mut rlen) = (1_usize, 0_u64);
    for f in feats {
        if f.pos > at {
            rlen += (f.pos - at) as u64;
            at = f.pos;
        }
        match f.code {
            b'X' => {
                rlen += 1;
                at += 1;
            }
            b'I' | b'S' => at += f.len,
            b'i' => at += 1,
            b'D' | b'N' => rlen += f.len as u64,
            _ => {}
        }
    }
    if at <= rl {
        rlen += (rl - at + 1) as u64;
    }
    rlen
}

impl Pending {
    /// Returns `true` when this record's sequence/`CIGAR`/quality/aux payload is unneeded
    /// (`Headers` mode, outside `want`, or rejected by `skip_rec`), reclaiming any just-appended
    /// quality/aux bytes while preserving `ref_len` so mate `TLEN` resolution stays exact.
    fn skip_body(
        &mut self,
        feats: &[Feat<'_>],
        level: DecodeLevel,
        (want, rec_idx): (Option<DecodeFilter<'_>>, usize),
        out: &mut LiteRecords,
    ) -> bool {
        let set_rlen = |p: &mut Self| {
            if p.bf & 0x4 == 0 && p.bases.is_none() {
                p.ref_len = ref_len_from_feats(feats, p.rl);
            }
        };
        let skip = match (level, want) {
            (DecodeLevel::Headers, _) => {
                set_rlen(self);
                true
            }
            (_, Some(DecodeFilter::Indices(keep))) => {
                set_rlen(self);
                !keep.contains(&rec_idx)
            }
            (_, Some(DecodeFilter::Intervals(want_rid, exact, skip_rec))) => {
                set_rlen(self);
                let span = self.start.map(|s| (s, s + self.ref_len.saturating_sub(1)));
                let hit = self.ref_id == Some(want_rid)
                    && span.is_some_and(|s| crate::cram::overlaps_any(s, exact));
                !hit || (level == DecodeLevel::Light
                    && skip_rec.is_some_and(|skip_fn| {
                        let qn = self
                            .name
                            .as_ref()
                            .and_then(|r| out.names.get(r.clone()))
                            .unwrap_or_default();
                        self.start.is_some_and(|s| {
                            self.name.is_some() && skip_fn(want_rid, s - 1, self.bf, qn)
                        })
                    }))
            }
            (_, None) => false,
        };
        if skip {
            if !self.qual.is_empty() {
                out.qual.truncate(self.qual.start);
                self.qual = 0..0;
            }
            if !self.aux.is_empty() {
                out.aux.truncate(self.aux.start);
                self.aux = 0..0;
            }
        }
        skip
    }

    /// Builds the record's `CIGAR`, bases and feature qualities into `out`'s arenas, skipping
    /// non-overlapping or unselected records when `want` filters the container.
    pub(super) fn store(
        &mut self,
        feats: &[Feat<'_>],
        (refs, subst, level): (&mut RefCache<'_>, &[[u8; 4]; 5], DecodeLevel),
        filter: (Option<DecodeFilter<'_>>, usize),
        out: &mut LiteRecords,
    ) -> Result<()> {
        let (c0, s0) = (out.cigar.len(), out.seq.len());
        if self.skip_body(feats, level, filter, out) {
            (self.cigar, self.seq) = (c0..c0, s0..s0);
            return Ok(());
        }
        let full = level == DecodeLevel::Full;
        if let Some(bases) = &self.bases {
            out.seq.extend(bases.iter().map(|&b| seq_base(b)));
        } else {
            build_cigar(feats, self.rl, &mut out.cigar)?;
            let ops = out.cigar.get(c0..).unwrap_or_default();
            let read_len: u32 = ops
                .iter()
                .filter(|o| o.consumes_query())
                .map(|o| o.len())
                .sum();
            self.ref_len = ops
                .iter()
                .filter(|o| o.consumes_ref())
                .map(|o| u64::from(o.len()))
                .sum();
            if self.cf & 0x8 == 0 {
                let (reference, first) = refs.bases_for(self.ref_id, self.start, self.ref_len)?;
                let has_ref = reference.is_some();
                let reference = reference.unwrap_or_default();
                let start = (self.start.unwrap_or(0) + 1).checked_sub(first);
                let start = start.and_then(|s| usize::try_from(s).ok());
                let start = start.ok_or_else(|| bad_ref("read before the reference"))?;
                let edits = build_seq((feats, self.rl, start), reference, subst, &mut out.seq)?;
                // An embedded reference may be a consensus of the reads (`embed_ref=2`): edits to
                // the `FASTA` are counted by the caller, as for a reference-free slice.
                self.nm = (has_ref && refs.is_fasta()).then_some(edits);
                // The `BAM` encoder refuses bases that disagree with the `CIGAR`.
                if read_len > 0 && usize::try_from(read_len).ok() != Some(out.seq.len() - s0) {
                    return Err(bad("read length-sequence length mismatch"));
                }
            }
            if full && self.cf & 0x1 == 0 {
                self.qual = store_feature_quals(feats, out.seq.len() - s0, &mut out.qual)?;
            }
        }
        if full && self.bases.is_some() && self.cf & 0x1 == 0 {
            let seq_len = out.seq.len() - s0;
            let q0 = out.qual.len();
            out.qual.resize(q0 + seq_len, 0xff);
            self.qual = q0..q0 + seq_len;
        }
        (self.cigar, self.seq) = (c0..out.cigar.len(), s0..out.seq.len());
        Ok(())
    }
}

/// Gives each record without a name its id (the slice's record counter plus its index) and
/// each attached mate the mate's strand and mapping bits and the name of the first of them, as
/// the full decode resolves them, then appends the records to `out`.
pub(super) fn resolve_mates(
    pending: &mut [Pending],
    counter: u64,
    headers_only: bool,
    out: &mut LiteRecords,
) -> Result<()> {
    let n = pending.len();
    let mut mate: Vec<Option<usize>> = (0..n).map(|i| pending[i].nf.map(|d| i + d + 1)).collect();
    if mate.iter().flatten().any(|&m| m >= n) {
        return Err(bad("mate outside the slice"));
    }
    let mut chain = Vec::new();
    for i in 0..n {
        if !headers_only && pending[i].name.is_none() {
            let s = out.names.len();
            push_u64(&mut out.names, counter + i as u64);
            pending[i].name = Some(s..out.names.len());
        }
        let mut j = i;
        chain.clear();
        while let Some(m) = mate[j] {
            if chain.is_empty() {
                chain.push(j);
            }
            set_mate(pending, j, m);
            chain.push(m);
            j = m;
        }
        if j != i {
            set_mate(pending, j, i);
            set_chain_tlen(pending, &chain);
        }
        j = i;
        while let Some(m) = mate[j].take() {
            j = m;
        }
    }
    out.recs.reserve(n);
    for p in pending.iter() {
        out.recs.push(LiteRec {
            ref_id: p.ref_id,
            span: p.start.map(|s| (s, s + p.ref_len.saturating_sub(1))),
            flag: p.bf,
            mapq: p.mapq,
            next_ref_id: p.next_ref_id,
            next_pos0: p.next_pos0,
            tlen: p.tlen,
            dx: p.dx,
            nm: p.nm,
            name: p.name.clone().unwrap_or(0..0),
            cigar: p.cigar.clone(),
            seq: p.seq.clone(),
            qual: p.qual.clone(),
            aux: p.aux.clone(),
        });
    }
    Ok(())
}

/// Template length (`TLEN`, `CRAM` spec §10.4.2) of an attached mate chain inside one slice:
/// measured across the first and last record in chain order (`+size` on the first, `-size` on
/// every subsequent record), 0 where the record or its mate is unmapped, as `samtools` gives it.
fn set_chain_tlen(pending: &mut [Pending], chain: &[usize]) {
    let (Some(&first), Some(&last)) = (chain.first(), chain.last()) else {
        return;
    };
    if chain.len() < 2 || pending[first].ref_id != pending[last].ref_id {
        return;
    }
    let (Some(s0), Some(s1)) = (pending[first].start, pending[last].start) else {
        return;
    };
    let end0 = s0 + pending[first].ref_len.max(1) - 1;
    let end1 = s1 + pending[last].ref_len.max(1) - 1;
    let min_start = s0.min(s1);
    let max_end = end0.max(end1);
    let size = i32::try_from(max_end.saturating_sub(min_start) + 1).unwrap_or(0);
    for &idx in chain {
        let unmapped = pending[idx].bf & (0x4 | 0x8) != 0;
        let signed = if idx == first { size } else { -size };
        pending[idx].tlen = if unmapped { 0 } else { signed };
    }
}

/// Record `j` takes mate `m`'s reverse (`0x20`), unmapped (`0x8`), contig and start; `m` takes
/// `j`'s name when it has none.
fn set_mate(pending: &mut [Pending], j: usize, m: usize) {
    let mf = pending[m].bf;
    let reverse = if mf & 0x10 != 0 { 0x20 } else { 0 };
    let unmapped = if mf & 0x4 != 0 { 0x8 } else { 0 };
    pending[j].bf |= reverse | unmapped;
    pending[j].next_ref_id = pending[m]
        .ref_id
        .map_or(-1, |id| i32::try_from(id).unwrap_or(-1));
    pending[j].next_pos0 = pending[m]
        .start
        .map_or(-1, |s| i32::try_from(s - 1).unwrap_or(-1));
    if pending[m].name.is_none() {
        let name = pending[j].name.clone();
        pending[m].name = name;
    }
}

/// The `dx` value as the `BAM` tag parser reads tag `k` (name and type) with value `v`.
pub(super) fn dx_value(k: [u8; 3], v: &[u8]) -> Result<Option<i32>> {
    let aux = [&k[..], v].concat();
    let mut r = BamRecord::default();
    r.decode_aux(&aux).map_err(|_| bad("dx tag"))?;
    Ok(r.dx)
}
