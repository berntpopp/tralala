//! Light records of a container (`super`): bases and `CIGAR` built from the read features
//! (§10.6), mate resolution within a slice, and the [`BamRecord`] a light record stands for.

use std::io::Result;
use std::ops::Range;

use super::Feat;
use crate::bam::{BamRecord, CigarKind, CigarOp};
use crate::rans_nx16::bad;

/// One light record: what the sweep reads of it, its strings in [`LiteRecords`]' arenas.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct LiteRec {
    pub(crate) ref_id: Option<usize>,
    /// Closed 1-based reference span (`None` without a position), as the full decode gives.
    pub(crate) span: Option<(u64, u64)>,
    flag: u16,
    mapq: u8,
    dx: Option<i32>,
    nm: Option<u32>,
    name: Range<usize>,
    cigar: Range<usize>,
    seq: Range<usize>,
}

/// The light records of a container, in file order.
#[derive(Debug, Default)]
pub(crate) struct LiteRecords {
    pub(crate) recs: Vec<LiteRec>,
    names: Vec<u8>,
    cigar: Vec<CigarOp>,
    seq: Vec<u8>,
}

impl LiteRecords {
    /// The name of record `i`.
    pub(crate) fn name(&self, i: usize) -> &[u8] {
        let r = self.recs.get(i).map(|r| r.name.clone()).unwrap_or_default();
        self.names.get(r).unwrap_or_default()
    }

    /// Record `i` as a [`BamRecord`] without qualities, mate fields or tags but `dx` (its
    /// virtual offset left for the caller).
    pub(crate) fn record(&self, i: usize) -> Option<BamRecord> {
        let r = self.recs.get(i)?;
        let start = r.span.map(|s| s.0);
        Some(BamRecord {
            ref_id: r.ref_id.map_or(Some(-1), |id| i32::try_from(id).ok())?,
            pos0: start.map_or(Some(-1), |s| i32::try_from(s - 1).ok())?,
            mapq: r.mapq,
            flag: r.flag,
            next_ref_id: -1,
            next_pos0: -1,
            tlen: 0,
            qname: self.names.get(r.name.clone())?.to_vec(),
            cigar: self.cigar.get(r.cigar.clone())?.to_vec(),
            seq: self.seq.get(r.seq.clone())?.to_vec(),
            dx: r.dx,
            nm: r.nm,
            ..BamRecord::default()
        })
    }
}

/// Reference bases of a slice and the 1-based position of the first.
pub(super) type SliceRef<'r> = (Option<&'r [u8]>, u64);

/// A record while its slice is decoded.
#[derive(Default)]
pub(super) struct Pending {
    pub(super) bf: u16,
    pub(super) cf: i32,
    pub(super) rl: usize,
    /// 1-based alignment start (`None`: no position).
    pub(super) start: Option<u64>,
    pub(super) name: Option<Vec<u8>>,
    /// Records between this one and its mate further on in the slice.
    pub(super) nf: Option<usize>,
    pub(super) dx: Option<i32>,
    /// Edits to the reference ([`feature_edits`]) of a reference-based mapped read.
    nm: Option<u32>,
    pub(super) mapq: u8,
    /// An unmapped read's stored bases.
    pub(super) bases: Option<Vec<u8>>,
    cigar: Range<usize>,
    seq: Range<usize>,
    ref_len: u64,
}

/// A base as `BAM` stores and [`BamRecord`] decodes it: `ACGT` in either case, else `N`.
fn seq_base(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        c @ (b'A' | b'C' | b'G' | b'T') => c,
        _ => b'N',
    }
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

/// Appends reference bases `[at, at + n)` (1-based).
fn copy_ref(reference: &[u8], at: usize, n: usize, seq: &mut Vec<u8>) -> Result<()> {
    if n == 0 {
        return Ok(());
    }
    let bases = at
        .checked_sub(1)
        .and_then(|a| reference.get(a..a + n))
        .ok_or_else(|| bad("read past the reference"))?;
    seq.extend(bases.iter().map(|&b| seq_base(b)));
    Ok(())
}

/// The bases of a mapped read starting at `start` from its features and `reference`.
fn build_seq(
    (feats, rl, start): (&[Feat<'_>], usize, usize),
    reference: &[u8],
    subst: &[[u8; 4]; 5],
    seq: &mut Vec<u8>,
) -> Result<()> {
    let (mut ref_at, mut at) = (start, 1);
    for f in feats.iter().filter(|f| f.code != b'q' && f.code != b'Q') {
        let gap = f.pos.checked_sub(at).ok_or_else(|| bad("feature order"))?;
        copy_ref(reference, ref_at, gap, seq)?;
        (ref_at, at) = (ref_at + gap, at + gap);
        let (r, q) = match f.code {
            b'b' | b'I' | b'S' => {
                seq.extend(f.bases.iter().map(|&b| seq_base(b)));
                (if f.code == b'b' { f.len } else { 0 }, f.len)
            }
            b'B' | b'i' => {
                seq.push(seq_base(f.base));
                (usize::from(f.code == b'B'), 1)
            }
            b'X' => {
                let r = reference
                    .get(ref_at.wrapping_sub(1))
                    .ok_or_else(|| bad("subst"))?;
                let ri = b"ACGTN".iter().position(|&b| b == r.to_ascii_uppercase());
                let row = &subst[ri.unwrap_or(4)];
                seq.push(seq_base(
                    *row.get(usize::from(f.base)).ok_or_else(|| bad("subst"))?,
                ));
                (1, 1)
            }
            b'D' | b'N' => (f.len, 0),
            _ => (0, 0),
        };
        (ref_at, at) = (ref_at + r, at + q);
    }
    if at <= rl {
        copy_ref(reference, ref_at, rl - at + 1, seq)?;
    }
    Ok(())
}

/// `NM` of a reference-based read from its features: substitutions, inserted and deleted bp,
/// and stored bases (`B`, `b`; they may match the reference, so `NM` is at most this).
fn feature_edits(feats: &[Feat<'_>]) -> u32 {
    let one = |f: &Feat<'_>| match f.code {
        b'X' | b'B' | b'i' => 1,
        b'b' | b'I' | b'D' => f.len,
        _ => 0,
    };
    u32::try_from(feats.iter().map(one).sum::<usize>()).unwrap_or(u32::MAX)
}

impl Pending {
    /// Builds the record's `CIGAR` and bases into `out`'s arenas.
    pub(super) fn store(
        &mut self,
        feats: &[Feat<'_>],
        ((reference, first), subst): (SliceRef<'_>, &[[u8; 4]; 5]),
        out: &mut LiteRecords,
    ) -> Result<()> {
        let (c0, s0) = (out.cigar.len(), out.seq.len());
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
                // Without a reference every base is in the features; a gap is an error.
                self.nm = reference.map(|_| feature_edits(feats));
                let reference = reference.unwrap_or_default();
                let start = (self.start.unwrap_or(0) + 1).checked_sub(first);
                let start = start.and_then(|s| usize::try_from(s).ok());
                let start = start.ok_or_else(|| bad("read before the reference"))?;
                build_seq((feats, self.rl, start), reference, subst, &mut out.seq)?;
                // The `BAM` encoder refuses bases that disagree with the `CIGAR`.
                if read_len > 0 && usize::try_from(read_len).ok() != Some(out.seq.len() - s0) {
                    return Err(bad("read length-sequence length mismatch"));
                }
            }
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
    ref_id: Option<usize>,
    out: &mut LiteRecords,
) -> Result<()> {
    let n = pending.len();
    let mut mate: Vec<Option<usize>> = (0..n).map(|i| pending[i].nf.map(|d| i + d + 1)).collect();
    if mate.iter().flatten().any(|&m| m >= n) {
        return Err(bad("mate outside the slice"));
    }
    for i in 0..n {
        if pending[i].name.is_none() {
            pending[i].name = Some((counter + i as u64).to_string().into_bytes());
        }
        let mut j = i;
        while let Some(m) = mate[j] {
            set_mate(pending, j, m);
            j = m;
        }
        if j != i {
            set_mate(pending, j, i);
        }
        j = i;
        while let Some(m) = mate[j].take() {
            j = m;
        }
    }
    for p in pending.iter() {
        let name = p.name.as_deref().unwrap_or_default();
        out.names.extend_from_slice(name);
        out.recs.push(LiteRec {
            ref_id,
            span: p.start.map(|s| (s, s + p.ref_len.saturating_sub(1))),
            flag: p.bf,
            mapq: p.mapq,
            dx: p.dx,
            nm: p.nm,
            name: out.names.len() - name.len()..out.names.len(),
            cigar: p.cigar.clone(),
            seq: p.seq.clone(),
        });
    }
    Ok(())
}

/// Record `j` takes mate `m`'s reverse (`0x20`) and unmapped (`0x8`) bits; `m` takes `j`'s
/// name when it has none.
fn set_mate(pending: &mut [Pending], j: usize, m: usize) {
    let mf = pending[m].bf;
    let reverse = if mf & 0x10 != 0 { 0x20 } else { 0 };
    let unmapped = if mf & 0x4 != 0 { 0x8 } else { 0 };
    pending[j].bf |= reverse | unmapped;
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
