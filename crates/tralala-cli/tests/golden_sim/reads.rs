//! Reads of one [`Case`] with their ideal alignments.

use tralala_core::rng::RngStream;
use tralala_io::IoError;
use tralala_io::bam::{BamRecord, CigarKind, CigarOp};

use super::{Case, FLANK, Sampling, random_base, revcomp};

const SHORT_READ: usize = 150;

/// Per-base error rates and the base quality that goes with them.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Errors {
    pub(crate) sub: f64,
    pub(crate) ins: f64,
    pub(crate) del: f64,
    pub(crate) qual: u8,
}

pub(crate) const ILLUMINA: Errors = Errors {
    sub: 0.001,
    ins: 0.0,
    del: 0.0,
    qual: 37,
};
pub(crate) const HIFI: Errors = Errors {
    sub: 0.0005,
    ins: 0.0002,
    del: 0.0003,
    qual: 35,
};
pub(crate) const ONT: Errors = Errors {
    sub: 0.004,
    ins: 0.002,
    del: 0.004,
    qual: 22,
};

/// One allele's molecule and the reference tract length it is aligned against.
struct Molecule {
    seq: Vec<u8>,
    tract: usize,
    ref_tract: usize,
}

/// `(pos0, CIGAR, bases)`; `pos0` is `None` for a read wholly inside the tract (unmapped).
type Aligned = (Option<usize>, Vec<(CigarKind, u32)>, Vec<u8>);

impl Molecule {
    fn new(case: &Case, tract: &[u8]) -> Self {
        let (left, right) = case.flanks();
        Self {
            seq: [left.as_slice(), tract, right.as_slice()].concat(),
            tract: tract.len(),
            ref_tract: case.ref_tract.len(),
        }
    }

    /// CIGAR operation of molecule base `i` in a read over `[beg, end)`.
    fn op(&self, i: usize, (beg, end): (usize, usize)) -> CigarKind {
        let (t0, t1) = (FLANK, FLANK + self.tract);
        if i < t0 || i >= t1 {
            return CigarKind::Match;
        }
        let aligned = self.tract.min(self.ref_tract);
        let matched = if beg < t0 {
            i - t0 < aligned
        } else {
            t1 - i <= aligned
        };
        match (matched, beg < t0 && end > t1) {
            (true, _) => CigarKind::Match,
            (false, true) => CigarKind::Ins,
            (false, false) => CigarKind::SoftClip,
        }
    }

    /// 0-based reference position of the first aligned base of a read over `[beg, end)`.
    fn pos0(&self, (beg, end): (usize, usize)) -> Option<usize> {
        let (t0, t1) = (FLANK, FLANK + self.tract);
        if beg < t0 {
            return Some(beg);
        }
        if beg >= t1 {
            return Some(beg - self.tract + self.ref_tract);
        }
        let aligned = (t1 - beg).min(self.tract.min(self.ref_tract));
        (end > t1).then(|| t0 + self.ref_tract - aligned)
    }

    fn read(&self, span: (usize, usize), err: Errors, rng: &mut RngStream) -> Aligned {
        let (beg, end) = span;
        let deleted = u32::try_from(self.ref_tract.saturating_sub(self.tract)).unwrap_or(0);
        let across = beg < FLANK && end > FLANK + self.tract;
        let (mut cigar, mut seq) = (Vec::new(), Vec::with_capacity(end - beg));
        for i in beg..end {
            if across && i == FLANK + self.tract && deleted > 0 {
                push_op(&mut cigar, CigarKind::Del, deleted);
            }
            let kind = self.op(i, span);
            let draw = rng.unit_f64();
            let inner = i >= beg + 10 && i + 10 < end;
            if inner && draw < err.del {
                if kind == CigarKind::Match {
                    push_op(&mut cigar, CigarKind::Del, 1);
                }
                continue;
            }
            if inner && draw < err.del + err.ins {
                push_op(&mut cigar, insertion_beside(kind), 1);
                seq.push(random_base(rng));
            }
            let substituted = draw > 1.0 - err.sub;
            seq.push(if substituted {
                random_base(rng)
            } else {
                self.seq[i]
            });
            push_op(&mut cigar, kind, 1);
        }
        (self.pos0(span), cigar, seq)
    }
}

/// An inserted base extends a soft clip next to it, and is an insertion elsewhere.
fn insertion_beside(kind: CigarKind) -> CigarKind {
    if kind == CigarKind::SoftClip {
        CigarKind::SoftClip
    } else {
        CigarKind::Ins
    }
}

fn push_op(cigar: &mut Vec<(CigarKind, u32)>, kind: CigarKind, n: u32) {
    match cigar.last_mut() {
        Some((k, len)) if *k == kind => *len += n,
        _ => cigar.push((kind, n)),
    }
}

/// A record for `aligned`, before its mate fields: unmapped without a position.
fn record(aligned: Aligned, ref_id: i32, qname: &str, qual: u8) -> Result<BamRecord, IoError> {
    let (pos0, cigar, seq) = aligned;
    let ops = cigar.into_iter().map(|(k, n)| CigarOp::new(k, n));
    Ok(BamRecord {
        ref_id: if pos0.is_some() { ref_id } else { -1 },
        pos0: pos0.map_or(-1, |p| i32::try_from(p).unwrap_or(-1)),
        mapq: if pos0.is_some() { 60 } else { 0 },
        flag: if pos0.is_some() { 0 } else { 0x4 },
        next_ref_id: -1,
        next_pos0: -1,
        qname: qname.as_bytes().to_vec(),
        cigar: if pos0.is_some() {
            ops.collect::<Result<_, _>>()?
        } else {
            Vec::new()
        },
        qual: vec![qual; seq.len()],
        seq,
        ..BamRecord::default()
    })
}

/// Pairs a forward and a reverse mate: flags, mate positions, and the anchor's position for an
/// unmapped mate, as aligners write them. An unmapped reverse mate is stored as sequenced.
fn pair(mut fwd: BamRecord, mut rev: BamRecord, fwd_is_r1: bool) -> [BamRecord; 2] {
    let (r1, r2) = (0x1 | 0x40, 0x1 | 0x80);
    fwd.flag |= if fwd_is_r1 { r1 } else { r2 };
    rev.flag |= if fwd_is_r1 { r2 } else { r1 };
    let (fwd_mapped, rev_mapped) = (!fwd.is_unmapped(), !rev.is_unmapped());
    if rev_mapped {
        rev.flag |= 0x10;
        fwd.flag |= 0x20;
    } else {
        rev.seq = revcomp(&rev.seq);
        fwd.flag |= 0x8;
    }
    if !fwd_mapped {
        rev.flag |= 0x8;
    }
    match (fwd_mapped, rev_mapped) {
        (true, false) => (rev.ref_id, rev.pos0) = (fwd.ref_id, fwd.pos0),
        (false, true) => (fwd.ref_id, fwd.pos0) = (rev.ref_id, rev.pos0),
        (true, true) => {
            let end = i32::try_from(rev.reference_end0()).unwrap_or(0);
            (fwd.tlen, rev.tlen) = (end - fwd.pos0, fwd.pos0 - end);
            fwd.flag |= 0x2;
            rev.flag |= 0x2;
        }
        (false, false) => {}
    }
    (fwd.next_ref_id, fwd.next_pos0) = (rev.ref_id, rev.pos0);
    (rev.next_ref_id, rev.next_pos0) = (fwd.ref_id, fwd.pos0);
    [fwd, rev]
}

/// Short-read pairs from fragments `[beg, end)` of `mol`.
fn push_pairs(
    out: &mut Vec<BamRecord>,
    mol: &Molecule,
    (ref_id, name, err): (i32, &str, Errors),
    fragments: impl Iterator<Item = (usize, usize)>,
    rng: &mut RngStream,
) -> Result<(), IoError> {
    for (k, (beg, end)) in fragments.enumerate() {
        let qname = format!("{name}:{k}");
        let len = SHORT_READ.min(end - beg);
        let fwd = mol.read((beg, beg + len), err, rng);
        let rev = mol.read((end - len, end), err, rng);
        out.extend(pair(
            record(fwd, ref_id, &qname, err.qual)?,
            record(rev, ref_id, &qname, err.qual)?,
            rng.below(2) == 0,
        ));
    }
    Ok(())
}

/// Every read of `case`, on contig `ref_id`, in no particular order.
pub(crate) fn simulate(case: &Case, ref_id: i32, err: Errors) -> Result<Vec<BamRecord>, IoError> {
    let mut out = Vec::new();
    for (i, (tract, sampling)) in case.reads.iter().enumerate() {
        let mol = Molecule::new(case, tract);
        let name = format!("{}:{i}", case.id);
        let mut rng = RngStream::new(2, "GOLDEN_READS").fork(&name);
        let short = (ref_id, name.as_str(), err);
        match *sampling {
            Sampling::Wgs(depth) => {
                let n = (mol.seq.len() * depth).div_ceil(2 * SHORT_READ);
                let mut at = rng.fork("fragments");
                let fragments = (0..n).map(|_| {
                    let insert = 350 + at.below(101);
                    let beg = at.below(mol.seq.len() as u64 - insert);
                    (to_usize(beg), to_usize(beg + insert))
                });
                push_pairs(&mut out, &mol, short, fragments, &mut rng)?;
            }
            Sampling::Amplicon(n) => {
                let span = (FLANK - 40, FLANK + tract.len() + 40);
                push_pairs(&mut out, &mol, short, (0..n).map(|_| span), &mut rng)?;
            }
            Sampling::Spanning(n, hp) => {
                let right = FLANK + tract.len();
                for k in 0..n {
                    let span = (
                        flank_start(&mut rng),
                        right + 500 + to_usize(rng.below(1_500)),
                    );
                    let read = mol.read(span, err, &mut rng);
                    out.push(long_record(read, (ref_id, &name, k), err.qual, hp)?);
                }
            }
            Sampling::Censored(n, into_tract) => {
                for k in 0..n {
                    let span = (flank_start(&mut rng), FLANK + into_tract);
                    let read = mol.read(span, err, &mut rng);
                    out.push(long_record(read, (ref_id, &name, k), err.qual, None)?);
                }
            }
        }
    }
    Ok(out)
}

/// A long read's start, 500-2,000 bp before the tract.
fn flank_start(rng: &mut RngStream) -> usize {
    FLANK - 500 - to_usize(rng.below(1_500))
}

fn long_record(
    read: Aligned,
    (ref_id, name, k): (i32, &str, usize),
    qual: u8,
    hp: Option<u8>,
) -> Result<BamRecord, IoError> {
    let mut rec = record(read, ref_id, &format!("{name}:{k}"), qual)?;
    rec.flag = if k % 2 == 1 { 0x10 } else { 0 };
    rec.hp = hp;
    Ok(rec)
}

fn to_usize(n: u64) -> usize {
    usize::try_from(n).unwrap_or(usize::MAX)
}
