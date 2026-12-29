//! Duplicate flags at a repeat (ws-32). `markdup` keys a template on its reads' unclipped 5'
//! ends, which an aligner parks on one spot of a tract it cannot place reads in: distinct
//! molecules whose 5' end lies in the repeat share a key and all but one are
//! flagged (HTT se150 17/40: the one read showing 40 CAG into the interruption was flagged).
//! Such a template is judged by its sequence instead: read from the shared 5' end, a PCR copy
//! differs from a counted read only by base errors, while another molecule's flank comes in at
//! another offset. A flag anywhere else stands. Mapped or unclipped spans cannot tell them apart:
//! a copy's mapped 3' end moves with errors and clips, and a single-end read's unclipped span is
//! fixed by its 5' end. A PCR stutter copy (a unit shorter or longer) reads the same 5' tract
//! and then the flank a unit nearer or farther: it is a copy after a whole-unit shift.

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};

use crate::catalog::LocusSpec;
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::RawReadRecord;

/// Bases and qualities of a counted read.
type Read = (Vec<u8>, Vec<u8>);

/// What still makes a dup-flagged read at a repeat a PCR copy of a counted one.
#[derive(Debug, Clone, Copy)]
pub(crate) struct CopyRule {
    /// `markdup_copy_max_mismatch`.
    max_mismatch: u32,
    /// `markdup_copy_min_base_q`.
    min_base_q: u8,
    /// `markdup_copy_max_stutter_units`.
    stutter_units: u32,
    /// `min_anchor_bp`: a shifted comparison must reach this far past the read's tract.
    min_flank_bp: usize,
}

impl CopyRule {
    /// The rule of `p`.
    pub(crate) const fn of(p: &ShortModelParams) -> Self {
        Self {
            max_mismatch: p.markdup_copy_max_mismatch,
            min_base_q: p.markdup_copy_min_base_q,
            stutter_units: p.markdup_copy_max_stutter_units,
            min_flank_bp: p.min_anchor_bp,
        }
    }
}

/// Per `markdup` key (unclipped 5' end, strand) of a read whose 5' end lies in the tract, the
/// reads of the templates counted there: the unflagged ones and those taken back.
#[derive(Debug)]
pub(super) struct DupJudge {
    kept: BTreeMap<(i64, bool), Vec<Read>>,
    rule: CopyRule,
}

impl DupJudge {
    /// `Some(DupJudge)` when any kept group carries a `0x400` duplicate flag, else `None`.
    pub(super) fn for_groups(
        (groups, stride): (&[Vec<&RawReadRecord>], &dyn Fn(usize) -> bool),
        locus: &LocusSpec,
        rule: CopyRule,
    ) -> Option<Self> {
        let has_dup = (groups.iter().enumerate())
            .any(|(i, g)| stride(i) && g.iter().any(|r| r.is_duplicate()));
        has_dup.then(|| Self::new((groups, stride), locus, rule))
    }

    /// Seeds the judge with the unflagged templates the stride keeps.
    pub(super) fn new(
        (groups, stride): (&[Vec<&RawReadRecord>], &dyn Fn(usize) -> bool),
        locus: &LocusSpec,
        rule: CopyRule,
    ) -> Self {
        let mut kept: BTreeMap<_, Vec<_>> = BTreeMap::new();
        let unflagged = (groups.iter().enumerate())
            .filter(|&(i, g)| stride(i) && !g.iter().any(|r| r.is_duplicate()))
            .map(|(_, g)| g);
        for r in unflagged.flatten().filter(|r| ends_in_repeat(r, locus)) {
            kept.entry(markdup_key(r))
                .or_default()
                .push((r.seq.clone(), r.qual.clone()));
        }
        Self { kept, rule }
    }

    /// Whether a dup-flagged template is a false positive of the repeat: its read whose 5' end
    /// lies in the tract differs, from that end, from every template counted on its key by more
    /// than a PCR copy's errors, also when shifted by up to `stutter_units` whole units of any
    /// of the locus's motif lengths (a stutter copy, CNBP's `CA` slips included). Another
    /// molecule's flank reaches the read at another offset. A different allele's molecule
    /// shifted by whole units is collapsed too: losing one of its reads costs less than a
    /// stutter copy faking allele evidence.
    pub(super) fn takes_back(&mut self, grp: &[&RawReadRecord], locus: &LocusSpec) -> bool {
        if !grp.iter().any(|r| r.is_duplicate()) {
            return false;
        }
        let Some(r) = grp.iter().find(|r| ends_in_repeat(r, locus)) else {
            return false;
        };
        let (rule, units) = (self.rule, unit_lengths(locus));
        let seen = self.kept.entry(markdup_key(r)).or_default();
        let read = (r.seq.clone(), r.qual.clone());
        let reverse = r.is_reverse();
        let copy = |one: &Read| {
            (Pair {
                one,
                two: &read,
                reverse,
            })
            .is_copy(rule, &units)
        };
        if seen.iter().any(copy) {
            return false;
        }
        seen.push(read);
        true
    }
}

/// `reads` with `0x400` cleared on the templates a [`DupJudge`] takes back, so every filter of
/// the locus counts them alike: fragments, the motif class call (`class_motif`) and the capture
/// gate (`expansion_evidence`) all skip `is_duplicate()` reads.
pub(crate) fn clear_false_dups<'a>(
    reads: &'a [RawReadRecord],
    locus: &LocusSpec,
    rule: CopyRule,
) -> Cow<'a, [RawReadRecord]> {
    let primary =
        |r: &&RawReadRecord| !r.is_secondary() && !r.is_supplementary() && !r.is_qc_fail();
    if !reads
        .iter()
        .filter(primary)
        .any(RawReadRecord::is_duplicate)
    {
        return Cow::Borrowed(reads);
    }
    let mut by_name: BTreeMap<&[u8], Vec<&RawReadRecord>> = BTreeMap::new();
    for r in reads.iter().filter(primary) {
        by_name.entry(r.qname.as_slice()).or_default().push(r);
    }
    let groups: Vec<Vec<&RawReadRecord>> = by_name
        .into_values()
        .map(|mut grp| {
            grp.sort_by(|a, b| crate::genotype::mate_merge::template_mate_order(a, b));
            grp
        })
        .collect();
    let mut judge = DupJudge::new((&groups, &|_| true), locus, rule);
    let back: BTreeSet<&[u8]> = (groups.iter())
        .filter(|g| judge.takes_back(g, locus))
        .filter_map(|g| g.first().map(|r| r.qname.as_slice()))
        .collect();
    if back.is_empty() {
        return Cow::Borrowed(reads);
    }
    let clear = |r: &RawReadRecord| {
        let mut r = r.clone();
        if back.contains(r.qname.as_slice()) {
            r.flag &= !0x400;
        }
        r
    };
    Cow::Owned(reads.iter().map(clear).collect())
}

/// The distinct unit lengths of a locus's motifs (`primary_motif_len` if it lists none).
fn unit_lengths(locus: &LocusSpec) -> BTreeSet<usize> {
    let mut units: BTreeSet<usize> = (locus.motifs_ref_oriented.iter())
        .map(Vec::len)
        .filter(|&n| n > 0)
        .collect();
    if units.is_empty() {
        units.insert(usize::try_from(locus.primary_motif_len).unwrap_or(0));
    }
    units
}

/// `markdup`'s key of a read: its unclipped 5' end and strand.
fn markdup_key(r: &RawReadRecord) -> (i64, bool) {
    let five = if r.is_reverse() {
        r.end0 + i64::from(r.trail_soft_clip)
    } else {
        r.pos0 - i64::from(r.lead_soft_clip)
    };
    (five, r.is_reverse())
}

/// Two reads compared from their shared 5' end (stored `+`-strand, so a reverse read's 5' end
/// is its last base): position `k` counts from that end.
#[derive(Clone, Copy)]
struct Pair<'a> {
    one: &'a Read,
    two: &'a Read,
    reverse: bool,
}

impl Pair<'_> {
    /// Base of `read` at 5'-end position `k`, if any.
    fn base(&self, read: &Read, k: usize) -> Option<(u8, u8)> {
        let at = if self.reverse {
            read.0.len().checked_sub(k + 1)?
        } else {
            k
        };
        let q = read.1.get(at).copied().unwrap_or(u8::MAX);
        read.0.get(at).map(|&b| (b, q))
    }

    /// Whether `two` is a PCR copy of `one`: unshifted, or shifted by up to `stutter_units`
    /// whole units of some motif length where the overlap reaches `min_flank_bp` past `one`'s
    /// tract (with no flank compared, a shift says nothing: a 60 bp VNTR unit shifted 3 units
    /// overlaps a 150 bp read nowhere).
    fn is_copy(self, rule: CopyRule, units: &BTreeSet<usize>) -> bool {
        let k = isize::try_from(rule.stutter_units).unwrap_or(0);
        let shifts = units.iter().filter_map(|&u| isize::try_from(u).ok());
        let mut tried = shifts.flat_map(|u| (-k..=k).filter(|&n| n != 0).map(move |n| (u, n * u)));
        self.mismatches(0, rule.min_base_q) <= rule.max_mismatch
            || tried.any(|(u, d)| {
                self.flank_overlap((u, d)) >= rule.min_flank_bp
                    && self.mismatches(d, rule.min_base_q) <= rule.max_mismatch
            })
    }

    /// Positions of `one` past its 5'-end tract run of period `unit` that `two`, shifted by
    /// `shift`, also covers.
    ///
    /// ponytail: the run assumes exact units. In a degenerate VNTR (unit copies differing at a
    /// few bases) it stops at the first unit variant, so repeat bases past it count as flank:
    /// with 60 bp units and a variant 5 bp from the 5' end, the run is 65 bp and a 1-unit shift
    /// "reaches the flank" on 25 repeat bases, so another molecule offset by a whole unit can
    /// pass as a copy on repeat bases alone (it is collapsed: one read lost, never one faked).
    /// Upgrade to the decomposition's tract end if degenerate VNTRs show such losses.
    fn flank_overlap(self, (unit, shift): (isize, isize)) -> usize {
        let period = usize::try_from(unit).unwrap_or(0);
        let periodic = |k: usize| {
            matches!((self.base(self.one, k), self.base(self.one, k + period)),
                (Some(a), Some(b)) if a.0 == b.0)
        };
        let tract = (0..self.one.0.len()).take_while(|&k| periodic(k)).count() + period;
        (tract..self.one.0.len())
            .filter(|&k| {
                k.checked_add_signed(shift)
                    .is_some_and(|k2| k2 < self.two.0.len())
            })
            .count()
    }

    /// Mismatched bases, both called at `min_q` or better, with `two` shifted by `shift`.
    fn mismatches(self, shift: isize, min_q: u8) -> u32 {
        let differs = |k: usize| {
            let k2 = k.checked_add_signed(shift)?;
            let (a, b) = (self.base(self.one, k)?, self.base(self.two, k2)?);
            Some(a.0 != b.0 && a.1 >= min_q && b.1 >= min_q)
        };
        let n = (0..self.one.0.len())
            .filter(|&k| differs(k) == Some(true))
            .count();
        u32::try_from(n).unwrap_or(u32::MAX)
    }
}

/// A mapped read whose 5' end (what `markdup` keys on, clipped or not) lies in the locus tract
/// `start0..end`: a forward read's first aligned base, a reverse read's last (`end0 - 1`). A 5'
/// end in a flank keys the template as reliably as anywhere else.
fn ends_in_repeat(r: &RawReadRecord, locus: &LocusSpec) -> bool {
    let tract = i64::try_from(locus.start0).unwrap_or(i64::MAX)
        ..i64::try_from(locus.end).unwrap_or(i64::MIN);
    let five_prime = if r.is_reverse() { r.end0 - 1 } else { r.pos0 };
    !r.is_unmapped() && tract.contains(&five_prime)
}

#[cfg(test)]
#[path = "markdup_tests.rs"]
mod tests;
