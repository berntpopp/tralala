//! Reads and pairs of a fixed-end short-read library that do not enclose the tract (#38).
//!
//! Every template of a two-primer amplicon (or a `Cas9` cut) starts and ends at the same place, so
//! an allele too long for the read, or for both mates to overlap past it, never yields an enclosing
//! read: all its templates are flanking partials or spanning pairs. They bound the allele from
//! below and nothing bounds it from above (the pair's reference span is the primers', whatever
//! the allele). Such an allele is reported at that bound with an open interval
//! (`FILTER=LowerBound`), never as a second copy of the allele the reads do enclose.

use serde::{Deserialize, Serialize};

use super::amplicon_tail::{TailEnd, nearest_count};
use super::calibrate::SampleProfile;
use super::fragment::{ClassifiedFragments, EnclosingFrag, FlankingPartialFrag, SpanningPairFrag};
use super::fragment_span::{far_flank_bp, partial_bound_bp};
use super::pass_gq::TailLengths;
use super::short_grid::ActiveBranch;
use super::short_rates::{
    STUTTER_HALF_WIDTH, flanking_partial_point_rate, partial_branch_factor, spanning_unit_floor,
};
use super::types::{CalledAllele, LocusCall};
use crate::num::{f64_to_u32_clamped, usize_to_f64};

/// `STR_FLAGS` value of a fixed-end short-read call whose reads reach past its longest allele.
pub const LONGER_READS_FLAG: &str = "LONGER_READS";

/// `VCF` header line for [`LONGER_READS_FLAG`] (written when a call carries it).
pub const LONGER_READS_META: &str = "##tralala_str_flag=<ID=LONGER_READS,Description=\"Amplicon or Cas9 short reads: at least amplicon.longer_min_share of the templates do not enclose the repeat and reach past the longest called allele, too few or too inconsistent to call a longer one: GQ capped at amplicon.longer_max_gq (a poorly amplified expansion, or chimeric templates)\">";

/// The `"amplicon"` JSON section: how templates that do not enclose the tract count.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct AmpliconParams {
    /// Weight of a partial or spanning pair under an allele shorter than its bound (`1e-3`, for
    /// `short_floor_eps`): a chimeric or misread template. At `0.05` an expansion amplified at a
    /// fifth of the templates lost to the homozygote; at `1e-3` the balance tips near a tenth.
    pub too_short_floor: f64,
    /// ... and one unit below its bound (`0.1`, for `partial_step_factor` and
    /// `spanning_step_factor`): a read end that mimics one more unit.
    pub one_unit_short_factor: f64,
    /// Share of the templates that must reach past the longest called allele (`0.05`) for the call
    /// to be flagged [`LONGER_READS_FLAG`].
    pub longer_min_share: f64,
    /// Templates a longer allele no read encloses needs, and the flag too (`2`): one chimeric
    /// read makes no allele.
    pub longer_min_reads: usize,
    /// `GQ` cap of a flagged call (`14`, under the short-read floor: `LowGQ`).
    pub longer_max_gq: u32,
    /// Share of a long allele's templates that must reach its reported lower bound (`0.1`): a
    /// few misread ends do not raise it.
    pub bound_min_share: f64,
    /// Enclosing reads an allele needs to count as sized, as a share of the templates that reach
    /// past the other alleles (`0.2`): a stray enclosing read sizes no expansion.
    pub sized_min_share: f64,
    /// Shortest piece of an adapter at a read end that is cut (`9` bp). Shorter ones match flanks
    /// by chance, and in a tail they change no call.
    pub adapter_min_bp: usize,
    /// Share of a matched adapter piece that may be misread (`0.16`: 2 of 13 bases).
    pub adapter_max_mismatch: f64,
    /// Lowest weight of a template under an allele that explains it (`0.5`; `1`: the allele holds
    /// the whole tail).
    pub explains_min_weight: f64,
}

impl AmpliconParams {
    /// The defaults.
    pub const DEFAULT: Self = Self {
        too_short_floor: 1e-3,
        one_unit_short_factor: 0.1,
        longer_min_share: 0.05,
        longer_min_reads: 2,
        longer_max_gq: 14,
        bound_min_share: 0.1,
        sized_min_share: 0.2,
        adapter_min_bp: 9,
        adapter_max_mismatch: 0.16,
        explains_min_weight: 0.5,
    };

    /// Validation rules.
    #[must_use]
    pub(crate) fn rules(&self) -> [(&'static str, bool); 7] {
        [
            (
                "0 < amplicon.too_short_floor <= amplicon.one_unit_short_factor <= amplicon.explains_min_weight <= 1",
                self.too_short_floor > 0.0
                    && self.too_short_floor <= self.one_unit_short_factor
                    && self.one_unit_short_factor <= self.explains_min_weight
                    && self.explains_min_weight <= 1.0,
            ),
            (
                "amplicon.longer_min_share in [0, 1]",
                (0.0..=1.0).contains(&self.longer_min_share),
            ),
            ("amplicon.longer_min_reads >= 1", self.longer_min_reads >= 1),
            (
                "amplicon.bound_min_share in [0, 1]",
                (0.0..=1.0).contains(&self.bound_min_share),
            ),
            (
                "amplicon.sized_min_share in [0, 1]",
                (0.0..=1.0).contains(&self.sized_min_share),
            ),
            ("amplicon.adapter_min_bp >= 1", self.adapter_min_bp >= 1),
            (
                "amplicon.adapter_max_mismatch in [0, 0.5]",
                (0.0..=0.5).contains(&self.adapter_max_mismatch),
            ),
        ]
    }
}

impl Default for AmpliconParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

/// The templates that do not enclose the tract, in scoring order: those with a repeat-side tail
/// (partials, and the longer tail of a pair anchored in both flanks), then pairs without one.
pub(super) struct Bounds<'a> {
    tails: Vec<&'a FlankingPartialFrag>,
    bare_pairs: Vec<&'a SpanningPairFrag>,
    /// The sample's model with the `amplicon` weights for a too-short allele.
    model: SampleProfile,
}

impl<'a> Bounds<'a> {
    pub(super) fn new(frags: &'a ClassifiedFragments, profile: &SampleProfile) -> Self {
        let mut model = profile.clone();
        let p = &mut model.short_model;
        p.short_floor_eps = p.amplicon.too_short_floor;
        p.partial_step_factor = p.amplicon.one_unit_short_factor;
        p.spanning_step_factor = p.amplicon.one_unit_short_factor;
        p.spanning_step_units = 1;
        let of_pairs = frags
            .spanning_pairs
            .iter()
            .filter_map(|s| s.far_tail.as_ref());
        Self {
            tails: (frags.flanking_partials.iter())
                .chain(of_pairs.map(|(tail, _)| tail))
                .collect(),
            bare_pairs: (frags.spanning_pairs.iter())
                .filter(|s| s.far_tail.is_none())
                .collect(),
            model,
        }
    }

    pub(super) const fn len(&self) -> usize {
        self.tails.len() + self.bare_pairs.len()
    }

    /// Each template's weight under an allele of `(repcn, len_bp)`: `1` when the allele holds its
    /// whole tail; a tail that shows where the repeat ends is scored there with stutter, like an
    /// enclosing read. The point rates less their `2 rho` start density, which fixed ends do not
    /// have.
    pub(super) fn weights(&self, at: (u32, u32), branch: &ActiveBranch) -> Vec<f64> {
        let p = &self.model.short_model;
        let tail = |f: &FlankingPartialFrag| match TailEnd::of(f, branch) {
            Some(end) => {
                let floor = (p.read_guard).partial_floor(p.short_floor_eps, f.min_units, at.0);
                partial_branch_factor(f, branch, p) * end.weight(at, branch, (&self.model, floor))
            }
            None if branch.has_mixed_unit_lengths() && !f.closes_count => {
                partial_branch_factor(f, branch, p) * self.mixed_bound(f, at, branch)
            }
            None => {
                flanking_partial_point_rate(f, at, branch, &self.model) / (2.0 * self.model.rho)
            }
        };
        let bare = |f: &&SpanningPairFrag| spanning_unit_floor(f, at.1, branch.unit_bp, p);
        (self.tails.iter().map(|f| tail(f)))
            .chain(self.bare_pairs.iter().map(bare))
            .collect()
    }

    /// Factor of a tail in units of unequal length at an allele of `(repcn, len_bp)`: its bases,
    /// less those its far flank explains, bound the allele. Every read of a `FAME8_RAI1` allele
    /// of 24 units ends in the same 4 bp of flank, which counted as repeat made it 25.
    fn mixed_bound(
        &self,
        f: &FlankingPartialFrag,
        (repcn, len_bp): (u32, u32),
        branch: &ActiveBranch,
    ) -> f64 {
        let p = &self.model.short_model;
        let need = (f.overhang_bp).saturating_sub(far_flank_bp(f, p.spanning_far_trim_min_llr));
        if len_bp >= need {
            1.0
        } else if len_bp.saturating_add(branch.unit_bp) >= need {
            p.partial_step_factor
        } else {
            (p.read_guard).partial_floor(p.short_floor_eps, f.min_units, repcn)
        }
    }

    /// Template `i`: its far end on `branch`, if it is weighed there.
    fn end_of(&self, i: usize, branch: &ActiveBranch) -> Option<TailEnd<'_>> {
        self.tails.get(i).and_then(|f| TailEnd::of(f, branch))
    }

    /// The count template `i` shows whole on `branch`: it passes every counted repeat, or reads
    /// on past the end of the allele.
    fn shown(&self, i: usize, branch: &ActiveBranch) -> Option<u32> {
        let min_llr = self.model.short_model.spanning_far_min_llr;
        let closed = (self.tails.get(i))
            .filter(|f| f.closes_count && f.branch_id == branch.branch_id)
            .filter(|f| {
                let len_bp = branch.len_bp(f.min_units).unwrap_or(0);
                TailEnd::closes_at(f, (len_bp, branch.unit_bp), min_llr)
            })
            .map(|f| f.min_units);
        closed.or_else(|| {
            let bp = self.end_of(i, branch)?.shown_bp(min_llr)?;
            Some(nearest_count(branch, bp))
        })
    }

    /// What the tails show of their allele's length on `branch`.
    pub(super) fn tail_lengths(&self, branch: &ActiveBranch) -> TailLengths {
        let min_llr = self.model.short_model.spanning_far_min_llr;
        let mut out = TailLengths::default();
        for (i, f) in self.tails.iter().enumerate() {
            let bp = |u: u32| Some((u, branch.len_bp(u)?));
            if let Some(shown) = self.shown(i, branch).and_then(bp) {
                out.shown.push(shown);
                continue;
            }
            let end = self.end_of(i, branch).filter(TailEnd::owes_units);
            let at_least = end.map_or(f.overhang_bp, |e| e.least_bp(min_llr));
            out.open_bp.push(at_least);
        }
        out
    }

    /// Each template's lower bound in counted units of `branch`.
    pub(super) fn units(&self, branch: &ActiveBranch) -> Vec<u32> {
        let p = &self.model.short_model;
        let mixed = branch.has_mixed_unit_lengths();
        let owed = |end: Option<TailEnd<'_>>| {
            let bp = end
                .filter(TailEnd::owes_units)?
                .least_bp(p.spanning_far_min_llr);
            Some(branch.units_within(bp.saturating_add(branch.unit_bp.saturating_sub(1))))
        };
        let tail = |f: &FlankingPartialFrag| {
            let bp = partial_bound_bp(f, branch.unit_bp, p.spanning_far_trim_min_llr);
            if f.closes_count {
                f.min_units
            } else if mixed {
                let slack = p.spanning_mixed_unit_slack_bp;
                branch.units_within(f.overhang_bp.saturating_sub(slack))
            } else {
                f.min_units.min(bp.div_ceil(branch.unit_bp.max(1)))
            }
        };
        let bare = |s: &&SpanningPairFrag| branch.units_within(s.min_repeat_bp);
        (self.tails.iter())
            .map(|f| owed(TailEnd::of(f, branch)).unwrap_or_else(|| tail(f)))
            .chain(self.bare_pairs.iter().map(bare))
            .collect()
    }

    /// Whether the allele of `slot` explains template `i`: it holds the whole tail, or the tail
    /// ends within a stutter window of it.
    fn explains(&self, i: usize, slot: &Slot<'_>) -> bool {
        let reach = u32::try_from(STUTTER_HALF_WIDTH).unwrap_or(0);
        if (self.shown(i, slot.branch)).is_some_and(|u| u.abs_diff(slot.repcn) <= reach) {
            return true;
        }
        self.end_of(i, slot.branch).map_or_else(
            || {
                slot.weights
                    .get(i)
                    .is_some_and(|&w| w >= self.model.short_model.amplicon.explains_min_weight)
            },
            |end| end.holds(slot.len_bp),
        )
    }

    /// Whether the tail of template `i`, in units of unequal length, is repeat to within a unit of
    /// the allele of `slot`. [`Self::units`] takes the slack off such a tail.
    fn fills(&self, i: usize, slot: &Slot<'_>) -> bool {
        let min_llr = self.model.short_model.spanning_far_trim_min_llr;
        let branch = slot.branch;
        branch.has_mixed_unit_lengths()
            && (self.tails.get(i)).is_some_and(|f| {
                !f.closes_count
                    && far_flank_bp(f, min_llr) == 0
                    && f.overhang_bp.saturating_add(branch.unit_bp) > slot.len_bp
            })
    }

    /// Whether template `i` shows the repeat to end at `slot`: a tail that reads on past it, or
    /// passes every counted repeat.
    fn sizes(&self, i: usize, slot: &Slot<'_>) -> bool {
        let min_llr = self.model.short_model.spanning_far_min_llr;
        self.end_of(i, slot.branch).map_or_else(
            || self.shown(i, slot.branch) == Some(slot.repcn),
            |end| end.ends_at(slot.len_bp, min_llr),
        )
    }
}

/// A called allele slot: its grid state, its templates' weights there, and its enclosing reads.
pub(super) struct Slot<'a> {
    pub(super) repcn: u32,
    pub(super) len_bp: u32,
    pub(super) branch: &'a ActiveBranch,
    pub(super) weights: &'a [f64],
}

/// What a called slot rests on.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Rests {
    /// Reads that show both of its ends: its size stands.
    Sized,
    /// Only templates that reach past every sized allele: at least this many units.
    AtLeast(u32),
    /// Too few templates for an allele of its own beside a sized one: a copy of that one.
    Unbacked,
}

/// The count of enclosing read `e` on `branch`.
fn enclosed_units(e: &EnclosingFrag, branch: &ActiveBranch) -> u32 {
    let own = branch.branch_idx.and_then(|b| e.branch_decomps.get(b));
    own.and_then(|d| *d).map_or(e.best_decomp.repcn, |d| d.0)
}

/// Reads and tails that show both ends of slot `s`: enclosing reads within a stutter window of it
/// and nearest it of all `slots`, and templates that size it.
fn sizing_reads(
    s: usize,
    slots: &[Slot<'_>],
    enclosing: &[EnclosingFrag],
    b: &Bounds<'_>,
) -> usize {
    let slot = &slots[s];
    let off = |x: &Slot<'_>, e: &EnclosingFrag| enclosed_units(e, x.branch).abs_diff(x.repcn);
    let reach = u32::try_from(STUTTER_HALF_WIDTH).unwrap_or(0);
    let enclosed = (enclosing.iter())
        .filter(|e| off(slot, e) <= reach && slots.iter().all(|o| off(slot, e) <= off(o, e)))
        .count();
    enclosed + (0..b.len()).filter(|&i| b.sizes(i, slot)).count()
}

/// The largest bound that `share` of the `units` (at least one) reach.
fn shared_bound(mut units: Vec<u32>, share: f64) -> u32 {
    units.sort_unstable_by(|a, b| b.cmp(a));
    let need = f64_to_u32_clamped((share * usize_to_f64(units.len())).ceil()).max(1);
    let k = usize::try_from(need - 1).unwrap_or(0);
    units.get(k).copied().unwrap_or(0)
}

/// The templates no slot of `others` explains.
fn unexplained(b: &Bounds<'_>, others: &[&Slot<'_>]) -> Vec<usize> {
    (0..b.len())
        .filter(|&i| !others.iter().any(|o| b.explains(i, o)))
        .collect()
}

/// Whether slot `s` is sized: some read shows both its ends, and not only a few strays beside the
/// templates that fill the whole allele (`units`, and in-repeat reads for the longest slot) and
/// that no other allele explains.
fn is_sized(
    s: usize,
    slots: &[Slot<'_>],
    (enclosing, bounds): (&[EnclosingFrag], &Bounds<'_>),
    irr_units: &[u32],
) -> bool {
    let slot = &slots[s];
    let others: Vec<&Slot<'_>> = slots.iter().filter(|o| o.repcn != slot.repcn).collect();
    let units = bounds.units(slot.branch);
    let filled = (unexplained(bounds, &others).into_iter())
        .filter(|&i| units.get(i).is_some_and(|&u| u >= slot.repcn) || bounds.fills(i, slot))
        .count();
    let longest = slots.iter().all(|o| o.repcn <= slot.repcn);
    let irrs = irr_units.iter().filter(|&&u| longest && u > slot.repcn);
    let shown = sizing_reads(s, slots, enclosing, bounds);
    let share = bounds.model.short_model.amplicon.sized_min_share;
    shown > 0 && usize_to_f64(shown) >= share * usize_to_f64(filled + irrs.count())
}

/// What each of the called `slots` rests on, and how many templates reach past every sized one.
/// `irr_units`: the units each in-repeat read of the locus fills.
pub(super) fn judge_slots(
    slots: &[Slot<'_>],
    (enclosing, bounds): (&[EnclosingFrag], &Bounds<'_>),
    irr_units: &[u32],
) -> (Vec<Rests>, usize) {
    let p = &bounds.model.short_model.amplicon;
    let sized: Vec<bool> = (0..slots.len())
        .map(|s| is_sized(s, slots, (enclosing, bounds), irr_units))
        .collect();
    let known: Vec<&Slot<'_>> = (slots.iter().zip(&sized))
        .filter_map(|(s, &ok)| ok.then_some(s))
        .collect();
    let longest = known.iter().map(|s| s.repcn).max();
    let past = unexplained(bounds, &known);
    let irrs = || irr_units.iter().copied().filter(|&u| Some(u) > longest);
    let n_past = past.len() + irrs().count();
    let rests = (slots.iter().zip(&sized))
        .map(|(slot, &ok)| {
            if ok {
                return Rests::Sized;
            }
            if longest.is_some() && n_past < p.longer_min_reads {
                return Rests::Unbacked;
            }
            let units = bounds.units(slot.branch);
            let reach = past.iter().filter_map(|&i| units.get(i).copied());
            let bound = shared_bound(reach.chain(irrs()).collect(), p.bound_min_share);
            Rests::AtLeast(longest.map_or(bound, |l| bound.max(l + 1)))
        })
        .collect();
    (rests, n_past)
}

/// Whether `n_past` of `n` templates past the longest called allele are too many to pass over.
pub(super) fn reaches_longer(p: &AmpliconParams, n_past: usize, n: usize) -> bool {
    n_past >= p.longer_min_reads && usize_to_f64(n_past) >= p.longer_min_share * usize_to_f64(n)
}

/// Flags `call` [`LONGER_READS_FLAG`], caps its `GQ`, and withdraws a clean clinical status: the
/// reads past its longest allele may be an expansion's.
pub(super) fn flag_longer(call: &mut LocusCall, p: &AmpliconParams) {
    call.gq = call.gq.min(p.longer_max_gq);
    call.str_flags.push(LONGER_READS_FLAG.to_owned());
    if call.str_zyg.as_deref() == Some("unaffected") {
        call.str_zyg = Some("inconclusive".to_owned());
    }
}

/// Turns `allele` into a lower bound of its own size: no sequence and no upper end.
pub(super) fn open_allele(allele: &mut CalledAllele) {
    (allele.ci_lo, allele.ci_hi) = (allele.repcn, CalledAllele::OPEN_CI_HI);
    allele.alt_seq = None;
    allele.purity = None;
}

#[cfg(test)]
#[path = "amplicon_bound_tests.rs"]
mod tests;
