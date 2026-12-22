//! Which allele lengths the repeat-side tail of a fixed-end template fits ([`TailEnd`]).

use super::calibrate::SampleProfile;
use super::fragment::FlankingPartialFrag;
use super::short_grid::ActiveBranch;
use super::short_rates::{STUTTER_HALF_WIDTH, stutter_probs_7, tail_weighed};

/// A tail weighed at its far end: against the far flank, or the fixed units it has yet to reach
/// ([`super::open_end::OpenEnd`]).
#[derive(Debug, Clone, Copy)]
pub(super) struct TailEnd<'a> {
    tail_bp: u32,
    /// Fixed length past the tail's open repeat.
    rest_bp: u32,
    /// `[b]`: log-likelihood ratio of its far `b` bases as the first `b` past the repeat.
    llrs: &'a [f64],
}

impl<'a> TailEnd<'a> {
    /// The end of partial `f` on `branch`; `None` when only its unit bound scores it, or it shows
    /// the count itself.
    pub(super) fn of(f: &'a FlankingPartialFrag, branch: &ActiveBranch) -> Option<Self> {
        let own = f.branch_id == branch.branch_id;
        if own && f.closes_count {
            return None;
        }
        let open = f.open_end.as_ref().filter(|_| own);
        let (rest_bp, llrs) = match open {
            Some(o) => (o.rest_bp, o.llrs.as_slice()),
            None if tail_weighed(f, branch) => (0, f.far_llrs.as_slice()),
            None => return None,
        };
        (!llrs.is_empty()).then_some(Self {
            tail_bp: f.overhang_bp,
            rest_bp,
            llrs,
        })
    }

    /// Whether a tail through every counted repeat shows its count of `len_bp`: it ends in the
    /// allele, or what follows fits the far flank. Foreign bases decode as units too.
    pub(super) fn closes_at(
        f: &'a FlankingPartialFrag,
        (len_bp, unit_bp): (u32, u32),
        min_llr: f64,
    ) -> bool {
        let end = Self {
            tail_bp: f.overhang_bp,
            rest_bp: 0,
            llrs: &f.far_llrs,
        };
        let past = end.past(i64::from(len_bp));
        past == 0 || (past <= unit_bp && end.holds(len_bp)) || end.ends_at(len_bp, min_llr)
    }

    /// Whether it owes fixed units past its open repeat.
    pub(super) const fn owes_units(&self) -> bool {
        self.rest_bp > 0
    }

    fn llr(&self, b: u32) -> f64 {
        let at = usize::try_from(b).ok().and_then(|b| self.llrs.get(b));
        at.copied().unwrap_or(f64::NEG_INFINITY)
    }

    /// Bases of the tail past an allele of `len_bp`.
    fn past(&self, len_bp: i64) -> u32 {
        let room = len_bp.saturating_sub(i64::from(self.rest_bp)).max(0);
        u32::try_from(i64::from(self.tail_bp) - room).unwrap_or(0)
    }

    fn peak(&self) -> f64 {
        self.llrs.iter().copied().fold(0.0, f64::max)
    }

    /// Likelihood of the tail at an allele of `len_bp`, against its best length.
    fn fit(&self, len_bp: i64) -> f64 {
        (self.llr(self.past(len_bp)) - self.peak()).exp()
    }

    /// [`Self::fit`] of a template of an allele of `(repcn, len_bp)`: its amplified copy may be a
    /// few units shorter or longer, as an enclosing read's (`enclosing_mol_prob`). At least
    /// `floor`: a chimeric or misread template.
    pub(super) fn weight(
        &self,
        (repcn, len_bp): (u32, u32),
        branch: &ActiveBranch,
        (profile, floor): (&SampleProfile, f64),
    ) -> f64 {
        let (min_c, p) = (branch.min_counted_units, &profile.short_model);
        let half = i64::try_from(STUTTER_HALF_WIDTH).unwrap_or(0);
        (stutter_probs_7(repcn, min_c, profile.pcr, p).iter())
            .zip(-half..)
            .filter(|(st, _)| **st > 0.0)
            .map(|(st, d)| st * self.fit(i64::from(len_bp) + d * i64::from(branch.unit_bp)))
            .sum::<f64>()
            .max(floor)
    }

    /// The allele length whose end the tail shows, by `min_llr` over a repeat that goes on.
    pub(super) fn shown_bp(&self, min_llr: f64) -> Option<u32> {
        let (b, best) = (0_u32..)
            .zip(self.llrs)
            .fold((0, 0.0), |m, (b, &x)| if x > m.1 { (b, x) } else { m });
        (best >= min_llr).then(|| self.bp_less(b))
    }

    /// The shortest allele the tail fits within `margin` of its best length.
    pub(super) fn least_bp(&self, margin: f64) -> u32 {
        let near = self.peak() - margin;
        let b = (0_u32..)
            .zip(self.llrs)
            .filter(|&(_, &x)| x >= near)
            .map(|(b, _)| b)
            .last();
        self.bp_less(b.unwrap_or(0))
    }

    const fn bp_less(&self, b: u32) -> u32 {
        self.tail_bp.saturating_sub(b).saturating_add(self.rest_bp)
    }

    /// Whether an allele of `len_bp` holds the tail, or ends where it does.
    pub(super) fn holds(&self, len_bp: u32) -> bool {
        self.llr(self.past(i64::from(len_bp))) >= -std::f64::consts::LN_2
    }

    /// Whether the tail shows its allele to end at `len_bp`, by `min_llr`.
    pub(super) fn ends_at(&self, len_bp: u32, min_llr: f64) -> bool {
        self.llr(self.past(i64::from(len_bp))) >= min_llr
    }
}

/// Clinical units of `bp` on `branch`, the nearest whole one.
pub(super) fn nearest_count(branch: &ActiveBranch, bp: u32) -> u32 {
    let half = branch.unit_bp.saturating_sub(1) >> 1;
    branch.units_within(bp.saturating_add(half))
}

#[cfg(test)]
mod tests {
    use super::{FlankingPartialFrag, TailEnd};

    const MIN_LLR: f64 = 5.0;

    /// 44 units (`SCA3_ATXN3`, 132 bp) read on through 68 foreign bases decoded as 47 units, a
    /// literal and 6 more: 53 units (159 bp) through every counted repeat, but no count.
    #[test]
    fn a_closed_count_that_leaves_foreign_bases_is_no_count() {
        let tail = |overhang_bp: u32, far_llrs: Vec<f64>| FlankingPartialFrag {
            ev: None,
            min_units: 53,
            overhang_bp,
            mapq: 60,
            branch_id: "default".to_owned(),
            segments: vec![47, 6],
            from_seg0: true,
            far_llrs,
            closes_count: true,
            crosses_literal: true,
            branch_lns: Vec::new(),
            class_fit: Vec::new(),
            units: Vec::new(),
            unique_anchor: true,
            open_end: None,
        };
        let shown = |f: &FlankingPartialFrag| TailEnd::closes_at(f, (159, 3), MIN_LLR);
        assert!(!shown(&tail(200, vec![0.0, -5.7, -11.4])));
        assert!(shown(&tail(158, vec![0.0])));
        assert!(shown(&tail(161, vec![0.0, 0.0, 0.0])));
        assert!(shown(&tail(163, vec![0.0, 0.0, 5.7, 11.4, 11.4])));
    }

    /// 14 pure units (42 bp) before 18 fixed bp that differ from the repeat at their second base.
    #[test]
    fn an_open_tail_is_owed_the_fixed_length_past_it() {
        let llrs = [0.0, 0.0, -7.0, -7.0, -14.0];
        let end = TailEnd {
            tail_bp: 42,
            rest_bp: 18,
            llrs: &llrs,
        };
        assert_eq!(end.least_bp(5.0), 59);
        assert_eq!(end.shown_bp(MIN_LLR), None);
        assert!(end.holds(60) && !end.holds(57) && !end.holds(42));
        assert!(!end.ends_at(60, MIN_LLR));
    }

    /// The same read of a 14-unit allele ends 4 bases into the literal.
    #[test]
    fn a_tail_that_ends_in_the_literal_shows_the_allele() {
        let llrs = [0.0, 0.0, 6.0, 12.0, 18.0, -9.0];
        let end = TailEnd {
            tail_bp: 28,
            rest_bp: 18,
            llrs: &llrs,
        };
        assert_eq!(end.shown_bp(MIN_LLR), Some(42));
        assert_eq!(end.least_bp(5.0), 42);
        assert!(end.ends_at(42, MIN_LLR) && end.holds(42) && !end.holds(39));
        assert!((end.fit(42) - 1.0).abs() < 1e-12 && end.fit(60) < 1e-7);
    }
}
