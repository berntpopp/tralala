//! Honest long-read `GQ` caps (`"long_gq"` JSON section, WS-LR-8): a call the reads cannot
//! pin to the unit stays under the `PASS` floor, whatever the size `CI` says.

use serde::{Deserialize, Serialize};

use crate::catalog::LocusSpec;
use crate::genotype::long_phase::SpanningLongObs;
use crate::genotype::types::{CalledAllele, TechMode};
use crate::num::{f64_to_u32_clamped, u32_to_f64, usize_to_f64};

/// `STR_FLAGS` value of a hom call capped for one-sided +-1-unit reads.
pub(crate) const HOM_LEAN_FLAG: &str = "LongGqHomLean";
/// `STR_FLAGS` value of a call capped for an imprecise somatic median.
pub(crate) const SOMATIC_SE_FLAG: &str = "LongGqSomaticSe";
/// `STR_FLAGS` value of a call capped for an impure mixed-motif allele.
pub(crate) const MIXED_MOTIF_FLAG: &str = "LongGqMixedMotif";

/// `GQ` cap for a right-censored (`!spanned`) allele when `censored_expansion_supported`.
const CENSORED_SUPPORTED_GQ: u32 = 22;
/// `GQ` cap for a right-censored allele on `no_spanning_fallback` with `>= 3` censored reads.
const CENSORED_NO_SPAN_GQ: u32 = 12;

/// The `"long_gq"` JSON section.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct LongGqParams {
    /// `GQ` of an ambiguous call (`9`, under the long-read `PASS` floor of 10).
    pub ambiguous_gq: u32,
    /// A homozygous call whose spanning reads one unit off it are this much more on one side
    /// than the other, as a share of the reads (`0.2`), is a 1-unit het as much as a hom:
    /// symmetric noise cancels, real HG002 stutter is ~2 % +1, the missed hets 33-37 %.
    pub hom_one_sided_share: f64,
    /// A somatic allele (`SOM_SD`) whose median has a standard error of at least this many
    /// units (`0.3`, where the chance of the exact unit falls under 0.9) is ambiguous.
    pub somatic_max_median_se: f64,
    /// An allele mixing motif lengths with at least this many units the grammar does not
    /// explain (`(1 - AP) * REPCN`, `1.0`) is ambiguous by half a unit: the decomposition can
    /// trade a long unit for a short one (DM2 `CAGC` without a `CAGC` motif, +2 bp).
    /// `0` (default) turns the cap off: on the sim's long sets it capped 21 exact DM2 calls for
    /// 3 wrong ones, because `AP` counts the locus' own `CA`/`CAGA` units as unexplained.
    pub mixed_period_impure_units: f64,
    /// `GQ` of an allele counts its size within `max(1, floor(frac * REPCN))` units of the
    /// call (`0.05`, #83): the 95% CI width enters [`Self::tolerant_size_gq`] in units of that
    /// tolerance. At 1000 units no read pins the exact unit, the size to 5 % is what `GQ` can
    /// say; under 40 units the tolerance is 1, the exact-unit `GQ` (like `gq_size_tolerance_frac`,
    /// short).
    pub size_tolerance_frac: f64,
    /// `GQ` is at most the phred chance that the reads' other het/hom reading is the right one,
    /// from the decision's margin times this scale (`1.0`, #44): a call at its threshold gets 3,
    /// 2 nats from it 9, 3.5 nats from it 15. Lower is stricter; `0` turns the cap off (`GQ` then
    /// says nothing of zygosity).
    pub margin_phred_scale: f64,
    /// `HiFi` `GQ` by tolerant 95% CI width (`0`, `1..=5`, `6`, `>= 7` tolerance units), fitted
    /// on real Tier-A HG002 `chr1-18` HiFi against GIAB TR v1.0.1.
    pub hifi_size_gq: [u32; 4],
    /// `ONT`/`CLR`/`Auto` `GQ` by tolerant 95% CI width (`[15, 11, 3, 1]`, arm L6).
    pub ont_size_gq: [u32; 4],
}

impl LongGqParams {
    /// The defaults.
    pub const DEFAULT: Self = Self {
        ambiguous_gq: 9,
        hom_one_sided_share: 0.2,
        somatic_max_median_se: 0.3,
        mixed_period_impure_units: 0.0,
        size_tolerance_frac: 0.05,
        margin_phred_scale: 1.0,
        hifi_size_gq: [30, 11, 3, 1],
        ont_size_gq: [15, 11, 3, 1],
    };

    /// Validation rules.
    #[must_use]
    pub(crate) fn rules(&self) -> [(&'static str, bool); 6] {
        [
            (
                "long_gq.hom_one_sided_share in [0, 1]",
                (0.0..=1.0).contains(&self.hom_one_sided_share),
            ),
            (
                "long_gq.somatic_max_median_se > 0",
                self.somatic_max_median_se > 0.0,
            ),
            (
                "long_gq.mixed_period_impure_units >= 0",
                self.mixed_period_impure_units >= 0.0,
            ),
            (
                "long_gq.size_tolerance_frac in [0, 1]",
                (0.0..=1.0).contains(&self.size_tolerance_frac),
            ),
            (
                "long_gq.margin_phred_scale >= 0",
                self.margin_phred_scale >= 0.0,
            ),
            (
                "long_gq.hifi_size_gq, ont_size_gq in [0, 99] non-increasing",
                valid_size_table(self.hifi_size_gq) && valid_size_table(self.ont_size_gq),
            ),
        ]
    }

    /// The `STR_FLAGS` of the caps `alleles` (sorted) trip, given the spanning reads' unit
    /// counts and the locus motif lengths (aligned to `motif_counts`); empty when none does.
    #[must_use]
    pub(crate) fn flags(
        &self,
        alleles: &[CalledAllele],
        span_units: &[u32],
        motif_lens: &[usize],
    ) -> Vec<&'static str> {
        let somatic = alleles.iter().any(|a| self.somatic_imprecise(a));
        let mixed = alleles
            .iter()
            .any(|a| self.mixed_period_impure(a, motif_lens));
        [
            (self.one_sided_hom(alleles, span_units), HOM_LEAN_FLAG),
            (somatic, SOMATIC_SE_FLAG),
            (mixed, MIXED_MOTIF_FLAG),
        ]
        .into_iter()
        .filter_map(|(fired, flag)| fired.then_some(flag))
        .collect()
    }

    /// The `GQ` cap and [`Self::flags`] of a call on these spanning reads at `locus`.
    #[must_use]
    pub(crate) fn call_cap(
        &self,
        locus: &LocusSpec,
        spanning: &[SpanningLongObs],
        alleles: &[CalledAllele],
    ) -> (u32, Vec<&'static str>) {
        let span_units: Vec<u32> = spanning.iter().map(|o| o.decomp.repcn).collect();
        let motif_lens: Vec<usize> = locus.motifs_ref_oriented.iter().map(Vec::len).collect();
        let flags = self.flags(alleles, &span_units, &motif_lens);
        let cap = if flags.is_empty() {
            u32::MAX
        } else {
            self.ambiguous_gq
        };
        (cap, flags)
    }

    /// `GQ` cap for a right-censored (`!spanned`) allele: `22` when `censored_expansion_supported`
    /// (`has_spanning && n_censored >= 2`), `12` on `no_spanning_fallback` with `>= 3` censored
    /// reads, and [`Self::ambiguous_gq`] below.
    #[must_use]
    pub(crate) const fn censored_gq_cap(&self, has_spanning: bool, n_censored: usize) -> u32 {
        if has_spanning && n_censored >= 2 {
            CENSORED_SUPPORTED_GQ
        } else if !has_spanning && n_censored >= 3 {
            CENSORED_NO_SPAN_GQ
        } else {
            self.ambiguous_gq
        }
    }

    /// Size-uncertainty `GQ` table for `tech`: `HiFi` uses [`Self::hifi_size_gq`]; `ONT`, `CLR`,
    /// and `Auto` keep [`Self::ont_size_gq`].
    #[must_use]
    pub(crate) const fn size_table(&self, tech: TechMode) -> [u32; 4] {
        match tech {
            TechMode::HiFi => self.hifi_size_gq,
            TechMode::Ont | TechMode::Clr | TechMode::Auto | TechMode::ShortRead => {
                self.ont_size_gq
            }
        }
    }

    /// Size-uncertainty `GQ` across `alleles` for `tech`, counting each spanned non-somatic
    /// allele's 95% CI width in units of `max(1, floor(size_tolerance_frac * REPCN))` (#83).
    /// Censored (`!spanned`) alleles receive `censored_cap` bounded by `size_table(tech)[0]`
    /// rather than being filtered out into `.max().unwrap_or(0)` or crushed by their bound CI.
    #[must_use]
    pub(crate) fn tolerant_size_gq(
        &self,
        alleles: &[CalledAllele],
        tech: TechMode,
        censored_cap: u32,
    ) -> u32 {
        let table = self.size_table(tech);
        alleles
            .iter()
            .map(|a| self.allele_size_gq(a, table, censored_cap))
            .min()
            .unwrap_or(0)
    }

    fn allele_size_gq(&self, a: &CalledAllele, table: [u32; 4], censored_cap: u32) -> u32 {
        let somatic = a.somatic_sd.is_some_and(|sd| sd > 0.0);
        if !super::single::spanned(a) {
            let cap = censored_cap.min(table[0]);
            return if somatic {
                cap.min(size_gq_for_width(a.ci_hi.saturating_sub(a.ci_lo), table))
            } else {
                cap
            };
        }
        let frac = if somatic {
            0.0
        } else {
            self.size_tolerance_frac
        };
        let tol = f64_to_u32_clamped((frac * u32_to_f64(a.repcn)).floor()).max(1);
        let width = a.ci_hi.saturating_sub(a.ci_lo).div_euclid(tol);
        size_gq_for_width(width, table)
    }

    /// Applies size, diploid-hom dropout, censored, and ambiguity `GQ` caps to a long-read call.
    #[must_use]
    pub(crate) fn apply_caps(
        &self,
        gq: u32,
        (locus, tech): (&LocusSpec, TechMode),
        (spanning, n_censored): (&[SpanningLongObs], usize),
        alleles: &[CalledAllele],
    ) -> (u32, Vec<&'static str>) {
        let cens_cap = self.censored_gq_cap(!spanning.is_empty(), n_censored);
        let (flag_cap, flags) = self.call_cap(locus, spanning, alleles);
        let capped = gq
            .min(self.tolerant_size_gq(alleles, tech, cens_cap))
            .min(hom_dropout_cap(spanning, alleles))
            .min(flag_cap);
        (capped, flags)
    }

    fn one_sided_hom(&self, alleles: &[CalledAllele], span_units: &[u32]) -> bool {
        let Some(c) = alleles.first().map(|a| a.repcn) else {
            return false;
        };
        if alleles.len() < 2 || alleles.iter().any(|a| a.repcn != c) || span_units.is_empty() {
            return false;
        }
        let count = |u: Option<u32>| span_units.iter().filter(|&&x| Some(x) == u).count();
        let (lo, hi) = (count(c.checked_sub(1)), count(c.checked_add(1)));
        usize_to_f64(lo.abs_diff(hi)) >= self.hom_one_sided_share * usize_to_f64(span_units.len())
    }

    fn somatic_imprecise(&self, a: &CalledAllele) -> bool {
        let (Some(sd), Some(s)) = (a.somatic_sd, a.spread) else {
            return false;
        };
        // Standard error of a median: sqrt(pi / 2) * sd / sqrt(n).
        let se = 1.2533 * sd / u32_to_f64(s.support.max(1)).sqrt();
        se >= self.somatic_max_median_se
    }

    fn mixed_period_impure(&self, a: &CalledAllele, motif_lens: &[usize]) -> bool {
        let mut lens = a
            .motif_counts
            .iter()
            .zip(motif_lens)
            .filter(|&(&n, _)| n > 0)
            .map(|(_, &l)| l);
        let mixed = lens.next().is_some_and(|l0| lens.any(|l| l != l0));
        let impure = a.purity.map_or(0.0, |p| (1.0 - p) * u32_to_f64(a.repcn));
        self.mixed_period_impure_units > 0.0 && mixed && impure >= self.mixed_period_impure_units
    }
}

impl Default for LongGqParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

/// Whether a 4-bin `size_gq` table has entries in `0..=99` and is monotonically non-increasing.
fn valid_size_table(t: [u32; 4]) -> bool {
    t.iter().all(|&q| q <= 99) && t.windows(2).all(|w| w[0] >= w[1])
}

fn hom_dropout_gq_iter<'a>(obs: impl Iterator<Item = &'a SpanningLongObs>) -> u32 {
    let (mut n, mut hp1, mut hp2) = (0_usize, 0_usize, 0_usize);
    for o in obs {
        n += 1;
        match o.hp {
            Some(1) => hp1 += 1,
            Some(2) => hp2 += 1,
            _ => {}
        }
    }
    if hp1 >= 2 && hp2 >= 2 {
        return u32::MAX;
    }
    if n <= 1 {
        return 0;
    }
    let phred = 10.0 * usize_to_f64(n - 1) * std::f64::consts::LOG10_2;
    f64_to_u32_clamped(phred.round()).min(99)
}

/// Binomial allele-dropout Phred cap `-10 * log10(0.5^(n - 1))` for a diploid/polyploid
/// spanning call; returns `u32::MAX` (no cap) when both `HP=1` and `HP=2` have `>= 2` reads.
#[must_use]
pub(crate) fn hom_dropout_gq(spanning: &[SpanningLongObs]) -> u32 {
    hom_dropout_gq_iter(spanning.iter())
}

/// Applies [`hom_dropout_gq`] to homozygous diploid/polyploid spanning calls using spanning reads
/// consistent with the called allele; returns `u32::MAX` for haploid, het, or no-spanning calls.
#[must_use]
pub(crate) fn hom_dropout_cap(spanning: &[SpanningLongObs], alleles: &[CalledAllele]) -> u32 {
    let hom = alleles.len() >= 2
        && alleles
            .windows(2)
            .all(|w| super::super::hemizygous::one_allele(&w[0], &w[1]));
    let Some(a) = alleles.first().filter(|_| hom && !spanning.is_empty()) else {
        return u32::MAX;
    };
    let tol = f64_to_u32_clamped((0.05 * u32_to_f64(a.repcn)).floor()).max(2);
    let (lo, hi) = (a.ci_lo.saturating_sub(tol), a.ci_hi.saturating_add(tol));
    let consistent = spanning
        .iter()
        .filter(|o| (lo..=hi).contains(&o.decomp.repcn));
    if consistent.clone().next().is_some() {
        hom_dropout_gq_iter(consistent)
    } else {
        hom_dropout_gq(spanning)
    }
}

/// Genotype quality from a single allele's tolerant 95% CI width using `table`.
pub(crate) const fn size_gq_for_width(width: u32, table: [u32; 4]) -> u32 {
    match width {
        0 => table[0],
        1..=5 => table[1],
        6 => table[2],
        _ => table[3],
    }
}

#[cfg(test)]
#[path = "long_gq_tests.rs"]
mod tests;
