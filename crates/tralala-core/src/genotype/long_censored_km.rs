//! Somatic expansion size from spanning plus censored long reads (#80): Kaplan-Meier.
//!
//! A read spans a molecule only when it reaches past it, so a somatic spread's spanning reads
//! favour its short end. A read's reach into the repeat does not depend on the molecule it
//! reads, which makes this textbook right-censoring: a spanning read is an exact molecule size,
//! a read ending in the repeat a lower bound. Kaplan-Meier undoes the short-molecule bias.

use super::LongCensoredParams;
use crate::genotype::types::CalledAllele;
use crate::num::{f64_to_u32_clamped, u32_to_f64, usize_to_f64};

/// Median and CI of a Kaplan-Meier fit.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct KmMedian {
    /// Median, interpolated between the event times around one half; `None` when the curve
    /// never falls to one half (the longest reads are censored).
    pub median: Option<u32>,
    /// Brookmeyer-Crowley low: the first event time whose survival is within `z` Greenwood SEs
    /// of one half.
    pub lo: Option<u32>,
    /// The first event time whose survival lies `z` SEs below one half; `None`: open.
    pub hi: Option<u32>,
}

/// Kaplan-Meier median of `exact` sizes and right-`censored` lower bounds (ties: events first).
pub(super) fn km_median(exact: &[u32], censored: &[u32], z: f64) -> KmMedian {
    let mut obs: Vec<(u32, bool)> = exact.iter().map(|&t| (t, false)).collect();
    obs.extend(censored.iter().map(|&t| (t, true)));
    obs.sort_unstable();
    let (mut at_risk, mut surv, mut greenwood) = (obs.len(), 1.0_f64, 0.0_f64);
    let mut prev: Option<(u32, f64)> = None;
    let mut out = KmMedian {
        median: None,
        lo: None,
        hi: None,
    };
    let mut pos = 0;
    while let Some(&(time, _)) = obs.get(pos) {
        let tied = obs[pos..].iter().take_while(|o| o.0 == time);
        let (n_tied, events) = tied.fold((0, 0), |(n, e), o| (n + 1, e + usize::from(!o.1)));
        if events > 0 {
            let (risk_f, ev_f) = (usize_to_f64(at_risk), usize_to_f64(events));
            let s_new = surv * (1.0 - ev_f / risk_f);
            if at_risk > events {
                greenwood += ev_f / (risk_f * (risk_f - ev_f));
            }
            let se = s_new * greenwood.sqrt();
            if out.median.is_none() && s_new <= 0.5 {
                out.median = Some(prev.map_or(time, |p0| interpolate(p0, (time, s_new))));
            }
            if out.lo.is_none() && s_new - z * se <= 0.5 {
                out.lo = Some(time);
            }
            if out.hi.is_none() && s_new + z * se < 0.5 {
                out.hi = Some(time);
            }
            (surv, prev) = (s_new, Some((time, s_new)));
        }
        at_risk -= n_tied;
        pos += n_tied;
    }
    out
}

/// Time at which the survival line from `(t0, s0)` to `(t1, s1)` crosses one half.
fn interpolate((t0, s0): (u32, f64), (t1, s1): (u32, f64)) -> u32 {
    let frac = ((s0 - 0.5) / (s0 - s1).max(f64::EPSILON)).clamp(0.0, 1.0);
    f64_to_u32_clamped((u32_to_f64(t0) + frac * u32_to_f64(t1 - t0)).round())
}

/// Resizes the expanded allele `a` from its spanning reads (those of `spanning`, sorted, within
/// its spread) and the `censored` reads' extents when it is somatic and at least
/// [`LongCensoredParams::somatic_km_min_censored_past`] censored reads reach past its spanning
/// median: `REPCN` the Kaplan-Meier median, never lowered, the CI from the estimator.
pub(super) fn somatic_km_size(
    a: &mut CalledAllele,
    (spanning, censored): (&[u32], &[u32]),
    unit_bp: u32,
    p: LongCensoredParams,
) {
    let Some(sp) = a.spread else { return };
    let exact: Vec<u32> = (spanning.iter().copied())
        .filter(|u| (sp.min..=sp.max).contains(u))
        .collect();
    let (Some(&lo), Some(&hi)) = (exact.first(), exact.last()) else {
        return;
    };
    let mid = exact[(exact.len() - 1) >> 1].midpoint(exact[exact.len() >> 1]);
    let past = censored.iter().filter(|&&c| c > mid).count();
    let wide = u32_to_f64(hi - lo) >= p.somatic_km_min_spread_frac * u32_to_f64(mid);
    let somatic = a.somatic_sd.is_some() || wide;
    if p.somatic_km_min_censored_past == 0 || past < p.somatic_km_min_censored_past || !somatic {
        return;
    }
    let km = km_median(&exact, censored, p.somatic_km_ci_z);
    // The curve never reaching one half: the longest reads are censored; the second-longest
    // (one stray read alone does not move it, #78) is what the reads show.
    let mut ends: Vec<u32> = censored.to_vec();
    ends.sort_unstable_by(|x, y| y.cmp(x));
    let Some(median) = km.median.or_else(|| ends.get(1).copied()) else {
        return;
    };
    if median <= a.repcn {
        return;
    }
    a.repcn = median;
    a.ci_lo = km.lo.unwrap_or(median).min(median);
    a.ci_hi = a.ci_hi.max(km.hi.unwrap_or(median)).max(median);
    a.allele_bp = median.saturating_mul(unit_bp);
    // The spanning consensus is shorter than the new size: emit the symbolic allele. Only a
    // defined median is an estimate; the censored-read fallback stays a `LOWER_BOUND_SIZE`.
    a.alt_seq = None;
    a.km_sized = km.median.is_some();
    // How the added units split between several motifs is unknown: `MC` empty, as for a
    // censored-only allele (a stale split would undo the size in `catalog_mc`).
    if let [only] = a.motif_counts.as_mut_slice() {
        *only = median;
    } else {
        a.motif_counts.clear();
    }
    a.somatic_sd = a.somatic_sd.or_else(|| Some(sample_sd(&exact)));
}

/// Sample standard deviation of `units` (`0` below two).
fn sample_sd(units: &[u32]) -> f64 {
    let n = usize_to_f64(units.len());
    let mean = units.iter().map(|&u| u32_to_f64(u)).sum::<f64>() / n.max(1.0);
    let ss: f64 = units.iter().map(|&u| (u32_to_f64(u) - mean).powi(2)).sum();
    (ss / (n - 1.0).max(1.0)).sqrt()
}

#[cfg(test)]
mod tests {
    use super::{LongCensoredParams, km_median, somatic_km_size};
    use crate::genotype::types::{CalledAllele, UnitSpread};

    /// A somatic allele called 600 units with `motif_counts`, resized from its reads.
    fn resized(motif_counts: Vec<u32>) -> CalledAllele {
        let span: Vec<u32> = (0..8).map(|i| 500 + 25 * i).collect();
        let mut a = CalledAllele {
            repcn: 600,
            ci_lo: 580,
            ci_hi: 620,
            allele_bp: 1_800,
            motif_counts,
            branch_id: "default".to_owned(),
            alt_seq: Some(b"CAG".repeat(600)),
            class_resolved: true,
            purity: Some(1.0),
            somatic_sd: Some(60.0),
            cpg_meth: None,
            spread: UnitSpread::from_sorted(&span),
            km_sized: false,
        };
        let cens = [620, 700, 710, 720, 730, 740, 750, 760, 770, 780];
        somatic_km_size(&mut a, (&span, &cens), 3, LongCensoredParams::DEFAULT);
        a
    }

    /// The resize moves a one-motif `MC` with `REPCN`; a multi-motif one no longer sums to it
    /// and how the added units split is unknown, so it is dropped (HTT 853 with `MC` `787_7`).
    #[test]
    fn resized_allele_keeps_no_stale_motif_split() {
        let one = resized(vec![600]);
        assert!(one.repcn > 600, "{one:?}");
        assert_eq!(one.motif_counts, vec![one.repcn]);
        let two = resized(vec![593, 7]);
        assert_eq!((two.repcn, two.motif_counts), (one.repcn, Vec::new()));
    }

    /// No censoring: the median of 1..=4 interpolates to 2 (S 0.75 at 1, 0.5 at 2).
    #[test]
    fn uncensored_median_is_the_sample_median() {
        assert_eq!(km_median(&[1, 2, 3, 4], &[], 1.96).median, Some(2));
    }

    /// Censored reads beyond every event leave no median; censored mass lifts it.
    #[test]
    fn censoring_lifts_the_median() {
        assert_eq!(km_median(&[10], &[20, 30], 1.96).median, None);
        let m = km_median(&[10, 40, 50], &[20, 30, 35], 1.96).median;
        assert!(m.is_some_and(|m| m > 30), "{m:?}");
    }
}
