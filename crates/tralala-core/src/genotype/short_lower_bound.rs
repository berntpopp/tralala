//! `WS-3T` lower-bound alleles at an unfitted motif `GC` ([`crate::genotype::gc_dropout`]).

use super::{AllocatedIrrEvidence, ModelTables, PosteriorSummary, solve_two_stage_posterior};
use crate::catalog::LocusSpec;
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::fragment::ClassifiedFragments;
use crate::genotype::ln_product::LnProduct;
use crate::genotype::short_grid::ActiveBranch;
use crate::genotype::types::LocusCall;
use crate::num::{f64_to_u32_clamped, u64_to_f64, usize_to_f64};

/// `(scale, first anchored-IRR fragment)` of a tuple's in-repeat rates: `1` unless the locus
/// profiles its in-repeat efficiency.
pub(super) fn tuple_irr_scale(indices: &[usize], tbl: &ModelTables) -> (f64, usize) {
    let Some(d) = tbl.dropout.filter(|d| d.active) else {
        return (1.0, usize::MAX);
    };
    let expected: f64 = indices
        .iter()
        .map(|&g_i| {
            let pt = &tbl.points[g_i];
            pt.irr_lambda + pt.motif_mu_irr.iter().sum::<f64>()
        })
        .sum();
    (d.scale(expected), d.first_airr)
}

/// Adds the per-fragment log-likelihood terms onto `ln_prob`. Splitting at `first_airr` drops
/// the per-fragment branch and replaces `1.0_f64.mul_add` (software `fma` on baseline `x86_64`)
/// with plain `+` (bit-exact for finite rates).
pub(super) fn add_frag_log_prob(
    ln_prob: f64,
    indices: &[usize],
    tbl: &ModelTables,
    (s, first_airr): (f64, usize),
) -> f64 {
    let frd = tbl.frd_rates.as_slice();
    let n = frd.len();
    let split = first_airr.min(n);
    let mut acc = LnProduct::from_ln(ln_prob);
    if let &[g0, g1] = indices
        && let (Some(r0), Some(r1)) = (
            tbl.points[g0].frag_rates.get(..n),
            tbl.points[g1].frag_rates.get(..n),
        )
    {
        for ((&bg, &a), &b) in frd[..split].iter().zip(&r0[..split]).zip(&r1[..split]) {
            acc.push((bg + a) + b);
        }
        for ((&bg, &a), &b) in frd[split..].iter().zip(&r0[split..]).zip(&r1[split..]) {
            acc.push(s.mul_add(b, s.mul_add(a, bg)));
        }
        return acc.ln();
    }
    for (f_i, &bg) in frd.iter().enumerate() {
        let mut sum_rate = bg;
        if f_i < split {
            for &g_i in indices {
                sum_rate += tbl.points[g_i].frag_rates[f_i];
            }
        } else {
            for &g_i in indices {
                sum_rate = s.mul_add(tbl.points[g_i].frag_rates[f_i], sum_rate);
            }
        }
        acc.push(sum_rate);
    }
    acc.ln()
}

/// Solves the locus (plain, then depth-tempered when applicable), without running the GC-profiled
/// open-allele check.
pub(super) fn solve_tempered_posterior(
    (ploidy, locus): (usize, &LocusSpec),
    (branches, frags): (&[ActiveBranch], &ClassifiedFragments),
    profile: &SampleProfile,
    ctx: (&AllocatedIrrEvidence, u64, u64),
) -> (ModelTables, PosteriorSummary, Option<SampleProfile>) {
    let solve = |prof: &SampleProfile| {
        solve_two_stage_posterior((ploidy, locus), branches, frags, prof, ctx)
    };
    let (mut tbl, mut post) = solve(profile);
    let mut used = None;
    if let Some(t_prof) = depth_tempered(&tbl, &post.map_indices, profile) {
        let (t_tbl, t_post) = solve(&t_prof);
        // The temper only saturates `GQ`: a re-solve that moves the call inside the reads is
        // a flip, and the first solve stays.
        if depth_tempered(&t_tbl, &t_post.map_indices, profile).is_some() {
            (tbl, post, used) = (t_tbl, t_post, Some(t_prof));
        }
    }
    (tbl, post, used)
}

/// Solves the locus. At an unfitted motif `GC` with a called allele longer than the reads, it
/// re-solves with the in-repeat efficiency profiled (missing in-repeat reads uninformative);
/// when nothing bounds the called alleles from above ([`bound_missing`]), the plain call's
/// alleles longer than the reads are lower bounds: it returns the read length.
pub(super) fn solve_short_posterior(
    (ploidy, locus): (usize, &LocusSpec),
    (branches, frags): (&[ActiveBranch], &ClassifiedFragments),
    profile: &SampleProfile,
    ctx: (&AllocatedIrrEvidence, u64, u64),
) -> (ModelTables, PosteriorSummary, Option<u32>) {
    let (tbl, post, used) =
        solve_tempered_posterior((ploidy, locus), (branches, frags), profile, ctx);
    let active = used.as_ref().unwrap_or(profile);
    let Some(read_bp) = open_allele_bp(&tbl, &post.map_indices, active) else {
        return (tbl, post, None);
    };
    let mut profiled = active.clone();
    profiled.gc_profile_irr = true;
    let (p_tbl, p_post) =
        solve_two_stage_posterior((ploidy, locus), branches, frags, &profiled, ctx);
    let fit = (&p_tbl, p_post.map_indices.as_slice());
    let missing = bound_missing(fit, frags, (active, read_bp));
    // The plain call stays: the profiled sizes overshoot at low depth (WGS 30x OPDM 66 -> 116).
    (tbl, post, missing.then_some(read_bp))
}

/// The `depth_temper` re-solve profile when a called allele is past what the reads enclose
/// and the locus has more reads than `n0` (else the power is `1`: nothing to re-solve).
fn depth_tempered(
    tbl: &ModelTables,
    map: &[usize],
    profile: &SampleProfile,
) -> Option<SampleProfile> {
    let p = &profile.short_model;
    let open = (map.iter().filter_map(|&i| tbl.points.get(i)))
        .any(|pt| (p.depth_temper).applies(pt.len_bp, profile.mean_read_len, p.min_anchor_bp));
    let capped = (p.depth_temper).class_weight(tbl.temper_reads()) < 1.0;
    (open && capped).then(|| {
        let mut t = profile.clone();
        t.depth_tempered = Some(p.depth_temper);
        t
    })
}

/// A solved fit: its tables and called grid points.
type Fit<'a> = (&'a ModelTables, &'a [usize]);

/// Spanning-pair evidence of a called allele longer than the reads.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Span {
    /// Past the insert: no pair can span it.
    Unreachable,
    /// Fewer than `min_pure_pairs` spanning pairs expected: they show nothing.
    Underpowered,
    /// Expected, but none or fewer than `min_span_ratio` per expected one support it.
    Depleted,
    /// Spanning pairs support it: it is sized, not a lower bound.
    Supported,
}

/// Whether the profiled fit's alleles longer than the reads are evidence-starved (supported only
/// by `IRR`/flanking reads). Spanning pairs that support every one bound them; otherwise, with
/// enough pure pairs predicted to test (kept or missing), any allele not spanning-supported is
/// flagged, and with too few to tell, an unreachable or depleted one.
fn bound_missing(
    fit: Fit<'_>,
    frags: &ClassifiedFragments,
    (profile, read_bp): (&SampleProfile, u32),
) -> bool {
    let Some(d) = fit.0.dropout else {
        return false;
    };
    let rates: Vec<(f64, f64)> = (fit.1.iter().filter_map(|&i| fit.0.points.get(i)))
        .map(|pt| (pt.irr_lambda, pt.motif_mu_irr.iter().sum()))
        .collect();
    let spans = long_allele_spans(fit, frags, (profile, read_bp));
    if d.pure_pairs_powered(&rates, &profile.short_model.gc_dropout) {
        spans.iter().any(|&s| s != Span::Supported)
    } else {
        (spans.iter()).any(|&s| matches!(s, Span::Unreachable | Span::Depleted))
    }
}

/// [`Span`] of each called allele longer than the reads. Support is per expected spanning pair,
/// against a called read-length allele's when that one is powered too (`GC` dropout capture
/// C9/FMR1 0.08-0.11 of it; 1000x WGS 0.37; 30x WGS >= 1.4), else against one per expected.
fn long_allele_spans(
    (tbl, map): Fit<'_>,
    frags: &ClassifiedFragments,
    (profile, read_bp): (&SampleProfile, u32),
) -> Vec<Span> {
    let p = &profile.short_model;
    let gp = &p.gc_dropout;
    let reach = profile
        .f99_insert
        .saturating_sub(2 * p.min_anchor_bp as u64);
    let pts = || (map.iter()).filter_map(|&i| tbl.points.get(i).map(|pt| (i, pt.len_bp)));
    let powered =
        |len_bp| expected_spanning_pairs(len_bp, profile) >= u64_to_f64(gp.min_pure_pairs);
    let per_expected = |i: usize, len_bp: u32| {
        let support = usize_to_f64(spanning_support(tbl, (map, i), frags));
        support / expected_spanning_pairs(len_bp, profile).max(1e-9)
    };
    let reference = (pts().filter(|&(_, l)| l <= read_bp && powered(l)))
        .map(|(i, l)| per_expected(i, l))
        .reduce(f64::max)
        .unwrap_or(1.0);
    (pts().filter(|p| p.1 > read_bp))
        .map(|(i, len_bp)| {
            let r = per_expected(i, len_bp);
            if u64::from(len_bp) > reach {
                Span::Unreachable
            } else if !powered(len_bp) {
                Span::Underpowered
            } else if r <= 0.0 || r < gp.min_span_ratio * reference {
                Span::Depleted
            } else {
                Span::Supported
            }
        })
        .collect()
}

/// Expected spanning pairs of one allele of `len_bp`: templates whose mates anchor both flanks,
/// less those a mate encloses (filed as enclosing reads, `fragment.rs`).
fn expected_spanning_pairs(len_bp: u32, profile: &SampleProfile) -> f64 {
    let anchors = 2 * profile.short_model.min_anchor_bp;
    let span = profile.expected_spanning_positions(len_bp as usize + anchors);
    let read_bp = f64_to_u32_clamped(profile.mean_read_len) as usize;
    let enclosing = 2 * (read_bp + 1).saturating_sub(len_bp as usize + anchors);
    profile.rho * (span - usize_to_f64(enclosing)).max(0.0)
}

/// Spanning pairs the called allele at `idx` fits better than their background and within
/// `span_tie_ratio` of every other called allele (`gc_dropout`).
fn spanning_support(
    tbl: &ModelTables,
    (map, idx): (&[usize], usize),
    frags: &ClassifiedFragments,
) -> usize {
    let first = frags.enclosing.len();
    let Some(pt) = tbl.points.get(idx) else {
        return 0;
    };
    let tie = tbl.params.gc_dropout.span_tie_ratio;
    let rate = |p: &super::GridPoint, f: usize| p.frag_rates.get(f).copied().unwrap_or(0.0);
    (first..first + frags.spanning_pairs.len())
        .filter(|&f| {
            let r = rate(pt, f);
            r > tbl.frd_rates.get(f).copied().unwrap_or(0.0)
                && (map.iter().filter(|&&j| j != idx))
                    .all(|&j| tbl.points.get(j).is_none_or(|o| r * tie >= rate(o, f)))
        })
        .count()
}

/// The read length when a called allele is longer than the reads (no read encloses it or
/// reaches its far flank; partial reads only bound it from below), else `None`.
fn open_allele_bp(tbl: &ModelTables, map: &[usize], profile: &SampleProfile) -> Option<u32> {
    tbl.dropout?;
    let read_bp = f64_to_u32_clamped(profile.mean_read_len);
    (map.iter().filter_map(|&i| tbl.points.get(i)))
        .any(|pt| pt.len_bp > read_bp)
        .then_some(read_bp)
}

/// Marks alleles longer than `open_bp` as lower bounds (`FILTER=LowerBound`) and caps the `GQ`.
/// Their `ci_lo`/`ci_hi` stay the `95%` `HPD` that set `STR_BAND`/`STR_ZYG`, so `REPCI` shows
/// the deciding interval (ws-39, user decision 2026-11-21); the lower bound is `lower_bound_bp`.
pub(super) fn mark_lower_bound(
    call: &mut LocusCall,
    open_bp: Option<u32>,
    profile: &SampleProfile,
) {
    let Some(bp) = open_bp else {
        return;
    };
    call.lower_bound_bp = Some(bp);
    call.gq = call
        .gq
        .min(profile.short_model.gc_dropout.lower_bound_max_gq);
}

/// The shorter allele's posterior median lies past `ridge_cut` bp: on a supra-fragment ridge the
/// MAP split of the sum is arbitrary (ws-29c: a hom 300/300 `CAG` MAP moved 142 -> 132 units
/// across a 133-unit cut when in-band anchored IRRs became pure pairs, its 95 % HPD 120-403).
pub(super) fn shorter_median_past(
    post: &PosteriorSummary,
    tbl: &ModelTables,
    branches: &[ActiveBranch],
    ridge_cut: f64,
) -> bool {
    let (Some(&g0), Some(marg)) = (post.map_indices.first(), post.order_marginals.first()) else {
        return false;
    };
    let b = &branches[tbl.points[g0].branch_idx];
    let fixed =
        f64::from(b.uncounted_bp.saturating_add(b.counted_fixed_bp)) + f64::from(b.bp_offset);
    let cut_u = (ridge_cut - fixed).max(0.0) / f64::from(b.unit_bp.max(1));
    let total: f64 = marg.values().sum();
    let mut acc = 0.0;
    marg.iter()
        .find(|&(_, &p)| {
            acc += p;
            acc >= 0.5 * total
        })
        .is_some_and(|(&u, _)| f64::from(u.saturating_sub(b.min_counted_units)) > cut_u)
}

#[cfg(test)]
mod tests {
    use super::super::{GridPoint, ModelTables};
    use super::bound_missing;
    use crate::genotype::calibrate::SampleProfile;
    use crate::genotype::fragment::ClassifiedFragments;
    use crate::genotype::gc_dropout::IrrDropout;
    use crate::genotype::params::ShortModelParams;

    fn point(repcn: u32, irr_lambda: f64, pure: f64) -> GridPoint {
        GridPoint {
            repcn,
            len_bp: 3 * repcn,
            branch_idx: 0,
            ln_prior: 0.0,
            big_lambda: 3.0,
            irr_lambda,
            frag_rates: Vec::new(),
            motif_mu_irr: vec![pure],
            segments: None,
            joint: false,
        }
    }

    fn profile() -> Option<SampleProfile> {
        use crate::catalog::parse_trgt_catalog;
        use crate::genotype::types::{GenotypeConfig, LocusRefContext};
        let locus = parse_trgt_catalog("chr1\t2000\t2030\tID=T;MOTIFS=CGG;STRUC=(CGG)n\n")
            .ok()?
            .remove(0);
        let window: Vec<u8> = (0..5_000_usize)
            .map(|i| b"ACGT"[(i * 7 + (i >> 2)) % 4])
            .collect();
        let ref_ctx = LocusRefContext::from_window(&locus, 0, &window).ok()?;
        let cfg = GenotypeConfig::default();
        let mut p = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &cfg);
        (p.mean_read_len, p.f99_insert, p.rho) = (151.0, 920, 0.28);
        Some(p)
    }

    /// WS-6N: FXS 24/500 at 1000x (deep, no dropout) called 24/379. The anchored `IRR`s
    /// predict the pure pairs seen (`Shown`), but no spanning pair can reach the 1242 bp allele:
    /// nothing bounds it from above, so it is a lower bound.
    #[test]
    fn kept_pure_pairs_do_not_bound_an_unspanned_allele() {
        let Some(prof) = profile() else {
            return;
        };
        let tbl = ModelTables {
            points: vec![point(24, 0.0, 0.0), point(414, 154.5, 261.5)],
            frd_rates: Vec::new(),
            pirr_counts: Vec::new(),
            n_local: 0,
            dropout: Some(IrrDropout {
                s_min: 0.01,
                first_airr: 0,
                n_airr: 146.0,
                k_pure: 224,
                active: true,
            }),
            params: ShortModelParams::default(),
            read_len: 151.0,
            temper: None,
        };
        let frags = ClassifiedFragments::default();
        assert!(bound_missing((&tbl, &[0, 1]), &frags, (&prof, 151)));
    }

    /// DM2 mb1 150/168 bp at 30x (exact, `PASS GQ58 -> LowerBound GQ5`): 19 spanning pairs fit
    /// both alleles, 18 bp apart, about equally. Won outright they split 16/3, a span ratio of
    /// 0.1999 against 0.2 (here 17/3, 0.195), as by default; with `span_tie_ratio` 1.25 a pair
    /// supports both. A long allele the pairs fit far worse than the short one stays depleted.
    #[test]
    fn near_alleles_share_their_spanning_pairs() {
        use crate::genotype::fragment::SpanningPairFrag;
        let Some(prof) = profile() else {
            return;
        };
        let tbl = |far: f64, tie: f64| {
            let mut params = ShortModelParams::default();
            params.gc_dropout.span_tie_ratio = tie;
            let mut pts = vec![point(50, 0.0, 0.0), point(56, 1.0, 0.0)];
            pts[0].frag_rates = (0..20).map(|i| if i < 17 { 1.0 } else { 0.9 }).collect();
            pts[1].frag_rates = (0..20)
                .map(|i| if i < 17 { 0.9 * far } else { far })
                .collect();
            ModelTables {
                points: pts,
                frd_rates: vec![1e-3; 20],
                pirr_counts: Vec::new(),
                n_local: 0,
                dropout: Some(IrrDropout {
                    s_min: 0.01,
                    first_airr: 0,
                    n_airr: 1.0,
                    k_pure: 0,
                    active: true,
                }),
                params,
                read_len: 151.0,
                temper: None,
            }
        };
        let pair = SpanningPairFrag {
            obs_ref_span: 400,
            min_repeat_bp: 0,
            mapq: 60,
            far_tail: None,
        };
        let frags = ClassifiedFragments {
            spanning_pairs: vec![pair; 20],
            ..ClassifiedFragments::default()
        };
        let missing = |far, tie| bound_missing((&tbl(far, tie), &[0, 1]), &frags, (&prof, 151));
        assert!(missing(1.0, 1.0));
        assert!(!missing(1.0, 1.25));
        assert!(missing(0.01, 1.25));
    }

    /// Two equal-length het branches/segment-states have identical spanning-pair rates: with
    /// default `span_tie_ratio = 1.0`, every spanning pair must count for both (`>=`, not `>`).
    #[test]
    fn equal_length_het_shares_spanning_support() {
        use crate::genotype::fragment::SpanningPairFrag;
        let Some(prof) = profile() else {
            return;
        };
        let mut pts = vec![point(56, 1.0, 0.0), point(56, 1.0, 0.0)];
        pts[1].branch_idx = 1;
        pts[0].frag_rates = vec![1.0; 20];
        pts[1].frag_rates = vec![1.0; 20];
        let tbl = ModelTables {
            points: pts,
            frd_rates: vec![1e-3; 20],
            pirr_counts: Vec::new(),
            n_local: 0,
            dropout: Some(IrrDropout {
                s_min: 0.01,
                first_airr: 0,
                n_airr: 1.0,
                k_pure: 0,
                active: true,
            }),
            params: ShortModelParams::default(),
            read_len: 151.0,
            temper: None,
        };
        let pair = SpanningPairFrag {
            obs_ref_span: 400,
            min_repeat_bp: 0,
            mapq: 60,
            far_tail: None,
        };
        let frags = ClassifiedFragments {
            spanning_pairs: vec![pair; 20],
            ..ClassifiedFragments::default()
        };
        assert!(!bound_missing((&tbl, &[0, 1]), &frags, (&prof, 151)));
    }
}
