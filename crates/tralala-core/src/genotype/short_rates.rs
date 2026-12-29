//! Per-fragment point rates and the integrated local fragment rate of the short-read model.

use std::collections::BTreeMap;

use crate::genotype::calibrate::SampleProfile;
use crate::genotype::fragment::{
    AnchoredIrrFrag, EnclosingFrag, FlankingPartialFrag, SpanningPairFrag,
};
use crate::genotype::params::ShortModelParams;
use crate::genotype::short_grid::ActiveBranch;
use crate::genotype::types::{AssayMode, PcrMode};
use crate::genotype::weak_anchor::{end_weighted, partial_far_weight, weighted_irr_mass};
use crate::num::{f64_to_u32_clamped, nearest_units, usize_to_f64};

pub(super) fn frd_background_rate(mapq: u8, profile: &SampleProfile) -> f64 {
    let pi_frd = 10.0_f64.powf(-f64::from(mapq) / 10.0).clamp(1e-5, 0.5);
    (2.0 * profile.rho * pi_frd * profile.short_model.mismap_rate_scale).max(1e-12)
}

/// Stutter weight of reading `obs` units from a true `repcn` using precomputed `probs` (`Opus C1`).
pub(super) fn stutter_weight_with(
    obs: u32,
    repcn: u32,
    probs: &[f64; STUTTER_WINDOW],
    p: &ShortModelParams,
) -> f64 {
    let delta = i64::from(obs) - i64::from(repcn);
    if let Some(i) = stutter_index(delta) {
        probs[i]
    } else {
        let past = usize::try_from(delta.unsigned_abs()).unwrap_or(usize::MAX);
        let excess = usize_to_f64(past.saturating_sub(STUTTER_HALF_WIDTH));
        p.stutter_tail_scale * (-p.stutter_tail_decay * excess).exp()
    }
}

/// Stutter weight of reading `obs` units from a true `repcn` (`Opus C1`), with a geometric tail.
pub(super) fn stutter_weight(
    obs: u32,
    repcn: u32,
    min_c: u32,
    pcr: PcrMode,
    p: &ShortModelParams,
) -> f64 {
    stutter_weight_with(obs, repcn, &stutter_probs_7(repcn, min_c, pcr, p), p)
}

/// The best decomposition log-likelihood of a read over the branches that can hold its count:
/// a class below its [`ClassBranch::count_floor`](crate::catalog::types::ClassBranch::count_floor)
/// (`FMR1` `two_AGG`, at least 21 units, fitting a 19-unit read) sets no bar for the others.
/// Branch 0 holds every count; a dynamic motif-switch winner counts as is.
pub(super) fn feasible_fit_norm(
    locus: &crate::catalog::LocusSpec,
    best: &crate::automaton::DecompositionResult,
    decomps: &[Option<(u32, f64)>],
) -> f64 {
    let listed = best.branch_idx < locus.branches.len();
    let holds =
        |b: usize, c: u32| b == 0 || locus.branches.get(b).is_none_or(|cb| c >= cb.count_floor());
    let norm = decomps
        .iter()
        .enumerate()
        .filter_map(|(b, d)| d.filter(|&(c, _)| holds(b, c)).map(|d| d.1))
        .fold(
            if listed {
                f64::NEG_INFINITY
            } else {
                best.ln_likelihood
            },
            f64::max,
        );
    if norm > f64::NEG_INFINITY {
        norm
    } else {
        best.ln_likelihood
    }
}

/// `len_bp`: the grid point's allele length (`branch.len_bp(repcn)`, or a segment vector's).
pub(super) fn enclosing_point_rate(
    f: &EnclosingFrag,
    (repcn, len_bp): (u32, u32),
    probs: &[f64; STUTTER_WINDOW],
    branch: &ActiveBranch,
    (profile, locus_ref_bp): (&SampleProfile, i64),
) -> f64 {
    let p = &profile.short_model;
    let (obs_c, rel_fit) = if let Some(b_idx) = branch.branch_idx {
        let Some((c_b, ln_b)) = f.branch_decomps.get(b_idx).and_then(|x| *x) else {
            return 0.0;
        };
        (c_b, (ln_b - f.fit_norm_ln).clamp(-35.0, 0.0).exp())
    } else if f.best_decomp.branch_id == branch.branch_id {
        (f.best_decomp.repcn, 1.0)
    } else {
        (f.best_decomp.repcn, p.off_branch_fit)
    };

    let obs_c = grid_count(f, obs_c, branch);
    let stutter_at = |o: u32| stutter_weight_with(o, repcn, probs, p);
    // A soft read (`run_soft`) is equally likely at both counts: the mean of their stutter weights.
    let stutter = (f.run_alt.and_then(|d| obs_c.checked_add_signed(d))).map_or_else(
        || stutter_at(obs_c),
        |alt| f64::midpoint(stutter_at(obs_c), stutter_at(alt)),
    );

    let cand_bp = branch.len_bp(obs_c).unwrap_or(obs_c * branch.unit_bp);
    let max_encl_bp = f
        .eff_read_len
        .saturating_sub(2 * f.min_anchor_bp)
        .saturating_add(p.enclosing_len_slack_bp);
    let obs_indicator = if cand_bp <= max_encl_bp {
        1.0
    } else {
        p.over_read_enclosing_weight
    };
    let ins_factor = f.outer_ref_span.map_or(1.0, |span| {
        let l_c = i64::from(len_bp);
        profile.insert_prob(span + l_c - locus_ref_bp).max(1e-7)
    });
    2.0 * profile.rho * rel_fit * stutter * obs_indicator * ins_factor
}

/// An enclosing read's decomposed count `obs_c` in the grid's geometry: the count whose
/// `len_bp` is nearest its repeat span, a half-unit tie keeping `obs_c` ([`nearest_units`]). An interrupted tract (SCA3 `C(CTG)n..TTGCTGCTTTTG..`)
/// decomposes a 102 bp span to 33 units where the geometry puts 34 units at 102 bp; scored in
/// count space such reads voted for 99 bp while partial tails, scored in bp, read 102.
/// Mixed-unit branches are calibrated to their reads, and a long-unit reference branch is
/// shifted onto the reference allele, before this runs (`branch_calib`).
/// ponytail: one tract only (both junctions border the same repeat); a multi-tract span mixes
/// the tracts' lengths and needs segment-aware placement.
pub(super) fn grid_count(f: &EnclosingFrag, obs_c: u32, branch: &ActiveBranch) -> u32 {
    // Only one variable tract between the flanks: HTT's span also carries its (CCG)n.
    let single = branch.edge_units[0] == branch.edge_units[1] && !branch.has_mixed_unit_lengths();
    let Some(proj) = branch.len_bp(obs_c).filter(|_| single) else {
        return obs_c;
    };
    let unit = i64::from(branch.unit_bp.max(1));
    let span = i64::try_from(f.repeat_seq.len()).unwrap_or(i64::MAX);
    let shift = nearest_units(span - i64::from(proj), unit);
    u32::try_from(i64::from(obs_c) + shift).unwrap_or(obs_c)
}

/// `far`: a [`spanning_far_weight`] factor, which replaces the unit bound's.
pub(super) fn spanning_point_rate(
    f: &SpanningPairFrag,
    (len_bp, unit_bp, far): (u32, u32, Option<f64>),
    profile: &SampleProfile,
    locus_ref_bp: i64,
) -> f64 {
    let implied_x = f.obs_ref_span + i64::from(len_bp) - locus_ref_bp;
    // min_repeat_bp counts whole units seen in one read: a lower bound up to read-end errors
    // that mimic the repeat (OPDM1 +1 unit), so a few missing units cost a step factor, then the floor.
    let floor =
        far.unwrap_or_else(|| spanning_unit_floor(f, len_bp, unit_bp, &profile.short_model));
    floor * profile.rho * profile.insert_prob(implied_x)
}

/// Factor of an allele `len_bp` below a spanning pair's whole-unit bound: a few missing units
/// cost a step factor, then the floor.
pub(super) fn spanning_unit_floor(
    f: &SpanningPairFrag,
    len_bp: u32,
    unit_bp: u32,
    p: &ShortModelParams,
) -> f64 {
    let short_units = f
        .min_repeat_bp
        .saturating_sub(len_bp)
        .div_ceil(unit_bp.max(1));
    if short_units == 0 {
        1.0
    } else if short_units <= p.spanning_step_units {
        p.spanning_step_factor
    } else {
        p.short_floor_eps
    }
}

/// Far-flank factor of a spanning pair at an allele of `len_bp`, replacing its unit bound: a
/// repeat-side tail that reads into the far flank (peak ratio `M >= spanning_far_min_llr`)
/// places the repeat end like an enclosing read. An allele then weighs `exp(far[b] - M)`, its
/// `b` overhanging bases' ratio against the peak (`0` for an allele holding the whole tail),
/// floored at `short_floor_eps` so one stutter read never vetoes harder than the unit bound
/// (TCF4 v3 `(GAG)n|(CAG)39`: 25/41 called; only the unit bound saw it). Peaks: TCF4 +14.6 and
/// +22.1, AFF3 `CAG|(CCG)38` +5.7; a harsh-error TCF4 read one unit off +4.9 stays below 5.0.
/// One read-end base reading the flank alone scores 5-5.7: 5.0 is only just above that range.
/// Weighed on the branches a partial's tail is (`tail_weighed`): FXS `(CGG)n(AGG)n` 24/44, a
/// one-segment 136 bp tail (132 + 4 flank bases) unit-bound gave 44 the step factor, 46 1.0.
/// `None`: no qualifying tail, the unit bound applies.
pub(super) fn spanning_far_weight(
    f: &SpanningPairFrag,
    len_bp: u32,
    branch: &ActiveBranch,
    p: &ShortModelParams,
) -> Option<f64> {
    let (tail, peak) = f
        .far_tail
        .as_ref()
        .filter(|t| t.1 >= p.spanning_far_min_llr && tail_weighed(&t.0, branch))?;
    let x = match tail.overhang_bp.checked_sub(len_bp) {
        None | Some(0) => 0.0,
        Some(b) => tail
            .far_llrs
            .get(b as usize)
            .copied()
            .unwrap_or(f64::NEG_INFINITY),
    };
    Some((x - peak).exp().max(p.short_floor_eps))
}

/// Factor of a partial on another class than its own.
pub(super) fn partial_branch_factor(
    f: &FlankingPartialFrag,
    branch: &ActiveBranch,
    p: &ShortModelParams,
) -> f64 {
    let shows = branch.branch_idx.is_none() || f.crosses_literal;
    let mismatch = if f.branch_id != branch.branch_id && shows {
        p.branch_mismatch_penalty
    } else {
        1.0
    };
    let class_fit = branch.branch_idx.and_then(|i| f.class_fit.get(i));
    // A literal mismatch and a class vote are the same evidence: the stronger counts once.
    mismatch.min(class_fit.copied().unwrap_or(1.0))
}

pub(super) fn flanking_partial_point_rate_with(
    f: &FlankingPartialFrag,
    (repcn, len_bp): (u32, u32),
    probs: &[f64; STUTTER_WINDOW],
    branch: &ActiveBranch,
    profile: &SampleProfile,
) -> f64 {
    let p = &profile.short_model;
    let branch_pen = partial_branch_factor(f, branch, p);
    // A tail that crosses every variable segment shows the count itself, not a lower bound.
    if f.closes_count && f.branch_id == branch.branch_id {
        return 2.0 * profile.rho * stutter_weight_with(f.min_units, repcn, probs, p);
    }
    // A tail ending a few bases into the far flank shows the repeat end (weighed like WS-2B).
    // ponytail: only when the tail sees one repeat up to the far flank (see `tail_weighed`); a
    // multi-segment length projection (CCD polyQ|polyA) is not the tail's.
    if !f.far_llrs.is_empty() && tail_weighed(f, branch) {
        let tail = (f.overhang_bp as usize, len_bp as usize);
        let floor = (p.read_guard).partial_floor(p.short_floor_eps, f.min_units, repcn);
        let w = partial_far_weight(&f.far_llrs, tail, floor);
        return 2.0 * profile.rho * branch_pen * w;
    }
    2.0 * profile.rho * branch_pen * partial_total_bound(f, (repcn, len_bp), branch, p)
}

pub(super) fn flanking_partial_point_rate(
    f: &FlankingPartialFrag,
    (repcn, len_bp): (u32, u32),
    branch: &ActiveBranch,
    profile: &SampleProfile,
) -> f64 {
    let probs = stutter_probs_7(
        repcn,
        branch.min_counted_units,
        profile.pcr,
        &profile.short_model,
    );
    flanking_partial_point_rate_with(f, (repcn, len_bp), &probs, branch, profile)
}

/// The 1-D lower bound a partial's run puts on the total (1, step, floor). A per-segment state
/// bounds its open tract instead and divides this out (`partial_state_factor`). 1 where the
/// rate scores the count or the far flank instead.
pub(super) fn partial_total_bound(
    f: &FlankingPartialFrag,
    (repcn, len_bp): (u32, u32),
    branch: &ActiveBranch,
    p: &ShortModelParams,
) -> f64 {
    let counted = f.closes_count && f.branch_id == branch.branch_id;
    if counted || (!f.far_llrs.is_empty() && tail_weighed(f, branch)) {
        return 1.0;
    }
    // Mixed unit lengths (DM2 CAGG/CA): a unit count is not a length, so bound in bp.
    let (have, need, step) = if branch.has_mixed_unit_lengths() {
        (len_bp, f.overhang_bp, branch.unit_bp.max(1))
    } else {
        (repcn, f.min_units, 1)
    };
    if have >= need {
        1.0
    } else if have + step >= need {
        p.partial_step_factor
    } else {
        (p.read_guard).partial_floor(p.short_floor_eps, f.min_units, repcn)
    }
}

/// Whether partial tails are weighed at the far flank on `branch`: both junctions border the
/// same repeat of the branch's motif family (WS-2D) and its units have one length. "Same" is up
/// to rotation and strand: a TRGT `(CAG)n(CTG)n` lists one tract's two strands (DM1), whose
/// unit-bound tails read flank bases as extra units; `(CAR)nGAG(GCD)n` stays unweighed.
fn far_tails_weighed(branch: &ActiveBranch) -> bool {
    *branch.far_weighed.get_or_init(|| {
        let [edge, far] = &branch.edge_units;
        edge.iter().all(|u| end_weighted(far, u))
            && far.iter().all(|u| end_weighted(edge, u))
            && !branch.has_mixed_unit_lengths()
            && branch
                .canonical_motifs
                .iter()
                .any(|cm| end_weighted(edge, cm))
    })
}

/// Whether `f`'s tail is weighed at the far flank: on a weighed branch, or a tail decomposed to a
/// single segment of a branch whose length is all counted repeat (no literal or uncounted bp).
/// The far-flank ratio scores the tail end against the read's own phase consensus, which one
/// tract holds up to its end; a second segment the tract does not use (FXS `(CGG)n(AGG)n`, FRDA
/// `(GAA)n(GAAGGA)n` on a pure tract) must not make the tail a unit bound that reads flank bases
/// as extra units (FXS 24/44 called 24/45, FRDA 19/33 as 19/37). A tail with units of two
/// segments stays a bound (`SCA8` `CTA` then `CTG`).
/// Packs too, deliberately: the test is on the tail's bases and the branch geometry, not the
/// catalog source. A segment of several units (pack chain, TRGT IUPAC `(GCN)n`) is still one
/// tract when the units share a length (`len_bp` is then the tail's bp); interleaved lengths
/// within one segment (pack `TTTTA`/`TA`/`TTA`) fail `single_unit_geometry`, as on TRGT.
pub(super) fn tail_weighed(f: &FlankingPartialFrag, branch: &ActiveBranch) -> bool {
    far_tails_weighed(branch)
        || (f.branch_id == branch.branch_id
            && one_tract_geometry(branch)
            && f.segments.iter().filter(|&&n| n > 0).count() == 1)
}

/// A catalog branch whose length is all counted repeat of one unit length (`tail_weighed`): a
/// read of one tract's units then reads that tract up to either flank.
fn one_tract_geometry(branch: &ActiveBranch) -> bool {
    // `spacer_lost` clears a literal the reference holds between two tracts: still two tracts
    // (HTT `CAG` then `CCG`: a `CAG` mate's far end read as flank, GQ 29 -> 3).
    branch.branch_idx.is_some()
        && branch.branch_id != "spacer_lost"
        && branch.uncounted_bp == 0
        && branch.counted_fixed_bp == 0
        && single_unit_geometry(branch)
}

/// `len_bp` is a faithful bp length of a one-unit tract: always on uniform unit lengths (any
/// intercept there is the reference's part unit, PRNP `+3`, still real bp); on mixed ones only
/// when the read calibration (`branch_calib`) fit one unit's own length with no intercept (FRDA
/// pure `GAA` under `(GAA)n(GAAGGA)n`), not an interleaved tract's slope and intercept (FAME8
/// `TTTTA`/`TA`/`TTA`: 5 bp, -3) or the uncalibrated mean unit, which a tail's bp cannot test.
fn single_unit_geometry(branch: &ActiveBranch) -> bool {
    !branch.has_mixed_unit_lengths()
        || (branch.bp_offset == 0
            && branch
                .unit_seqs
                .iter()
                .any(|u| u.len() == branch.unit_bp as usize))
}

/// Whether some weighed partial (`tail_weighed`) reads into the far flank at an allele of `len_bp`
/// (its far-flank ratio there exceeds `min_llr`): the reads then bound that allele from above.
pub(super) fn far_flank_bounds_above(
    partials: &[FlankingPartialFrag],
    branch: &ActiveBranch,
    (len_bp, min_llr): (u32, f64),
) -> bool {
    partials.iter().any(|f| {
        let b = f.overhang_bp.saturating_sub(len_bp) as usize;
        b > 0 && f.far_llrs.get(b).is_some_and(|&x| x > min_llr) && tail_weighed(f, branch)
    })
}

/// `(len_bp, probs)`: the grid point's length and hoisted stutter probabilities. `cache` memoizes
/// `mass_at(len)` across all grid points of this `(branch, f)` pair (avoiding 6–7x recomputation).
pub(super) fn anchored_irr_point_rate_cached(
    f: &AnchoredIrrFrag,
    (len_bp, base_probs): (u32, &[f64; STUTTER_WINDOW]),
    branch: &ActiveBranch,
    profile: &SampleProfile,
    cache: &mut BTreeMap<u32, f64>,
) -> f64 {
    let p = &profile.short_model;
    let labelled = branch.matches_motif(&f.canonical_motif);
    // A unit-k-mer mate carries the locus's first motif whatever its units: a branch whose units
    // cover its bases best is its source (`RCPS_EIF4A3` `B`/`A` mates labelled `C`, ws-13c).
    let covered = !labelled && f.kmer_branches.contains(&branch.branch_id);
    if !labelled && !covered {
        return p.motif_mismatch_rate;
    }
    // Weak anchors per junction: multi-segment loci need segment-aware placement. A covered
    // mate is of this branch's units, so either end may be flank.
    let one_tract = p.irr_robust.one_tract_ends && one_tract_geometry(branch);
    let weighed = |left: bool| {
        one_tract
            || covered
            || end_weighted(&branch.edge_units[usize::from(!left)], &f.canonical_motif)
    };
    let (near_w, far_w) = (weighed(f.anchored_left), weighed(!f.anchored_left));
    let pad = p.min_anchor_bp.saturating_sub(1);
    // A unit outlier share bounds what one mate's end says about adjacent alleles (WS-6F).
    let probs = p.irr_robust.mix(*base_probs);
    let unit = i64::from(branch.unit_bp.max(1));
    let mut mass = 0.0;
    for (d, w) in (-3_i64..=3).zip(probs) {
        if w <= 0.0 {
            continue;
        }
        let Ok(len) = u32::try_from(i64::from(len_bp) + d * unit) else {
            continue;
        };
        let m = *cache.entry(len).or_insert_with(|| {
            if near_w || far_w {
                weighted_irr_mass(f, len as usize, (near_w, far_w, pad), profile)
            } else {
                purity_window_irr_mass(f, len, pad, profile)
            }
        });
        mass += w * m;
    }
    let kept = profile.gc_ratio * anchored_irr_efficiency(len_bp, profile);
    2.0 * profile.rho * profile.dup_scale * kept * mass
}

#[cfg(test)]
pub(super) fn anchored_irr_point_rate(
    f: &AnchoredIrrFrag,
    (repcn, len_bp): (u32, u32),
    branch: &ActiveBranch,
    profile: &SampleProfile,
) -> f64 {
    let probs = stutter_probs_7(
        repcn,
        branch.min_counted_units,
        profile.pcr,
        &profile.short_model,
    );
    anchored_irr_point_rate_cached(f, (len_bp, &probs), branch, profile, &mut BTreeMap::new())
}

/// Pre-WS-2B placement: insert mass from `anchor + purity × length` to the allele end plus
/// `pad` bp of slack, flat within the slack.
fn purity_window_irr_mass(
    f: &AnchoredIrrFrag,
    len_bp: u32,
    pad: usize,
    profile: &SampleProfile,
) -> f64 {
    let lo = (f.anchor_dist_bp.saturating_add(f.irr_repeat_bp)) as usize;
    let reach = f.anchor_dist_bp.saturating_add(len_bp) as usize + pad;
    // Within the slack the read only fits via repeat-like flank bases, whatever the length.
    let hi = reach.max(if reach >= lo { lo + pad } else { 0 });
    profile.insert_mass_range(lo, hi)
}

#[cfg(test)]
pub(super) fn integrated_local_rate(len_bp: u32, unit_bp: u32, profile: &SampleProfile) -> f64 {
    integrated_local_rate_for((len_bp, len_bp), unit_bp, profile)
}

/// Integrated local fragment rate separating total allele span `len_bp` (enclosing, spanning and
/// flanking partials) from in-repeat span `repeat_bp` (`anchored_irr_positions` and `pooled_band`).
pub(super) fn integrated_local_rate_for(
    (len_bp, repeat_bp): (u32, u32),
    unit_bp: u32,
    profile: &SampleProfile,
) -> f64 {
    let p = &profile.short_model;
    let anchor = p.min_anchor_bp;
    let r_bp = f64_to_u32_clamped(profile.mean_read_len).max(p.min_model_read_len_bp) as usize;
    let l_u = len_bp as usize;
    let u_bp = (unit_bp as usize).max(1);
    let min_span = l_u + 2 * anchor;
    // A read reaching < `anchor` into the far flank is still partial, up to read - anchor.
    let max_part = (l_u + anchor - 1).min(r_bp.saturating_sub(anchor));

    if !profile.is_paired_end {
        let single_encl = r_bp.saturating_sub(min_span - 1);
        let part_pos = (max_part + 1).saturating_sub(u_bp);
        return profile.rho * 2.0 * usize_to_f64(single_encl + 2 * part_pos);
    }

    let cross_both = profile.expected_spanning_positions(min_span);
    let lambda_part = if max_part >= u_bp {
        let lo = profile.expected_spanning_positions(u_bp + anchor);
        let hi = profile.expected_spanning_positions(max_part + anchor + 1);
        2.0 * (lo - hi).max(0.0)
    } else {
        0.0
    };
    let rep_cross = if repeat_bp == len_bp {
        cross_both
    } else {
        profile.expected_spanning_positions(repeat_bp as usize + 2 * anchor)
    };
    let airr = anchored_irr_positions((repeat_bp, rep_cross), profile);
    profile.rho * (cross_both + lambda_part + airr - pooled_band(repeat_bp, profile)).max(0.0)
}

/// The pooled flank band's fragments at the anchored-`IRR` rate: pure pairs, not local (ws-42e).
fn pooled_band(len_bp: u32, profile: &SampleProfile) -> f64 {
    airr_gc(len_bp, profile) * profile.dup_scale * profile.pooled_band_positions(len_bp)
}

/// The anchored-`IRR` positions' `GC` factor: `gc_ratio` thinned by [`anchored_irr_efficiency`],
/// floored at `airr_min_gc_ratio` (#21.2: below it a longer hidden allele would be cheaper).
fn airr_gc(len_bp: u32, profile: &SampleProfile) -> f64 {
    let kept = profile.gc_ratio * anchored_irr_efficiency(len_bp, profile);
    kept.max(profile.short_model.airr_min_gc_ratio)
}

/// Kept share of a `len_bp` allele's anchored-`IRR` fragments under the sample's measured
/// `GC` curve (`gc_dropout.anchored_tract_efficiency`, fmr1ld): the efficiency at their `GC`, the
/// near flank's plus the repeat share of a mean anchored fragment, `(insert + read - anchor) / 2`
/// repeat bases of a mean insert, at most the allele. `1` off, off `WGS`, without a sample
/// estimate, or without the tract or flank `GC`.
pub(super) fn anchored_irr_efficiency(len_bp: u32, profile: &SampleProfile) -> f64 {
    let p = &profile.short_model.gc_dropout;
    let measured = p.anchored_tract_efficiency
        && profile.assay == AssayMode::Wgs
        && p.sample_survival.is_some();
    let (Some(tract), Some(flank), true) = (profile.tract_gc, profile.airr_flank_gc, measured)
    else {
        return 1.0;
    };
    let ins = profile.insert_mean.max(1.0);
    let anchor = usize_to_f64(profile.short_model.min_anchor_bp);
    let repeat = (0.5 * (ins + profile.mean_read_len - anchor)).min(f64::from(len_bp));
    let share = (repeat / ins).clamp(0.0, 1.0);
    p.tract_efficiency_at(share.mul_add(tract - flank, flank))
}

/// Anchored-`IRR` positions (per `rho`) of an allele whose spanning positions are `cross_both`:
/// the in-repeat share of [`integrated_local_rate_for`].
fn anchored_irr_positions((len_bp, cross_both): (u32, f64), profile: &SampleProfile) -> f64 {
    let p = &profile.short_model;
    let r_bp = f64_to_u32_clamped(profile.mean_read_len).max(p.min_model_read_len_bp) as usize;
    // The inner mate has no anchor once it reaches past read - anchor into the repeat: IRR
    // depths start where partial depths end, so the rate is continuous at the read length.
    let all_x = profile.expected_spanning_positions(r_bp + 1);
    // Clamped: each bp of allele turns ~1 spanning into ~2 IRR positions; gc < 0.5 would
    // make a longer hidden allele cheaper (#21.2).
    let lambda_airr = 2.0 * airr_gc(len_bp, profile) * (all_x - cross_both).max(0.0);
    lambda_airr * profile.dup_scale
}

/// Expected anchored-`IRR` fragments of one allele of `len_bp`, as the likelihood rates them
/// ([`integrated_local_rate_for`]); pass the thinned profile of a thinned locus.
pub(super) fn expected_anchored_irrs(len_bp: u32, profile: &SampleProfile) -> f64 {
    let min_span = len_bp as usize + 2 * profile.short_model.min_anchor_bp;
    let airr = anchored_irr_positions(
        (len_bp, profile.expected_spanning_positions(min_span)),
        profile,
    );
    profile.rho * (airr - pooled_band(len_bp, profile)).max(0.0)
}

/// Half-width in units of [`stutter_probs_7`]'s explicit stutter window (`3`: `-3..=3`, the
/// HipSTR/GangSTR-style geometric step model of `Opus C1`); slips past it are the
/// `stutter_tail_*` tail. Also bounds `markdup_copy_max_stutter_units` (ws-32).
pub(crate) const STUTTER_HALF_WIDTH: usize = 3;

/// Weights in [`stutter_probs_7`]'s window, `-STUTTER_HALF_WIDTH..=STUTTER_HALF_WIDTH`.
pub(crate) const STUTTER_WINDOW: usize = 2 * STUTTER_HALF_WIDTH + 1;

/// Index of a stutter `delta` (units) in [`stutter_probs_7`]'s weights, `None` outside it.
pub(crate) fn stutter_index(delta: i64) -> Option<usize> {
    let half = i64::try_from(STUTTER_HALF_WIDTH).ok()?;
    let i = usize::try_from(delta.checked_add(half)?).ok()?;
    (i < STUTTER_WINDOW).then_some(i)
}

/// Computes normalized stutter probabilities for `delta` over [`STUTTER_WINDOW`] at repeat count
/// `c` (`Opus C1`), indexed by [`stutter_index`].
#[must_use]
pub(crate) fn stutter_probs_7(
    repcn: u32,
    min_c: u32,
    pcr: PcrMode,
    p: &ShortModelParams,
) -> [f64; STUTTER_WINDOW] {
    let (theta_unit, (contract_w, expand_w)) = match pcr {
        PcrMode::PcrFree => {
            let share = p.stutter_expansion_share_pcr_free;
            (p.stutter_theta_pcr_free, (1.0 - share, share))
        }
        PcrMode::Pcr | PcrMode::Auto => (
            p.stutter_theta_pcr,
            (p.stutter_contraction_weight, p.stutter_expansion_weight),
        ),
    };
    let units_i = i32::try_from(repcn.saturating_sub(min_c).min(500)).unwrap_or(500);
    let p_slip =
        (1.0 - (1.0_f64 - theta_unit).powi(units_i)).clamp(p.stutter_min_slip, p.stutter_max_slip);
    let mut raw = [0.0_f64; STUTTER_WINDOW];
    let half = i32::try_from(STUTTER_HALF_WIDTH).unwrap_or(0);

    for (idx, delta) in (-half..=half).enumerate() {
        let target = i64::from(repcn) + i64::from(delta);
        if target < i64::from(min_c) {
            continue;
        }
        raw[idx] = if delta == 0 {
            1.0 - p_slip
        } else {
            let dir_w = if delta < 0 { contract_w } else { expand_w };
            let step = delta.unsigned_abs();
            // Geometric step size rho*(1-rho)^(k-1) (HipSTR/GangSTR).
            let decay = p
                .stutter_geom_continue
                .powi(i32::try_from(step - 1).unwrap_or(0));
            p_slip * dir_w * p.stutter_geom_rho * decay
        };
    }
    let sum: f64 = raw.iter().sum();
    if sum > 0.0 {
        for v in &mut raw {
            *v /= sum;
        }
    } else {
        raw[STUTTER_HALF_WIDTH] = 1.0;
    }
    raw
}

#[cfg(test)]
mod tests {
    use super::{expected_anchored_irrs, integrated_local_rate, integrated_local_rate_for};
    use crate::catalog::parse_trgt_catalog;
    use crate::genotype::calibrate::SampleProfile;
    use crate::genotype::types::{GenotypeConfig, LocusRefContext};

    #[test]
    fn non_repeat_bp_zero_is_bit_identical_and_positive_reduces_only_in_repeat_rate()
    -> Result<(), Box<dyn std::error::Error>> {
        let locus =
            parse_trgt_catalog("chr1\t2000\t2030\tID=T;MOTIFS=GCC;STRUC=(GCC)n\n")?.remove(0);
        let win: Vec<u8> = (0..5_000_usize).map(|i| b"ACGT"[(i * 7) % 4]).collect();
        let ref_ctx = LocusRefContext::from_window(&locus, 0, &win)?;
        let prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &GenotypeConfig::default());
        for len_bp in [60_u32, 150, 298, 450] {
            let plain = integrated_local_rate(len_bp, 3, &prof);
            let zero = integrated_local_rate_for((len_bp, len_bp), 3, &prof);
            assert_eq!(plain.to_bits(), zero.to_bits(), "len={len_bp}");
        }
        // XYLT1-like: 298 bp allele with 187 bp non-repeat spacer+tail -> repeat_bp = 111.
        let full = integrated_local_rate_for((298, 298), 3, &prof);
        let split = integrated_local_rate_for((298, 111), 3, &prof);
        assert_eq!(
            expected_anchored_irrs(111, &prof).to_bits(),
            0.0_f64.to_bits()
        );
        assert!(expected_anchored_irrs(298, &prof) > 0.0);
        let diff = (full - split) - expected_anchored_irrs(298, &prof);
        assert!(diff.abs() < 1e-12, "full={full} split={split} diff={diff}");
        Ok(())
    }
}
