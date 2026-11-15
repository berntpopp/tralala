//! Per-fragment point rates and the integrated local fragment rate of the short-read model.

use crate::genotype::calibrate::SampleProfile;
use crate::genotype::fragment::{
    AnchoredIrrFrag, EnclosingFrag, FlankingPartialFrag, SpanningPairFrag,
};
use crate::genotype::short::{MIN_ANCHOR_BP, SHORT_FLOOR_EPS};
use crate::genotype::short_grid::ActiveBranch;
use crate::genotype::types::PcrMode;
use crate::num::{f64_to_u32_clamped, u32_to_f64, usize_to_f64};

pub(super) fn frd_background_rate(mapq: u8, rho: f64) -> f64 {
    let pi_frd = 10.0_f64.powf(-f64::from(mapq) / 10.0).clamp(1e-5, 0.5);
    (2.0 * rho * pi_frd * 1e-2).max(1e-12)
}

pub(super) fn enclosing_point_rate(
    f: &EnclosingFrag,
    repcn: u32,
    branch: &ActiveBranch,
    profile: &SampleProfile,
    locus_ref_bp: i64,
) -> f64 {
    let (obs_c, rel_fit) = if let Some(b_idx) = branch.branch_idx {
        let Some((c_b, ln_b)) = f.branch_decomps.get(b_idx).and_then(|x| *x) else {
            return 0.0;
        };
        let mut max_ln = f.best_decomp.ln_likelihood;
        for entry in f.branch_decomps.iter().flatten() {
            max_ln = max_ln.max(entry.1);
        }
        (c_b, (ln_b - max_ln).clamp(-35.0, 0.0).exp())
    } else if f.best_decomp.branch_id == branch.branch_id {
        (f.best_decomp.repcn, 1.0)
    } else {
        (f.best_decomp.repcn, 1e-6)
    };

    let delta = i64::from(obs_c) - i64::from(repcn);
    let stutter = if (-3..=3).contains(&delta) {
        let probs = stutter_probs_7(repcn, branch.min_counted_units, profile.pcr);
        probs[usize::try_from(delta + 3).unwrap_or(3)]
    } else {
        let excess = u32_to_f64(u32::try_from(delta.unsigned_abs()).unwrap_or(10) - 3);
        1e-5 * (-1.4 * excess).exp()
    };

    let cand_bp = branch.len_bp(obs_c).unwrap_or(obs_c * branch.unit_bp);
    let max_encl_bp = f
        .eff_read_len
        .saturating_sub(2 * f.min_anchor_bp)
        .saturating_add(4);
    let obs_indicator = if cand_bp <= max_encl_bp { 1.0 } else { 0.02 };
    let ins_factor = f.outer_ref_span.map_or(1.0, |span| {
        let l_c = i64::from(branch.len_bp(repcn).unwrap_or(cand_bp));
        profile.insert_prob(span + l_c - locus_ref_bp).max(1e-7)
    });
    2.0 * profile.rho * rel_fit * stutter * obs_indicator * ins_factor
}

pub(super) fn spanning_point_rate(
    f: &SpanningPairFrag,
    len_bp: u32,
    unit_bp: u32,
    profile: &SampleProfile,
    locus_ref_bp: i64,
) -> f64 {
    let implied_x = f.obs_ref_span + i64::from(len_bp) - locus_ref_bp;
    // min_repeat_bp counts whole units seen in one read: a lower bound up to read-end errors
    // that mimic the repeat (OPDM1 +1 unit), so each missing unit costs 0.45, beyond 2 the floor.
    let short_units = f
        .min_repeat_bp
        .saturating_sub(len_bp)
        .div_ceil(unit_bp.max(1));
    let floor = match short_units {
        0 => 1.0,
        1 | 2 => 0.45,
        _ => SHORT_FLOOR_EPS,
    };
    floor * profile.rho * profile.insert_prob(implied_x)
}

pub(super) fn flanking_partial_point_rate(
    f: &FlankingPartialFrag,
    repcn: u32,
    branch: &ActiveBranch,
    profile: &SampleProfile,
) -> f64 {
    let branch_pen = if branch.branch_idx.is_none() && f.branch_id != branch.branch_id {
        1e-3
    } else {
        1.0
    };
    // Mixed unit lengths (DM2 CAGG/CA): a unit count is not a length, so bound in bp.
    let (have, need, step) = if branch.has_mixed_unit_lengths() {
        let len = branch.len_bp(repcn).unwrap_or(0);
        (len, f.overhang_bp, branch.unit_bp.max(1))
    } else {
        (repcn, f.min_units, 1)
    };
    if have >= need {
        2.0 * profile.rho * branch_pen
    } else if have + step >= need {
        0.45 * 2.0 * profile.rho * branch_pen
    } else {
        2.0 * profile.rho * branch_pen * SHORT_FLOOR_EPS
    }
}

pub(super) fn anchored_irr_point_rate(
    f: &AnchoredIrrFrag,
    len_bp: u32,
    branch: &ActiveBranch,
    profile: &SampleProfile,
) -> f64 {
    if !branch.matches_motif(&f.canonical_motif) {
        return 1e-9;
    }
    let anchor_pad = u32::try_from(MIN_ANCHOR_BP.saturating_sub(1)).unwrap_or(9);
    let lo = (f.anchor_dist_bp.saturating_add(f.irr_repeat_bp)) as usize;
    let reach = f
        .anchor_dist_bp
        .saturating_add(len_bp)
        .saturating_add(anchor_pad) as usize;
    // Within the slack the read only fits via repeat-like flank bases, whatever the length.
    let hi = reach.max(if reach >= lo {
        lo + anchor_pad as usize
    } else {
        0
    });
    let mass = profile.insert_mass_range(lo, hi);
    2.0 * profile.rho * profile.gc_ratio * mass
}

pub(super) fn integrated_local_rate(len_bp: u32, unit_bp: u32, profile: &SampleProfile) -> f64 {
    let r_bp = f64_to_u32_clamped(profile.mean_read_len).max(50) as usize;
    let l_u = len_bp as usize;
    let u_bp = (unit_bp as usize).max(1);
    let min_span = l_u + 2 * MIN_ANCHOR_BP;
    // A read reaching < MIN_ANCHOR_BP into the far flank is still partial, up to read - anchor.
    let max_part = (l_u + MIN_ANCHOR_BP - 1).min(r_bp.saturating_sub(MIN_ANCHOR_BP));

    if !profile.is_paired_end {
        let single_encl = r_bp.saturating_sub(min_span - 1);
        let part_pos = (max_part + 1).saturating_sub(u_bp);
        return profile.rho * 2.0 * usize_to_f64(single_encl + part_pos);
    }

    let cross_both = profile.expected_spanning_positions(min_span);
    let lambda_part = if max_part >= u_bp {
        let lo = profile.expected_spanning_positions(u_bp + MIN_ANCHOR_BP);
        let hi = profile.expected_spanning_positions(max_part + MIN_ANCHOR_BP + 1);
        2.0 * (lo - hi).max(0.0)
    } else {
        0.0
    };
    // The inner mate has no anchor once it reaches past read - anchor into the repeat: IRR
    // depths start where partial depths end, so the rate is continuous at the read length.
    let all_x = profile.expected_spanning_positions(r_bp + 1);
    // Clamped: each bp of allele turns ~1 spanning into ~2 IRR positions; gc < 0.5 would
    // make a longer hidden allele cheaper (#21.2).
    let lambda_airr = 2.0 * profile.gc_ratio.max(0.5) * (all_x - cross_both).max(0.0);
    profile.rho * (cross_both + lambda_part + lambda_airr)
}

/// Computes normalized stutter probabilities for `delta in -3..=3` at repeat count `c` (`Opus C1`).
#[must_use]
pub(crate) fn stutter_probs_7(repcn: u32, min_c: u32, pcr: PcrMode) -> [f64; 7] {
    let theta_unit = match pcr {
        PcrMode::PcrFree => 5e-4,
        PcrMode::Pcr | PcrMode::Auto => 4e-3,
    };
    let units_i = i32::try_from(repcn.saturating_sub(min_c).min(500)).unwrap_or(500);
    let p_slip = (1.0 - (1.0_f64 - theta_unit).powi(units_i)).clamp(1e-4, 0.45);
    let mut raw = [0.0_f64; 7];

    for (idx, delta) in (-3_i32..=3_i32).enumerate() {
        let target = i64::from(repcn) + i64::from(delta);
        if target < i64::from(min_c) {
            continue;
        }
        raw[idx] = if delta == 0 {
            1.0 - p_slip
        } else {
            let dir_w = if delta < 0 { 0.90 } else { 0.10 };
            let step = delta.unsigned_abs();
            // Geometric step size rho*(1-rho)^(k-1), rho = 0.85 (HipSTR/GangSTR).
            p_slip * dir_w * 0.85 * 0.15_f64.powi(i32::try_from(step - 1).unwrap_or(0))
        };
    }
    let sum: f64 = raw.iter().sum();
    if sum > 0.0 {
        for v in &mut raw {
            *v /= sum;
        }
    } else {
        raw[3] = 1.0;
    }
    raw
}
