//! Short-read Gamma-Poisson per-grid-point rate tables (`ModelTables`).

use std::collections::BTreeMap;

use super::AllocatedIrrEvidence;
use crate::genotype::branch_calib::mixed_unit_calibrated;
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::fragment::ClassifiedFragments;
use crate::genotype::gc_dropout::{IrrDropout, irr_dropout};
use crate::genotype::params::ShortModelParams;
use crate::genotype::segment_states::enclosing_factor;
use crate::genotype::short_grid::{ActiveBranch, group_irr_buckets};
use crate::genotype::short_joint::{BpKernel, joint_states};
use crate::genotype::short_rates::{
    STUTTER_HALF_WIDTH, anchored_irr_point_rate_cached, enclosing_point_rate,
    expected_anchored_irrs, flanking_partial_point_rate_with, frd_background_rate, grid_count,
    integrated_local_rate_for, partial_total_bound, spanning_far_weight, spanning_point_rate,
    stutter_probs_7, stutter_weight, stutter_weight_with,
};
use crate::genotype::tail_anchor::partial_state_factor;
use crate::genotype::uncounted_states::run_factors;
use crate::num::usize_to_f64;

#[derive(Debug, Clone)]
pub(super) struct GridPoint {
    pub(super) repcn: u32,
    pub(super) len_bp: u32,
    pub(super) branch_idx: usize,
    pub(super) ln_prior: f64,
    pub(super) big_lambda: f64,
    /// The anchored-`IRR` share of `big_lambda` (`gc_dropout` scales it).
    pub(super) irr_lambda: f64,
    pub(super) frag_rates: Vec<f64>,
    pub(super) motif_mu_irr: Vec<f64>,
    /// Per-grammar-segment counts of a motif-switch state (`segment_states`), else 1-D.
    pub(super) segments: Option<Vec<u32>>,
    /// On a branch with joint `(count, bp)` states (`short_joint`): `len_bp` is part of the state.
    pub(super) joint: bool,
}

pub(super) struct ModelTables {
    pub(super) points: Vec<GridPoint>,
    pub(super) frd_rates: Vec<f64>,
    pub(super) pirr_counts: Vec<u64>,
    pub(super) n_local: usize,
    pub(super) dropout: Option<IrrDropout>,
    pub(super) params: ShortModelParams,
    pub(super) read_len: f64,
    /// `depth_temper` power `min(1, n0 / n)` of the likelihood (`None`: untempered).
    pub(super) temper: Option<f64>,
}

/// Paired `IRR`s come only from the sample-wide pool allocation: local pure pairs carry no
/// locus information and were pooled by `deconvolve_global_irr_pool` (issue #25).
pub(super) fn combine_paired_irrs(alloc: &AllocatedIrrEvidence) -> (Vec<Vec<u8>>, Vec<u64>) {
    let motifs: Vec<Vec<u8>> = alloc.extra_counts.keys().cloned().collect();
    let counts: Vec<u64> = alloc.extra_counts.values().map(|&c| u64::from(c)).collect();
    (motifs, counts)
}

fn build_frd_vector(frags: &ClassifiedFragments, profile: &SampleProfile) -> Vec<f64> {
    let es = profile.short_model.enclosing_mismap_scale;
    let bg = |mq: u8| frd_background_rate(mq, profile);
    let mut frd = Vec::with_capacity(frags.local_count());
    frd.extend(frags.enclosing.iter().map(|e| bg(e.mapq) * es));
    frd.extend(frags.spanning_pairs.iter().map(|s| bg(s.mapq)));
    frd.extend(frags.flanking_partials.iter().map(|p| bg(p.mapq)));
    frd.extend(frags.anchored_irrs.iter().map(|a| bg(a.anchor_mapq)));
    frd
}

/// Per-fragment rates of one grid point, in `build_frd_vector` order. A segment-vector point
/// scales enclosing and partial reads by their per-segment stutter fit.
fn point_frag_rates(
    (c, len_bp, seg, joint): (u32, u32, Option<&[u32]>, bool),
    branch: &ActiveBranch,
    frags: &ClassifiedFragments,
    (profile, l_ref_i): (&SampleProfile, i64),
    airr_cache: &mut [BTreeMap<u32, f64>],
) -> Vec<f64> {
    let p = &profile.short_model;
    let probs = stutter_probs_7(c, branch.min_counted_units, profile.pcr, p);
    let stutter = |o: u32, t: u32| stutter_weight(o, t, 0, profile.pcr, p);
    let b_idx = branch.branch_idx.unwrap_or(usize::MAX);
    let on = seg.is_none() && (joint || mixed_unit_calibrated(branch, frags));
    let kernel = on.then(|| BpKernel::new(branch, p)).flatten();
    let runs = run_factors(branch, (c, seg), &stutter);
    let seg = seg.filter(|_| runs.is_none());
    let run_f = |i: usize, enc: bool| {
        let v = runs.as_ref().map(|r| if enc { &r.0 } else { &r.1 });
        v.and_then(|v| v.get(i)).copied().unwrap_or(1.0)
    };
    let s0 = probs[STUTTER_HALF_WIDTH];
    let mut frag_rates = Vec::with_capacity(frags.local_count());
    for (i, e) in frags.enclosing.iter().enumerate() {
        let dec = e.branch_decomps.get(b_idx).copied().flatten();
        let bp_fit = kernel.as_ref().zip(dec).map_or(1.0, |(kn, (o, _))| {
            let bp = i64::try_from(e.repeat_seq.len()).unwrap_or(i64::MAX);
            kn.fit(i64::from(o) - i64::from(c), bp - i64::from(len_bp), s0)
        });
        let f = seg
            .and_then(|s| enclosing_factor(e, (b_idx, s), &stutter, p))
            .zip(dec)
            .map_or(1.0, |(k, (o, _))| {
                let tw = stutter_weight_with(grid_count(e, o, branch), c, &probs, p);
                k / tw.max(f64::MIN_POSITIVE)
            });
        let rate = enclosing_point_rate(e, (c, len_bp), &probs, branch, (profile, l_ref_i));
        frag_rates.push(rate * f * bp_fit * run_f(i, true));
    }
    for s in &frags.spanning_pairs {
        let geom = (
            len_bp,
            branch.unit_bp,
            spanning_far_weight(s, len_bp, branch, p),
        );
        frag_rates.push(spanning_point_rate(s, geom, profile, l_ref_i));
    }
    for (i, f) in frags.flanking_partials.iter().enumerate() {
        let k = run_f(i, false)
            * seg.map_or(1.0, |s| {
                let total = partial_total_bound(f, (c, len_bp), branch, p);
                partial_state_factor(f, (&branch.branch_id, s, total), &stutter, p)
            });
        frag_rates
            .push(flanking_partial_point_rate_with(f, (c, len_bp), &probs, branch, profile) * k);
    }
    for (a, cache) in frags.anchored_irrs.iter().zip(airr_cache.iter_mut()) {
        frag_rates.push(anchored_irr_point_rate_cached(
            a,
            (len_bp, &probs),
            branch,
            profile,
            cache,
        ));
    }
    frag_rates
}

/// `(branch index, count, length bp, segment vector)` of one grid point.
type GridState = (usize, u32, u32, Option<Vec<u32>>);

fn build_single_grid_point(
    (state, joint): (GridState, bool),
    branch: &ActiveBranch,
    frags: &ClassifiedFragments,
    (profile, airr_cache): (&SampleProfile, &mut [BTreeMap<u32, f64>]),
    irr_ctx: (&[u64], f64, i64),
) -> GridPoint {
    let (b_i, c, len_bp, segments) = state;
    let (bucket_masks, eta, l_ref_i) = irr_ctx;
    let frag_rates = point_frag_rates(
        (c, len_bp, segments.as_deref(), joint),
        branch,
        frags,
        (profile, l_ref_i),
        airr_cache,
    );
    let repeat_bp = len_bp.saturating_sub(branch.non_repeat_bp);
    let bit = if b_i < 63 { 1_u64 << b_i } else { 0 };
    let k_match = bucket_masks.iter().filter(|&&mk| (mk & bit) != 0).count();
    let per_bucket = if k_match > 0 {
        let se_scale = if profile.is_paired_end { 1.0 } else { 2.0 };
        se_scale
            * profile.gc_ratio
            * profile.rho
            * profile.dup_scale
            * eta
            * profile.pure_pair_positions(repeat_bp)
            / usize_to_f64(k_match)
    } else {
        0.0
    };
    let motif_mu_irr = bucket_masks
        .iter()
        .map(|&mk| if (mk & bit) != 0 { per_bucket } else { 0.0 })
        .collect();
    GridPoint {
        repcn: c,
        len_bp,
        branch_idx: b_i,
        ln_prior: branch.ln_prior,
        big_lambda: integrated_local_rate_for((len_bp, repeat_bp), branch.unit_bp, profile),
        irr_lambda: expected_anchored_irrs(repeat_bp, profile),
        frag_rates,
        motif_mu_irr,
        segments,
        joint,
    }
}

/// `(total, segment vector, length bp)` states of an eligible branch, `None` for 1-D.
pub(super) type SegStates = Option<Vec<SegState>>;
type SegState = (u32, Vec<u32>, u32);
/// `(count, segment vector, length bp)` of a grid point.
type PointState = (u32, Option<Vec<u32>>, u32);

/// A branch's `(count, segment vector, length bp)` states: its segment vectors, else the 1-D
/// grid `totals` plus any joint `(count, bp)` states (`short_joint`; flag: the branch has them).
fn branch_states(
    branch: &ActiveBranch,
    (totals, seg): (&[u32], Option<&[SegState]>),
    frags: &ClassifiedFragments,
    p: &ShortModelParams,
) -> (Vec<PointState>, bool) {
    if let Some(v) = seg {
        let states = v.iter().map(|(c, s, len)| (*c, Some(s.clone()), *len));
        return (states.collect(), false);
    }
    let (joint, phantom) = joint_states(branch, frags, p);
    let one_d = |&c: &u32| branch.len_bp(c).map(|len| (c, None, len));
    let real = |c: &&u32| !phantom.contains(c);
    let mut states: Vec<_> = totals.iter().filter(real).filter_map(one_d).collect();
    for &(c, len) in &joint {
        if !states.iter().any(|s| s.0 == c && s.2 == len) {
            states.push((c, None, len));
        }
    }
    (states, !joint.is_empty())
}

/// `seg_states`: per-branch segment-vector states replacing the 1-D totals (fine pass).
pub(super) fn build_model_tables(
    branches: &[ActiveBranch],
    (unit_sets, seg_states): (&[Vec<u32>], Option<&[SegStates]>),
    frags: &ClassifiedFragments,
    profile: &SampleProfile,
    irr_env: (&AllocatedIrrEvidence, u64),
) -> ModelTables {
    let (alloc, locus_ref_bp) = irr_env;
    let (obs_motifs, obs_counts) = combine_paired_irrs(alloc);
    let (bucket_masks, pirr_counts) = group_irr_buckets(branches, &obs_motifs, &obs_counts);
    let frd_rates = build_frd_vector(frags, profile);
    let l_ref_i = i64::try_from(locus_ref_bp).unwrap_or(0);
    let eta = alloc.eta();
    let mut points = Vec::new();
    for (b_i, branch) in branches.iter().enumerate() {
        let seg = seg_states
            .and_then(|t| t.get(b_i))
            .and_then(Option::as_deref);
        let p = &profile.short_model;
        let (states, joint) = branch_states(branch, (&unit_sets[b_i], seg), frags, p);
        let mut airr_cache = vec![BTreeMap::new(); frags.anchored_irrs.len()];
        for (c, seg, len_bp) in states {
            points.push(build_single_grid_point(
                ((b_i, c, len_bp, seg), joint),
                branch,
                frags,
                (profile, &mut airr_cache),
                (&bucket_masks, eta, l_ref_i),
            ));
        }
    }
    points.sort_by_key(|p| (p.repcn, p.len_bp, p.branch_idx));
    let dropout = irr_dropout(frags, &pirr_counts, profile);
    let mut tbl = ModelTables {
        points,
        frd_rates,
        pirr_counts,
        n_local: frags.local_count(),
        dropout,
        params: profile.short_model,
        read_len: profile.mean_read_len,
        temper: None,
    };
    tbl.temper = (profile.depth_tempered).map(|t| t.class_weight(tbl.temper_reads()));
    let rates = (tbl.points.iter()).map(|pt| (pt.repcn, pt.frag_rates.as_slice()));
    (profile.short_model.read_guard).floor_enclosing(
        &mut tbl.frd_rates,
        frags.enclosing.len(),
        &rates,
    );
    tbl
}

impl ModelTables {
    /// Reads the `depth_temper` power counts: local fragments and pooled `IRR` pairs, whose
    /// negative-binomial terms it tempers too.
    pub(super) fn temper_reads(&self) -> usize {
        let pooled = usize::try_from(self.pirr_counts.iter().sum::<u64>()).unwrap_or(usize::MAX);
        self.n_local.saturating_add(pooled)
    }
}
