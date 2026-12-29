//! Structural branch geometry, `PCR` stutter kernel, candidate grid, and `CalledAllele` assembly.

use std::collections::{BTreeMap, BTreeSet};

use crate::catalog::{ClassBranch, CompiledSegment, LocusSpec, SegmentLengthPrior};
use crate::genotype::branch_calib::calibrate_branch_offset;
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::fragment::ClassifiedFragments;
use crate::genotype::params::ShortModelParams;
use crate::genotype::repeat_piece::is_locus_repeat_substring;
use crate::genotype::uncounted_states::{UncountedRuns, uncounted_runs};
use crate::genotype::unit_kmers::{UnitKmers, is_exact_periodic_subrepeat};
use crate::genotype::weak_anchor::edge_units;
use crate::num::{f64_to_u32_clamped, i64_to_f64, u32_to_f64, u64_to_f64, usize_to_f64};
use crate::seq::canonical_motif;

/// Active structural hypothesis branch parameterized for `L(c, b)` length projection.
#[derive(Debug, Clone)]
pub(crate) struct ActiveBranch {
    /// Index in `locus.branches`, or `None` for a dynamic motif-switch branch (`"novel:<MOTIF>"`).
    pub(crate) branch_idx: Option<usize>,
    pub(crate) branch_id: String,
    pub(crate) ln_prior: f64,
    pub(crate) min_counted_units: u32,
    /// Smallest count the branch's segment minima allow; the grid offers nothing below it.
    pub(crate) grid_floor_units: u32,
    pub(crate) counted_fixed_bp: u32,
    pub(crate) uncounted_bp: u32,
    /// Fixed / gap / choice literal bases that are not repeat-like (excluded from in-repeat rates).
    pub(crate) non_repeat_bp: u32,
    pub(crate) unit_bp: u32,
    /// Intercept in bp: read-calibrated (mixed unit lengths) or the reference's part unit.
    pub(crate) bp_offset: i32,
    pub(crate) canonical_motifs: Vec<Vec<u8>>,
    pub(crate) unit_seqs: Vec<Vec<u8>>,
    pub(crate) unit_kmers: UnitKmers,
    /// Units of the repeat segment next to the left / right flank (empty: not a repeat).
    pub(crate) edge_units: [Vec<Vec<u8>>; 2],
    /// Uncounted repeat runs, whose per-allele length is latent (`uncounted_states`).
    pub(crate) runs: UncountedRuns,
    /// `short_rates::far_tails_weighed`, computed on first use: it depends on the branch alone
    /// but is asked per partial and grid point (36 x 36 unit pairs on MUC1).
    pub(crate) far_weighed: std::sync::OnceLock<bool>,
}

impl ActiveBranch {
    /// Projects clinical repeat count `c` to total repeat-body length `L(c, b)` in bp.
    #[inline]
    #[must_use]
    pub(crate) fn len_bp(&self, repcn: u32) -> Option<u32> {
        if repcn < self.min_counted_units {
            return None;
        }
        let var_units = repcn - self.min_counted_units;
        Some(
            self.uncounted_bp
                .saturating_add(self.counted_fixed_bp)
                .saturating_add(var_units.saturating_mul(self.unit_bp))
                .saturating_add_signed(self.bp_offset),
        )
    }

    /// Most clinical units whose [`Self::len_bp`] fits in `bp` (`min_counted_units` if none).
    #[must_use]
    pub(crate) fn units_within(&self, bp: u32) -> u32 {
        let fixed = i64::from(self.uncounted_bp)
            + i64::from(self.counted_fixed_bp)
            + i64::from(self.bp_offset);
        let var = (i64::from(bp) - fixed)
            .max(0)
            .div_euclid(i64::from(self.unit_bp.max(1)));
        self.min_counted_units
            .saturating_add(u32::try_from(var).unwrap_or(u32::MAX))
    }

    /// Unit repertoire mixes lengths (unit counts are then not proportional to bp).
    #[must_use]
    pub(crate) fn has_mixed_unit_lengths(&self) -> bool {
        self.unit_seqs
            .iter()
            .any(|u| u.len() != self.unit_seqs[0].len())
    }

    /// Returns `true` if `canon_motif` belongs to this branch's repeat unit repertoire
    /// (exact canonical motif, exact periodic sub/super-repeat, a unit of a family label such as
    /// `CNG`, or `>= 0.70` 12-mer overlap).
    #[must_use]
    pub(crate) fn matches_motif(&self, canon_motif: &[u8]) -> bool {
        if self
            .canonical_motifs
            .iter()
            .any(|m| m.as_slice() == canon_motif)
        {
            return true;
        }
        if self.unit_seqs.iter().any(|u| {
            is_exact_periodic_subrepeat(canon_motif, u)
                || is_exact_periodic_subrepeat(u, canon_motif)
                || crate::degenerate::unit_fits_class(canon_motif, u)
        }) {
            return true;
        }
        self.unit_kmers.matches_tiled_motif(canon_motif)
    }
}

pub(crate) fn uncounted_repeat_modal_units(
    seg_idx: usize,
    prior: &SegmentLengthPrior,
    (frags, min_purity): (&ClassifiedFragments, f64),
    branch_idx: usize,
) -> u32 {
    let mut vals: Vec<u32> = frags
        .enclosing
        .iter()
        .filter(|e| e.best_decomp.branch_idx == branch_idx && e.best_decomp.purity >= min_purity)
        .filter_map(|e| e.best_decomp.segment_counts.get(seg_idx).copied())
        .collect();
    if vals.is_empty() {
        return prior.default_units();
    }
    vals.sort_unstable();
    vals[vals.len() >> 1]
}

#[expect(clippy::integer_division, reason = "rounded mean unit length in bp")]
pub(crate) fn rounded_mean_u32(vals: &[u32], fallback: u32) -> u32 {
    if vals.is_empty() {
        return fallback.max(1);
    }
    let sum: u64 = vals.iter().map(|&v| u64::from(v)).sum();
    let cnt = vals.len() as u64;
    u32::try_from((sum + (cnt >> 1)) / cnt).unwrap_or(1).max(1)
}

#[derive(Default)]
struct BranchAccum {
    min_counted_units: u32,
    counted_fixed_bp: u32,
    uncounted_bp: u32,
    non_repeat_bp: u32,
    counted_unit_lens: Vec<u32>,
    canon_set: BTreeSet<Vec<u8>>,
    unit_seqs: Vec<Vec<u8>>,
}

impl BranchAccum {
    fn add_fixed_bp(&mut self, is_counted: bool, units: u32, bp: u32) {
        if is_counted {
            self.min_counted_units = self.min_counted_units.saturating_add(units);
            self.counted_fixed_bp = self.counted_fixed_bp.saturating_add(bp);
        } else {
            self.uncounted_bp = self.uncounted_bp.saturating_add(bp);
        }
    }

    fn register_units(&mut self, units: &[crate::catalog::types::UnitDef]) {
        for u in units {
            self.canon_set.insert(canonical_motif(&u.seq));
            if !self.unit_seqs.contains(&u.seq) {
                self.unit_seqs.push(u.seq.clone());
            }
        }
    }
}

fn accumulate_repeat_geom(
    acc: &mut BranchAccum,
    seg_meta: (usize, bool, usize, bool),
    units: &[crate::catalog::types::UnitDef],
    length_prior: &SegmentLengthPrior,
    ctx: (&LocusSpec, &ClassifiedFragments, &ShortModelParams),
) {
    let (s_i, is_c, b_idx, has_var_c) = seg_meta;
    let (locus, frags, p) = ctx;
    let unit_lens: Vec<u32> = units
        .iter()
        .map(|u| u32::try_from(u.seq.len()).unwrap_or(1).max(1))
        .collect();
    let u_bp = rounded_mean_u32(&unit_lens, locus.primary_motif_len);
    acc.register_units(units);
    if is_c {
        if let SegmentLengthPrior::Fixed(n) = length_prior
            && has_var_c
        {
            acc.add_fixed_bp(true, *n, n.saturating_mul(u_bp));
        } else {
            acc.counted_unit_lens.extend(unit_lens.iter().copied());
            if unit_lens.is_empty() {
                acc.counted_unit_lens.push(u_bp);
            }
        }
    } else {
        let modal_u =
            uncounted_repeat_modal_units(s_i, length_prior, (frags, p.uncounted_min_purity), b_idx);
        acc.add_fixed_bp(false, 0, modal_u.saturating_mul(u_bp));
    }
}

fn non_repeat_seg_bp(seg: &CompiledSegment, ctx: (&LocusSpec, &ShortModelParams)) -> u32 {
    match seg {
        CompiledSegment::Fixed { seq, .. } => {
            if !seq.is_empty() && !is_locus_repeat_substring(seq, ctx) {
                u32::try_from(seq.len()).unwrap_or(0)
            } else {
                0
            }
        }
        CompiledSegment::Choice { options, .. } => options
            .iter()
            .max_by(|a, b| a.1.total_cmp(&b.1))
            .filter(|(s, _)| !s.is_empty() && !is_locus_repeat_substring(s, ctx))
            .map_or(0, |(s, _)| u32::try_from(s.len()).unwrap_or(0)),
        CompiledSegment::ReferenceGap {
            start0,
            end,
            resolved_seq,
            ..
        } => {
            let bp = u64::try_from(resolved_seq.len())
                .ok()
                .filter(|&n| n > 0)
                .unwrap_or_else(|| end.saturating_sub(*start0));
            if resolved_seq.is_empty() || !is_locus_repeat_substring(resolved_seq, ctx) {
                u32::try_from(bp).unwrap_or(0)
            } else {
                0
            }
        }
        CompiledSegment::Repeat { .. } | CompiledSegment::Array { .. } => 0,
    }
}

fn accumulate_segment_geom(
    acc: &mut BranchAccum,
    seg_meta: (usize, bool, usize, bool),
    seg: &CompiledSegment,
    ctx: (&LocusSpec, &ClassifiedFragments, &ShortModelParams),
) {
    let (_, is_c, _, _) = seg_meta;
    acc.non_repeat_bp = acc
        .non_repeat_bp
        .saturating_add(non_repeat_seg_bp(seg, (ctx.0, ctx.2)));
    match seg {
        CompiledSegment::Repeat {
            units,
            length_prior,
            ..
        } => accumulate_repeat_geom(acc, seg_meta, units, length_prior, ctx),
        CompiledSegment::Fixed {
            seq, counted_units, ..
        } => acc.add_fixed_bp(is_c, *counted_units, u32::try_from(seq.len()).unwrap_or(0)),
        CompiledSegment::Array {
            unit_indices,
            units,
            ..
        } => {
            let bp: u32 = unit_indices
                .iter()
                .filter_map(|&ui| units.get(usize::from(ui)))
                .map(|u| u32::try_from(u.seq.len()).unwrap_or(0))
                .sum();
            acc.register_units(units);
            acc.add_fixed_bp(is_c, u32::try_from(unit_indices.len()).unwrap_or(0), bp);
        }
        CompiledSegment::Choice { options, .. } => {
            let bp = options
                .iter()
                .max_by(|a, b| a.1.total_cmp(&b.1))
                .map_or(0, |(s, _)| u32::try_from(s.len()).unwrap_or(0));
            acc.add_fixed_bp(false, 0, bp);
        }
        CompiledSegment::ReferenceGap {
            start0,
            end,
            resolved_seq,
            ..
        } => {
            let bp = u64::try_from(resolved_seq.len())
                .ok()
                .filter(|&n| n > 0)
                .unwrap_or_else(|| end.saturating_sub(*start0));
            acc.add_fixed_bp(false, 0, u32::try_from(bp).unwrap_or(0));
        }
    }
}

fn compile_catalog_branch(
    b_idx: usize,
    branch: &ClassBranch,
    locus: &LocusSpec,
    (frags, p): (&ClassifiedFragments, &ShortModelParams),
) -> ActiveBranch {
    let has_var_c = branch.segments.iter().enumerate().any(|(i, s)| {
        branch.counted_mask.get(i).copied().unwrap_or(false)
            && matches!(
                s,
                CompiledSegment::Repeat {
                    length_prior,
                    ..
                } if !matches!(length_prior, SegmentLengthPrior::Fixed(_))
            )
    });
    let mut acc = BranchAccum::default();
    for (s_i, seg) in branch.segments.iter().enumerate() {
        let is_c = branch.counted_mask.get(s_i).copied().unwrap_or(false);
        let ctx = (locus, frags, p);
        accumulate_segment_geom(&mut acc, (s_i, is_c, b_idx, has_var_c), seg, ctx);
    }
    if acc.canon_set.is_empty() {
        for cm in &locus.canonical_motifs {
            acc.canon_set.insert(cm.clone());
        }
    }
    if acc.unit_seqs.is_empty() {
        acc.unit_seqs.clone_from(&locus.motifs_ref_oriented);
    }
    let unit_bp = rounded_mean_u32(&acc.counted_unit_lens, locus.primary_motif_len);
    let unit_kmers = UnitKmers::from_branch(branch, &locus.motifs_ref_oriented);
    let mixed = acc.counted_unit_lens.iter().any(|&l| l != unit_bp);

    // Branch 0 (reference) stays the catch-all for every length.
    let floor = branch.count_floor();
    debug_assert_eq!(
        floor,
        acc.min_counted_units + branch.counted_repeat_min_units()
    );
    let mut active = ActiveBranch {
        branch_idx: Some(b_idx),
        branch_id: branch.id.clone(),
        ln_prior: branch.ln_prior,
        min_counted_units: acc.min_counted_units,
        grid_floor_units: if b_idx == 0 { 0 } else { floor },
        counted_fixed_bp: acc.counted_fixed_bp,
        uncounted_bp: acc.uncounted_bp,
        non_repeat_bp: acc.non_repeat_bp,
        unit_bp,
        bp_offset: 0,
        canonical_motifs: acc.canon_set.into_iter().collect(),
        unit_seqs: acc.unit_seqs,
        unit_kmers,
        edge_units: edge_units(&branch.segments),
        runs: uncounted_runs(locus, b_idx, frags, p),
        far_weighed: std::sync::OnceLock::new(),
    };
    calibrate_branch_offset(&mut active, (b_idx, mixed), (locus, frags, p));
    active
}

pub(crate) fn prune_excess_catalog_branches(
    all_cat: Vec<ActiveBranch>,
    frags: &ClassifiedFragments,
) -> Vec<ActiveBranch> {
    if all_cat.len() <= 6 {
        return all_cat;
    }
    let mut keep = BTreeSet::from([0_usize]);
    for e in &frags.enclosing {
        if e.best_decomp.branch_idx < all_cat.len() {
            keep.insert(e.best_decomp.branch_idx);
        }
    }
    for (i, b) in all_cat.iter().enumerate() {
        if frags
            .anchored_irrs
            .iter()
            .any(|a| b.matches_motif(&a.canonical_motif))
            || frags
                .flanking_partials
                .iter()
                .any(|p| p.branch_id == b.branch_id)
        {
            keep.insert(i);
        }
    }
    let mut ranked: Vec<usize> = (1..all_cat.len()).collect();
    ranked.sort_by(|&a, &b| all_cat[b].ln_prior.total_cmp(&all_cat[a].ln_prior));
    for idx in ranked {
        if keep.len() >= 5 {
            break;
        }
        keep.insert(idx);
    }
    keep.into_iter().map(|i| all_cat[i].clone()).collect()
}

/// Selects active catalog branches plus any supported dynamic motif-switch branches (`Opus M4`).
pub(crate) fn select_active_branches(
    locus: &LocusSpec,
    frags: &ClassifiedFragments,
    p: &ShortModelParams,
) -> Vec<ActiveBranch> {
    let raw_cat: Vec<ActiveBranch> = locus
        .branches
        .iter()
        .enumerate()
        .map(|(i, b)| compile_catalog_branch(i, b, locus, (frags, p)))
        .collect();
    let mut all_cat = prune_excess_catalog_branches(raw_cat, frags);

    let mut novel_motifs: BTreeSet<Vec<u8>> = BTreeSet::new();
    for e in &frags.enclosing {
        if let Some(rest) = e.best_decomp.branch_id.strip_prefix("novel:") {
            novel_motifs.insert(canonical_motif(rest.as_bytes()));
        }
    }
    for a in &frags.anchored_irrs {
        if !all_cat.iter().any(|b| b.matches_motif(&a.canonical_motif)) {
            novel_motifs.insert(a.canonical_motif.clone());
        }
    }
    for nm in novel_motifs {
        if !nm.is_empty() {
            let m_str = String::from_utf8_lossy(&nm);
            let unit_kmers = UnitKmers::from_unit_sequences(&[nm.as_slice()]);
            all_cat.push(ActiveBranch {
                branch_idx: None,
                branch_id: format!("novel:{m_str}"),
                ln_prior: p.novel_branch_ln_prior,
                min_counted_units: 0,
                grid_floor_units: 0,
                counted_fixed_bp: 0,
                uncounted_bp: 0,
                non_repeat_bp: 0,
                unit_bp: u32::try_from(nm.len()).unwrap_or(5).max(1),
                bp_offset: 0,
                canonical_motifs: vec![nm.clone()],
                edge_units: [vec![nm.clone()], vec![nm.clone()]],
                unit_seqs: vec![nm],
                unit_kmers,
                runs: UncountedRuns::default(),
                far_weighed: std::sync::OnceLock::new(),
            });
        }
    }
    all_cat
}

/// Builds a coarse-to-fine candidate unit count set covering enclosing, spanning, and `IRR` regimes.
pub(crate) fn build_unit_grid(
    branch: &ActiveBranch,
    frags: &ClassifiedFragments,
    profile: &SampleProfile,
    total_paired_irr_for_branch: f64,
    locus_ref_bp: u64,
) -> Vec<u32> {
    let p = &profile.short_model;
    let mut pts: BTreeSet<u32> = BTreeSet::new();
    let min_c = branch.min_counted_units;
    let u_bp = u32_to_f64(branch.unit_bp.max(1));

    let cap_bp = profile.insert_mean + p.grid_cap_insert_sds * profile.insert_sd;
    let full_cap = f64_to_u32_clamped(cap_bp / u_bp).clamp(
        min_c + p.grid_min_dense_units,
        min_c + p.grid_max_dense_units,
    );
    for e in &frags.enclosing {
        let c0 = e.best_decomp.repcn.max(min_c);
        add_neighborhood(&mut pts, c0, p.grid_enclosing_radius, min_c);
    }
    for fp in &frags.flanking_partials {
        let c0 = fp.min_units.max(min_c);
        for c in c0.saturating_sub(p.grid_partial_below).max(min_c)..=(c0 + p.grid_partial_above) {
            pts.insert(c);
        }
    }
    for sp in &frags.spanning_pairs {
        let implied_bp = (profile.insert_mean
            - (i64_to_f64(sp.obs_ref_span) - u64_to_f64(locus_ref_bp)))
        .max(0.0);
        let c_est = f64_to_u32_clamped(implied_bp / u_bp).max(min_c);
        add_neighborhood(&mut pts, c_est, p.grid_spanning_radius, min_c);
    }

    // Without any in-repeat evidence the dense block ends just past the read evidence; the
    // step-5 tail below still reaches the old cap, and the fine pass densifies around the
    // posterior (issue #8: ~230 points scored pairwise where reads showed one normal allele).
    let no_irr = total_paired_irr_for_branch <= 0.5 && frags.anchored_irrs.is_empty();
    let dense_cap = if no_irr {
        pts.last()
            .map_or(min_c, |&c| c + p.grid_dense_past_evidence)
            .clamp(min_c + p.grid_min_dense_units, full_cap)
    } else {
        full_cap
    };
    for c in min_c..=dense_cap {
        pts.insert(c);
    }

    let rate_denom = (profile.gc_ratio * profile.rho * profile.dup_scale).max(1e-4);
    let irr_bp_est = if total_paired_irr_for_branch > 0.5 {
        profile.insert_mean + total_paired_irr_for_branch / rate_denom
    } else if !frags.anchored_irrs.is_empty() {
        profile.insert_mean + (usize_to_f64(frags.anchored_irrs.len()) / rate_denom)
    } else {
        0.0
    };
    let max_units = f64_to_u32_clamped((irr_bp_est * p.grid_irr_len_factor) / u_bp)
        .min(p.grid_max_units)
        .max(full_cap + p.grid_tail_past_cap);
    add_sparse_tail(&mut pts, (dense_cap, max_units), p);
    pts.split_off(&branch.grid_floor_units)
        .into_iter()
        .collect()
}

/// Sparse grid points after `dense_cap` up to `max_units`, widening at the step breaks.
fn add_sparse_tail(
    pts: &mut BTreeSet<u32>,
    (dense_cap, max_units): (u32, u32),
    p: &ShortModelParams,
) {
    let ([s0, s1, s2], [b0, b1]) = (p.grid_tail_steps, p.grid_tail_step_breaks);
    let mut cur = dense_cap + s0;
    while cur <= max_units {
        pts.insert(cur);
        cur += if cur < b0 {
            s0
        } else if cur < b1 {
            s1
        } else {
            s2
        };
    }
}

/// Computes the 95% highest-posterior-density (`HPD`) interval from a discrete repeat-count
/// marginal whose entries hold Voronoi-integrated cell masses.
pub(crate) fn hpd_95_interval(marg: &BTreeMap<u32, f64>, point_est: u32) -> (u32, u32) {
    let entries: Vec<(u32, f64)> = marg.iter().map(|(&c, &p)| (c, p)).collect();
    if entries.is_empty() {
        return (point_est, point_est);
    }
    let n = entries.len();
    let mut cells: Vec<(u32, f64, u32, u32)> = Vec::with_capacity(n);
    for (idx, &(c, p)) in entries.iter().enumerate() {
        let left_gap = if idx > 0 { c - entries[idx - 1].0 } else { 1 };
        let right_gap = if idx + 1 < n {
            entries[idx + 1].0 - c
        } else {
            1
        };
        let width = f64::midpoint(f64::from(left_gap), f64::from(right_gap));
        let left_hw = if idx > 0 { left_gap >> 1 } else { 0 };
        let right_hw = if idx + 1 < n { right_gap >> 1 } else { 0 };
        cells.push((c, p / width, left_hw, right_hw));
    }
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| {
        cells[b].1.total_cmp(&cells[a].1).then_with(|| {
            cells[a]
                .0
                .abs_diff(point_est)
                .cmp(&cells[b].0.abs_diff(point_est))
        })
    });

    let mut acc = 0.0_f64;
    let mut lo = point_est;
    let mut hi = point_est;
    for idx in order {
        let (c, _, lhw, rhw) = cells[idx];
        lo = lo.min(c.saturating_sub(lhw));
        hi = hi.max(c.saturating_add(rhw));
        acc += entries[idx].1;
        if acc >= 0.95 {
            break;
        }
    }
    (lo, hi)
}

/// Collapses observed `PairedIrr` motifs into disjoint equivalence buckets by branch-matching bitmask
/// so multi-unit VNTRs (`MUC1`, `EIF4A3`, `HOXD13`) conserve total expected `IRR` fragments (`1x` per allele).
#[must_use]
pub(crate) fn group_irr_buckets(
    branches: &[ActiveBranch],
    obs_motifs: &[Vec<u8>],
    obs_counts: &[u64],
) -> (Vec<u64>, Vec<u64>) {
    let mut by_mask: BTreeMap<u64, u64> = BTreeMap::new();
    for (m, &cnt) in obs_motifs.iter().zip(obs_counts) {
        let mut mask = 0_u64;
        for (i, b) in branches.iter().enumerate().take(63) {
            if b.matches_motif(m) {
                mask |= 1_u64 << i;
            }
        }
        if mask != 0 {
            *by_mask.entry(mask).or_insert(0) += cnt;
        }
    }
    for i in 0..branches.len().min(63) {
        let bit = 1_u64 << i;
        if !by_mask.keys().any(|&mk| (mk & bit) != 0) {
            by_mask.insert(bit, 0);
        }
    }
    let masks: Vec<u64> = by_mask.keys().copied().collect();
    let counts: Vec<u64> = masks.iter().map(|mk| by_mask[mk]).collect();
    (masks, counts)
}

fn add_neighborhood(set: &mut BTreeSet<u32>, center: u32, radius: u32, min_c: u32) {
    if center < min_c {
        return;
    }
    for d in center.saturating_sub(radius).max(min_c)..=(center + radius) {
        set.insert(d);
    }
}

/// Refines coarse candidate unit grids around MAP states and `>= 1%` marginal posterior modes.
#[must_use]
pub(crate) fn refine_unit_sets(
    coarse_sets: &[Vec<u32>],
    branches: &[ActiveBranch],
    map_points: &[(usize, u32)],
    order_marginals: &[BTreeMap<u32, f64>],
    p: &ShortModelParams,
) -> Vec<Vec<u32>> {
    let mut refined: Vec<BTreeSet<u32>> = coarse_sets
        .iter()
        .map(|v| v.iter().copied().collect())
        .collect();
    for &(b_idx, repcn) in map_points {
        add_neighborhood(
            &mut refined[b_idx],
            repcn,
            p.refine_map_radius,
            branches[b_idx].min_counted_units,
        );
    }
    for marg in order_marginals {
        for (&c, &mass) in marg {
            if mass < p.refine_mode_min_mass {
                continue;
            }
            for (b_i, b) in branches.iter().enumerate() {
                add_neighborhood(
                    &mut refined[b_i],
                    c,
                    p.refine_mode_radius,
                    b.min_counted_units,
                );
            }
        }
    }
    for (b_i, set) in refined.iter_mut().enumerate() {
        if set.len() > 280 {
            let dense_keep = branches[b_i].min_counted_units.saturating_add(150);
            let v: Vec<u32> = set.iter().copied().collect();
            *set = v
                .into_iter()
                .enumerate()
                .filter_map(|(k, c)| (c <= dense_keep || (k & 1) == 0).then_some(c))
                .collect();
        }
    }
    for &(b_idx, repcn) in map_points {
        add_neighborhood(
            &mut refined[b_idx],
            repcn,
            p.refine_final_radius,
            branches[b_idx].min_counted_units,
        );
    }
    refined
        .into_iter()
        .zip(branches)
        .map(|(mut s, b)| s.split_off(&b.grid_floor_units).into_iter().collect())
        .collect()
}

/// Marks on each anchored `IRR` the active branches its label does not match that place it by
/// unit 12-mers: they cover its bases at `pair_irr_min_purity_kmers` and within
/// `irr_robust.kmer_cover_tolerance` of its best coverage over all active branches. A `C` mate
/// of `RCPS_EIF4A3` is ~0.9 covered by the `B`/`A` reference branch, ~1.0 by the `C` class: the
/// reference branch must not absorb a `C` expansion's mates (ws-13d).
pub(crate) fn mark_kmer_branches(
    frags: &mut ClassifiedFragments,
    branches: &[ActiveBranch],
    p: &ShortModelParams,
) {
    for a in &mut frags.anchored_irrs {
        let cov: Vec<f64> = (branches.iter())
            .map(|b| b.unit_kmers.base_coverage(&a.irr_seq))
            .collect();
        let floor = cov.iter().copied().fold(0.0, f64::max) - p.irr_robust.kmer_cover_tolerance;
        a.kmer_branches = (branches.iter().zip(&cov))
            .filter(|&(_, &c)| c >= floor && c >= p.pair_irr_min_purity_kmers)
            .filter(|(b, _)| !b.matches_motif(&a.canonical_motif))
            .map(|(b, _)| b.branch_id.clone())
            .collect();
    }
}
