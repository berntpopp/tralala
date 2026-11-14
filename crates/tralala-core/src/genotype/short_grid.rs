//! Structural branch geometry, `PCR` stutter kernel, candidate grid, and `CalledAllele` assembly.

use std::collections::BTreeSet;

use crate::automaton::{
    ConsensusRead, DecompScratch, build_motif_guided_consensus, decompose_slice,
    decompose_slice_for_branch,
};
use crate::catalog::{ClassBranch, CompiledSegment, LocusSpec, SegmentLengthPrior};
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::fragment::ClassifiedFragments;
use crate::genotype::types::{CalledAllele, PcrMode};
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
    pub(crate) counted_fixed_bp: u32,
    pub(crate) uncounted_bp: u32,
    pub(crate) unit_bp: u32,
    pub(crate) canonical_motifs: Vec<Vec<u8>>,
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
                .saturating_add(var_units.saturating_mul(self.unit_bp)),
        )
    }

    /// Returns `true` if `canon_motif` belongs to this branch's repeat unit repertoire.
    #[must_use]
    pub(crate) fn matches_motif(&self, canon_motif: &[u8]) -> bool {
        self.canonical_motifs
            .iter()
            .any(|m| m.as_slice() == canon_motif)
    }
}

fn default_prior_units(prior: &SegmentLengthPrior) -> u32 {
    match prior {
        SegmentLengthPrior::Fixed(n) => *n,
        SegmentLengthPrior::Uniform { min, max } => u32::midpoint(*min, *max),
        SegmentLengthPrior::TruncatedNormal { mean, min, max, .. } => {
            f64_to_u32_clamped(*mean).clamp(*min, *max)
        }
        SegmentLengthPrior::Empirical { pmf } => pmf
            .iter()
            .max_by(|a, b| a.1.total_cmp(&b.1))
            .map_or(5, |&(c, _)| c),
        SegmentLengthPrior::Unbounded => 5,
    }
}

fn uncounted_repeat_modal_units(
    seg_idx: usize,
    prior: &SegmentLengthPrior,
    frags: &ClassifiedFragments,
    branch_idx: usize,
) -> u32 {
    let mut vals: Vec<u32> = frags
        .enclosing
        .iter()
        .filter(|e| e.best_decomp.branch_idx == branch_idx && e.best_decomp.purity >= 0.80)
        .filter_map(|e| e.best_decomp.segment_counts.get(seg_idx).copied())
        .collect();
    if vals.is_empty() {
        return default_prior_units(prior);
    }
    vals.sort_unstable();
    vals[vals.len() >> 1]
}

#[derive(Default)]
struct BranchAccum {
    min_counted_units: u32,
    counted_fixed_bp: u32,
    uncounted_bp: u32,
    counted_unit_lens: Vec<u32>,
    canon_set: BTreeSet<Vec<u8>>,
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
        }
    }
}

fn accumulate_segment_geom(
    acc: &mut BranchAccum,
    seg_meta: (usize, bool, usize),
    seg: &CompiledSegment,
    locus: &LocusSpec,
    frags: &ClassifiedFragments,
) {
    let (s_i, is_c, b_idx) = seg_meta;
    match seg {
        CompiledSegment::Repeat {
            units,
            length_prior,
            ..
        } => {
            let u_bp = units.first().map_or(locus.primary_motif_len.max(1), |u| {
                u32::try_from(u.seq.len()).unwrap_or(1)
            });
            acc.register_units(units);
            if is_c {
                acc.counted_unit_lens.push(u_bp);
            } else {
                let modal_u = uncounted_repeat_modal_units(s_i, length_prior, frags, b_idx);
                acc.add_fixed_bp(false, 0, modal_u.saturating_mul(u_bp));
            }
        }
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
            let bp = if resolved_seq.is_empty() {
                u32::try_from(end.saturating_sub(*start0)).unwrap_or(0)
            } else {
                u32::try_from(resolved_seq.len()).unwrap_or(0)
            };
            acc.add_fixed_bp(false, 0, bp);
        }
    }
}

fn compile_catalog_branch(
    b_idx: usize,
    branch: &ClassBranch,
    locus: &LocusSpec,
    frags: &ClassifiedFragments,
) -> ActiveBranch {
    let mut acc = BranchAccum::default();
    for (s_i, seg) in branch.segments.iter().enumerate() {
        let is_c = branch.counted_mask.get(s_i).copied().unwrap_or(false);
        accumulate_segment_geom(&mut acc, (s_i, is_c, b_idx), seg, locus, frags);
    }
    if acc.canon_set.is_empty() {
        for cm in &locus.canonical_motifs {
            acc.canon_set.insert(cm.clone());
        }
    }
    let unit_bp = acc
        .counted_unit_lens
        .first()
        .copied()
        .unwrap_or_else(|| locus.primary_motif_len.max(1));

    ActiveBranch {
        branch_idx: Some(b_idx),
        branch_id: branch.id.clone(),
        ln_prior: branch.ln_prior,
        min_counted_units: acc.min_counted_units,
        counted_fixed_bp: acc.counted_fixed_bp,
        uncounted_bp: acc.uncounted_bp,
        unit_bp: unit_bp.max(1),
        canonical_motifs: acc.canon_set.into_iter().collect(),
    }
}

fn prune_excess_catalog_branches(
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
) -> Vec<ActiveBranch> {
    let raw_cat: Vec<ActiveBranch> = locus
        .branches
        .iter()
        .enumerate()
        .map(|(i, b)| compile_catalog_branch(i, b, locus, frags))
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
    for (cm, &cnt) in &frags.local_paired_irrs {
        if cnt >= 2 && !all_cat.iter().any(|b| b.matches_motif(cm)) {
            novel_motifs.insert(cm.clone());
        }
    }
    for nm in novel_motifs {
        if !nm.is_empty() {
            let m_str = String::from_utf8_lossy(&nm);
            all_cat.push(ActiveBranch {
                branch_idx: None,
                branch_id: format!("novel:{m_str}"),
                ln_prior: -6.0,
                min_counted_units: 0,
                counted_fixed_bp: 0,
                uncounted_bp: 0,
                unit_bp: u32::try_from(nm.len()).unwrap_or(5).max(1),
                canonical_motifs: vec![nm],
            });
        }
    }
    all_cat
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
            p_slip * dir_w * 0.15 * 0.85_f64.powi(i32::try_from(step - 1).unwrap_or(0))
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

/// Builds a coarse-to-fine candidate unit count set covering enclosing, spanning, and `IRR` regimes.
pub(crate) fn build_unit_grid(
    branch: &ActiveBranch,
    frags: &ClassifiedFragments,
    profile: &SampleProfile,
    total_paired_irr_for_branch: f64,
    locus_ref_bp: u64,
) -> Vec<u32> {
    let mut pts: BTreeSet<u32> = BTreeSet::new();
    let min_c = branch.min_counted_units;
    let u_bp = u32_to_f64(branch.unit_bp.max(1));

    let dense_cap = f64_to_u32_clamped((profile.insert_mean + 2.5 * profile.insert_sd) / u_bp)
        .clamp(min_c + 40, min_c + 220);
    for c in min_c..=dense_cap {
        pts.insert(c);
    }

    for e in &frags.enclosing {
        let c0 = e.best_decomp.repcn.max(min_c);
        for c in c0.saturating_sub(4).max(min_c)..=(c0 + 4) {
            pts.insert(c);
        }
    }
    for fp in &frags.flanking_partials {
        let c0 = fp.min_units.max(min_c);
        for c in c0.saturating_sub(2).max(min_c)..=(c0 + 8) {
            pts.insert(c);
        }
    }
    for sp in &frags.spanning_pairs {
        let implied_bp = (profile.insert_mean
            - (i64_to_f64(sp.obs_ref_span) - u64_to_f64(locus_ref_bp)))
        .max(0.0);
        let c_est = f64_to_u32_clamped(implied_bp / u_bp).max(min_c);
        for c in c_est.saturating_sub(15).max(min_c)..=(c_est + 15) {
            pts.insert(c);
        }
    }

    let rate_denom = (profile.gc_ratio * profile.rho).max(1e-4);
    let irr_bp_est = if total_paired_irr_for_branch > 0.5 {
        profile.insert_mean + total_paired_irr_for_branch / rate_denom
    } else if !frags.anchored_irrs.is_empty() {
        profile.insert_mean + (usize_to_f64(frags.anchored_irrs.len()) / rate_denom)
    } else {
        0.0
    };
    let max_units = f64_to_u32_clamped((irr_bp_est * 2.2) / u_bp).clamp(dense_cap + 60, 4_000);
    let mut cur = dense_cap + 5;
    while cur <= max_units {
        pts.insert(cur);
        cur += if cur < 400 {
            5
        } else if cur < 1_200 {
            10
        } else {
            25
        };
    }
    pts.into_iter().collect()
}

fn try_enclosing_consensus_allele(
    locus: &LocusSpec,
    branch: &ActiveBranch,
    target_with_ci: (u32, (u32, u32)),
    frags: &ClassifiedFragments,
    scratch: &mut DecompScratch,
) -> Option<CalledAllele> {
    let b_idx = branch.branch_idx?;
    let (repcn, ci) = target_with_ci;
    let supp: Vec<ConsensusRead<'_>> = frags
        .enclosing
        .iter()
        .filter(|e| {
            e.branch_decomps
                .get(b_idx)
                .and_then(|x| *x)
                .is_some_and(|(c_b, _)| c_b.abs_diff(repcn) <= 1)
        })
        .map(|e| ConsensusRead {
            seq_ref_plus: &e.repeat_seq,
            quals_ref_plus: Some(&e.repeat_qual),
        })
        .collect();
    if supp.is_empty() {
        return None;
    }
    let cons = build_motif_guided_consensus(locus, b_idx, repcn, &supp, scratch).ok()?;
    let dec = decompose_slice_for_branch(
        locus,
        b_idx,
        &cons.seq_ref_plus,
        Some(&cons.quals_ref_plus),
        scratch,
    )?;
    Some(CalledAllele {
        repcn: dec.repcn,
        ci_lo: ci.0.min(dec.repcn),
        ci_hi: ci.1.max(dec.repcn),
        allele_bp: dec.allele_bp,
        motif_counts: dec.motif_counts,
        branch_id: branch.branch_id.clone(),
        alt_seq: Some(cons.seq_ref_plus),
        purity: Some(dec.purity),
        somatic_sd: None,
        cpg_meth: None,
    })
}

/// Materializes a [`CalledAllele`] (with sequence consensus when supported by enclosing reads).
pub(crate) fn materialize_short_allele(
    locus: &LocusSpec,
    branch: &ActiveBranch,
    target_with_ci: (u32, (u32, u32)),
    frags: &ClassifiedFragments,
    scratch: &mut DecompScratch,
) -> CalledAllele {
    if let Some(allele) =
        try_enclosing_consensus_allele(locus, branch, target_with_ci, frags, scratch)
    {
        return allele;
    }
    let (repcn, ci) = target_with_ci;
    let proj_bp = branch.len_bp(repcn).unwrap_or(repcn * branch.unit_bp);
    let mut motif_counts = vec![0_u32; locus.motifs_ref_oriented.len()];
    if !motif_counts.is_empty() {
        motif_counts[0] = repcn;
    }
    if let Some(b_idx) = branch.branch_idx
        && let Ok(tmpl) = build_motif_guided_consensus(locus, b_idx, repcn, &[], scratch)
    {
        let dec = decompose_slice(locus, &tmpl.seq_ref_plus, None, false, scratch);
        if !dec.motif_counts.is_empty() {
            motif_counts = dec.motif_counts;
        }
    }

    CalledAllele {
        repcn,
        ci_lo: ci.0.min(repcn),
        ci_hi: ci.1.max(repcn),
        allele_bp: proj_bp,
        motif_counts,
        branch_id: branch.branch_id.clone(),
        alt_seq: None,
        purity: None,
        somatic_sd: None,
        cpg_meth: None,
    }
}
