//! `Amplicon` and `Cas9` fixed-molecule genotyper (`Opus C6`).

use std::collections::{BTreeMap, BTreeSet};

use crate::automaton::DecompScratch;
use crate::catalog::LocusSpec;
use crate::genotype::amplicon_bound::{
    Bounds, Rests, Slot, flag_longer, judge_slots, open_allele, reaches_longer,
};
use crate::genotype::assay_detect::fixed_ends;
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::fragment::{
    ClassifiedFragments, EnclosingFrag, reconcile_and_classify_short_capped,
};
use crate::genotype::ln_product::LnProduct;
use crate::genotype::long::genotype_long_locus;
use crate::genotype::params::ShortModelParams;
use crate::genotype::pass_gq::TailLengths;
use crate::genotype::posterior::solve_tuples;
use crate::genotype::read_tail::without_adapters;
use crate::genotype::short::{AllocatedIrrEvidence, genotype_short_locus};
use crate::genotype::short_allele::materialize_short_allele;
use crate::genotype::short_grid::{ActiveBranch, select_active_branches};
use crate::genotype::short_rates::{stutter_index, stutter_probs_7};
use crate::genotype::types::{AssayMode, CalledAllele, LocusCall, LocusJob, sort_coupled_alleles};
use crate::num::{f64_to_u32_clamped, u32_to_f64, usize_to_f64};
use crate::repeat_mut::evaluate_short_locus_mut;

const AMPLICON_LENGTH_ALPHA: f64 = 1.5e-4;
const CHIMERA_PI: f64 = 0.02;
const CHIMERA_UNIFORM_PROB: f64 = 1e-3;
/// Minimum identical-column multiplicity before collapsing enclosing reads to `k * ln(mix)`.
const ENCL_COLLAPSE_MIN_MULT: usize = 16;

/// Post-table bitwise-deduplicated amplicon enclosing columns (`k >= 16`), stored state-major
/// (`probs[state * mults.len() + col]`).
#[derive(Default)]
struct CollapsedEncl {
    mults: Vec<f64>,
    probs: Vec<f64>,
}

impl CollapsedEncl {
    #[inline]
    fn row(&self, state: usize) -> &[f64] {
        let cols = self.mults.len();
        &self.probs[state * cols..(state + 1) * cols]
    }
}

fn col_hash(states: &[AmpliconState], r_i: usize) -> u64 {
    let mut h = 0xcbf2_9ce4_8422_2325_u64;
    for st in states {
        h ^= st.encl_probs[r_i].to_bits();
        h = h.wrapping_mul(0x0000_0100_0000_01b3);
    }
    h
}

fn col_bits_cmp(states: &[AmpliconState], a: usize, b: usize) -> std::cmp::Ordering {
    for st in states {
        let cmp = st.encl_probs[a].to_bits().cmp(&st.encl_probs[b].to_bits());
        if cmp != std::cmp::Ordering::Equal {
            return cmp;
        }
    }
    std::cmp::Ordering::Equal
}

/// Deterministically collapses bit-identical enclosing columns with multiplicity `>= 16`.
fn collapse_enclosing_columns(states: &mut [AmpliconState]) -> CollapsedEncl {
    let n_reads = states.first().map_or(0, |s| s.encl_probs.len());
    if states.is_empty() || n_reads < ENCL_COLLAPSE_MIN_MULT {
        return CollapsedEncl::default();
    }
    let mut order: Vec<(u64, usize)> = (0..n_reads).map(|r| (col_hash(states, r), r)).collect();
    order.sort_unstable_by(|&(ha, a), &(hb, b)| {
        ha.cmp(&hb)
            .then_with(|| col_bits_cmp(states, a, b))
            .then_with(|| a.cmp(&b))
    });
    let mut collapsed = vec![false; n_reads];
    let mut groups: Vec<(usize, usize)> = Vec::new();
    let mut i = 0;
    while i < n_reads {
        let (h0, r0) = order[i];
        let mut j = i + 1;
        while j < n_reads && order[j].0 == h0 && col_bits_cmp(states, r0, order[j].1).is_eq() {
            j += 1;
        }
        if j - i >= ENCL_COLLAPSE_MIN_MULT {
            groups.push((r0, j - i));
            for &(_, r) in &order[i..j] {
                collapsed[r] = true;
            }
        }
        i = j;
    }
    if groups.is_empty() {
        return CollapsedEncl::default();
    }
    let mults: Vec<f64> = groups.iter().map(|&(_, k)| usize_to_f64(k)).collect();
    let mut probs = Vec::with_capacity(states.len() * groups.len());
    for st in states.iter_mut() {
        probs.extend(groups.iter().map(|&(r, _)| st.encl_probs[r]));
        let mut keep_idx = 0;
        st.encl_probs.retain(|_| {
            let keep = !collapsed[keep_idx];
            keep_idx += 1;
            keep
        });
    }
    CollapsedEncl { mults, probs }
}

#[derive(Clone)]
struct AmpliconState {
    repcn: u32,
    len_bp: u32,
    branch_idx: usize,
    ln_prior: f64,
    amp_weight: f64,
    encl_probs: Vec<f64>,
    /// Weights of the partials and spanning pairs ([`Bounds::weights`]).
    bound_weights: Vec<f64>,
    non_encl_prob: f64,
}

fn enclosing_mol_prob(
    f: &EnclosingFrag,
    repcn: u32,
    branch: &ActiveBranch,
    profile: &SampleProfile,
) -> f64 {
    let (obs_c, rel_fit) = if let Some(b_idx) = branch.branch_idx {
        let Some((c_b, ln_b)) = f.branch_decomps.get(b_idx).and_then(|x| *x) else {
            return 0.0;
        };
        (c_b, (ln_b - f.fit_norm_ln).clamp(-35.0, 0.0).exp())
    } else if f.best_decomp.branch_id == branch.branch_id {
        (f.best_decomp.repcn, 1.0)
    } else {
        (f.best_decomp.repcn, 1e-6)
    };
    let cand_bp = branch.len_bp(repcn).unwrap_or(repcn * branch.unit_bp);
    if cand_bp > f.eff_read_len.saturating_sub(16) {
        return 1e-5;
    }
    let delta = i64::from(obs_c) - i64::from(repcn);
    let st = if let Some(i) = stutter_index(delta) {
        let probs = stutter_probs_7(
            repcn,
            branch.min_counted_units,
            profile.pcr,
            &profile.short_model,
        );
        probs[i]
    } else {
        1e-4
    };
    rel_fit * st
}

/// Longest tract (bp) an anchored in-repeat read is not evidence against.
fn enclosable_bp(profile: &SampleProfile) -> u32 {
    f64_to_u32_clamped(profile.mean_read_len).saturating_sub(18)
}

/// Candidate counts of branch `b`: around the enclosing reads, at the lower bounds of the
/// templates that enclose nothing (`bounds`), and past the read length for in-repeat reads.
fn candidate_units(
    b: &ActiveBranch,
    (frags, bounds): (&ClassifiedFragments, &[u32]),
    r_cap: u32,
) -> BTreeSet<u32> {
    let mut units: BTreeSet<u32> = BTreeSet::new();
    // The grid's floor: a class offers no count below its segment minima.
    let floor = b.min_counted_units.max(b.grid_floor_units);
    for e in &frags.enclosing {
        let c0 = e.best_decomp.repcn.max(floor);
        for c in c0.saturating_sub(3).max(floor)..=(c0 + 3) {
            units.insert(c);
        }
    }
    let enclosed = units.last().copied();
    for fp in &frags.flanking_partials {
        let c0 = fp.min_units.max(floor);
        units.insert(c0);
        units.insert(c0 + 10);
    }
    // A bound past every enclosed count is a longer allele's; its tail may show where it ends.
    for &c0 in bounds.iter().filter(|&&c| Some(c) > enclosed) {
        for c in c0.saturating_sub(2).max(floor)..=c0.max(floor) + 1 {
            units.insert(c);
        }
    }
    if !frags.anchored_irrs.is_empty() || !frags.local_paired_irrs.is_empty() {
        let exp_c = f64_to_u32_clamped(u32_to_f64(r_cap) / u32_to_f64(b.unit_bp.max(1))) + 30;
        for step in 0..8 {
            units.insert(exp_c + step * 25);
        }
    }
    if units.is_empty() {
        units.insert(floor + 10);
    }
    units
}

fn build_amplicon_states(
    branches: &[ActiveBranch],
    (frags, bounds): (&ClassifiedFragments, &Bounds<'_>),
    profile: &SampleProfile,
    alpha: f64,
) -> Vec<AmpliconState> {
    let mut states = Vec::new();
    let r_cap = enclosable_bp(profile);
    for (b_i, b) in branches.iter().enumerate() {
        for c in candidate_units(b, (frags, &bounds.units(b)), r_cap) {
            if let Some(len_bp) = b.len_bp(c) {
                let encl_probs = frags
                    .enclosing
                    .iter()
                    .map(|e| enclosing_mol_prob(e, c, b, profile))
                    .collect();
                let non_encl_prob = if len_bp > r_cap { 0.85 } else { 1e-3 };
                states.push(AmpliconState {
                    repcn: c,
                    len_bp,
                    branch_idx: b_i,
                    ln_prior: b.ln_prior,
                    amp_weight: (-alpha * u32_to_f64(len_bp)).exp(),
                    encl_probs,
                    bound_weights: bounds.weights((c, len_bp), b),
                    non_encl_prob,
                });
            }
        }
    }
    states.sort_by_key(|s| (s.repcn, s.len_bp, s.branch_idx));
    states
}

fn score_amplicon_tuple_collapsed(
    indices: &[usize],
    states: &[AmpliconState],
    collapsed: &CollapsedEncl,
    n_non_encl: usize,
) -> f64 {
    let w_sum: f64 = indices
        .iter()
        .map(|&i| states[i].amp_weight)
        .sum::<f64>()
        .max(1e-12);
    let mut weights = [0.0_f64; 3];
    let mut ll = 0.0_f64;
    for (slot, &i) in indices.iter().enumerate() {
        if let Some(w) = weights.get_mut(slot) {
            *w = states[i].amp_weight / w_sum;
        }
        ll += 0.15 * states[i].ln_prior;
    }
    let weight_of = |slot: usize, g_i: usize| {
        weights
            .get(slot)
            .copied()
            .unwrap_or_else(|| states[g_i].amp_weight / w_sum)
    };
    let mut acc = LnProduct::from_ln(ll);
    let mut add = |probs: fn(&AmpliconState) -> &[f64]| {
        for r_i in 0..states.first().map_or(0, |s| probs(s).len()) {
            let mut sig = 0.0_f64;
            for (slot, &g_i) in indices.iter().enumerate() {
                sig += weight_of(slot, g_i) * probs(&states[g_i])[r_i];
            }
            let mix = (1.0 - CHIMERA_PI).mul_add(sig, CHIMERA_PI * CHIMERA_UNIFORM_PROB);
            acc.push(mix);
        }
    };
    add(|s| &s.encl_probs);
    add(|s| &s.bound_weights);
    ll = acc.ln();
    for (c_i, &mult) in collapsed.mults.iter().enumerate() {
        let mut sig = 0.0_f64;
        for (slot, &g_i) in indices.iter().enumerate() {
            sig += weight_of(slot, g_i) * collapsed.row(g_i)[c_i];
        }
        let mix = (1.0 - CHIMERA_PI).mul_add(sig, CHIMERA_PI * CHIMERA_UNIFORM_PROB);
        ll += mult * mix.max(1e-300).ln();
    }
    if n_non_encl > 0 {
        let mut sig_ne = 0.0_f64;
        for (slot, &g_i) in indices.iter().enumerate() {
            sig_ne += weight_of(slot, g_i) * states[g_i].non_encl_prob;
        }
        let mix_ne = (1.0 - CHIMERA_PI).mul_add(sig_ne, CHIMERA_PI * CHIMERA_UNIFORM_PROB);
        ll += usize_to_f64(n_non_encl) * mix_ne.max(1e-300).ln();
    }
    ll
}

#[cfg(test)]
fn score_amplicon_tuple(indices: &[usize], states: &[AmpliconState], n_non_encl: usize) -> f64 {
    score_amplicon_tuple_collapsed(indices, states, &CollapsedEncl::default(), n_non_encl)
}

fn hpd_from_map(marg: &BTreeMap<u32, f64>, best_c: u32) -> (u32, u32) {
    let mut ranked: Vec<(u32, f64)> = marg.iter().map(|(&c, &p)| (c, p)).collect();
    ranked.sort_by(|a, b| b.1.total_cmp(&a.1));
    let mut acc = 0.0;
    let mut lo = best_c;
    let mut hi = best_c;
    for (c, p) in ranked {
        lo = lo.min(c);
        hi = hi.max(c);
        acc += p;
        if acc >= 0.95 {
            break;
        }
    }
    (lo, hi)
}

fn solve_amplicon_posterior(
    ploidy: (usize, usize),
    states: &mut [AmpliconState],
    n_non_encl: usize,
) -> (Vec<usize>, Vec<BTreeMap<u32, f64>>, u32) {
    let collapsed = collapse_enclosing_columns(states);
    let post = solve_tuples(
        states.len(),
        ploidy,
        |idx| score_amplicon_tuple_collapsed(idx, states, &collapsed, n_non_encl),
        (|i| states[i].repcn, |_| 0, |_| (0, 0)),
    );
    (post.map_indices, post.order_marginals, post.gq)
}

/// The called slots' alleles: each sized one as its state, a long one no read encloses as the
/// lower bound its templates set ([`judge_slots`]), with the bp past which alleles are bounds, and
/// whether templates reach past the longest allele of a call without such a bound.
fn call_alleles(
    locus: &LocusSpec,
    (states, map, margs): (&[AmpliconState], &[usize], &[BTreeMap<u32, f64>]),
    (branches, frags, bounds): (&[ActiveBranch], &ClassifiedFragments, &Bounds<'_>),
    (p, n_pairs): (&ShortModelParams, usize),
    scratch: &mut DecompScratch,
) -> (Vec<CalledAllele>, Option<u32>, bool) {
    let slots: Vec<Slot<'_>> = (map.iter().map(|&i| &states[i]))
        .map(|s| Slot {
            repcn: s.repcn,
            len_bp: s.len_bp,
            branch: &branches[s.branch_idx],
            weights: &s.bound_weights,
        })
        .collect();
    let unit = slots.iter().map(|s| s.branch.unit_bp).max().unwrap_or(1);
    let irr_units: Vec<u32> = (frags.anchored_irrs.iter())
        .filter_map(|a| a.irr_repeat_bp.checked_div(unit))
        .collect();
    let (rests, n_past) = judge_slots(&slots, (&frags.enclosing, bounds), &irr_units);
    let longest_sized = (map.iter().zip(margs).zip(&rests))
        .filter(|(_, r)| **r == Rests::Sized)
        .map(|(m, _)| m)
        .max_by_key(|(i, _)| states[**i].repcn);
    let mut open_bp = None;
    let mut alleles = Vec::with_capacity(map.len());
    for (kept, rest) in map.iter().zip(margs).zip(&rests) {
        let ((&si, marg), at_least) = match *rest {
            Rests::Sized => (kept, None),
            Rests::Unbacked => (longest_sized.unwrap_or(kept), None),
            Rests::AtLeast(n) => (kept, Some(n)),
        };
        let (st, fp) = (&states[si], (frags, p));
        let branch = &branches[st.branch_idx];
        let n = at_least.map_or(st.repcn, |n| n.max(branch.min_counted_units));
        let ci = at_least.map_or_else(|| hpd_from_map(marg, st.repcn), |_| (n, n));
        let mut a = materialize_short_allele(locus, branch, (n, ci, None), fp, scratch);
        if at_least.is_some() {
            open_allele(&mut a);
            a.allele_bp = branch.len_bp(n).unwrap_or(a.allele_bp);
            let below = a.allele_bp.saturating_sub(1);
            open_bp = Some(open_bp.map_or(below, |o: u32| o.min(below)));
        }
        alleles.push(a);
    }
    let n = frags.local_count() + n_pairs;
    let longer = open_bp.is_none()
        && (rests.contains(&Rests::Unbacked) || reaches_longer(&p.amplicon, n_past, n));
    (alleles, open_bp, longer)
}

/// Whether the amplicon model can call the locus: some read encloses the tract, or templates with
/// the library's fixed ends bound it (#38). The general model reads those ends as an insert size
/// and called 45/45 the reference length at `GQ` 99; it keeps reads whose ends vary.
fn fixed_end_evidence(
    job: &LocusJob<'_>,
    frags: &ClassifiedFragments,
    p: &ShortModelParams,
) -> bool {
    let bounds = frags.flanking_partials.len() + frags.spanning_pairs.len();
    !frags.enclosing.is_empty()
        || (bounds >= p.sink_gate.no_reads.min_own_reads
            && fixed_ends(job.reads, job.locus, p.min_anchor_bp) != Some(false))
}

pub(crate) fn genotype_amplicon_locus(job: &LocusJob<'_>, profile: &SampleProfile) -> LocusCall {
    if profile.tech.is_long_read() {
        return genotype_long_locus(job, profile);
    }
    if job.ploidy == 0 {
        return job.empty_call();
    }

    let pad = usize::from(job.ref_ctx.has_pad_base);
    let mut scratch =
        DecompScratch::new().with_edge_template(job.ref_ctx.ref_bases.get(pad..).unwrap_or(&[]));
    let p = &profile.short_model;
    let reads = &*without_adapters(job.reads, job.ref_ctx, p);
    let (frags, thin_ratio) =
        reconcile_and_classify_short_capped(reads, job.locus, job.ref_ctx, profile, &mut scratch);
    // ponytail: this fallback drops the locus's own local paired IRRs (an amplicon or Cas9 locus with
    // only pure-repeat pairs reports NoReads); count frags.local_paired_irrs here if that case shows up.
    if !fixed_end_evidence(job, &frags, p) {
        let pre = Some((frags, thin_ratio));
        return genotype_short_locus(job, profile, &AllocatedIrrEvidence::default(), pre);
    }

    // ponytail: the ws-17 opt-in gate is short-read capture/WGS only (it targets capture-artifact
    // partials), so weight-0 classes stay entertained here.
    let branches = select_active_branches(job.locus, &frags, p);
    let alpha = if profile.assay == AssayMode::Amplicon {
        AMPLICON_LENGTH_ALPHA
    } else {
        0.0
    };
    let bounds = Bounds::new(&frags, profile);
    let mut states = build_amplicon_states(&branches, (&frags, &bounds), profile, alpha);
    let pirr_cnt: usize = frags.local_paired_irrs.values().map(BTreeSet::len).sum();
    let n_non_encl = frags.anchored_irrs.len() + pirr_cnt;
    let (map, margs, gq) =
        solve_amplicon_posterior((job.ploidy, p.triploid_top_k), &mut states, n_non_encl);
    let (mut alleles, open_bp, longer) = call_alleles(
        job.locus,
        (&states, &map, &margs),
        (&branches, &frags, &bounds),
        (p, pirr_cnt),
        &mut scratch,
    );
    sort_coupled_alleles(&mut alleles);
    let rmut = evaluate_short_locus_mut(job, &alleles, (profile.assay, profile.pcr, p));
    let mut call = job.finish_call(
        alleles,
        (gq, false),
        rmut,
        frags.to_evidence_counts(pirr_cnt as u64),
    );
    if open_bp.is_some() {
        (call.lower_bound_bp, call.gq) = (open_bp, call.gq.min(p.gc_dropout.lower_bound_max_gq));
    } else if longer {
        flag_longer(&mut call, &p.amplicon);
    }
    let longest = (map.iter().map(|&i| &states[i])).max_by_key(|s| s.len_bp);
    let tails = longest.map_or_else(TailLengths::default, |s| {
        bounds.tail_lengths(&branches[s.branch_idx])
    });
    (p.pass_gq).short_caps(&mut call, profile, (&frags, &tails));
    let none = AllocatedIrrEvidence::default();
    super::read_evidence::short(&mut call, (&frags, &none, job), profile);
    call
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn het_and_hom_of_identical_states_score_equally() {
        // One het rule for every assay: uniform over unordered genotypes (design §4.5 #13).
        let state = |repcn| AmpliconState {
            repcn,
            len_bp: 3 * repcn,
            branch_idx: 0,
            ln_prior: -1.0,
            amp_weight: 1.0,
            encl_probs: vec![0.4, 0.3],
            bound_weights: vec![1.0],
            non_encl_prob: 0.1,
        };
        let states = [state(20), state(21)];
        let het = score_amplicon_tuple(&[0, 1], &states, 2);
        let hom = score_amplicon_tuple(&[0, 0], &states, 2);
        assert!((het - hom).abs() < 1e-12, "het {het} hom {hom}");
    }

    /// Issue #13: a triploid amplicon with reads at 20, 25 and 30 calls all three alleles.
    #[test]
    fn amplicon_triploid_solves_three_distinct_alleles() {
        let read_allele: Vec<u32> = [20, 25, 30].iter().flat_map(|&u| [u; 10]).collect();
        let mut states: Vec<AmpliconState> = [20_u32, 25, 30]
            .iter()
            .map(|&c| AmpliconState {
                repcn: c,
                len_bp: 3 * c,
                branch_idx: 0,
                ln_prior: 0.0,
                amp_weight: 1.0,
                encl_probs: read_allele
                    .iter()
                    .map(|&u| if u == c { 0.9 } else { 1e-4 })
                    .collect(),
                bound_weights: Vec::new(),
                non_encl_prob: 1e-3,
            })
            .collect();
        let (idx, margs, gq) = solve_amplicon_posterior((3, 28), &mut states, 0);
        let got: Vec<u32> = idx.iter().map(|&i| states[i].repcn).collect();
        assert_eq!(got, vec![20, 25, 30]);
        assert_eq!(margs.len(), 3);
        assert!(gq >= 50, "gq {gq}");
    }

    /// The grid's class floor holds in amplicon mode too: a 19-unit `FMR1` tail offers no
    /// `two_AGG` state below the class's 21 units.
    #[test]
    fn amplicon_states_respect_the_class_floor() -> Result<(), String> {
        let path = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/tests/fixtures/fmr1_two_agg_pack.json"
        );
        let json = std::fs::read_to_string(path).map_err(|e| e.to_string())?;
        let locus = crate::catalog::load_pack_json(&json, "hg38").map_err(|e| e.to_string())?;
        let two = locus
            .branches
            .iter()
            .position(|b| b.id == "two_AGG")
            .ok_or("two_AGG")?;
        let tail = crate::genotype::fragment::FlankingPartialFrag {
            ev: None,
            min_units: 19,
            overhang_bp: 57,
            mapq: 60,
            branch_id: "two_AGG".to_owned(),
            segments: Vec::new(),
            from_seg0: true,
            far_llrs: Vec::new(),
            closes_count: false,
            crosses_literal: false,
            branch_lns: Vec::new(),
            class_fit: Vec::new(),
            units: Vec::new(),
            unique_anchor: true,
            open_end: None,
        };
        let frags = ClassifiedFragments {
            flanking_partials: vec![tail],
            ..ClassifiedFragments::default()
        };
        let flank = b"ACGT".repeat(250);
        let window = [flank.as_slice(), &b"CGG".repeat(20), &flank].concat();
        let start = locus.start0 - 1_000;
        let ref_ctx = crate::genotype::types::LocusRefContext::from_window(&locus, start, &window)
            .map_err(|e| e.to_string())?;
        let cfg = crate::genotype::types::GenotypeConfig::default();
        let profile = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &cfg);
        let branches = select_active_branches(&locus, &frags, &profile.short_model);
        let bounds = Bounds::new(&frags, &profile);
        let (evidence, alpha) = ((&frags, &bounds), AMPLICON_LENGTH_ALPHA);
        let states = build_amplicon_states(&branches, evidence, &profile, alpha);
        let below: Vec<u32> = states
            .iter()
            .filter(|s| branches[s.branch_idx].branch_idx == Some(two))
            .map(|s| s.repcn)
            .filter(|&c| c < locus.branches[two].count_floor())
            .collect();
        assert!(
            states
                .iter()
                .any(|s| branches[s.branch_idx].branch_idx == Some(two))
        );
        assert!(
            below.is_empty(),
            "two_AGG states below its floor: {below:?}"
        );
        Ok(())
    }

    #[test]
    fn collapsed_enclosing_columns_match_uncollapsed_and_are_order_invariant() {
        use crate::rng::RngStream;
        // 4 groups >= 16 (850, 850, 120, 120), 1 group == 15 (stays uncollapsed), 45 unique reads.
        let mut obs: Vec<(u32, f64)> = Vec::with_capacity(2_000);
        obs.extend(std::iter::repeat_n((20, 1.0), 850));
        obs.extend(std::iter::repeat_n((25, 1.0), 850));
        obs.extend(std::iter::repeat_n((19, 1.0), 120));
        obs.extend(std::iter::repeat_n((24, 1.0), 120));
        obs.extend(std::iter::repeat_n((21, 1.0), 15));
        for i in 0..45_u32 {
            obs.push((20 + (i % 6), 0.99 - f64::from(i) * 1e-3));
        }
        let mk_states = |reads: &[(u32, f64)]| -> Vec<AmpliconState> {
            (18_u32..=27)
                .map(|c| AmpliconState {
                    repcn: c,
                    len_bp: 3 * c,
                    branch_idx: 0,
                    ln_prior: -0.02 * f64::from(c),
                    amp_weight: (-AMPLICON_LENGTH_ALPHA * f64::from(3 * c)).exp(),
                    encl_probs: reads
                        .iter()
                        .map(|&(u, fit)| {
                            let st = match u.abs_diff(c) {
                                0 => 0.88,
                                1 => 0.05,
                                2 => 0.01,
                                _ => 1e-4,
                            };
                            fit * st
                        })
                        .collect(),
                    bound_weights: vec![0.4, 0.2],
                    non_encl_prob: 1e-3,
                })
                .collect()
        };
        let orig = mk_states(&obs);
        let mut col_states = orig.clone();
        let collapsed = collapse_enclosing_columns(&mut col_states);
        assert_eq!(collapsed.mults.len(), 4);
        assert_eq!(col_states[0].encl_probs.len(), 60);

        for tuple in [&[2_usize][..], &[2, 7][..], &[2, 2][..], &[1, 2, 7][..]] {
            let want = score_amplicon_tuple(tuple, &orig, 12);
            let got = score_amplicon_tuple_collapsed(tuple, &col_states, &collapsed, 12);
            assert!(
                (got - want).abs() <= 1e-11 * want.abs().max(1.0),
                "tuple {tuple:?}: got {got} vs want {want}"
            );
        }
        // Order invariance across shuffled reads.
        let mut shuffled = obs;
        let mut rng = RngStream::new(99, "amp-collapse-shuffle");
        for i in (1..shuffled.len()).rev() {
            let j = usize::try_from(rng.below(i as u64 + 1)).unwrap_or(0);
            shuffled.swap(i, j);
        }
        let mut shuf_states = mk_states(&shuffled);
        let shuf_col = collapse_enclosing_columns(&mut shuf_states);
        let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        assert_eq!(bits(&collapsed.mults), bits(&shuf_col.mults));
        assert_eq!(bits(&collapsed.probs), bits(&shuf_col.probs));
    }
}
