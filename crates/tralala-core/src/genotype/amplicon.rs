//! `Amplicon` and `Cas9` fixed-molecule genotyper (`Opus C6`).

use std::collections::{BTreeMap, BTreeSet};

use crate::automaton::DecompScratch;
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::fragment::{ClassifiedFragments, EnclosingFrag, reconcile_and_classify_short};
use crate::genotype::long::genotype_long_locus;
use crate::genotype::short::{AllocatedIrrEvidence, genotype_short_locus};
use crate::genotype::short_grid::{ActiveBranch, materialize_short_allele, select_active_branches};
use crate::genotype::short_rates::stutter_probs_7;
use crate::genotype::types::{
    AssayMode, EvidenceCounts, LocusCall, LocusJob, sort_coupled_alleles,
};
use crate::num::{f64_to_u32_clamped, logsumexp, u32_to_f64, usize_to_f64};
use crate::repeat_mut::evaluate_short_locus_mut;

const AMPLICON_LENGTH_ALPHA: f64 = 1.5e-4;
const CHIMERA_PI: f64 = 0.02;
const CHIMERA_UNIFORM_PROB: f64 = 1e-3;

struct AmpliconState {
    repcn: u32,
    len_bp: u32,
    branch_idx: usize,
    ln_prior: f64,
    amp_weight: f64,
    encl_probs: Vec<f64>,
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
    let cand_bp = branch.len_bp(repcn).unwrap_or(repcn * branch.unit_bp);
    if cand_bp > f.eff_read_len.saturating_sub(16) {
        return 1e-5;
    }
    let delta = i64::from(obs_c) - i64::from(repcn);
    let st = if (-3..=3).contains(&delta) {
        let probs = stutter_probs_7(repcn, branch.min_counted_units, profile.pcr);
        probs[usize::try_from(delta + 3).unwrap_or(3)]
    } else {
        1e-4
    };
    rel_fit * st
}

fn build_amplicon_states(
    branches: &[ActiveBranch],
    frags: &ClassifiedFragments,
    profile: &SampleProfile,
    alpha: f64,
) -> Vec<AmpliconState> {
    let mut states = Vec::new();
    let r_cap = f64_to_u32_clamped(profile.mean_read_len).saturating_sub(18);

    for (b_i, b) in branches.iter().enumerate() {
        let mut units: BTreeSet<u32> = BTreeSet::new();
        for e in &frags.enclosing {
            let c0 = e.best_decomp.repcn.max(b.min_counted_units);
            for c in c0.saturating_sub(3).max(b.min_counted_units)..=(c0 + 3) {
                units.insert(c);
            }
        }
        for fp in &frags.flanking_partials {
            let c0 = fp.min_units.max(b.min_counted_units);
            units.insert(c0);
            units.insert(c0 + 10);
        }
        if !frags.anchored_irrs.is_empty() || !frags.local_paired_irrs.is_empty() {
            let exp_c = f64_to_u32_clamped(u32_to_f64(r_cap) / u32_to_f64(b.unit_bp.max(1))) + 30;
            for step in 0..8 {
                units.insert(exp_c + step * 25);
            }
        }
        if units.is_empty() {
            units.insert(b.min_counted_units + 10);
        }

        for c in units {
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
                    non_encl_prob,
                });
            }
        }
    }
    states.sort_by_key(|s| (s.repcn, s.len_bp, s.branch_idx));
    states
}

fn score_amplicon_tuple(indices: &[usize], states: &[AmpliconState], n_non_encl: usize) -> f64 {
    let w_sum: f64 = indices
        .iter()
        .map(|&i| states[i].amp_weight)
        .sum::<f64>()
        .max(1e-12);
    let mut ll = 0.0_f64;
    for &i in indices {
        ll += 0.15 * states[i].ln_prior;
    }
    let n_encl = states.first().map_or(0, |s| s.encl_probs.len());
    for r_i in 0..n_encl {
        let mut sig = 0.0_f64;
        for &g_i in indices {
            sig += (states[g_i].amp_weight / w_sum) * states[g_i].encl_probs[r_i];
        }
        let mix = (1.0 - CHIMERA_PI).mul_add(sig, CHIMERA_PI * CHIMERA_UNIFORM_PROB);
        ll += mix.max(1e-300).ln();
    }
    if n_non_encl > 0 {
        let mut sig_ne = 0.0_f64;
        for &g_i in indices {
            sig_ne += (states[g_i].amp_weight / w_sum) * states[g_i].non_encl_prob;
        }
        let mix_ne = (1.0 - CHIMERA_PI).mul_add(sig_ne, CHIMERA_PI * CHIMERA_UNIFORM_PROB);
        ll += usize_to_f64(n_non_encl) * mix_ne.max(1e-300).ln();
    }
    ll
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
    ploidy: usize,
    states: &[AmpliconState],
    n_non_encl: usize,
) -> (Vec<usize>, Vec<BTreeMap<u32, f64>>, u32) {
    if ploidy == 3 {
        return solve_amplicon_triploid(states, n_non_encl);
    }
    if ploidy == 1 {
        let scores: Vec<f64> = (0..states.len())
            .map(|i| score_amplicon_tuple(&[i], states, n_non_encl))
            .collect();
        let lse = logsumexp(&scores);
        let mut bi = 0_usize;
        let mut m0 = BTreeMap::new();
        for (i, &s) in scores.iter().enumerate() {
            if s > scores[bi] {
                bi = i;
            }
            *m0.entry(states[i].repcn).or_insert(0.0) += (s - lse).exp();
        }
        let mp = m0.get(&states[bi].repcn).copied().unwrap_or(1.0);
        let q = f64_to_u32_clamped((-10.0 * (1.0 - mp).clamp(1e-10, 1.0).log10()).round()).min(99);
        return (vec![bi], vec![m0], q);
    }

    let m = states.len();
    let mut pairs: Vec<(usize, usize, f64)> = Vec::with_capacity((m * (m + 1)) >> 1);
    let mut best_k = 0_usize;
    for i in 0..m {
        for j in i..m {
            let s = score_amplicon_tuple(&[i, j], states, n_non_encl);
            if pairs.is_empty() || s > pairs[best_k].2 {
                best_k = pairs.len();
            }
            pairs.push((i, j, s));
        }
    }
    let lse = logsumexp(&pairs.iter().map(|x| x.2).collect::<Vec<_>>());
    let mut m1 = BTreeMap::new();
    let mut m2 = BTreeMap::new();
    let (bi, bj, _) = pairs[best_k];
    let mut map_p = 0.0_f64;
    for &(i, j, s) in &pairs {
        let p = (s - lse).exp();
        *m1.entry(states[i].repcn).or_insert(0.0) += p;
        *m2.entry(states[j].repcn).or_insert(0.0) += p;
        if (states[i].repcn, states[j].repcn) == (states[bi].repcn, states[bj].repcn) {
            map_p += p;
        }
    }
    let q = f64_to_u32_clamped((-10.0 * (1.0 - map_p).clamp(1e-10, 1.0).log10()).round()).min(99);
    (vec![bi, bj], vec![m1, m2], q)
}

/// Triploid: every sorted triple over the 28 states with the highest haploid posterior.
fn solve_amplicon_triploid(
    states: &[AmpliconState],
    n_non_encl: usize,
) -> (Vec<usize>, Vec<BTreeMap<u32, f64>>, u32) {
    let (_, single, _) = solve_amplicon_posterior(1, states, n_non_encl);
    let p1 = |i: usize| single[0].get(&states[i].repcn).copied().unwrap_or(0.0);
    let mut ranked: Vec<usize> = (0..states.len()).collect();
    ranked.sort_by(|&a, &b| p1(b).total_cmp(&p1(a)));
    ranked.truncate(28);
    ranked.sort_unstable();
    let mut triples: Vec<([usize; 3], f64)> = Vec::new();
    for (ai, &i) in ranked.iter().enumerate() {
        for (aj, &j) in ranked.iter().enumerate().skip(ai) {
            for &k in ranked.iter().skip(aj) {
                triples.push((
                    [i, j, k],
                    score_amplicon_tuple(&[i, j, k], states, n_non_encl),
                ));
            }
        }
    }
    let Some(&first) = triples.first() else {
        return (Vec::new(), vec![BTreeMap::new(); 3], 0);
    };
    let best = triples
        .iter()
        .fold(first, |b, &t| if t.1 > b.1 { t } else { b })
        .0;
    let lse = logsumexp(&triples.iter().map(|t| t.1).collect::<Vec<_>>());
    let repcns = |t: [usize; 3]| t.map(|i| states[i].repcn);
    let mut ms = vec![BTreeMap::new(); 3];
    let mut map_p = 0.0_f64;
    for &(t, s) in &triples {
        let p = (s - lse).exp();
        for (m, &i) in ms.iter_mut().zip(&t) {
            *m.entry(states[i].repcn).or_insert(0.0) += p;
        }
        // Merge branch-split states by repeat count, as the diploid GQ does.
        if repcns(t) == repcns(best) {
            map_p += p;
        }
    }
    let q = f64_to_u32_clamped((-10.0 * (1.0 - map_p).clamp(1e-10, 1.0).log10()).round()).min(99);
    (best.to_vec(), ms, q)
}

/// Genotypes fixed-molecule `Amplicon` (`alpha = 1.5e-4`) and `Cas9` (`alpha = 0.0`) assays (`Opus C6`).
pub(crate) fn genotype_amplicon_locus(job: &LocusJob<'_>, profile: &SampleProfile) -> LocusCall {
    if profile.tech.is_long_read() {
        return genotype_long_locus(job, profile);
    }
    if job.ploidy == 0 {
        return job.empty_call();
    }

    let mut scratch = DecompScratch::new();
    let frags =
        reconcile_and_classify_short(job.reads, job.locus, job.ref_ctx, profile, &mut scratch);
    if frags.enclosing.is_empty() {
        return genotype_short_locus(job, profile, &AllocatedIrrEvidence::default(), None);
    }

    let branches = select_active_branches(job.locus, &frags);
    let alpha = if profile.assay == AssayMode::Amplicon {
        AMPLICON_LENGTH_ALPHA
    } else {
        0.0
    };
    let states = build_amplicon_states(&branches, &frags, profile, alpha);
    let pirr_cnt: usize = frags.local_paired_irrs.values().map(BTreeSet::len).sum();
    let n_non_encl = frags.anchored_irrs.len() + pirr_cnt;
    let (win_indices, margs, gq) = solve_amplicon_posterior(job.ploidy, &states, n_non_encl);

    let mut alleles = Vec::with_capacity(job.ploidy);
    for (slot, &si) in win_indices.iter().enumerate() {
        let st = &states[si];
        let ci = hpd_from_map(&margs[slot], st.repcn);
        alleles.push(materialize_short_allele(
            job.locus,
            &branches[st.branch_idx],
            (st.repcn, ci),
            &frags,
            &mut scratch,
        ));
    }
    sort_coupled_alleles(&mut alleles);
    let rmut = evaluate_short_locus_mut(
        job.locus,
        job.reads,
        &alleles,
        job.ploidy,
        (profile.assay, profile.pcr),
    );
    let counts = EvidenceCounts {
        enclosing: u32::try_from(frags.enclosing.len()).unwrap_or(u32::MAX),
        spanning_pairs: u32::try_from(frags.spanning_pairs.len()).unwrap_or(u32::MAX),
        flanking_partial: u32::try_from(frags.flanking_partials.len()).unwrap_or(u32::MAX),
        anchored_irr: u32::try_from(frags.anchored_irrs.len()).unwrap_or(u32::MAX),
        paired_irr: u32::try_from(pirr_cnt).unwrap_or(u32::MAX),
        censored_long: 0,
    };
    job.finish_call(alleles, (gq, false), rmut, counts)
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
        let states: Vec<AmpliconState> = [20_u32, 25, 30]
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
                non_encl_prob: 1e-3,
            })
            .collect();
        let (idx, margs, gq) = solve_amplicon_posterior(3, &states, 0);
        let got: Vec<u32> = idx.iter().map(|&i| states[i].repcn).collect();
        assert_eq!(got, vec![20, 25, 30]);
        assert_eq!(margs.len(), 3);
        assert!(gq >= 50, "gq {gq}");
    }
}
