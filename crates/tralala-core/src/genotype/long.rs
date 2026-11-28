//! Long-read `EM`-phased, indel-debiased, right-censored-rescued, and somatic genotyper (`Opus I4`).

use std::collections::BTreeSet;

use crate::automaton::{
    ConsensusRead, DecompScratch, DecompositionResult, build_motif_guided_consensus,
    decompose_slice, decompose_slice_for_branch, decompose_slice_with_spans,
};
use crate::catalog::LocusSpec;
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::flank_realign::FlankRealignMode;
use crate::genotype::fragment_anchor::{
    FlankRepeatMemo, ReadAnchorHit, best_irr_motif_purity, locate_read_anchors_memo,
};
use crate::genotype::long_phase::{
    PhaseAssignment, SpanningLongObs, phase_diploid_spanning, populate_flank_snv_calls,
    tech_unit_sd,
};
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::{
    CalledAllele, EvidenceCounts, LocusCall, LocusJob, RawReadRecord, TechMode, UnitSpread,
    sort_coupled_alleles,
};
use crate::num::{f64_to_u32_clamped, logsumexp, stride_keep, u32_to_f64, usize_to_f64};
use crate::repeat_mut::{LongMutEvalEnv, evaluate_long_repeat_mut};

#[path = "long_censored.rs"]
pub(crate) mod censored;
use censored::rescue_censored_allele;
#[path = "long_gq.rs"]
pub(crate) mod gq;
#[path = "long_half_unit.rs"]
mod half_unit;
#[path = "long_single.rs"]
mod single;
use single::{
    censored_confirms, flag_censored_size, flag_single_read_allele, homozygous_or_single_read,
    long_scratch,
};
#[path = "long_support.rs"]
mod support;
use support::{cluster_modal_branch, supported_split};

const MIN_CENSORED_TAIL_BP: usize = 150;

#[derive(Debug, Clone)]
struct CensoredLongObs {
    tail_bp: u32,
    min_units: u32,
    branch_id: String,
    cpg_meth: Option<f32>,
    ev: Option<crate::genotype::read_evidence::ReadEvidence>,
}

fn try_extract_censored_obs(
    hit: &ReadAnchorHit,
    read: &RawReadRecord,
    (locus, p): (&LocusSpec, &ShortModelParams),
    scratch: &mut DecompScratch,
) -> Option<CensoredLongObs> {
    let (t_seq, t_qual) = match (hit.left_end, hit.right_start) {
        (Some(le), None) if hit.seq_plus.len().saturating_sub(le) >= MIN_CENSORED_TAIL_BP => {
            (&hit.seq_plus[le..], hit.qual_plus.get(le..))
        }
        (None, Some(rs)) if rs >= MIN_CENSORED_TAIL_BP => {
            (&hit.seq_plus[..rs], hit.qual_plus.get(..rs))
        }
        _ => return None,
    };
    let qs = t_qual.filter(|q| q.len() == t_seq.len());
    let dec = decompose_slice(locus, t_seq, qs, true, scratch);
    if !is_repeat_like(dec.purity, t_seq, (locus, p)) {
        return None;
    }
    let (t_seq, dec) = trim_censored_tail(
        (t_seq, qs, dec),
        hit.left_end.is_some(),
        (locus, p),
        scratch,
    )?;
    let raw_u =
        f64_to_u32_clamped(usize_to_f64(t_seq.len()) / u32_to_f64(locus.primary_motif_len.max(1)));
    Some(CensoredLongObs {
        ev: censored::evidence(
            hit,
            (t_seq, dec.repcn.max(raw_u), &dec),
            (locus, p),
            scratch,
        ),
        tail_bp: u32::try_from(t_seq.len()).unwrap_or(0),
        min_units: dec.repcn.max(raw_u),
        branch_id: dec.branch_id,
        cpg_meth: read.cpg_meth,
    })
}

/// `(tail, decomposition)` cut by [`censored::trimmed_tail_len`] (re-decomposed when cut);
/// `None` when under [`MIN_CENSORED_TAIL_BP`] remains.
fn trim_censored_tail<'a>(
    (t_seq, qs, dec): (&'a [u8], Option<&[u8]>, DecompositionResult),
    at_start: bool,
    (locus, p): (&LocusSpec, &ShortModelParams),
    scratch: &mut DecompScratch,
) -> Option<(&'a [u8], DecompositionResult)> {
    let n = t_seq.len();
    let keep = censored::trimmed_tail_len(
        t_seq,
        at_start,
        &locus.motifs_ref_oriented,
        p.long_censored,
        |r| {
            let (w, q) = (&t_seq[r.clone()], qs.and_then(|q| q.get(r)));
            let purity = decompose_slice(locus, w, q, true, scratch).purity;
            is_repeat_like(purity, w, (locus, p))
        },
    );
    if keep >= n {
        return Some((t_seq, dec));
    }
    if keep < MIN_CENSORED_TAIL_BP {
        return None;
    }
    let kept = if at_start { 0..keep } else { n - keep..n };
    let (seq, quals) = (&t_seq[kept.clone()], qs.and_then(|q| q.get(kept)));
    Some((seq, decompose_slice(locus, seq, quals, true, scratch)))
}

/// Grammar purity >= `overflow_gap_min_decomp_purity` or an `IRR`-like motif purity >= 0.78.
fn is_repeat_like(
    decomp_purity: f64,
    slice: &[u8],
    (locus, p): (&LocusSpec, &ShortModelParams),
) -> bool {
    decomp_purity >= p.overflow_gap_min_decomp_purity
        || best_irr_motif_purity(slice, locus, p.purity_phase_window_bp)
            .is_some_and(|(_, q)| q >= 0.78)
}

fn extract_long_observations(
    job: &LocusJob<'_>,
    profile: &SampleProfile,
    scratch: &mut DecompScratch,
) -> (Vec<SpanningLongObs>, Vec<CensoredLongObs>) {
    let mut spanning = Vec::new();
    let mut censored = Vec::new();
    let memo = FlankRepeatMemo::default();
    // Flank realigner `on` is short-read only (#53): long reads keep their hard junctions.
    let mut short_model = profile.short_model;
    if short_model.flank_realign.mode == FlankRealignMode::On {
        short_model.flank_realign.mode = FlankRealignMode::Off;
    }
    let contig = super::background::locus_contig(job.reads, job.locus);

    for (r_idx, r) in job.reads.iter().enumerate() {
        if !SampleProfile::should_retain_read(r, profile.assay) || r.is_supplementary() {
            continue;
        }

        let hit =
            locate_read_anchors_memo(r, job.ref_ctx, (job.locus, &short_model, &memo, contig));
        if let (Some(le), Some(rs)) = (hit.left_end, hit.right_start)
            && le <= rs
        {
            let rep_seq = hit.seq_plus[le..rs].to_vec();
            let rep_qual = if rs <= hit.qual_plus.len() {
                hit.qual_plus[le..rs].to_vec()
            } else {
                vec![30; rep_seq.len()]
            };
            let (decomp, unit_spans) =
                decompose_slice_with_spans(job.locus, &rep_seq, Some(&rep_qual), scratch);
            // Short slices (contractions) carry too few units to judge purity.
            let p = &profile.short_model;
            if rep_seq.len() >= 30 && !is_repeat_like(decomp.purity, &rep_seq, (job.locus, p)) {
                continue;
            }
            let ev = censored::span_evidence(
                &hit,
                (le, rs),
                (&decomp, &unit_spans),
                (job.locus, p),
                scratch,
            );
            spanning.push(SpanningLongObs {
                ev,
                read_idx: r_idx,
                repeat_seq: rep_seq,
                repeat_qual: rep_qual,
                decomp,
                unit_spans,
                hp: r.hp,
                cpg_meth: r.cpg_meth,
                snv_calls: Vec::new(),
            });
        } else if !r.off_target
            && let Some(c_obs) =
                try_extract_censored_obs(&hit, r, (job.locus, &profile.short_model), scratch)
        {
            censored.push(c_obs);
        }
    }

    (spanning, censored)
}

fn estimate_somatic_sd(units_sorted: &[u32], (tech, p): (TechMode, &ShortModelParams)) -> f64 {
    if units_sorted.len() < 4 {
        return 0.0;
    }
    let slice = if units_sorted.len() >= 10 {
        #[expect(clippy::integer_division, reason = "10% symmetric outlier trimming")]
        let trim = units_sorted.len() / 10;
        &units_sorted[trim..units_sorted.len() - trim]
    } else {
        units_sorted
    };
    let n_f = usize_to_f64(slice.len());
    let mean: f64 = slice.iter().map(|&u| u32_to_f64(u)).sum::<f64>() / n_f;
    let var_obs: f64 = slice
        .iter()
        .map(|&u| (u32_to_f64(u) - mean).powi(2))
        .sum::<f64>()
        / (n_f - 1.0).max(1.0);
    // A few gross outliers (truncated reads with a false far-flank anchor, ZNF713 367/535 among
    // 1667s) must not make a germline cluster somatic: cap the sd at a multiple of 1.4826 * MAD.
    let med = u32_to_f64(units_sorted[units_sorted.len() >> 1]);
    let mut dev: Vec<f64> = units_sorted
        .iter()
        .map(|&u| (u32_to_f64(u) - med).abs())
        .collect();
    dev.sort_unstable_by(f64::total_cmp);
    let robust_sd = 1.4826 * dev[dev.len() >> 1] * p.long_somatic_mad_cap;
    // Only when the reads past the cap are few: a majority on one count (MAD 0) under a real
    // somatic tail keeps its spread. A read within the cap's multiple of the tech sd is noise,
    // not past it (tbciiont 7x4 + 5 + 10: the 5 kept sd 1.9 and the 10 pulled 4 to 5).
    let cut = robust_sd.max(p.long_somatic_mad_cap * tech_unit_sd(med, tech));
    let past = usize_to_f64(dev.iter().filter(|&&d| d > cut).count());
    let capped = past <= p.long_somatic_mad_cap_max_outlier_share * usize_to_f64(dev.len());
    let var_obs = if capped {
        var_obs.min(robust_sd * robust_sd)
    } else {
        var_obs
    };
    let var_tech = tech_unit_sd(mean, tech).powi(2);
    (var_obs - var_tech).max(0.0).sqrt()
}

fn hpd_from_candidates(cands: &[u32], lls: &[f64], best_c: u32) -> (u32, u32) {
    let lse = logsumexp(lls);
    let mut ranked: Vec<(u32, f64)> = cands
        .iter()
        .zip(lls)
        .map(|(&c, &ll)| (c, (ll - lse).exp()))
        .collect();
    ranked.sort_by(|a, b| b.1.total_cmp(&a.1));
    let mut acc = 0.0_f64;
    let mut ci_lo = best_c;
    let mut ci_hi = best_c;
    for (c, p) in ranked {
        ci_lo = ci_lo.min(c);
        ci_hi = ci_hi.max(c);
        acc += p;
        if acc >= 0.95 {
            break;
        }
    }
    (ci_lo, ci_hi)
}

fn debiased_germline_units_and_ci<T: Copy + Into<f64>>(
    units_sorted: &[T],
    som_sd: f64,
    (tech, p): (TechMode, &ShortModelParams),
) -> (u32, (u32, u32)) {
    let slice = if units_sorted.len() >= 10 {
        #[expect(clippy::integer_division, reason = "symmetric 10% outlier trim")]
        let trim = units_sorted.len() / 10;
        &units_sorted[trim..units_sorted.len() - trim]
    } else {
        units_sorted
    };
    let lo_cand = f64_to_u32_clamped(slice[0].into().floor()).saturating_sub(2);
    let hi_cand = f64_to_u32_clamped(slice[slice.len() - 1].into().ceil()).saturating_add(4);
    let mut cands = Vec::with_capacity((hi_cand - lo_cand + 1) as usize);
    let mut lls = Vec::with_capacity(cands.capacity());
    let mut best_i = 0_usize;
    // One sd at the data's median: a per-candidate sd(c) adds a -ln sd(c) pull of ~kappa^2 * c
    // units toward shorter counts (ONT -1 unit at ~1667 units, lr2o very_long).
    let sd = tech_unit_sd(slice[slice.len() >> 1].into(), tech).hypot(som_sd);

    // Reads of a c-unit allele average c + slip * (2 * share - 1), at most one slip per read.
    let skew = 2.0_f64.mul_add(p.long_stutter_expansion_share, -1.0);
    for c in lo_cand..=hi_cand {
        let slip = (p.long_stutter_per_unit * u32_to_f64(c)).min(1.0);
        let exp_u = slip.mul_add(skew, u32_to_f64(c));
        // Symmetric around the count plus that shift (real HG002 in-repeat reads show no length-proportional
        // bias, so the former flank-indel beta scaling only shifted long alleles, #16); the split normal (1.45/0.85 sd) let a
        // longer mean absorb shorter reads (+1 bias, 1-unit hets collapsed; arm L1a).
        let mut ll = 0.0_f64;
        for &obs_u in slice {
            let z = ((obs_u.into() - exp_u) / sd).abs().min(6.0);
            ll -= 0.5 * z * z;
        }
        if lls.is_empty() || ll > lls[best_i] {
            best_i = lls.len();
        }
        cands.push(c);
        lls.push(ll);
    }
    let best_c = cands[best_i];
    let ci = hpd_from_candidates(&cands, &lls, best_c);
    (best_c, ci)
}

fn try_cluster_consensus(
    cluster: &[&SpanningLongObs],
    locus: &LocusSpec,
    win_b_idx: usize,
    target_with_ci: (u32, (u32, u32)),
    scratch: &mut DecompScratch,
) -> Option<CalledAllele> {
    if win_b_idx >= locus.branches.len() {
        return None;
    }
    let (target_u, ci) = target_with_ci;
    let cons_reads: Vec<ConsensusRead<'_>> = cluster
        .iter()
        .filter(|o| o.decomp.branch_idx == win_b_idx)
        .map(|o| ConsensusRead {
            seq_ref_plus: &o.repeat_seq,
            quals_ref_plus: Some(&o.repeat_qual),
        })
        .collect();
    let cons =
        build_motif_guided_consensus(locus, win_b_idx, target_u, &cons_reads, scratch).ok()?;
    let dec = decompose_slice_for_branch(
        locus,
        win_b_idx,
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
        branch_id: locus.branches[win_b_idx].id.clone(),
        alt_seq: Some(cons.seq_ref_plus),
        class_resolved: true,
        purity: Some(dec.purity),
        somatic_sd: None,
        cpg_meth: None,
        spread: None,
        km_sized: false,
    })
}

fn call_spanning_cluster(
    cluster: &[&SpanningLongObs],
    locus: &LocusSpec,
    profile: &SampleProfile,
    scratch: &mut DecompScratch,
) -> CalledAllele {
    let tp = (profile.tech, &profile.short_model);
    let mut units_sorted: Vec<u32> = cluster.iter().map(|o| o.decomp.repcn).collect();
    units_sorted.sort_unstable();

    let som_sd = estimate_somatic_sd(&units_sorted, tp);
    let (target_u, ci) = if som_sd >= 2.8 && cluster.len() >= 4 {
        let n = units_sorted.len();
        let med = units_sorted[(n - 1) >> 1].midpoint(units_sorted[n >> 1]);
        let half_ci =
            f64_to_u32_clamped((2.0 * som_sd / usize_to_f64(cluster.len()).sqrt()).ceil()).max(1);
        (med, (med.saturating_sub(half_ci), med + half_ci))
    } else {
        let units = half_unit::sorted_credited(cluster, (locus, tp.1), scratch);
        debiased_germline_units_and_ci(&units, som_sd, tp)
    };

    let (win_b_idx, win_b_id) = cluster_modal_branch(cluster);
    let meth_vals: Vec<f64> = cluster
        .iter()
        .filter_map(|o| o.cpg_meth.map(|m| f64::from(m.clamp(0.0, 1.0))))
        .collect();
    let cpg_meth = (!meth_vals.is_empty())
        .then(|| meth_vals.iter().sum::<f64>() / usize_to_f64(meth_vals.len()));
    let som_opt = (som_sd >= 1.0).then_some(som_sd);

    if let Some(mut allele) =
        try_cluster_consensus(cluster, locus, win_b_idx, (target_u, ci), scratch)
    {
        allele.somatic_sd = som_opt;
        allele.cpg_meth = cpg_meth;
        allele.spread = UnitSpread::from_sorted(&units_sorted);
        return allele;
    }

    let medoid = cluster
        .iter()
        .min_by_key(|o| o.decomp.repcn.abs_diff(target_u))
        .copied()
        .unwrap_or(cluster[0]);
    CalledAllele {
        repcn: target_u,
        ci_lo: ci.0.min(target_u),
        ci_hi: ci.1.max(target_u),
        allele_bp: medoid.decomp.allele_bp,
        motif_counts: medoid.decomp.motif_counts.clone(),
        branch_id: win_b_id.to_owned(),
        alt_seq: Some(medoid.repeat_seq.clone()),
        class_resolved: true,
        purity: Some(medoid.decomp.purity),
        somatic_sd: som_opt,
        cpg_meth,
        spread: UnitSpread::from_sorted(&units_sorted),
        km_sized: false,
    }
}

fn solve_polyploid_long(
    job: &LocusJob<'_>,
    spanning: &[SpanningLongObs],
    censored: &[CensoredLongObs],
    profile: &SampleProfile,
) -> (Vec<CalledAllele>, u32, PhaseAssignment) {
    let mut scratch = long_scratch(profile);
    let phase = phase_diploid_spanning(
        spanning,
        job.locus,
        job.sex,
        (profile.tech, profile.assay),
        &profile.short_model,
    );
    let mode = (profile.assay, &profile.short_model);
    let widen = (job.ploidy, job.locus, &profile.short_model);
    if let Some((c0, c1)) = supported_split(spanning, &phase, mode) {
        let a0 = call_spanning_cluster(&c0, job.locus, profile, &mut scratch);
        let a1 = call_spanning_cluster(&c1, job.locus, profile, &mut scratch);
        let (major, minor) = if c1.len() > c0.len() {
            (a1, a0)
        } else {
            (a0, a1)
        };
        // Censored reads past both spanning alleles need an allele neither explains (issue
        // #20); a minor cluster a few units below (stutter, PCR-favoured short product) yields
        // to it, one farther below is an allele (ws-19 dm1fold 5/500).
        // A longer minor cluster is the expansion itself, measured by spanning reads: keep
        // it (lr2n very_long 3/417 was called 3/594 when it yielded to overshooting reads).
        let minor_is_stutter = censored::is_stutter_of(&minor, &major, &profile.short_model);
        let (mut out, gq) =
            if minor_is_stutter && censored_expansion_supported(censored, &major, spanning.len()) {
                let a_exp = rescue_censored_allele(censored, job.locus, profile, job.ploidy);
                (vec![major, a_exp], 55)
            } else {
                (vec![major, minor], phase.gq)
            };
        censored::widen_to_censored(&mut out, (spanning, censored), widen);
        return (out, gq, phase);
    }

    let refs: Vec<&SpanningLongObs> = spanning.iter().collect();
    let a_norm = call_spanning_cluster(&refs, job.locus, profile, &mut scratch);
    if job.ploidy >= 2 && censored_expansion_supported(censored, &a_norm, spanning.len()) {
        let a_exp = rescue_censored_allele(censored, job.locus, profile, job.ploidy);
        let mut out = expanded_spanners_to_censored(&refs, (a_norm, a_exp), profile, job.locus);
        censored::widen_to_censored(&mut out, (spanning, censored), widen);
        (out, 55, phase)
    } else {
        homozygous_or_single_read(job, spanning, a_norm, profile, phase)
    }
}

/// More than 12 units past the spanning call: a read of an expansion, not of that allele.
fn past_call(units: u32, a_norm: &CalledAllele) -> bool {
    units > a_norm.repcn.saturating_add(12)
}

/// At least two censored reads reaching past the spanning call ([`past_call`]), and >=20% as many
/// censored as spanning reads, signal an expansion too long for reads to span (`FMR1`, `C9orf72`).
fn censored_expansion_supported(
    censored: &[CensoredLongObs],
    a_norm: &CalledAllele,
    n_spanning: usize,
) -> bool {
    let max_cens_u = censored.iter().map(|c| c.min_units).max().unwrap_or(0);
    censored.len() >= 2 && past_call(max_cens_u, a_norm) && censored.len() * 5 >= n_spanning
}

/// `[normal, censored expansion]`, with spanning reads past the normal call (too few for a phase
/// cluster: somatic spread, ws-18 ONT C9) moved from the normal allele's spread and methylation
/// to the expansion's spread (`ALLR`/`SD`), its size raised to their floor (`join_spanners`), or
/// sized by them from [`censored::LongCensoredParams::spanners_to_size`] spanners on.
fn expanded_spanners_to_censored(
    refs: &[&SpanningLongObs],
    (a_norm, mut a_exp): (CalledAllele, CalledAllele),
    profile: &SampleProfile,
    locus: &LocusSpec,
) -> Vec<CalledAllele> {
    let (exp, norm): (Vec<&SpanningLongObs>, Vec<&SpanningLongObs>) = refs
        .iter()
        .partition(|o| past_call(o.decomp.repcn, &a_norm));
    if exp.is_empty() || norm.is_empty() {
        return vec![a_norm, a_exp];
    }
    let a_norm = call_spanning_cluster(&norm, locus, profile, &mut long_scratch(profile));
    if exp.len() >= profile.short_model.long_censored.spanners_to_size {
        // Spanned (ws-27): sized by its spanners; censored tails (fold-backs) only widen the CI.
        let mut a = call_spanning_cluster(&exp, locus, profile, &mut long_scratch(profile));
        a.ci_hi = a.ci_hi.max(a_exp.repcn);
        return vec![a_norm, a];
    }
    let mut units: Vec<u32> = exp.iter().map(|o| o.decomp.repcn).collect();
    units.sort_unstable();
    let unit = (locus.primary_motif_len, &profile.short_model);
    censored::join_spanners(&mut a_exp, &units, unit);
    vec![a_norm, a_exp]
}

/// Haploid call; a supported censored expansion wins over short spanning reads (size mosaics).
fn solve_haploid_long(
    job: &LocusJob<'_>,
    spanning: &[SpanningLongObs],
    censored: &[CensoredLongObs],
    profile: &SampleProfile,
) -> (Vec<CalledAllele>, u32) {
    let mut scratch = long_scratch(profile);
    let refs: Vec<&SpanningLongObs> = spanning.iter().collect();
    let a = call_spanning_cluster(&refs, job.locus, profile, &mut scratch);
    if censored_expansion_supported(censored, &a, spanning.len()) {
        return (
            vec![rescue_censored_allele(censored, job.locus, profile, 1)],
            55,
        );
    }
    let q = (15 + u32::try_from(spanning.len() * 8).unwrap_or(80)).min(99);
    (vec![a], q)
}

fn no_spanning_fallback(
    job: &LocusJob<'_>,
    censored: &[CensoredLongObs],
    profile: &SampleProfile,
) -> (Vec<CalledAllele>, u32) {
    if !censored.is_empty() {
        let a = rescue_censored_allele(censored, job.locus, profile, job.ploidy);
        return (vec![a; job.ploidy], 35);
    }
    // No read at all: `finish_call` writes a missing call (#45).
    (Vec::new(), 0)
}

/// Keeps every record of an evenly strided `cap` subset of sorted distinct `qname`s.
/// Returns `None` when `cap == 0` or the locus is within the cap, else `(reads, kept / total)`.
fn thin_long_reads(reads: &[RawReadRecord], cap: usize) -> Option<(Vec<RawReadRecord>, f64)> {
    let qnames: BTreeSet<&[u8]> = reads.iter().map(|r| r.qname.as_slice()).collect();
    let total = qnames.len();
    if cap == 0 || total <= cap {
        return None;
    }
    let kept: BTreeSet<&[u8]> = qnames
        .into_iter()
        .enumerate()
        .filter_map(|(idx, q)| stride_keep(idx, total, cap).then_some(q))
        .collect();
    let thinned = reads
        .iter()
        .filter(|r| kept.contains(r.qname.as_slice()))
        .cloned()
        .collect();
    Some((thinned, usize_to_f64(kept.len()) / usize_to_f64(total)))
}

/// Drops repeats of one alignment record (same `qname`, flag and start; e.g. a BAM cut with
/// overlapping regions writes a read once per region) so one molecule is one read. Returns
/// `None` when every record is distinct, else `(reads, kept / total)`.
fn distinct_long_records(reads: &[RawReadRecord]) -> Option<(Vec<RawReadRecord>, f64)> {
    let mut seen = BTreeSet::new();
    let keep: Vec<bool> = reads
        .iter()
        .map(|r| seen.insert((r.qname.as_slice(), r.flag, r.pos0)))
        .collect();
    if seen.len() == reads.len() {
        return None;
    }
    let kept: Vec<RawReadRecord> = reads
        .iter()
        .zip(&keep)
        .filter(|&(_, &k)| k)
        .map(|(r, _)| r.clone())
        .collect();
    // Over on-target records: the ratio scales `flank_depth`, calibrated on those alone.
    let on_target = |rs: &[RawReadRecord]| rs.iter().filter(|r| !r.off_target).count();
    let (k_on, n_on) = (on_target(&kept), on_target(reads));
    let ratio = if n_on == 0 {
        1.0
    } else {
        usize_to_f64(k_on) / usize_to_f64(n_on)
    };
    Some((kept, ratio))
}

/// The call on [`distinct_long_records`], else on loci deeper than `job.max_long_reads`
/// templates thinned, with depth-scaled `flank_depth` (`TRGT --max-depth` analogue); `None` when
/// the reads need neither.
fn genotype_reduced_long_reads(job: &LocusJob<'_>, profile: &SampleProfile) -> Option<LocusCall> {
    let (reads, ratio, cap) = distinct_long_records(job.reads)
        .map(|(r, x)| (r, x, job.max_long_reads))
        .or_else(|| thin_long_reads(job.reads, job.max_long_reads).map(|(r, x)| (r, x, 0)))?;
    let thin_job = LocusJob {
        reads: &reads,
        max_long_reads: cap,
        depth: job.depth.thinned(ratio),
        ..*job
    };
    let mut thin_prof = profile.clone();
    thin_prof.flank_depth = (thin_prof.flank_depth * ratio).max(1.0);
    Some(genotype_long_locus(&thin_job, &thin_prof))
}

/// Runs the long-read genotyper across `ploidy` in `0..=3` (`Opus I4`) on distinct, depth-capped
/// reads ([`genotype_reduced_long_reads`]).
pub(crate) fn genotype_long_locus(job: &LocusJob<'_>, profile: &SampleProfile) -> LocusCall {
    let mut call = long_locus_call(job, profile);
    call.read_tech = profile.tech;
    profile.short_model.pass_gq.flag_size_uncertain(&mut call);
    call
}

fn long_locus_call(job: &LocusJob<'_>, profile: &SampleProfile) -> LocusCall {
    if job.ploidy == 0 {
        return job.empty_call();
    }
    if let Some(call) = genotype_reduced_long_reads(job, profile) {
        return call;
    }
    let mut scratch = long_scratch(profile);
    let (mut spanning, censored) = extract_long_observations(job, profile, &mut scratch);
    populate_flank_snv_calls(job.reads, &mut spanning, job.locus, job.ref_ctx);

    let (mut alleles, gq, phase_opt) = if spanning.is_empty() {
        let (a, q) = no_spanning_fallback(job, &censored, profile);
        (a, q, None)
    } else if job.ploidy == 1 {
        let (a, q) = solve_haploid_long(job, &spanning, &censored, profile);
        (a, q, None)
    } else {
        let (a, q, p) = solve_polyploid_long(job, &spanning, &censored, profile);
        (a, q, Some(p))
    };

    if alleles.iter().any(|a| a.somatic_sd.is_some()) {
        for a in &mut alleles {
            a.somatic_sd.get_or_insert(0.0);
        }
    }
    sort_coupled_alleles(&mut alleles);
    let long_gq = &profile.short_model.long_gq;
    let gq = gq.min(long_gq.tolerant_size_gq(&alleles));
    let (gq_cap, gq_flags) = long_gq.call_cap(job.locus, &spanning, &alleles);
    let gq = gq.min(gq_cap);

    let none_u = profile.short_model.mut_default_units_per_hap;
    let mean_u = crate::repeat_mut::short_call::mean_units(&alleles, none_u);
    let repeat_mut = evaluate_long_repeat_mut(&LongMutEvalEnv {
        locus: job.locus,
        reads: job.reads,
        spanning: &spanning,
        phase: phase_opt.as_ref(),
        censored_count: censored.len(),
        ploidy: job.ploidy,
        tech: profile.tech,
        assay: profile.assay,
        pcr: profile.pcr,
        est_units_per_hap: mean_u,
        adapters: profile.short_model.adapters,
        hp_null: profile.short_model.long_hp_null(profile.tech),
    });
    let counts = EvidenceCounts {
        enclosing: u32::try_from(spanning.len()).unwrap_or(u32::MAX),
        censored_long: u32::try_from(censored.len()).unwrap_or(u32::MAX),
        ..EvidenceCounts::default()
    };
    let mut call = job.finish_call(alleles, (gq, false), repeat_mut, counts);
    call.str_flags
        .extend(gq_flags.into_iter().map(str::to_owned));
    let confirmed = censored_confirms(&call.alleles, &censored, spanning.len());
    flag_single_read_allele(&mut call, confirmed, &profile.short_model);
    flag_censored_size(&mut call);
    single::with_evidence(call, (&spanning, &censored, phase_opt.as_ref()), profile)
}

#[cfg(test)]
#[path = "long_tests.rs"]
mod tests;

#[cfg(test)]
#[path = "long_short_minor_tests.rs"]
mod short_minor_tests;
