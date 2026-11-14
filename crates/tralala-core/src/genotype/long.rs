//! Long-read `EM`-phased, indel-debiased, right-censored-rescued, and somatic genotyper (`Opus I4`).

use std::collections::BTreeMap;

use crate::automaton::{
    ConsensusAllele, ConsensusRead, DecompScratch, build_motif_guided_consensus, decompose_slice,
    decompose_slice_for_branch,
};
use crate::catalog::{ClassBranch, CompiledSegment, LocusSpec};
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::fragment_anchor::{ReadAnchorHit, best_irr_motif_purity, locate_read_anchors};
use crate::genotype::long_phase::{
    PhaseAssignment, SpanningLongObs, call_concordant_spanning_frameshift, phase_diploid_spanning,
    populate_flank_snv_calls, tech_unit_sd,
};
use crate::genotype::short::evaluate_locus_frameshift;
use crate::genotype::types::{
    CalledAllele, EvidenceCounts, LocusCall, LocusJob, RawReadRecord, TechMode,
    sort_coupled_alleles,
};
use crate::num::{
    f64_to_u32_clamped, ln_poisson_pmf, logsumexp, u32_to_f64, u64_to_f64, usize_to_f64,
};

const MIN_CENSORED_TAIL_BP: usize = 150;

#[derive(Debug, Clone)]
struct CensoredLongObs {
    tail_bp: u32,
    min_units: u32,
    branch_id: String,
    cpg_meth: Option<f32>,
}

fn try_extract_censored_obs(
    hit: &ReadAnchorHit,
    read: &RawReadRecord,
    locus: &LocusSpec,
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
    let irr_ok = best_irr_motif_purity(t_seq, locus).is_some_and(|(_, p)| p >= 0.78);
    if dec.purity < 0.72 && !irr_ok {
        return None;
    }
    let raw_u =
        f64_to_u32_clamped(usize_to_f64(t_seq.len()) / u32_to_f64(locus.primary_motif_len.max(1)));
    Some(CensoredLongObs {
        tail_bp: u32::try_from(t_seq.len()).unwrap_or(0),
        min_units: dec.repcn.max(raw_u),
        branch_id: dec.branch_id,
        cpg_meth: read.cpg_meth,
    })
}

fn extract_long_observations(
    job: &LocusJob<'_>,
    profile: &SampleProfile,
    scratch: &mut DecompScratch,
) -> (Vec<SpanningLongObs>, Vec<CensoredLongObs>, f64) {
    let mut spanning = Vec::new();
    let mut censored = Vec::new();
    let mut ins_sum = 0_u64;
    let mut del_sum = 0_u64;
    let mut flank_bp_sum = 0_u64;
    let excl_l = job.locus.start0.saturating_sub(50);
    let excl_r = job.locus.end + 50;

    for (r_idx, r) in job.reads.iter().enumerate() {
        if !SampleProfile::should_retain_read(r, profile.assay) || r.is_supplementary() {
            continue;
        }
        let (ins, del, fbp) = r.flank_small_indel_balance(excl_l, excl_r);
        ins_sum += ins;
        del_sum += del;
        flank_bp_sum += fbp;

        let hit = locate_read_anchors(r, job.locus, job.ref_ctx);
        if let (Some(le), Some(rs)) = (hit.left_end, hit.right_start)
            && le <= rs
        {
            let rep_seq = hit.seq_plus[le..rs].to_vec();
            let rep_qual = if rs <= hit.qual_plus.len() {
                hit.qual_plus[le..rs].to_vec()
            } else {
                vec![30; rep_seq.len()]
            };
            let decomp = decompose_slice(job.locus, &rep_seq, Some(&rep_qual), false, scratch);
            spanning.push(SpanningLongObs {
                read_idx: r_idx,
                repeat_seq: rep_seq,
                repeat_qual: rep_qual,
                decomp,
                hp: r.hp,
                cpg_meth: r.cpg_meth,
                snv_calls: Vec::new(),
            });
        } else if let Some(c_obs) = try_extract_censored_obs(&hit, r, job.locus, scratch) {
            censored.push(c_obs);
        }
    }

    let beta_hat = if flank_bp_sum >= 2_000 {
        let net = u64_to_f64(ins_sum) - u64_to_f64(del_sum);
        (2.0 * net / u64_to_f64(flank_bp_sum)).clamp(-0.015, 0.005)
    } else {
        match profile.tech {
            TechMode::HiFi | TechMode::ShortRead | TechMode::Auto => -0.002,
            TechMode::Ont => -0.005,
            TechMode::Clr => -0.010,
        }
    };
    (spanning, censored, beta_hat)
}

fn estimate_somatic_sd(units_sorted: &[u32], tech: TechMode) -> f64 {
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

fn debiased_germline_units_and_ci(
    units_sorted: &[u32],
    beta_hat: f64,
    tech: TechMode,
) -> (u32, (u32, u32)) {
    let lo_cand = units_sorted[0].saturating_sub(2);
    let hi_cand = units_sorted[units_sorted.len() - 1].saturating_add(6);
    let mut cands = Vec::with_capacity((hi_cand - lo_cand + 1) as usize);
    let mut lls = Vec::with_capacity(cands.capacity());
    let mut best_i = 0_usize;

    for c in lo_cand..=hi_cand {
        let exp_u = ((1.0 + beta_hat) * u32_to_f64(c)).max(0.0);
        let sd = tech_unit_sd(u32_to_f64(c), tech);
        let sd_lo = 1.45 * sd;
        let sd_hi = 0.85 * sd;
        let norm_ln = -f64::midpoint(sd_lo, sd_hi).ln();
        let mut ll = 0.0_f64;
        for &obs_u in units_sorted {
            let diff = u32_to_f64(obs_u) - exp_u;
            let scale = if diff < 0.0 { sd_lo } else { sd_hi };
            let z = (diff / scale).abs().min(10.0);
            ll += norm_ln - 0.5 * z * z;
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

fn cluster_modal_branch<'a>(cluster: &[&'a SpanningLongObs]) -> (usize, &'a str) {
    let mut branch_counts: BTreeMap<(usize, &'a str), usize> = BTreeMap::new();
    for o in cluster {
        *branch_counts
            .entry((o.decomp.branch_idx, o.decomp.branch_id.as_str()))
            .or_insert(0) += 1;
    }
    branch_counts
        .into_iter()
        .max_by_key(|&(_, cnt)| cnt)
        .map_or((0, "default"), |(k, _)| k)
}

fn branch_min_counted_units(branch: &ClassBranch) -> u32 {
    let mut min_u = 0_u32;
    for (seg, &counted) in branch.segments.iter().zip(&branch.counted_mask) {
        if !counted {
            continue;
        }
        match seg {
            CompiledSegment::Fixed { counted_units, .. } => min_u += counted_units,
            CompiledSegment::Array { unit_indices, .. } => {
                min_u += u32::try_from(unit_indices.len()).unwrap_or(0);
            }
            _ => {}
        }
    }
    min_u
}

fn select_best_consensus(
    locus: &LocusSpec,
    win_b_idx: usize,
    target_u: u32,
    cons_reads: &[ConsensusRead<'_>],
    scratch: &mut DecompScratch,
) -> Option<ConsensusAllele> {
    if target_u.saturating_mul(locus.primary_motif_len) > 2_500 || cons_reads.len() < 3 {
        return build_motif_guided_consensus(locus, win_b_idx, target_u, cons_reads, scratch).ok();
    }
    let min_u = branch_min_counted_units(&locus.branches[win_b_idx]);
    let raw_cands = [
        target_u.max(min_u),
        target_u.saturating_sub(1).max(min_u),
        target_u.saturating_add(1).max(min_u),
    ];
    let mut best: Option<(u64, ConsensusAllele)> = None;
    for (idx, &cand_u) in raw_cands.iter().enumerate() {
        if raw_cands[..idx].contains(&cand_u) {
            continue;
        }
        let Ok(cons) = build_motif_guided_consensus(locus, win_b_idx, cand_u, cons_reads, scratch)
        else {
            continue;
        };
        let max_dist = u32::try_from((cons.seq_ref_plus.len() >> 2).clamp(32, 500)).unwrap_or(128);
        let tot_dist: u64 = cons_reads
            .iter()
            .map(|r| {
                u64::from(crate::simd::myers_global_edit_distance(
                    &cons.seq_ref_plus,
                    r.seq_ref_plus,
                    max_dist,
                ))
            })
            .sum();
        if best.as_ref().is_none_or(|(b_dist, _)| tot_dist < *b_dist) {
            best = Some((tot_dist, cons));
        }
    }
    best.map(|(_, cons)| cons)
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
    let cons = select_best_consensus(locus, win_b_idx, target_u, &cons_reads, scratch)?;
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
        purity: Some(dec.purity),
        somatic_sd: None,
        cpg_meth: None,
    })
}

fn call_spanning_cluster(
    cluster: &[&SpanningLongObs],
    locus: &LocusSpec,
    beta_hat: f64,
    tech: TechMode,
    scratch: &mut DecompScratch,
) -> CalledAllele {
    let mut units_sorted: Vec<u32> = cluster.iter().map(|o| o.decomp.repcn).collect();
    units_sorted.sort_unstable();

    let som_sd = estimate_somatic_sd(&units_sorted, tech);
    let (target_u, ci) = if som_sd >= 2.8 && cluster.len() >= 8 {
        let lower_med = units_sorted[(units_sorted.len() - 1) >> 1];
        let half_ci =
            f64_to_u32_clamped((2.0 * som_sd / usize_to_f64(cluster.len()).sqrt()).ceil()).max(1);
        (
            lower_med,
            (lower_med.saturating_sub(half_ci), lower_med + half_ci),
        )
    } else {
        debiased_germline_units_and_ci(&units_sorted, beta_hat, tech)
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
        purity: Some(medoid.decomp.purity),
        somatic_sd: som_opt,
        cpg_meth,
    }
}

fn rescue_censored_allele(
    censored: &[CensoredLongObs],
    locus: &LocusSpec,
    profile: &SampleProfile,
    ploidy: usize,
) -> CalledAllele {
    let max_bp = censored.iter().map(|c| c.tail_bp).max().unwrap_or(300);
    let max_u = censored.iter().map(|c| c.min_units).max().unwrap_or(10);
    let u_bp = locus.primary_motif_len.max(1);
    let r_long = profile.mean_read_len.max(1_000.0);
    let hap_rate = (profile.flank_depth / (r_long * usize_to_f64(ploidy.max(1)))).max(1e-4);

    let hi_u = (max_u * 4).clamp(max_u + 100, 12_000);
    let step = f64_to_u32_clamped(u32_to_f64(hi_u - max_u) / 200.0).max(1);
    let mut best_u = max_u;
    let mut best_ll = f64::NEG_INFINITY;
    let mut cands = Vec::new();
    let mut lls = Vec::new();

    let mut u = max_u;
    while u <= hi_u {
        let l_bp = f64::from(u.saturating_mul(u_bp)).max(f64::from(max_bp));
        let exp_span = hap_rate * (r_long - l_bp - 40.0).max(0.0);
        let eff_trunc = l_bp.min(r_long - 20.0).max(150.0);
        let exp_cens = 2.0 * hap_rate * eff_trunc;
        let ll = ln_poisson_pmf(0, exp_span) + ln_poisson_pmf(censored.len() as u64, exp_cens)
            - usize_to_f64(censored.len()) * eff_trunc.ln();
        if ll > best_ll {
            best_ll = ll;
            best_u = u;
        }
        cands.push(u);
        lls.push(ll);
        u += step;
    }
    let (ci_lo, ci_hi) = hpd_from_candidates(&cands, &lls, best_u);

    let meth_vals: Vec<f64> = censored
        .iter()
        .filter_map(|c| c.cpg_meth.map(|m| f64::from(m.clamp(0.0, 1.0))))
        .collect();
    let cpg_meth = (!meth_vals.is_empty())
        .then(|| meth_vals.iter().sum::<f64>() / usize_to_f64(meth_vals.len()));
    let mut mc = vec![0_u32; locus.motifs_ref_oriented.len()];
    if !mc.is_empty() {
        mc[0] = best_u;
    }

    CalledAllele {
        repcn: best_u,
        ci_lo: ci_lo.max(max_u).min(best_u),
        ci_hi: ci_hi.max(best_u),
        allele_bp: best_u.saturating_mul(u_bp).max(max_bp),
        motif_counts: mc,
        branch_id: censored[0].branch_id.clone(),
        alt_seq: None,
        purity: None,
        somatic_sd: None,
        cpg_meth,
    }
}

fn solve_polyploid_long(
    job: &LocusJob<'_>,
    spanning: &[SpanningLongObs],
    censored: &[CensoredLongObs],
    beta_hat: f64,
    profile: &SampleProfile,
) -> (Vec<CalledAllele>, u32, PhaseAssignment) {
    let mut scratch = DecompScratch::new();
    let phase = phase_diploid_spanning(spanning, job.locus, job.sex, (profile.tech, profile.assay));
    if phase.is_heterozygous {
        let mut c0: Vec<&SpanningLongObs> = Vec::new();
        let mut c1: Vec<&SpanningLongObs> = Vec::new();
        for (o, &r0) in spanning.iter().zip(&phase.resp_h0) {
            if r0 >= 0.5 {
                c0.push(o);
            } else {
                c1.push(o);
            }
        }
        if !c0.is_empty() && !c1.is_empty() {
            let a0 = call_spanning_cluster(&c0, job.locus, beta_hat, profile.tech, &mut scratch);
            let a1 = call_spanning_cluster(&c1, job.locus, beta_hat, profile.tech, &mut scratch);
            let mut out = vec![a0, a1];
            if job.ploidy == 3 {
                let dom_idx = usize::from(c1.len() > c0.len());
                out.push(out[dom_idx].clone());
            }
            let gq = phase.gq;
            return (out, gq, phase);
        }
    }

    let refs: Vec<&SpanningLongObs> = spanning.iter().collect();
    let a_norm = call_spanning_cluster(&refs, job.locus, beta_hat, profile.tech, &mut scratch);
    let max_cens_u = censored.iter().map(|c| c.min_units).max().unwrap_or(0);
    if job.ploidy >= 2
        && censored.len() >= 2
        && max_cens_u > a_norm.repcn.saturating_add(12)
        && censored.len() * 5 >= spanning.len()
    {
        let a_exp = rescue_censored_allele(censored, job.locus, profile, job.ploidy);
        let mut out = vec![a_norm, a_exp];
        if job.ploidy == 3 {
            out.push(out[0].clone());
        }
        (out, 55, phase)
    } else {
        let gq = phase.gq;
        (vec![a_norm; job.ploidy], gq, phase)
    }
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
    let mut scratch = DecompScratch::new();
    let ref_body = &job.ref_ctx.ref_bases[usize::from(job.ref_ctx.has_pad_base)..];
    let ref_dec = decompose_slice(job.locus, ref_body, None, false, &mut scratch);
    let a = CalledAllele {
        repcn: ref_dec.repcn,
        ci_lo: ref_dec.repcn,
        ci_hi: ref_dec.repcn,
        allele_bp: ref_dec.allele_bp,
        motif_counts: ref_dec.motif_counts,
        branch_id: ref_dec.branch_id,
        alt_seq: None,
        purity: None,
        somatic_sd: None,
        cpg_meth: None,
    };
    (vec![a; job.ploidy], 0)
}

/// Runs the long-read genotyper across `ploidy` in `0..=3` (`Opus I4`).
pub(crate) fn genotype_long_locus(job: &LocusJob<'_>, profile: &SampleProfile) -> LocusCall {
    if job.ploidy == 0 {
        return job.empty_call();
    }
    let mut scratch = DecompScratch::new();
    let (mut spanning, censored, beta_hat) = extract_long_observations(job, profile, &mut scratch);
    populate_flank_snv_calls(job.reads, &mut spanning, job.locus, job.ref_ctx);

    let (mut alleles, gq, phase_opt) = if spanning.is_empty() {
        let (a, q) = no_spanning_fallback(job, &censored, profile);
        (a, q, None)
    } else if job.ploidy == 1 {
        let refs: Vec<&SpanningLongObs> = spanning.iter().collect();
        let a = call_spanning_cluster(&refs, job.locus, beta_hat, profile.tech, &mut scratch);
        let q = (15 + u32::try_from(spanning.len() * 8).unwrap_or(80)).min(99);
        (vec![a], q, None)
    } else {
        let (a, q, p) = solve_polyploid_long(job, &spanning, &censored, beta_hat, profile);
        (a, q, Some(p))
    };

    if alleles.iter().any(|a| a.somatic_sd.is_some()) {
        for a in &mut alleles {
            a.somatic_sd.get_or_insert(0.0);
        }
    }
    sort_coupled_alleles(&mut alleles);

    let span_fs = call_concordant_spanning_frameshift(
        job.locus,
        job.reads,
        &spanning,
        phase_opt.as_ref(),
        job.ploidy,
    );
    let frameshift = if spanning.len() >= 4 {
        span_fs
    } else {
        span_fs.or_else(|| {
            evaluate_locus_frameshift(job.locus, job.reads, job.ploidy, profile.assay, profile.pcr)
        })
    };
    let counts = EvidenceCounts {
        enclosing: u32::try_from(spanning.len()).unwrap_or(u32::MAX),
        censored_long: u32::try_from(censored.len()).unwrap_or(u32::MAX),
        ..EvidenceCounts::default()
    };
    job.finish_call(alleles, (gq, false), frameshift, counts)
}
