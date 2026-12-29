//! Expanded minority (mosaic) component on top of the short-read MAP genotype (WS-3F).
//!
//! `GT` reports the majority genotype. An expanded allele held by a share `f` of the molecules
//! is a further mixture component: a fragment's rate is the molecule-weighted sum of the
//! per-allele rates, which already carry the length-dependent sampling and capture terms, so
//! `f` is a molecule share, not a raw read fraction. A het's longer allele sits at `f = 1/2`; a
//! mosaic well below it (prancSTR, Sehgal et al. 2024, models the same read-share mixture).

use super::ModelTables;
use crate::catalog::LocusSpec;
use crate::clinical::ClinicalSpec;
use crate::genotype::ln_product::ln_irr_count;
use crate::genotype::short_grid::ActiveBranch;
use crate::genotype::types::{CalledAllele, LocusCall};
use crate::num::{u32_to_f64, usize_to_f64};

/// Fitted minority component: its grid point, molecule share, and log-likelihood gain.
#[derive(Debug, Clone, Copy)]
pub(super) struct MosaicFit {
    pub(super) point: usize,
    pub(super) frac: f64,
    pub(super) llr: f64,
}

/// Log per-copy rate of fragment `f_i` under `comps` (`(point, molecule share)`) at `ploidy`
/// `pf`: its background plus `pf` times the share-weighted allele rates.
fn frag_ln(comps: &[(usize, f64)], f_i: usize, tbl: &ModelTables, pf: f64) -> f64 {
    let mix = comps
        .iter()
        .map(|&(i, w)| w * tbl.points[i].frag_rates[f_i])
        .sum::<f64>();
    ((tbl.frd_rates[f_i] + pf * mix) / pf).max(1e-300).ln()
}

/// Log-likelihood of `comps` (`(point, molecule share)`, shares summing to 1) without priors;
/// equal shares give `score_genotype_tuple` less its prior term.
fn weighted_ll(comps: &[(usize, f64)], tbl: &ModelTables, ploidy: usize) -> f64 {
    let p = &tbl.params;
    let pf = usize_to_f64(ploidy.max(1));
    let mix = |x: &dyn Fn(usize) -> f64| pf * comps.iter().map(|&(i, w)| w * x(i)).sum::<f64>();
    let mut ll = 0.0;
    for f_i in 0..tbl.frd_rates.len() {
        ll += frag_ln(comps, f_i, tbl, pf);
    }
    let (phi, n) = (p.gamma_poisson_phi, usize_to_f64(tbl.n_local));
    let lambda = mix(&|i| tbl.points[i].big_lambda);
    ll += n * pf.ln() - (n + 1.0 / phi) * phi.mul_add(lambda, 1.0).ln();
    for (m_i, &k) in tbl.pirr_counts.iter().enumerate() {
        let mu = p.irr_background_mean + mix(&|i| tbl.points[i].motif_mu_irr[m_i]);
        if k > 0 || mu > p.irr_background_mean + 1e-6 {
            ll += ln_irr_count(k, mu, phi);
        }
    }
    ll * tbl.temper.unwrap_or(1.0)
}

/// A minority that is `mosaic_min_gap_units` past `top` units and no longer than a read: past
/// the read length only in-repeat pairs see it, whose count confounds its share with its length.
fn eligible(m: usize, top: u32, tbl: &ModelTables) -> bool {
    let pt = &tbl.points[m];
    pt.repcn >= top.saturating_add(tbl.params.mosaic_min_gap_units)
        && f64::from(pt.len_bp) <= tbl.read_len
}

/// Slot of the longest majority allele: it gives up the minority's share.
fn longest_slot(majority: &[usize], tbl: &ModelTables) -> usize {
    let key = |s: &usize| {
        let pt = &tbl.points[majority[*s]];
        (pt.repcn, pt.len_bp)
    };
    (0..majority.len()).max_by_key(key).unwrap_or(0)
}

/// Majority slots at `1/P` each, the longest less `f`, plus minority `m` at `f`.
fn mixture(majority: &[usize], (m, f): (usize, f64), tbl: &ModelTables) -> Vec<(usize, f64)> {
    let share = 1.0 / usize_to_f64(majority.len().max(1));
    let top = longest_slot(majority, tbl);
    let slots = majority.iter().enumerate();
    let mut comps: Vec<(usize, f64)> = slots
        .map(|(s, &i)| (i, if s == top { share - f } else { share }))
        .collect();
    comps.push((m, f));
    comps
}

/// Maximum-likelihood share of minority `m` on the `mosaic_frac_step` grid up to
/// `mosaic_max_frac` (and never past one copy): `(share, log-likelihood)`.
fn best_frac(majority: &[usize], m: usize, tbl: &ModelTables) -> (f64, f64) {
    let p = &tbl.params;
    let cap = p
        .mosaic_max_frac
        .min(1.0 / usize_to_f64(majority.len().max(1)));
    let steps = (cap / p.mosaic_frac_step).floor();
    let mut best = (0.0, f64::NEG_INFINITY);
    let mut k = 1.0;
    while k <= steps {
        let f = k * p.mosaic_frac_step;
        let ll = weighted_ll(&mixture(majority, (m, f), tbl), tbl, majority.len());
        if ll > best.1 {
            best = (f, ll);
        }
        k += 1.0;
    }
    best
}

/// `mosaic_min_reads` fragments (or paired `IRR`s) fit minority `m` `mosaic_read_min_ratio`
/// times better than the majority's per-copy mean: a cheap gate before the share fit.
fn supported(majority: &[usize], m: usize, tbl: &ModelTables) -> bool {
    let p = &tbl.params;
    let (pf, ratio) = (usize_to_f64(majority.len().max(1)), p.mosaic_read_min_ratio);
    let pts = &tbl.points;
    let mut n = 0_u64;
    for (f_i, &frd) in tbl.frd_rates.iter().enumerate() {
        let maj = (frd
            + majority
                .iter()
                .map(|&i| pts[i].frag_rates[f_i])
                .sum::<f64>())
            / pf;
        n += u64::from(pts[m].frag_rates[f_i] > ratio * maj);
    }
    for (m_i, &k) in tbl.pirr_counts.iter().enumerate() {
        let sum = majority
            .iter()
            .map(|&i| pts[i].motif_mu_irr[m_i])
            .sum::<f64>();
        let maj = (p.irr_background_mean + sum) / pf;
        n += if pts[m].motif_mu_irr[m_i] > ratio * maj {
            k
        } else {
            0
        };
    }
    n >= u64::from(p.mosaic_min_reads)
}

/// Best expanded minority beyond the MAP tuple, if its share fit gains `mosaic_min_llr`.
fn third_component(map: &[usize], tbl: &ModelTables) -> Option<MosaicFit> {
    let p = &tbl.params;
    let top = tbl.points[map[longest_slot(map, tbl)]].repcn;
    // Share 0: the MAP tuple itself.
    let base = weighted_ll(&mixture(map, (map[0], 0.0), tbl), tbl, map.len());
    let mut best: Option<MosaicFit> = None;
    for m in 0..tbl.points.len() {
        if !eligible(m, top, tbl) || !supported(map, m, tbl) {
            continue;
        }
        let (frac, ll) = best_frac(map, m, tbl);
        if best.is_none_or(|b| ll - base > b.llr) {
            best = Some(MosaicFit {
                point: m,
                frac,
                llr: ll - base,
            });
        }
    }
    best.filter(|b| b.llr >= p.mosaic_min_llr)
}

/// A diploid het `(a, b)`, `a` the shorter, whose longer allele `b` is eligible as a minority
/// over `a/a`: log-likelihoods of the het, of `a/a`, and of the best `a/a + b` at share `frac`,
/// and that mosaic's gain over the het on the reads that tell `a` from `b` (`resolved_llr`).
struct HetContest {
    a: usize,
    b: usize,
    het_ll: f64,
    hom_ll: f64,
    frac: f64,
    mosaic_ll: f64,
    read_llr: Option<f64>,
}

/// Gain of `a/a + b` at share `frac` over the het `a/b` on the fragments that resolve the two
/// alleles: rates (with background) `mosaic_read_min_ratio` fold apart in either direction;
/// `None` when no fragment does. The share is a read share of those reads; spanning-pair
/// inserts and the depth term see a few units' length only through the insert and depth
/// calibration (SCA12 18/33: +6.2 of a +6.7 nat gain).
fn resolved_llr((a, b): (usize, usize), frac: f64, tbl: &ModelTables) -> Option<f64> {
    let (pa, pb) = (&tbl.points[a].frag_rates, &tbl.points[b].frag_rates);
    let ratio = tbl.params.mosaic_read_min_ratio;
    let (mosaic, het) = (mixture(&[a, a], (b, frac), tbl), [(a, 0.5), (b, 0.5)]);
    let mut llr = None;
    for (f_i, &frd) in tbl.frd_rates.iter().enumerate() {
        let (ra, rb) = (frd + pa[f_i], frd + pb[f_i]);
        if ra.max(rb) > ratio * ra.min(rb) {
            let d = frag_ln(&mosaic, f_i, tbl, 2.0) - frag_ln(&het, f_i, tbl, 2.0);
            llr = Some(llr.unwrap_or(0.0) + d);
        }
    }
    llr.map(|x| x * tbl.temper.unwrap_or(1.0))
}

fn het_contest(map: &[usize], tbl: &ModelTables) -> Option<HetContest> {
    let [first, second] = *map else { return None };
    let (a, b) = if tbl.points[first].repcn <= tbl.points[second].repcn {
        (first, second)
    } else {
        (second, first)
    };
    if !eligible(b, tbl.points[a].repcn, tbl) {
        return None;
    }
    let (frac, mosaic_ll) = best_frac(&[a, a], b, tbl);
    Some(HetContest {
        a,
        b,
        het_ll: weighted_ll(&[(a, 0.5), (b, 0.5)], tbl, 2),
        hom_ll: weighted_ll(&[(a, 0.5), (a, 0.5)], tbl, 2),
        frac,
        mosaic_ll,
        read_llr: resolved_llr((a, b), frac, tbl),
    })
}

/// Nats by which the mosaic `a/a + b` clears the switch: its gain over the het past
/// `mosaic_switch_min_llr`, and the resolving reads' share of it past
/// `mosaic_switch_min_read_llr`, whichever is smaller (negative: the het stays). Without a
/// resolving read the het always stays, whatever the knob.
fn switch_margin(c: &HetContest, tbl: &ModelTables) -> f64 {
    margin(c, tbl.params.mosaic_switch_min_llr, tbl)
}

/// [`switch_margin`] with `min_llr` in place of `mosaic_switch_min_llr`.
fn margin(c: &HetContest, min_llr: f64, tbl: &ModelTables) -> f64 {
    let p = &tbl.params;
    let all = c.mosaic_ll - c.het_ll - min_llr;
    let read = c
        .read_llr
        .map_or(f64::NEG_INFINITY, |r| r - p.mosaic_switch_min_read_llr);
    all.min(read)
}

/// A het whose longer allele fits as a minority share past `switch_margin`: majority
/// homozygote of the shorter allele plus that minority.
fn het_as_mosaic(c: &HetContest, tbl: &ModelTables) -> Option<(Vec<usize>, MosaicFit)> {
    let p = &tbl.params;
    let llr = c.mosaic_ll - c.het_ll;
    let ok = switch_margin(c, tbl) >= 0.0 && c.mosaic_ll - c.hom_ll >= p.mosaic_min_llr;
    ok.then(|| {
        let fit = MosaicFit {
            point: c.b,
            frac: c.frac,
            llr,
        };
        (vec![c.a, c.a], fit)
    })
}

/// A kept het's `GQ` capped by the Phred probability that the mosaic `a/a + b` explains the
/// reads instead: `-10 log10(1 / (1 + e^m))`, `m` the het's [`margin`] short of the
/// mosaic at `mosaic_gq.min_llr` (`mosaic_gq`), so a het the mosaic fits about as well has
/// odds near one and a clear het keeps its `GQ`.
fn het_gq_vs_mosaic(c: &HetContest, het_gq: u32, tbl: &ModelTables) -> u32 {
    let m = -margin(c, tbl.params.mosaic_gq.min_llr, tbl);
    let nats = m.max(0.0) + (-m.abs()).exp().ln_1p();
    let phred = 10.0 * nats / std::f64::consts::LN_10;
    crate::num::f64_to_u32_clamped(phred.min(u32_to_f64(het_gq)))
}

/// Mosaic fit over the MAP tuple `map`: the reported majority's point indices (the MAP, or a
/// het's shorter allele twice) and the minority component.
fn fit_mosaic(
    map: &[usize],
    contest: Option<&HetContest>,
    tbl: &ModelTables,
) -> Option<(Vec<usize>, MosaicFit)> {
    if map.is_empty() {
        return None;
    }
    let switch = contest.and_then(|c| het_as_mosaic(c, tbl));
    switch.or_else(|| third_component(map, tbl).map(|f| (map.to_vec(), f)))
}

/// Reported minority: `MOSAIC_REPCN`, share, branch, and whether it replaced a het's allele.
pub(super) struct Mosaic {
    repcn: u32,
    frac: f64,
    branch_idx: usize,
    switched: bool,
}

/// Applies the mosaic fit over the MAP point indices `map` to its sorted `alleles` (none on a
/// sum ridge): `(GQ, minority)`. On a locus without clinical bands a het whose longer allele
/// became the minority keeps the shorter allele twice; a clinical locus never rewrites `GT`
/// (allelic bias mimics a minority share), the fit only annotates it. A het that stays a het
/// has its `GQ` capped by its margin over that mosaic (WS-3H).
pub(super) fn apply_mosaic(
    alleles: &mut [CalledAllele],
    (map, gq, ridge, locus): (&[usize], u32, bool, &LocusSpec),
    tbl: &ModelTables,
) -> (u32, Option<Mosaic>) {
    let contest = (!ridge).then(|| het_contest(map, tbl)).flatten();
    let kept_gq = contest
        .as_ref()
        .map_or(gq, |c| het_gq_vs_mosaic(c, gq, tbl));
    let Some((majority, fit)) = (!ridge)
        .then(|| fit_mosaic(map, contest.as_ref(), tbl))
        .flatten()
    else {
        return (kept_gq, None);
    };
    let pt = &tbl.points[fit.point];
    let clinical = locus.clinical.as_ref().is_some_and(ClinicalSpec::has_bands);
    let switched = majority != map && !clinical;
    let mosaic = |repcn| Mosaic {
        repcn,
        frac: (fit.frac * 1e4).round() / 1e4,
        branch_idx: pt.branch_idx,
        switched,
    };
    if majority == map || clinical {
        let repcn = if majority == map {
            pt.repcn
        } else {
            alleles[1].repcn
        };
        return (kept_gq, Some(mosaic(repcn)));
    }
    let repcn = alleles[1].repcn;
    alleles[1] = alleles[0].clone();
    (switched_gq(&fit, gq), Some(mosaic(repcn)))
}

/// Writes `mosaic` into `call`: `MOSAIC_*`, `FILTER=MosaicSwitch`, and on a clinical locus the
/// minority's band in `STR_FLAGS` (`clinical::mosaic_flag`).
pub(super) fn write_mosaic(
    call: &mut LocusCall,
    mosaic: Option<Mosaic>,
    (locus, branches): (&LocusSpec, &[ActiveBranch]),
) {
    let Some(m) = mosaic else { return };
    (call.mosaic_repcn, call.mosaic_frac) = (vec![m.repcn], vec![m.frac]);
    call.mosaic_switch = m.switched;
    let (Some(spec), Some(b)) = (&locus.clinical, branches.get(m.branch_idx)) else {
        return;
    };
    // Motif-gated: the default unless a called allele holds a motif class (ws-15).
    let held = (call.alleles.iter()).find(|a| a.branch_id != "default");
    let class = match held {
        _ if !spec.motif_gated() => &b.branch_id,
        Some(a) => &a.branch_id,
        None => "default",
    };
    let Some((flag, risky)) = crate::clinical::mosaic_flag(spec, class, m.repcn) else {
        return;
    };
    call.str_flags.push(flag);
    if risky && call.str_zyg.as_deref() == Some("unaffected") {
        call.str_zyg = Some("inconclusive".to_owned());
    }
}

/// `GQ` of a majority homozygote that replaced the het MAP: the switch's log-likelihood gain on
/// the Phred scale, never above the het's own `GQ`.
fn switched_gq(fit: &MosaicFit, het_gq: u32) -> u32 {
    let phred = 10.0 * fit.llr / std::f64::consts::LN_10;
    crate::num::f64_to_u32_clamped(phred.min(u32_to_f64(het_gq)).max(0.0))
}

#[cfg(test)]
#[path = "short_mosaic_unit_tests.rs"]
mod tests;
