//! Phasing-free + haplotype-conditional spanning long-read / amplicon intra-repeat mutation caller.

use std::collections::{BTreeMap, BTreeSet};

use crate::automaton::{UnitSpanRecord, orient_slice_to_pack};
use crate::catalog::{CompiledSegment, LocusSpec, UnitDef};
use crate::genotype::long_phase::{PhaseAssignment, SpanningLongObs};
use crate::genotype::types::{AssayMode, PcrMode, RawReadRecord, TechMode};
use crate::num::{f64_to_u32_clamped, ln_binomial_pmf, u32_to_f64, u64_to_f64, usize_to_f64};
use crate::repeat_mut::edit_norm::{
    SpanMutMatch, extract_noisy_span_mutation, match_catalog_on_dimer_span,
    roll_end_insertion_to_next, roll_head_insertion_to_prev,
};
use crate::repeat_mut::hp_slip::{
    boundary_shift_match, bucket_hp_p0, hp_underpowered, insample_hp_nulls,
};
use crate::repeat_mut::short_call::{ShortMutEvalEnv, evaluate_short_repeat_mut};
use crate::repeat_mut::{
    RepeatMutReport, RepeatMutStatus, VntrMutFilter, VntrMutTier, VntrMutationCall,
};

const MIN_LONG_LN_BF: f64 = 6.0;
const NOVEL_LONG_PRIOR_PENALTY: f64 = 4.094_344_562_222_1; // ln(60)

/// Evaluation context passed into [`evaluate_long_repeat_mut`].
pub(crate) struct LongMutEvalEnv<'a> {
    pub(crate) locus: &'a LocusSpec,
    pub(crate) reads: &'a [RawReadRecord],
    pub(crate) spanning: &'a [SpanningLongObs],
    pub(crate) phase: Option<&'a PhaseAssignment>,
    pub(crate) censored_count: usize,
    pub(crate) ploidy: usize,
    pub(crate) tech: TechMode,
    pub(crate) assay: AssayMode,
    pub(crate) pcr: PcrMode,
    pub(crate) est_units_per_hap: f64,
    pub(crate) adapters: crate::genotype::adapters::AdapterParams,
    /// ONT/CLR homopolymer-slip null settings; `None` elsewhere.
    pub(crate) hp_null: Option<crate::genotype::params::HpNull>,
}

struct SpanHit {
    read_ord: usize,
    is_rev: bool,
    in_h0: bool,
    pos5: u32,
    dist3: u32,
}

struct CandidateBucket {
    meta: SpanMutMatch,
    hits: Vec<SpanHit>,
}

struct WindowSupport {
    k_tot: u32,
    fwd: u32,
    rev: u32,
    k_h0: u32,
    k_h1: u32,
    idx5: u32,
    idx3: u32,
}

struct HapSplit {
    is_het: bool,
    n_h0: usize,
    n_h1: usize,
    h0_hap_num: u8,
    h1_hap_num: u8,
    minor_reads: Option<u32>,
}

fn summarize_hap_split(
    spanning: &[SpanningLongObs],
    phase: Option<&PhaseAssignment>,
    censored_count: usize,
    ploidy: usize,
) -> HapSplit {
    if ploidy >= 2
        && let Some(p) = phase
        && p.is_heterozygous
    {
        let (mut n0, mut n1, mut sum0, mut sum1) = (0_usize, 0_usize, 0_u64, 0_u64);
        for (o, &r0) in spanning.iter().zip(&p.resp_h0) {
            if r0 >= 0.5 {
                n0 += 1;
                sum0 += u64::from(o.decomp.repcn);
            } else {
                n1 += 1;
                sum1 += u64::from(o.decomp.repcn);
            }
        }
        let mu0 = if n0 > 0 {
            u64_to_f64(sum0) / usize_to_f64(n0)
        } else {
            0.0
        };
        let mu1 = if n1 > 0 {
            u64_to_f64(sum1) / usize_to_f64(n1)
        } else {
            0.0
        };
        let (h0_hap_num, h1_hap_num) = if mu0 <= mu1 { (1, 2) } else { (2, 1) };
        let minor = u32::try_from(n0.min(n1)).unwrap_or(0);
        return HapSplit {
            is_het: n0 > 0 && n1 > 0,
            n_h0: n0,
            n_h1: n1,
            h0_hap_num,
            h1_hap_num,
            minor_reads: Some(minor),
        };
    }
    let minor_reads = if ploidy >= 2 && !spanning.is_empty() {
        let mut units: Vec<u32> = spanning.iter().map(|o| o.decomp.repcn).collect();
        units.sort_unstable();
        let med = units[units.len() >> 1];
        let outliers = units.iter().filter(|&&u| u.abs_diff(med) >= 5).count();
        if outliers > 0 {
            Some(u32::try_from(outliers).unwrap_or(0))
        } else if censored_count >= 2 {
            Some(0)
        } else {
            None
        }
    } else {
        None
    };
    HapSplit {
        is_het: false,
        n_h0: spanning.len(),
        n_h1: 0,
        h0_hap_num: 1,
        h1_hap_num: 2,
        minor_reads,
    }
}

fn match_span_or_dimer(
    locus: &LocusSpec,
    seg_id: &str,
    units: &[UnitDef],
    span_ctx: (usize, &[UnitSpanRecord], &[u8]),
    max_bg_subs: u8,
) -> Option<SpanMutMatch> {
    let (sp_i, spans, slice_pack) = span_ctx;
    let sp = &spans[sp_i];
    if sp.edits == 0 {
        return None;
    }
    let (sb, eb) = (sp.start_byte as usize, sp.end_byte as usize);
    let obs_seq = slice_pack.get(sb..eb)?;
    let u_idx = usize::from(sp.local_unit_idx);
    let in_unit = extract_noisy_span_mutation(
        locus,
        seg_id,
        units,
        (u_idx, sp.unit_ord_1based, obs_seq),
        max_bg_subs,
    )
    .map(|m| roll_junction_insertion(m, locus, (seg_id, units), (sp_i, spans), obs_seq));
    // A novel tail-form slip is the catalogued head-form edit of the next unit (CEL DEL5, #71).
    if in_unit.as_ref().is_some_and(|m| m.catalog_id.is_none())
        && let Some((cat, _)) = boundary_shift_match(locus, seg_id, units, span_ctx, max_bg_subs)
            .filter(|(m, _)| m.catalog_id.is_some())
    {
        return Some(cat);
    }
    in_unit
        .or_else(|| {
            let prev = (sp.edits >= 2 && sp_i > 0).then(|| &spans[sp_i - 1])?;
            (prev.seg_idx == sp.seg_idx && prev.end_byte == sp.start_byte).then_some(())?;
            let obs_dimer = slice_pack.get(prev.start_byte as usize..eb)?;
            let info = (
                usize::from(prev.local_unit_idx),
                u_idx,
                sp.unit_ord_1based,
                true,
                obs_dimer,
            );
            match_catalog_on_dimer_span(locus, seg_id, units, info, max_bg_subs)
        })
        .or_else(|| {
            let next = (sp.edits >= 2).then(|| spans.get(sp_i + 1)).flatten()?;
            (next.seg_idx == sp.seg_idx && sp.end_byte == next.start_byte).then_some(())?;
            let obs_dimer = slice_pack.get(sb..next.end_byte as usize)?;
            let info = (
                usize::from(next.local_unit_idx),
                u_idx,
                sp.unit_ord_1based,
                false,
                obs_dimer,
            );
            match_catalog_on_dimer_span(locus, seg_id, units, info, max_bg_subs)
        })
        .or_else(|| {
            boundary_shift_match(locus, seg_id, units, span_ctx, max_bg_subs).map(|(m, _)| m)
        })
}

/// Names a novel insertion at a unit junction as the short-read index does (#29): in the next
/// unit when the novel tier searches it, else in the unit before a unit it does not search.
fn roll_junction_insertion(
    m: SpanMutMatch,
    locus: &LocusSpec,
    (seg_id, units): (&str, &[UnitDef]),
    (sp_i, spans): (usize, &[UnitSpanRecord]),
    obs_seq: &[u8],
) -> SpanMutMatch {
    let searched = |i: u16| {
        locus
            .repeat_mut_index()
            .is_some_and(|ix| ix.searches_unit(seg_id, usize::from(i)))
    };
    let sp = &spans[sp_i];
    let Some(wt) = units.get(usize::from(sp.local_unit_idx)) else {
        return m;
    };
    let joined = |o: &&UnitSpanRecord| o.seg_idx == sp.seg_idx;
    let next = (spans.get(sp_i + 1).filter(joined))
        .filter(|n| n.start_byte == sp.end_byte && searched(n.local_unit_idx))
        .and_then(|n| units.get(usize::from(n.local_unit_idx)));
    if let Some(next) = next {
        return roll_end_insertion_to_next(m, (wt, obs_seq), next);
    }
    let prev = (sp_i
        .checked_sub(1)
        .and_then(|i| spans.get(i))
        .filter(joined))
    .filter(|p| p.end_byte == sp.start_byte && !searched(sp.local_unit_idx))
    .and_then(|p| units.get(usize::from(p.local_unit_idx)));
    match prev {
        Some(p) => roll_head_insertion_to_prev(m, (wt, obs_seq), p),
        None => m,
    }
}

/// Background substitutions a long-read unit span may carry besides the edit.
const fn long_max_bg_subs(tech: TechMode) -> u8 {
    match tech {
        TechMode::HiFi | TechMode::ShortRead | TechMode::Auto => 1,
        TechMode::Ont | TechMode::Clr => 2,
    }
}

fn scan_spanning_mutations(
    env: &LongMutEvalEnv<'_>,
) -> (BTreeMap<String, CandidateBucket>, usize, usize) {
    let max_bg_subs = long_max_bg_subs(env.tech);
    let mut map: BTreeMap<String, CandidateBucket> = BTreeMap::new();
    let (mut total_units, mut clean_units, mut orient_buf) = (0_usize, 0_usize, Vec::new());

    for (ord, o) in env.spanning.iter().enumerate() {
        let Some(branch) = env.locus.branches.get(o.decomp.branch_idx) else {
            continue;
        };
        let slice_pack =
            orient_slice_to_pack(&o.repeat_seq, env.locus.orientation_flip, &mut orient_buf);
        let is_rev = env.reads[o.read_idx].is_reverse();
        let in_h0 = env.phase.is_none_or(|p| {
            !p.is_heterozygous || p.resp_h0.get(ord).copied().unwrap_or(1.0) >= 0.5
        });
        for (sp_i, sp) in o.unit_spans.iter().enumerate() {
            let Some(CompiledSegment::Repeat {
                id: seg_id, units, ..
            }) = branch.segments.get(usize::from(sp.seg_idx))
            else {
                continue;
            };
            let span_len = (sp.end_byte as usize).saturating_sub(sp.start_byte as usize);
            total_units += 1;
            if span_len
                == units
                    .get(usize::from(sp.local_unit_idx))
                    .map_or(0, |u| u.seq.len())
                && sp.edits <= max_bg_subs
            {
                clean_units += 1;
            }
            if let Some(m) = match_span_or_dimer(
                env.locus,
                seg_id.as_str(),
                units.as_slice(),
                (sp_i, o.unit_spans.as_slice(), slice_pack),
                max_bg_subs,
            ) {
                let key = m
                    .catalog_id
                    .clone()
                    .unwrap_or_else(|| m.canonical_name.clone());
                let bucket = map.entry(key).or_insert_with(|| CandidateBucket {
                    meta: m,
                    hits: Vec::new(),
                });
                let dist3 = o.decomp.repcn.saturating_sub(sp.unit_ord_1based);
                bucket.hits.push(SpanHit {
                    read_ord: ord,
                    is_rev,
                    in_h0,
                    pos5: sp.unit_ord_1based,
                    dist3,
                });
            }
        }
    }
    (map, total_units, clean_units)
}

/// Best `+/-1` unit window over `hits`: each center value in first-seen order, strictly more
/// reads wins. A window counts each read's first in-window hit; that matches a per-center scan
/// skipping repeats of the last kept read because `scan_spanning_mutations` pushes a read's
/// hits contiguously. Sweeping `(pos, read) -> first hit` makes this O(H log H), not O(H^2).
fn best_window_for_hits(hits: &[SpanHit], use_dist3: bool) -> WindowSupport {
    let key = |h: &SpanHit| if use_dist3 { h.dist3 } else { h.pos5 };
    let mut first: BTreeMap<(u32, usize), usize> = BTreeMap::new();
    for (i, h) in hits.iter().enumerate() {
        first.entry((key(h), h.read_ord)).or_insert(i);
    }
    let mut best = WindowSupport {
        k_tot: 0,
        fwd: 0,
        rev: 0,
        k_h0: 0,
        k_h1: 0,
        idx5: 1,
        idx3: 0,
    };
    let mut seen = BTreeSet::new();
    let mut chosen: BTreeMap<usize, usize> = BTreeMap::new();
    for center in hits.iter().map(key).filter(|&c| seen.insert(c)) {
        chosen.clear();
        let lo = (center.saturating_sub(1), 0);
        for (&(_, read), &i) in first.range(lo..=(center.saturating_add(1), usize::MAX)) {
            chosen
                .entry(read)
                .and_modify(|j| *j = (*j).min(i))
                .or_insert(i);
        }
        let tot = u32::try_from(chosen.len()).unwrap_or(u32::MAX);
        if tot > best.k_tot {
            best = window_support(chosen.values().map(|&i| &hits[i]), tot);
        }
    }
    best
}

fn window_support<'a>(kept: impl Iterator<Item = &'a SpanHit>, tot: u32) -> WindowSupport {
    let (mut fwd, mut rev, mut h0, mut h1) = (0_u32, 0_u32, 0_u32, 0_u32);
    let (mut sum5, mut sum3) = (0_u64, 0_u64);
    for h in kept {
        fwd += u32::from(!h.is_rev);
        rev += u32::from(h.is_rev);
        h0 += u32::from(h.in_h0);
        h1 += u32::from(!h.in_h0);
        sum5 += u64::from(h.pos5);
        sum3 += u64::from(h.dist3);
    }
    WindowSupport {
        k_tot: tot,
        fwd,
        rev,
        k_h0: h0,
        k_h1: h1,
        idx5: f64_to_u32_clamped(u64_to_f64(sum5) / u32_to_f64(tot.max(1))),
        idx3: f64_to_u32_clamped(u64_to_f64(sum3) / u32_to_f64(tot.max(1))),
    }
}

/// The bucket's window: dist-3' when it holds strictly more reads than pos-5'.
fn bucket_window(cand: &CandidateBucket) -> WindowSupport {
    let w5 = best_window_for_hits(&cand.hits, false);
    let w3 = best_window_for_hits(&cand.hits, true);
    if w3.k_tot > w5.k_tot { w3 } else { w5 }
}

fn score_window_bf(
    win: &WindowSupport,
    split: &HapSplit,
    ploidy: usize,
    n_span: usize,
    rates: (f64, f64),
) -> (f64, u8, Option<u8>, u32, usize) {
    let (sens, p0) = rates;
    let n_u = n_span as u64;
    let k_u = u64::from(win.k_tot);
    // Non-carrier reads still show the null share, so a carrier's share adds to it.
    let mix = |c: f64| c + p0 * (1.0 - c);
    let p1 = mix(sens / usize_to_f64(ploidy.max(1))).clamp(p0 + 0.02, 0.98);
    let ln_0 = ln_binomial_pmf(k_u, n_u, p0);
    let mut best_bf = ln_binomial_pmf(k_u, n_u, p1) - ln_0;
    let mut best_cs = 1_u8;
    let mut best_hap = None;
    let mut k_sup = win.k_tot;
    let mut carrier_n = n_span;

    if ploidy >= 2 {
        let p2 = mix(2.0 * sens / usize_to_f64(ploidy)).clamp(p1, 0.99);
        let bf2 = ln_binomial_pmf(k_u, n_u, p2) - ln_0;
        if bf2 > best_bf {
            best_bf = bf2;
            best_cs = 2;
        }
    }
    if split.is_het {
        let p_h = mix(0.88 * sens).clamp(p0 + 0.05, 0.99);
        let bf_h0 = if split.n_h0 >= 2 && win.k_h0 >= 2 {
            ln_binomial_pmf(u64::from(win.k_h0), split.n_h0 as u64, p_h)
                - ln_binomial_pmf(u64::from(win.k_h0), split.n_h0 as u64, p0)
        } else {
            f64::NEG_INFINITY
        };
        let bf_h1 = if split.n_h1 >= 2 && win.k_h1 >= 2 {
            ln_binomial_pmf(u64::from(win.k_h1), split.n_h1 as u64, p_h)
                - ln_binomial_pmf(u64::from(win.k_h1), split.n_h1 as u64, p0)
        } else {
            f64::NEG_INFINITY
        };
        if bf_h0 >= MIN_LONG_LN_BF && bf_h1 >= MIN_LONG_LN_BF && bf_h0 + bf_h1 > best_bf {
            return (bf_h0 + bf_h1, 2, None, win.k_h0 + win.k_h1, n_span);
        }
        if bf_h0 > best_bf && bf_h0 >= bf_h1 {
            best_bf = bf_h0;
            best_cs = 1;
            best_hap = Some(split.h0_hap_num);
            k_sup = win.k_h0;
            carrier_n = split.n_h0;
        } else if bf_h1 > best_bf {
            best_bf = bf_h1;
            best_cs = 1;
            best_hap = Some(split.h1_hap_num);
            k_sup = win.k_h1;
            carrier_n = split.n_h1;
        }
    }
    (best_bf, best_cs, best_hap, k_sup, carrier_n)
}

fn evaluate_candidate_bucket(
    (cand, win): (&CandidateBucket, &WindowSupport),
    split: &HapSplit,
    env: &LongMutEvalEnv<'_>,
    rates: (f64, f64, bool),
    strand_bias_seen: &mut bool,
) -> Option<VntrMutationCall> {
    let (sens, p0, req_both_strands) = rates;
    let (raw_bf, copy_state, hap, k_sup, carrier_n) =
        score_window_bf(win, split, env.ploidy, env.spanning.len(), (sens, p0));

    let tier = if cand.meta.catalog_id.is_some() {
        VntrMutTier::Catalog
    } else {
        VntrMutTier::Novel
    };
    let ln_bf = raw_bf
        - if tier == VntrMutTier::Novel {
            NOVEL_LONG_PRIOR_PENALTY
        } else {
            0.0
        };
    let min_k = if tier == VntrMutTier::Catalog && (3..=5).contains(&carrier_n) {
        2
    } else {
        3
    };
    if k_sup < min_k || ln_bf < MIN_LONG_LN_BF {
        return None;
    }
    if req_both_strands && k_sup >= 4 && (win.fwd == 0 || win.rev == 0) {
        *strand_bias_seen |= ln_bf >= 8.0;
        return None;
    }
    let n_span_u = u32::try_from(env.spanning.len()).unwrap_or(win.k_tot);
    let post_err = 1.0 / (1.0 + ln_bf.min(230.0).exp());
    let phred = f64_to_u32_clamped((-10.0 * post_err.log10()).round()).min(999);
    Some(VntrMutationCall {
        canonical_name: cand.meta.canonical_name.clone(),
        catalog_id: cand.meta.catalog_id.clone(),
        tier,
        unit_symbol: cand.meta.unit_symbol.clone(),
        pos_1based: cand.meta.pos_1based,
        net_len: cand.meta.net_len,
        copy_state,
        haplotype: hap,
        unit_idx5: Some(win.idx5),
        unit_idx3: Some(win.idx3),
        mut_count: win.k_tot,
        wt_count: n_span_u.saturating_sub(win.k_tot),
        fwd_count: win.fwd,
        rev_count: win.rev,
        hap_depth: usize_to_f64(env.spanning.len()) / usize_to_f64(env.ploidy.max(1)),
        eps_slip: p0 / 3.0,
        ln_bayes_factor: ln_bf,
        phred_qual: phred,
        is_pathogenic: cand.meta.is_pathogenic,
    })
}

fn finalize_long_report(
    mut calls: Vec<VntrMutationCall>,
    env: &LongMutEvalEnv<'_>,
    minor_reads: Option<u32>,
    (strand_bias_seen, hp_noise): (bool, bool),
) -> RepeatMutReport {
    calls.sort_by(|a, b| {
        (a.tier != VntrMutTier::Catalog)
            .cmp(&(b.tier != VntrMutTier::Catalog))
            .then_with(|| b.ln_bayes_factor.total_cmp(&a.ln_bayes_factor))
    });
    if calls.iter().any(|c| c.tier == VntrMutTier::Catalog) {
        calls.retain(|c| c.tier == VntrMutTier::Catalog);
    }
    calls.truncate(2);
    let n_span_u = u32::try_from(env.spanning.len()).unwrap_or(u32::MAX);
    let mut filters = Vec::new();
    let status = if !calls.is_empty() {
        if calls.iter().any(|c| c.tier == VntrMutTier::Novel) {
            filters.push(VntrMutFilter::NovelReview);
        }
        RepeatMutStatus::Detected
    } else if strand_bias_seen {
        filters.push(VntrMutFilter::StrandBias);
        RepeatMutStatus::Inconclusive
    } else if env.spanning.len() < 4 * env.ploidy {
        filters.push(VntrMutFilter::LowDepth);
        RepeatMutStatus::Inconclusive
    } else if (env.assay == AssayMode::Amplicon || env.phase.is_some_and(|p| p.is_heterozygous))
        && env.ploidy >= 2
        && minor_reads.is_some_and(|m| m < 5)
    {
        filters.push(VntrMutFilter::AlleleDropout);
        RepeatMutStatus::Inconclusive
    } else if hp_noise {
        filters.push(VntrMutFilter::HpNoise);
        RepeatMutStatus::Inconclusive
    } else {
        RepeatMutStatus::NotDetected
    };
    let wt_top = calls.first().map_or(n_span_u, |c| c.wt_count);
    RepeatMutReport {
        status,
        filters,
        hap_depth: usize_to_f64(env.spanning.len()) / usize_to_f64(env.ploidy.max(1)),
        wt_depth: wt_top,
        spanning_reads: n_span_u,
        minor_hap_reads: minor_reads,
        calls,
    }
}

/// Evaluates catalog and bounded novel intra-repeat mutations across spanning long reads / amplicons.
#[must_use]
pub(crate) fn evaluate_long_repeat_mut(env: &LongMutEvalEnv<'_>) -> RepeatMutReport {
    if env.ploidy == 0 || !env.locus.has_repeat_mut_rules() {
        return RepeatMutReport::default();
    }
    if env.spanning.len() < 3 {
        if env.reads.len() >= 6 {
            return evaluate_short_repeat_mut(&ShortMutEvalEnv {
                locus: env.locus,
                reads: env.reads,
                ploidy: env.ploidy,
                assay: env.assay,
                pcr: env.pcr,
                est_units_per_hap: env.est_units_per_hap,
                adapters: env.adapters,
                left_flank: &[],
                // The long-read fallback keeps its pre-#86 novel tier: no reference, no floor.
                ref_repeat: &[],
                novel_floor: (0.0, 0, 0.0),
            });
        }
        return RepeatMutReport {
            status: RepeatMutStatus::Inconclusive,
            filters: vec![VntrMutFilter::LowDepth],
            spanning_reads: u32::try_from(env.spanning.len()).unwrap_or(0),
            ..RepeatMutReport::default()
        };
    }

    let split = summarize_hap_split(env.spanning, env.phase, env.censored_count, env.ploidy);
    let (by_key, total_units, clean_units) = scan_spanning_mutations(env);
    let sens = (usize_to_f64(clean_units) / usize_to_f64(total_units.max(1))).clamp(0.30, 0.99);
    let total_hits: usize = by_key.values().map(|c| c.hits.len()).sum();
    let wins: Vec<WindowSupport> = by_key.values().map(bucket_window).collect();
    let max_win = wins.iter().map(|w| w.k_tot as usize).max().unwrap_or(0);
    let eps_slot = (usize_to_f64(total_hits.saturating_sub(max_win))
        / usize_to_f64(total_units.max(1)))
    .clamp(2e-4, 0.04);
    let p0 = (3.0 * eps_slot).clamp(8e-4, 0.12);
    let rev_n = env
        .spanning
        .iter()
        .filter(|o| env.reads[o.read_idx].is_reverse())
        .count();
    let req_both = env.spanning.len() - rev_n >= 2 && rev_n >= 2;

    let hp_nulls = insample_hp_nulls(env, long_max_bg_subs(env.tech));
    let mut strand_bias_seen = false;
    let calls: Vec<VntrMutationCall> = by_key
        .values()
        .zip(&wins)
        .filter_map(|cw| {
            let rates = (
                sens,
                bucket_hp_p0(env, &hp_nulls, &cw.0.meta, (sens, p0)),
                req_both,
            );
            evaluate_candidate_bucket(cw, &split, env, rates, &mut strand_bias_seen)
        })
        .collect();
    let hp_noise = hp_underpowered(env, &hp_nulls, (sens, p0), MIN_LONG_LN_BF);
    finalize_long_report(calls, env, split.minor_reads, (strand_bias_seen, hp_noise))
}

#[cfg(test)]
mod tests {
    use super::{SpanHit, WindowSupport, best_window_for_hits};

    use crate::num::{f64_to_u32_clamped, u32_to_f64, u64_to_f64};

    /// The pre-#30 O(H^2) scan, kept as the parity reference.
    fn best_window_reference(hits: &[SpanHit], use_dist3: bool) -> [u32; 7] {
        let mut best = [0, 0, 0, 0, 0, 1, 0];
        for c_hit in hits {
            let center = if use_dist3 { c_hit.dist3 } else { c_hit.pos5 };
            let (mut tot, mut fwd, mut rev, mut h0, mut h1) = (0_u32, 0_u32, 0_u32, 0_u32, 0_u32);
            let (mut sum5, mut sum3) = (0_u64, 0_u64);
            let mut last_ord: Option<usize> = None;
            for h in hits {
                let pos = if use_dist3 { h.dist3 } else { h.pos5 };
                if pos.abs_diff(center) > 1 || last_ord == Some(h.read_ord) {
                    continue;
                }
                last_ord = Some(h.read_ord);
                tot += 1;
                fwd += u32::from(!h.is_rev);
                rev += u32::from(h.is_rev);
                h0 += u32::from(h.in_h0);
                h1 += u32::from(!h.in_h0);
                sum5 += u64::from(h.pos5);
                sum3 += u64::from(h.dist3);
            }
            if tot > best[0] {
                let mean = |s: u64| f64_to_u32_clamped(u64_to_f64(s) / u32_to_f64(tot.max(1)));
                best = [tot, fwd, rev, h0, h1, mean(sum5), mean(sum3)];
            }
        }
        best
    }

    const fn fields(w: &WindowSupport) -> [u32; 7] {
        [w.k_tot, w.fwd, w.rev, w.k_h0, w.k_h1, w.idx5, w.idx3]
    }

    /// #30: the sweep equals the quadratic scan on random buckets whose reads push their hits
    /// contiguously (as `scan_spanning_mutations` does), with repeated and boundary positions.
    #[test]
    fn window_sweep_matches_quadratic_scan() {
        let mut state = 0x0bad_5eed_u32;
        let mut next = |m: u32| {
            state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            (state >> 8) % m
        };
        for case in 0..500 {
            let (span, mut hits) = (1 + next(12), Vec::new());
            for read_ord in 0..usize::try_from(next(25)).unwrap_or(0) {
                let (is_rev, in_h0) = (next(2) == 0, next(3) != 0);
                for _ in 0..next(4) {
                    let pos5 = next(span);
                    let dist3 = (span - pos5).saturating_sub(next(2));
                    hits.push(SpanHit {
                        read_ord,
                        is_rev,
                        in_h0,
                        pos5,
                        dist3,
                    });
                }
            }
            for use_dist3 in [false, true] {
                assert_eq!(
                    fields(&best_window_for_hits(&hits, use_dist3)),
                    best_window_reference(&hits, use_dist3),
                    "case {case}, dist3 {use_dist3}"
                );
            }
        }
    }
}
