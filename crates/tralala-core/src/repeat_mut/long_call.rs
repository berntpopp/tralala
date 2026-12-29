//! Phasing-free + haplotype-conditional spanning long-read / amplicon intra-repeat mutation caller.

use std::collections::BTreeMap;

use crate::automaton::{UnitSpanRecord, orient_slice_to_pack};
use crate::catalog::{CompiledSegment, LocusSpec, UnitDef};
use crate::genotype::long_phase::{PhaseAssignment, SpanningLongObs};
use crate::genotype::types::{AssayMode, PcrMode, RawReadRecord, TechMode};
use crate::num::{f64_to_u32_clamped, ln_binomial_pmf, usize_to_f64};
use crate::repeat_mut::edit_norm::{
    SpanMutMatch, extract_noisy_span_mutation, match_catalog_on_dimer_span,
    roll_end_insertion_to_next, roll_head_insertion_to_prev,
};
use crate::repeat_mut::hap_split::HapSplit;
use crate::repeat_mut::hp_slip::{
    HpNull, boundary_shift_match, bucket_hp_p0, hp_underpowered, insample_hp_nulls, is_hp_indel,
};
use crate::repeat_mut::long_absence::{Absence, HAP_CARRIER_SHARE, LongMutParams};
use crate::repeat_mut::long_window::{SpanHit, WindowSupport, best_window_for_hits};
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
    pub(crate) hp_null: Option<HpNull>,
    pub(crate) mut_long: LongMutParams,
}

struct CandidateBucket {
    meta: SpanMutMatch,
    hits: Vec<SpanHit>,
}

struct ScanCounts {
    total: usize,
    clean: usize,
    hp_total: usize,
    hp_clean: usize,
}

fn has_circular_hp_run(seq: &[u8], min_run: usize) -> bool {
    if seq.len() < min_run {
        return false;
    }
    let (mut cur, mut best) = (1_usize, 1_usize);
    for i in 1..seq.len() {
        cur = if seq[i] == seq[i - 1] { cur + 1 } else { 1 };
        best = best.max(cur);
    }
    if seq.first() == seq.last() {
        let head = seq.iter().take_while(|&&b| b == seq[0]).count();
        let tail = seq.iter().rev().take_while(|&&b| b == seq[0]).count();
        best = best.max((head + tail).min(seq.len()));
    }
    best >= min_run
}

fn match_dimer_neighbor(
    locus: &LocusSpec,
    seg_id: &str,
    units: &[UnitDef],
    span_ctx: (usize, &[UnitSpanRecord], &[u8]),
    max_bg_subs: u8,
) -> Option<(SpanMutMatch, u32)> {
    let (sp_i, spans, slice_pack) = span_ctx;
    let sp = &spans[sp_i];
    if sp.edits < 2 {
        return None;
    }
    let (sb, eb, u_idx) = (
        sp.start_byte as usize,
        sp.end_byte as usize,
        usize::from(sp.local_unit_idx),
    );
    let try_prev = || {
        let prev = (sp_i > 0).then(|| &spans[sp_i - 1])?;
        (prev.seg_idx == sp.seg_idx && prev.end_byte == sp.start_byte).then_some(())?;
        let obs = slice_pack.get(prev.start_byte as usize..eb)?;
        let info = (
            usize::from(prev.local_unit_idx),
            u_idx,
            sp.unit_ord_1based,
            true,
            obs,
        );
        match_catalog_on_dimer_span(locus, seg_id, units, info, max_bg_subs)
    };
    let try_next = || {
        let next = spans.get(sp_i + 1)?;
        (next.seg_idx == sp.seg_idx && sp.end_byte == next.start_byte).then_some(())?;
        let obs = slice_pack.get(sb..next.end_byte as usize)?;
        let info = (
            usize::from(next.local_unit_idx),
            u_idx,
            sp.unit_ord_1based,
            false,
            obs,
        );
        match_catalog_on_dimer_span(locus, seg_id, units, info, max_bg_subs)
    };
    try_prev()
        .or_else(try_next)
        .map(|m| (m, sp.unit_ord_1based))
}

fn match_span_or_dimer(
    locus: &LocusSpec,
    seg_id: &str,
    units: &[UnitDef],
    span_ctx: (usize, &[UnitSpanRecord], &[u8]),
    max_bg_subs: u8,
) -> Option<(SpanMutMatch, u32)> {
    let (sp_i, spans, slice_pack) = span_ctx;
    let sp = &spans[sp_i];
    if sp.edits == 0 {
        return None;
    }
    let obs_seq = slice_pack.get(sp.start_byte as usize..sp.end_byte as usize)?;
    let info = (usize::from(sp.local_unit_idx), sp.unit_ord_1based, obs_seq);
    let in_unit = extract_noisy_span_mutation(locus, seg_id, units, info, max_bg_subs)
        .map(|m| roll_junction_insertion(m, locus, (seg_id, units), (sp_i, spans), obs_seq));
    // A novel tail-form slip is the catalogued head-form edit of the next unit (CEL DEL5, #71).
    if in_unit.as_ref().is_some_and(|m| m.catalog_id.is_none())
        && let Some((cat, nb_ord)) =
            boundary_shift_match(locus, seg_id, units, span_ctx, max_bg_subs)
                .filter(|(m, _)| m.catalog_id.is_some())
    {
        return Some((cat, nb_ord));
    }
    in_unit
        .map(|m| (m, sp.unit_ord_1based))
        .or_else(|| match_dimer_neighbor(locus, seg_id, units, span_ctx, max_bg_subs))
        .or_else(|| boundary_shift_match(locus, seg_id, units, span_ctx, max_bg_subs))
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

fn record_span_hit(
    env: &LongMutEvalEnv<'_>,
    map: &mut BTreeMap<(String, bool), CandidateBucket>,
    (m, hit_ord): (SpanMutMatch, u32),
    (ord, is_rev, in_h0, repcn): (usize, bool, Option<bool>, u32),
) {
    let id_key = m
        .catalog_id
        .clone()
        .unwrap_or_else(|| m.canonical_name.clone());
    let is_hp = is_hp_indel(env, &m);
    let bucket = map
        .entry((id_key, is_hp))
        .or_insert_with(|| CandidateBucket {
            meta: m,
            hits: Vec::new(),
        });
    bucket.hits.push(SpanHit {
        read_ord: ord,
        is_rev,
        in_h0,
        pos5: hit_ord,
        dist3: repcn.saturating_sub(hit_ord),
    });
}

fn scan_spanning_mutations(
    env: &LongMutEvalEnv<'_>,
    split: &HapSplit,
) -> (BTreeMap<(String, bool), CandidateBucket>, ScanCounts) {
    let max_bg_subs = long_max_bg_subs(env.tech);
    let check_hp = env.hp_null.is_some();
    let mut map: BTreeMap<(String, bool), CandidateBucket> = BTreeMap::new();
    let mut counts = ScanCounts {
        total: 0,
        clean: 0,
        hp_total: 0,
        hp_clean: 0,
    };
    let mut orient_buf = Vec::new();

    for (ord, o) in env.spanning.iter().enumerate() {
        let Some(branch) = env.locus.branches.get(o.decomp.branch_idx) else {
            continue;
        };
        let slice_pack =
            orient_slice_to_pack(&o.repeat_seq, env.locus.orientation_flip, &mut orient_buf);
        let read_info = (
            ord,
            env.reads[o.read_idx].is_reverse(),
            split.side(ord),
            o.decomp.repcn,
        );
        for (sp_i, sp) in o.unit_spans.iter().enumerate() {
            let Some(CompiledSegment::Repeat {
                id: seg_id, units, ..
            }) = branch.segments.get(usize::from(sp.seg_idx))
            else {
                continue;
            };
            let span_len = (sp.end_byte as usize).saturating_sub(sp.start_byte as usize);
            let unit = units.get(usize::from(sp.local_unit_idx));
            let is_clean = unit.is_some_and(|u| span_len == u.seq.len()) && sp.edits <= max_bg_subs;
            counts.total += 1;
            counts.clean += usize::from(is_clean);
            if check_hp && unit.is_some_and(|u| has_circular_hp_run(&u.seq, 5)) {
                counts.hp_total += 1;
                counts.hp_clean += usize::from(is_clean);
            }
            if let Some(hit) = match_span_or_dimer(
                env.locus,
                seg_id.as_str(),
                units.as_slice(),
                (sp_i, o.unit_spans.as_slice(), slice_pack),
                max_bg_subs,
            ) {
                record_span_hit(env, &mut map, hit, read_info);
            }
        }
    }
    (map, counts)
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
    if split.is_split() {
        let p_h = mix(HAP_CARRIER_SHARE * sens).clamp(p0 + 0.05, 0.99);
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
            best_hap = Some(split.hap_nums.0);
            k_sup = win.k_h0;
            carrier_n = split.n_h0;
        } else if bf_h1 > best_bf {
            best_bf = bf_h1;
            best_cs = 1;
            best_hap = Some(split.hap_nums.1);
            k_sup = win.k_h1;
            carrier_n = split.n_h1;
        }
    }
    (best_bf, best_cs, best_hap, k_sup, carrier_n)
}

/// Joint 2-haplotype marginal Bayes factor integrating shared homopolymer slip rate `p_err`
/// uniformly over `[p_lo, p_hi]` across `H0`, `H1(h0)`, `H1(h1)`, and `H2` (#108).
fn score_split_hp_bf(
    win: &WindowSupport,
    split: &HapSplit,
    sens: f64,
    (p_lo, p_hi): (f64, f64),
) -> (f64, u8, Option<u8>, u32, usize) {
    const N_GRID: usize = 8;
    let c = HAP_CARRIER_SHARE * sens;
    let (k0, n0) = (u64::from(win.k_h0), split.n_h0 as u64);
    let (k1, n1) = (u64::from(win.k_h1), split.n_h1 as u64);
    let lse = |vals: &[f64; N_GRID]| {
        let m = vals.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        m + vals.iter().map(|&v| (v - m).exp()).sum::<f64>().ln()
    };
    let mut h0_v = [0.0; N_GRID];
    let mut c0_v = [0.0; N_GRID];
    let mut c1_v = [0.0; N_GRID];
    let mut c2_v = [0.0; N_GRID];
    for i in 0..N_GRID {
        let t = (usize_to_f64(i) + 0.5) / usize_to_f64(N_GRID);
        let pe = p_lo + (p_hi - p_lo) * t;
        let pc = (c + pe * (1.0 - c)).clamp(pe + 0.05, 0.99);
        let (l0_e, l1_e) = (ln_binomial_pmf(k0, n0, pe), ln_binomial_pmf(k1, n1, pe));
        let (l0_c, l1_c) = (ln_binomial_pmf(k0, n0, pc), ln_binomial_pmf(k1, n1, pc));
        h0_v[i] = l0_e + l1_e;
        c0_v[i] = l0_c + l1_e;
        c1_v[i] = l0_e + l1_c;
        c2_v[i] = l0_c + l1_c;
    }
    let ln_0 = lse(&h0_v);
    let bf0 = if split.n_h0 >= 2 && win.k_h0 >= 2 {
        lse(&c0_v) - ln_0
    } else {
        f64::NEG_INFINITY
    };
    let bf1 = if split.n_h1 >= 2 && win.k_h1 >= 2 {
        lse(&c1_v) - ln_0
    } else {
        f64::NEG_INFINITY
    };
    let bf2 = if split.n_h0 >= 2 && split.n_h1 >= 2 && win.k_h0 >= 2 && win.k_h1 >= 2 {
        lse(&c2_v) - ln_0
    } else {
        f64::NEG_INFINITY
    };
    if bf2 > bf0 && bf2 > bf1 && bf0 > 0.0 && bf1 > 0.0 {
        (bf2, 2, None, win.k_h0 + win.k_h1, split.n_h0 + split.n_h1)
    } else if bf0 >= bf1 {
        (bf0, 1, Some(split.hap_nums.0), win.k_h0, split.n_h0)
    } else {
        (bf1, 1, Some(split.hap_nums.1), win.k_h1, split.n_h1)
    }
}

fn evaluate_candidate_bucket(
    (cand, win): (&CandidateBucket, &WindowSupport),
    split: &HapSplit,
    env: &LongMutEvalEnv<'_>,
    rates: (f64, f64, Option<f64>, bool),
    strand_bias_seen: &mut bool,
) -> Option<VntrMutationCall> {
    let (sens, p0, split_hp_lo, req_both_strands) = rates;
    let (raw_bf, copy_state, hap, k_sup, carrier_n) = if let Some(p_lo) = split_hp_lo {
        score_split_hp_bf(win, split, sens, (p_lo, p0))
    } else {
        score_window_bf(win, split, env.ploidy, env.spanning.len(), (sens, p0))
    };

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
    split: &HapSplit,
    (strand_bias_seen, absence): (bool, Option<VntrMutFilter>),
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
    } else if split.tag_dropout
        || ((env.assay == AssayMode::Amplicon
            || env.phase.is_some_and(|p| p.is_heterozygous)
            || env.censored_count >= 2)
            && env.ploidy >= 2
            && split.minor_reads.is_some_and(|m| m < 5))
    {
        filters.push(VntrMutFilter::AlleleDropout);
        RepeatMutStatus::Inconclusive
    } else if let Some(why) = absence {
        filters.push(why);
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
        minor_hap_reads: split.minor_reads,
        calls,
    }
}

/// The short-read evaluation of a sample with too few spanning reads. It can find a mutation, not
/// rule one out: reads that end inside the array leave units no read covers, however deep its
/// ends.
fn evaluate_without_spanning(env: &LongMutEvalEnv<'_>) -> RepeatMutReport {
    let low_depth = RepeatMutReport {
        status: RepeatMutStatus::Inconclusive,
        filters: vec![VntrMutFilter::LowDepth],
        spanning_reads: u32::try_from(env.spanning.len()).unwrap_or(0),
        ..RepeatMutReport::default()
    };
    if env.reads.len() < 6 {
        return low_depth;
    }
    let report = evaluate_short_repeat_mut(&ShortMutEvalEnv {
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
    if report.status == RepeatMutStatus::NotDetected {
        return RepeatMutReport {
            status: low_depth.status,
            filters: low_depth.filters,
            ..report
        };
    }
    report
}

fn bucket_eval_rates(
    (cand, win): (&CandidateBucket, &WindowSupport),
    (env, split, hp_nulls): (
        &LongMutEvalEnv<'_>,
        &HapSplit,
        &BTreeMap<&str, crate::repeat_mut::hp_slip::SlipNull>,
    ),
    (sens, hp_sens, p0, total_units): (f64, f64, f64, usize),
    req_both: bool,
) -> (f64, f64, Option<f64>, bool) {
    let is_hp = is_hp_indel(env, &cand.meta);
    let b_sens = if is_hp { hp_sens } else { sens };
    let b_p0 = bucket_hp_p0(env, hp_nulls, &cand.meta, (b_sens, p0));
    let has_insample = cand
        .meta
        .catalog_id
        .as_deref()
        .is_some_and(|id| hp_nulls.contains_key(id));
    let split_hp_lo = (split.is_split() && is_hp && !has_insample).then(|| {
        let out_hits = cand.hits.len().saturating_sub(win.k_tot as usize);
        (3.0 * usize_to_f64(out_hits) / usize_to_f64(total_units.max(1))).clamp(8e-4, b_p0)
    });
    (b_sens, b_p0, split_hp_lo, req_both)
}

/// Evaluates catalog and bounded novel intra-repeat mutations across spanning long reads / amplicons.
#[must_use]
pub(crate) fn evaluate_long_repeat_mut(env: &LongMutEvalEnv<'_>) -> RepeatMutReport {
    if env.ploidy == 0 || !env.locus.has_repeat_mut_rules() {
        return RepeatMutReport::default();
    }
    if env.spanning.len() < 3 {
        return evaluate_without_spanning(env);
    }

    let split = HapSplit::new(env);
    let (by_key, counts) = scan_spanning_mutations(env, &split);
    let clean_share = usize_to_f64(counts.clean) / usize_to_f64(counts.total.max(1));
    let hp_clean_share = if counts.hp_total >= 20 {
        usize_to_f64(counts.hp_clean) / usize_to_f64(counts.hp_total)
    } else {
        clean_share
    };
    let (sens, hp_sens) = (
        clean_share.clamp(0.30, 0.99),
        hp_clean_share.clamp(0.30, 0.99),
    );
    let total_hits: usize = by_key.values().map(|c| c.hits.len()).sum();
    let wins: Vec<WindowSupport> = by_key.values().map(bucket_window).collect();
    let max_win = wins.iter().map(|w| w.k_tot as usize).max().unwrap_or(0);
    let eps_slot = (usize_to_f64(total_hits.saturating_sub(max_win))
        / usize_to_f64(counts.total.max(1)))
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
            let rates = bucket_eval_rates(
                cw,
                (env, &split, &hp_nulls),
                (sens, hp_sens, p0, counts.total),
                req_both,
            );
            evaluate_candidate_bucket(cw, &split, env, rates, &mut strand_bias_seen)
        })
        .collect();
    let hp_noise = hp_underpowered(env, &hp_nulls, (sens, p0), MIN_LONG_LN_BF);
    let absence = Absence {
        env,
        split: &split,
        nulls: &hp_nulls,
        clean_share: clean_share.min(hp_clean_share),
    };
    let not_shown = (hp_noise.then_some(VntrMutFilter::HpNoise))
        .or_else(|| absence.not_ruled_out(by_key.values().map(|c| &c.meta).zip(&wins)));
    finalize_long_report(calls, env, &split, (strand_bias_seen, not_shown))
}
