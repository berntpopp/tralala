//! Short-read / unspanned dimer `k`-mer mutation caller with WES depth cross-check and 4-state QC.

use rustc_hash::FxHashMap;

use crate::automaton::frameshift::{PCR_FREE_SLIP_FLOOR, PCR_SLIP_FLOOR};
use crate::catalog::LocusSpec;
use crate::genotype::adapters::AdapterParams;
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::{AssayMode, CalledAllele, LocusJob, PcrMode, RawReadRecord};
use crate::num::{
    exact_binomial_tail_ln, f64_to_u32_clamped, ln_neg_binomial_pmf, u32_to_f64, usize_to_f64,
};
use crate::repeat_mut::short_index::{
    CompiledMutHypothesis, NUM_RUN_BUCKETS, ShortKmerRole, ShortRepeatMutIndex,
};
use crate::repeat_mut::short_len_gate::{gate_novel_support, gate_unresolved_length};
use crate::repeat_mut::short_tpl::{filter_competing_mutants, score_template_on_read};
use crate::repeat_mut::{
    RepeatMutReport, RepeatMutStatus, VntrMutFilter, VntrMutTier, VntrMutationCall,
};
use crate::seq::for_each_canonical_kmer;

const NB_OVERDISPERSION_PHI: f64 = 0.05;
const CAPTURE_ALT_OVERDISPERSION_PHI: f64 = 0.35;
const MAX_CATALOG_TAIL_LN: f64 = -9.210_340_371_976_182; // ln(1e-4)
const MAX_NOVEL_TAIL_LN: f64 = -11.512_925_464_970_229; // ln(1e-5)
const MIN_MIN_BASE_QUAL: u8 = 20;
const MIN_LN_BF: f64 = 6.0;
const MIN_CLINICAL_DIPLOID_DEPTH: f64 = 6.0;
const MIN_SHORT_HAP_DEPTH: f64 = 0.2;
/// Evaluation context passed into [`evaluate_short_repeat_mut`].
#[derive(Debug, Clone, Copy)]
pub struct ShortMutEvalEnv<'a> {
    /// Target locus specification.
    pub locus: &'a LocusSpec,
    /// Locus read bag.
    pub reads: &'a [RawReadRecord],
    /// Effective locus ploidy (`0..=3`).
    pub ploidy: usize,
    /// Library assay mode.
    pub assay: AssayMode,
    /// PCR stutter regime.
    pub pcr: PcrMode,
    /// Estimated mean repeat units per haplotype for the capture WT depth cross-check, which
    /// clamps it to 6-120 units.
    pub est_units_per_hap: f64,
    /// Adapters trimmed off read-through reads before tallying.
    pub adapters: AdapterParams,
    /// Reference 5' flank (`&[]` when unknown): joins edits in a unit no unit precedes (#79).
    pub left_flank: &'a [u8],
    /// Reference repeat bases (`&[]` when unknown): a novel-tier mutant `k`-mer found there is
    /// reference sequence (hg38 MUC1 has a 61-bp X unit), not an edit (#86).
    pub ref_repeat: &'a [u8],
    /// Thin-support floor `(min depth, min ALT fragments, min ln BF)`: under the diploid
    /// per-position wild-type depth, a negative is Inconclusive `LowDepth` and a novel call
    /// needs both evidence bars (#86; depth `0.0` disables).
    pub novel_floor: (f64, u32, f64),
}

type RoleMap = FxHashMap<u64, Vec<ShortKmerRole>>;

#[derive(Default)]
struct FragTally {
    bnd_max_q: Vec<u8>,
    mut_max_q: Vec<u8>,
    mut_strands: Vec<u8>,
    wt_max_q: Vec<u8>,
    wt_strands: Vec<u8>,
    minus_max_q: Vec<u8>,
    ctrl_plus_q: [u8; NUM_RUN_BUCKETS],
    ctrl_wt_q: [u8; NUM_RUN_BUCKETS],
}

impl FragTally {
    fn new(n_bnd: usize, n_hyp: usize) -> Self {
        Self {
            bnd_max_q: vec![0; n_bnd],
            mut_max_q: vec![0; n_hyp],
            mut_strands: vec![0; n_hyp],
            wt_max_q: vec![0; n_hyp],
            wt_strands: vec![0; n_hyp],
            minus_max_q: vec![0; n_hyp],
            ctrl_plus_q: [0; NUM_RUN_BUCKETS],
            ctrl_wt_q: [0; NUM_RUN_BUCKETS],
        }
    }
}

struct LocusTallySummary {
    bnd_counts: Vec<u32>,
    mut_counts: Vec<u32>,
    fwd_counts: Vec<u32>,
    rev_counts: Vec<u32>,
    wt_counts: Vec<u32>,
    wt_fwd_counts: Vec<u32>,
    wt_rev_counts: Vec<u32>,
    minus_counts: Vec<u32>,
    ctrl_plus: [u32; NUM_RUN_BUCKETS],
    ctrl_wt: [u32; NUM_RUN_BUCKETS],
    mean_read_len: f64,
    locus_p_fwd: f64,
}

fn trim_adapters<'a>(
    seq: &'a [u8],
    quals: &'a [u8],
    (is_rev, adapters): (bool, &AdapterParams),
) -> (&'a [u8], &'a [u8]) {
    let ((start, _), (end, _)) = adapters.span(seq, is_rev);
    let cs = &seq[start..end];
    let cq = if quals.len() >= end {
        &quals[start..end]
    } else {
        &[]
    };
    (cs, cq)
}

fn fill_window_min_quals(quals: &[u8], seq_len: usize, k: usize, out: &mut Vec<u8>) {
    out.clear();
    if seq_len < k {
        return;
    }
    for start in 0..=(seq_len - k) {
        let min_q = if quals.len() >= seq_len {
            quals[start..start + k].iter().copied().min().unwrap_or(0)
        } else {
            30
        };
        out.push(min_q);
    }
}

fn accumulate_read_kmers(
    (idx, kmer_roles): (&ShortRepeatMutIndex, &RoleMap),
    read_ctx: (&[u8], bool),
    win_quals: &[u8],
    tally: &mut FragTally,
) {
    let (clean_seq, is_rev) = read_ctx;
    for_each_canonical_kmer(clean_seq, idx.k, |pos, km, read_is_rc| {
        let Some(roles) = kmer_roles.get(&km) else {
            return;
        };
        let q_win = win_quals.get(pos).copied().unwrap_or(0);
        let req_tpl_score =
            filter_competing_mutants(roles, clean_seq, pos, idx.k, (&idx.templates, &idx.flanks));
        for &role in roles {
            match role {
                ShortKmerRole::Boundary(g) => {
                    let s = &mut tally.bnd_max_q[usize::from(g)];
                    *s = (*s).max(q_win);
                }
                ShortKmerRole::Mutant { hyp_idx, ctx_idx } => {
                    let mut matched_rc = read_is_rc;
                    if let Some(tpl) = idx.templates.get(usize::from(ctx_idx)) {
                        let Some((sc, tpl_rc)) =
                            score_template_on_read(clean_seq, pos, idx.k, tpl, &idx.flanks)
                        else {
                            continue;
                        };
                        if req_tpl_score.is_some_and(|best_sc| sc < best_sc) {
                            continue;
                        }
                        matched_rc = tpl_rc;
                    }
                    let hi = usize::from(hyp_idx);
                    tally.mut_max_q[hi] = tally.mut_max_q[hi].max(q_win);
                    if q_win >= MIN_MIN_BASE_QUAL {
                        tally.mut_strands[hi] |= if matched_rc ^ is_rev { 0b10 } else { 0b01 };
                    }
                }
                ShortKmerRole::WildType { hyp_idx, idx_is_rc } => {
                    let hi = usize::from(hyp_idx);
                    tally.wt_max_q[hi] = tally.wt_max_q[hi].max(q_win);
                    if q_win >= MIN_MIN_BASE_QUAL {
                        let phys_rc = (read_is_rc ^ idx_is_rc) ^ is_rev;
                        tally.wt_strands[hi] |= if phys_rc { 0b10 } else { 0b01 };
                    }
                }
                ShortKmerRole::MinusSlip(h) => {
                    let s = &mut tally.minus_max_q[usize::from(h)];
                    *s = (*s).max(q_win);
                }
                ShortKmerRole::ControlPlus(b) => {
                    let bi = usize::from(b).min(NUM_RUN_BUCKETS - 1);
                    tally.ctrl_plus_q[bi] = tally.ctrl_plus_q[bi].max(q_win);
                }
                ShortKmerRole::ControlWt(b) => {
                    let bi = usize::from(b).min(NUM_RUN_BUCKETS - 1);
                    tally.ctrl_wt_q[bi] = tally.ctrl_wt_q[bi].max(q_win);
                }
            }
        }
    });
}

fn tally_fragments(
    (idx, kmer_roles): (&ShortRepeatMutIndex, &RoleMap),
    reads: &[RawReadRecord],
    (assay, adapters): (AssayMode, &AdapterParams),
) -> LocusTallySummary {
    let n_bnd = idx.num_boundary_groups;
    let n_hyp = idx.hypotheses.len();
    let mut frag_map: FxHashMap<&[u8], usize> = FxHashMap::default();
    let mut tallies: Vec<FragTally> = Vec::new();
    let mut win_quals = Vec::new();
    let (mut total_bp, mut kept_reads, mut fwd_r, mut rev_r) = (0_usize, 0_usize, 0_usize, 0_usize);

    for r in reads {
        if !SampleProfile::should_retain_read(r, assay)
            || r.is_supplementary()
            || r.seq.len() < idx.k
        {
            continue;
        }
        kept_reads += 1;
        // Template (fragment) strand: R2 reads the opposite strand, so overlapping mates of one
        // fragment count once on its strand (#27).
        let tpl_rev = r.is_reverse() ^ r.is_second_in_pair();
        if tpl_rev {
            rev_r += 1;
        } else {
            fwd_r += 1;
        }
        let (clean_seq, clean_quals) = trim_adapters(&r.seq, &r.qual, (r.is_reverse(), adapters));
        total_bp += clean_seq.len();
        let f_idx = *frag_map.entry(r.qname.as_slice()).or_insert_with(|| {
            let next_i = tallies.len();
            tallies.push(FragTally::new(n_bnd, n_hyp));
            next_i
        });
        fill_window_min_quals(clean_quals, clean_seq.len(), idx.k, &mut win_quals);
        accumulate_read_kmers(
            (idx, kmer_roles),
            (clean_seq, tpl_rev),
            &win_quals,
            &mut tallies[f_idx],
        );
    }

    let mut out = LocusTallySummary {
        bnd_counts: vec![0; n_bnd],
        mut_counts: vec![0; n_hyp],
        fwd_counts: vec![0; n_hyp],
        rev_counts: vec![0; n_hyp],
        wt_counts: vec![0; n_hyp],
        wt_fwd_counts: vec![0; n_hyp],
        wt_rev_counts: vec![0; n_hyp],
        minus_counts: vec![0; n_hyp],
        ctrl_plus: [0; NUM_RUN_BUCKETS],
        ctrl_wt: [0; NUM_RUN_BUCKETS],
        mean_read_len: if kept_reads == 0 {
            150.0
        } else {
            usize_to_f64(total_bp) / usize_to_f64(kept_reads)
        },
        locus_p_fwd: if fwd_r + rev_r >= 8 {
            (usize_to_f64(fwd_r) + 1.0) / (usize_to_f64(fwd_r + rev_r) + 2.0)
        } else {
            0.5
        },
    };
    reduce_fragment_tallies(&tallies, &mut out);
    out
}

fn reduce_fragment_tallies(tallies: &[FragTally], out: &mut LocusTallySummary) {
    for t in tallies {
        for (g, &q) in t.bnd_max_q.iter().enumerate() {
            if q >= MIN_MIN_BASE_QUAL {
                out.bnd_counts[g] += 1;
            }
        }
        for h in 0..out.mut_counts.len() {
            if t.mut_max_q[h] >= MIN_MIN_BASE_QUAL {
                out.mut_counts[h] += 1;
                out.fwd_counts[h] += u32::from((t.mut_strands[h] & 0b01) != 0);
                out.rev_counts[h] += u32::from((t.mut_strands[h] & 0b10) != 0);
            }
            if t.wt_max_q[h] >= MIN_MIN_BASE_QUAL {
                out.wt_counts[h] += 1;
                out.wt_fwd_counts[h] += u32::from((t.wt_strands[h] & 0b01) != 0);
                out.wt_rev_counts[h] += u32::from((t.wt_strands[h] & 0b10) != 0);
            }
            if t.minus_max_q[h] >= MIN_MIN_BASE_QUAL {
                out.minus_counts[h] += 1;
            }
        }
        for b in 0..NUM_RUN_BUCKETS {
            if t.ctrl_plus_q[b] >= MIN_MIN_BASE_QUAL {
                out.ctrl_plus[b] += 1;
            }
            if t.ctrl_wt_q[b] >= MIN_MIN_BASE_QUAL {
                out.ctrl_wt[b] += 1;
            }
        }
    }
}

/// Fragments holding a unit context present in every one of `units` units, per fragment over
/// one position: a read window reaches `1 + (units - 1) * unit_len / (read_len - k + 1)` of
/// them, at most `units` (#85: dividing by `units` made short units look 3-5x shallower).
fn wt_frags_per_position(units: f64, unit_len: f64, read_len: f64, k: f64) -> f64 {
    let windows = (read_len - k + 1.0).max(1.0);
    (units - 1.0)
        .max(0.0)
        .mul_add(unit_len / windows, 1.0)
        .min(units.max(1.0))
}

/// `(hap depth, max WT count, per-position WT depth per hap)`; `shape` is (mean units per
/// haplotype, unit length, `k`).
fn estimate_cross_checked_hap_depth(
    sum: &LocusTallySummary,
    ploidy: usize,
    shape: (f64, f64, usize),
) -> (f64, u32, f64) {
    let p_f = usize_to_f64(ploidy.max(1));
    let max_wt = sum.wt_counts.iter().copied().max().unwrap_or(0);
    let (units, unit_len, k) = shape;
    let per_pos = wt_frags_per_position(
        units.clamp(6.0, 120.0),
        unit_len,
        sum.mean_read_len,
        usize_to_f64(k),
    );
    let wt_per_hap = u32_to_f64(max_wt) / (p_f * per_pos);

    let mut nz: Vec<u32> = sum.bnd_counts.iter().copied().filter(|&c| c > 0).collect();
    if nz.is_empty() {
        return (wt_per_hap.max(MIN_SHORT_HAP_DEPTH), max_wt, wt_per_hap);
    }
    nz.sort_unstable();
    let mid = nz.len() >> 1;
    let bnd_med = if (nz.len() & 1) == 1 {
        u32_to_f64(nz[mid])
    } else {
        f64::midpoint(u32_to_f64(nz[mid - 1]), u32_to_f64(nz[mid]))
    };
    let d_bnd = bnd_med / p_f;
    // Cross-check boundary depth against interior wild-type depth for GC-biased WES/capture baits!
    let d_checked = if max_wt >= 20 {
        d_bnd.clamp(0.45 * wt_per_hap, 2.2 * wt_per_hap.max(1.0))
    } else {
        d_bnd
    };
    (d_checked.max(MIN_SHORT_HAP_DEPTH), max_wt, wt_per_hap)
}

#[expect(clippy::integer_division, reason = "exact 75th-percentile index")]
fn calibrated_eps_for_bucket(
    idx: &ShortRepeatMutIndex,
    sum: &LocusTallySummary,
    hyp_and_bucket: (usize, u8),
    base_floor: f64,
) -> f64 {
    let (h_idx, bucket) = hyp_and_bucket;
    let b = usize::from(bucket).min(NUM_RUN_BUCKETS - 1);
    let (mut ctrl_p, mut ctrl_w) = (0_u32, 0_u32);
    if b >= 3 {
        for slot in b.saturating_sub(1).max(3)..=b {
            ctrl_p += sum.ctrl_plus[slot];
            ctrl_w += sum.ctrl_wt[slot];
        }
    }
    let mut eps_ctrl = if ctrl_w >= 20 {
        u32_to_f64(ctrl_p) / u32_to_f64(ctrl_w)
    } else {
        0.0
    };
    if b >= 3 {
        let mut peer_rates: Vec<f64> = idx
            .hypotheses
            .iter()
            .enumerate()
            .filter(|&(j, h)| {
                j != h_idx && h.net_len == 1 && h.run_bucket == bucket && sum.wt_counts[j] >= 20
            })
            .map(|(j, _)| u32_to_f64(sum.mut_counts[j]) / u32_to_f64(sum.wt_counts[j]))
            .collect();
        if peer_rates.len() >= 6 {
            peer_rates.sort_by(f64::total_cmp);
            eps_ctrl = eps_ctrl.max(peer_rates[(peer_rates.len() * 3) / 4]);
        }
    }
    let k_wt = sum.wt_counts[h_idx];
    let eps_minus = if k_wt >= 10 {
        0.20 * (u32_to_f64(sum.minus_counts[h_idx]) / u32_to_f64(k_wt))
    } else {
        0.0
    };
    let floor = if b <= 2 { base_floor * 0.5 } else { base_floor };
    floor.max(eps_ctrl).max(eps_minus).clamp(1e-5, 0.25)
}

fn compute_nb_copy_bf(
    counts: (u32, u32),
    ploidy_assay: (usize, AssayMode),
    rates: (f64, f64, f64),
) -> Option<(u8, f64)> {
    let (k_mut, k_wt) = counts;
    let (ploidy, assay) = ploidy_assay;
    let (d_hat_u, eff_k, eps) = rates;
    let noise_mean = (eps * u32_to_f64(k_wt)).max(1e-3);
    if u32_to_f64(k_mut) <= 1.8 * noise_mean {
        return None;
    }
    let k64 = u64::from(k_mut);
    let ln_0 = ln_neg_binomial_pmf(k64, noise_mean, NB_OVERDISPERSION_PHI);
    let (phi_alt, scales): (f64, &[f64]) = if assay == AssayMode::Capture {
        (CAPTURE_ALT_OVERDISPERSION_PHI, &[1.0, 0.30])
    } else {
        (NB_OVERDISPERSION_PHI, &[1.0])
    };
    let mut ln_1 = f64::NEG_INFINITY;
    for &sc in scales {
        let m1 = (sc * d_hat_u).mul_add(eff_k, noise_mean);
        ln_1 = ln_1.max(ln_neg_binomial_pmf(k64, m1, phi_alt));
    }
    if !ln_0.is_finite() || !ln_1.is_finite() {
        return None;
    }
    let (copy_state, ln_alt) = if ploidy >= 2 {
        let mean_2 = (2.0 * d_hat_u).mul_add(eff_k, noise_mean);
        let ln_2 = ln_neg_binomial_pmf(k64, mean_2, phi_alt);
        if ln_2.is_finite() && ln_2 > ln_1 {
            (2_u8, ln_2)
        } else {
            (1_u8, ln_1)
        }
    } else {
        (1_u8, ln_1)
    };
    Some((copy_state, ln_alt - ln_0))
}

fn build_short_mut_call(
    hyp: &CompiledMutHypothesis,
    counts: (u32, u32, u32, u32),
    stats: (u8, f64, f64, f64),
) -> VntrMutationCall {
    let (k_mut, k_wt, fwd_c, rev_c) = counts;
    let (copy_state, d_hat_u, eps, ln_bf) = stats;
    let post_err = 1.0 / (1.0 + ln_bf.min(230.0).exp());
    let phred = f64_to_u32_clamped((-10.0 * post_err.log10()).round()).min(999);
    VntrMutationCall {
        canonical_name: hyp.canonical_name.clone(),
        catalog_id: hyp.catalog_id.clone(),
        tier: hyp.tier,
        unit_symbol: hyp.unit_symbol.clone(),
        pos_1based: hyp.pos_1based,
        net_len: hyp.net_len,
        copy_state,
        haplotype: None,
        unit_idx5: None,
        unit_idx3: None,
        mut_count: k_mut,
        wt_count: k_wt,
        fwd_count: fwd_c,
        rev_count: rev_c,
        hap_depth: d_hat_u,
        eps_slip: eps,
        ln_bayes_factor: ln_bf,
        phred_qual: phred,
        is_pathogenic: hyp.is_pathogenic,
    }
}

#[derive(Clone, Copy)]
struct ShortScoreParams {
    ploidy: usize,
    assay: AssayMode,
    d_hat_u: f64,
    base_floor: f64,
    novel_pen: f64,
}

fn has_discordant_strand_bias(
    hyp: &CompiledMutHypothesis,
    sum: &LocusTallySummary,
    h_i: usize,
    k_mut: u32,
) -> bool {
    if hyp.net_len.unsigned_abs() >= 3
        || k_mut < 6
        || (sum.fwd_counts[h_i] > 0 && sum.rev_counts[h_i] > 0)
    {
        return false;
    }
    let wt_f = sum.wt_fwd_counts[h_i];
    let wt_tot = wt_f + sum.wt_rev_counts[h_i];
    let p_fwd = if wt_tot >= 10 {
        (u32_to_f64(wt_f) + 1.0) / (u32_to_f64(wt_tot) + 2.0)
    } else {
        sum.locus_p_fwd
    };
    if !(0.25..=0.75).contains(&p_fwd) {
        return false;
    }
    let exp_k = i32::try_from(k_mut.min(1_000)).unwrap_or(1_000);
    (sum.fwd_counts[h_i] == 0 && (1.0 - p_fwd).powi(exp_k) < 1e-4)
        || (sum.rev_counts[h_i] == 0 && p_fwd.powi(exp_k) < 1e-4)
}

fn score_hypothesis(
    idx: &ShortRepeatMutIndex,
    h_i: usize,
    sum: &LocusTallySummary,
    sp: ShortScoreParams,
    strand_bias_seen: &mut bool,
) -> Option<VntrMutationCall> {
    let hyp: &CompiledMutHypothesis = &idx.hypotheses[h_i];
    let k_mut = sum.mut_counts[h_i];
    let min_reads = match (hyp.tier, sp.d_hat_u > 3.5) {
        (VntrMutTier::Novel, _) => 3,
        (_, true) => 2,
        (_, false) => 1,
    };
    if k_mut < min_reads {
        return None;
    }
    let k_wt = sum.wt_counts[h_i];
    let eps = calibrated_eps_for_bucket(idx, sum, (h_i, hyp.run_bucket), sp.base_floor);
    let k_f = usize_to_f64(idx.k);
    let eff_k = ((sum.mean_read_len - k_f + hyp.avg_mut_windows).max(1.0)
        / (sum.mean_read_len - k_f + idx.avg_boundary_windows).max(1.0))
    .clamp(0.5, 1.5);
    let (copy_state, raw_bf) = compute_nb_copy_bf(
        (k_mut, k_wt),
        (sp.ploidy, sp.assay),
        (sp.d_hat_u, eff_k, eps),
    )?;
    let is_novel = hyp.tier == VntrMutTier::Novel;
    let ln_bf = raw_bf - if is_novel { sp.novel_pen } else { 0.0 };
    let max_tail = if is_novel {
        MAX_NOVEL_TAIL_LN
    } else {
        MAX_CATALOG_TAIL_LN
    };
    let hap_tot =
        u64::from(f64_to_u32_clamped((sp.d_hat_u * usize_to_f64(sp.ploidy)).round()).max(1));
    let k64 = u64::from(k_mut);
    let tail_ok = exact_binomial_tail_ln(
        k64,
        k64 + u64::from(k_wt).max(hap_tot),
        eps.clamp(1e-6, 0.5),
    )
    .is_some_and(|t| t < max_tail);
    if ln_bf < MIN_LN_BF || !tail_ok {
        return None;
    }
    if has_discordant_strand_bias(hyp, sum, h_i, k_mut) {
        *strand_bias_seen |= ln_bf >= 8.0;
        return None;
    }
    Some(build_short_mut_call(
        hyp,
        (k_mut, k_wt, sum.fwd_counts[h_i], sum.rev_counts[h_i]),
        (copy_state, sp.d_hat_u, eps, ln_bf),
    ))
}

/// Catalogue calls first (dropping novel ones beside them), then by `ln` BF; the top two.
fn rank_short_calls(calls: &mut Vec<VntrMutationCall>) {
    calls.sort_by(|a, b| {
        (a.tier != VntrMutTier::Catalog)
            .cmp(&(b.tier != VntrMutTier::Catalog))
            .then_with(|| b.ln_bayes_factor.total_cmp(&a.ln_bayes_factor))
    });
    if calls.iter().any(|c| c.tier == VntrMutTier::Catalog) {
        calls.retain(|c| c.tier == VntrMutTier::Catalog);
    }
    calls.truncate(2);
}

/// `flags` = (strand bias seen, per-position depth under the support floor).
fn classify_short_mut_status(
    calls: &[VntrMutationCall],
    flags: (bool, bool),
    diploid_depth: f64,
    max_wt: u32,
) -> (RepeatMutStatus, Vec<VntrMutFilter>) {
    let (strand_bias_seen, thin) = flags;
    let mut filters = Vec::new();
    let status = if !calls.is_empty() {
        if calls.iter().any(|c| c.tier == VntrMutTier::Novel) {
            filters.push(VntrMutFilter::NovelReview);
        }
        RepeatMutStatus::Detected
    } else if strand_bias_seen {
        filters.push(VntrMutFilter::StrandBias);
        RepeatMutStatus::Inconclusive
    } else if thin || (diploid_depth < MIN_CLINICAL_DIPLOID_DEPTH && max_wt < 60) {
        filters.push(VntrMutFilter::LowDepth);
        RepeatMutStatus::Inconclusive
    } else {
        RepeatMutStatus::NotDetected
    };
    (status, filters)
}

/// Evaluates catalog and bounded novel intra-repeat mutations from short/unspanned reads.
#[must_use]
pub fn evaluate_short_repeat_mut(env: &ShortMutEvalEnv<'_>) -> RepeatMutReport {
    if env.ploidy == 0 || !env.locus.has_repeat_mut_rules() {
        return RepeatMutReport::default();
    }
    if env.reads.is_empty() && crate::repeat_mut::short_index::has_empty_read_index(env.locus) {
        return RepeatMutReport {
            status: RepeatMutStatus::Inconclusive,
            filters: vec![VntrMutFilter::LowDepth],
            hap_depth: MIN_SHORT_HAP_DEPTH,
            ..RepeatMutReport::default()
        };
    }
    let Some(idx) = env.locus.repeat_mut_index() else {
        return RepeatMutReport::default();
    };
    let mut roles = idx.roles_with_left_flank(env.left_flank);
    idx.mask_reference_novel(&mut roles, env.ref_repeat);
    let sum = tally_fragments((idx, &roles), env.reads, (env.assay, &env.adapters));
    let unit_len = f64::from(env.locus.primary_motif_len);
    let shape = (env.est_units_per_hap, unit_len, idx.k);
    let (d_hat_u, max_wt, wt_per_hap) = estimate_cross_checked_hap_depth(&sum, env.ploidy, shape);
    let base_floor = if env.pcr == PcrMode::PcrFree {
        PCR_FREE_SLIP_FLOOR
    } else {
        PCR_SLIP_FLOOR
    };
    let novel_pen = usize_to_f64(idx.num_novel_hypotheses.max(1)).ln();
    let sp = ShortScoreParams {
        ploidy: env.ploidy,
        assay: env.assay,
        d_hat_u,
        base_floor,
        novel_pen,
    };
    let mut strand_bias_seen = false;
    let mut scored = Vec::new();
    for h_i in 0..idx.hypotheses.len() {
        if let Some(c) = score_hypothesis(idx, h_i, &sum, sp, &mut strand_bias_seen) {
            scored.push((h_i, c));
        }
    }
    let mut raw_calls = idx.drop_junction_twins(scored);
    rank_short_calls(&mut raw_calls);
    let p_f = usize_to_f64(env.ploidy);
    let thin = gate_novel_support(&mut raw_calls, wt_per_hap * p_f, env.novel_floor);
    let (status, filters) =
        classify_short_mut_status(&raw_calls, (strand_bias_seen, thin), d_hat_u * p_f, max_wt);
    RepeatMutReport {
        status,
        filters,
        hap_depth: d_hat_u,
        wt_depth: max_wt,
        spanning_reads: 0,
        minor_hap_reads: None,
        calls: raw_calls,
    }
}

/// Mean called repeat units per allele (`none_units` with none): the per-haplotype size estimate.
pub(crate) fn mean_units(alleles: &[CalledAllele], none_units: f64) -> f64 {
    if alleles.is_empty() {
        none_units
    } else {
        alleles.iter().map(|a| u32_to_f64(a.repcn)).sum::<f64>() / usize_to_f64(alleles.len())
    }
}

/// Evaluates `ShortRepeatMutIndex` (`catalog` + bounded `novel` tier) on retained short reads.
#[must_use]
pub(crate) fn evaluate_short_locus_mut(
    job: &LocusJob<'_>,
    alleles: &[CalledAllele],
    mode: (AssayMode, PcrMode, &ShortModelParams),
) -> RepeatMutReport {
    let p = mode.2;
    let mean_u = mean_units(alleles, p.mut_default_units_per_hap);
    let mut rep = evaluate_short_repeat_mut(&ShortMutEvalEnv {
        locus: job.locus,
        reads: job.reads,
        ploidy: job.ploidy,
        assay: mode.0,
        pcr: mode.1,
        est_units_per_hap: mean_u.max(p.mut_short_min_units_per_hap),
        adapters: p.adapters,
        left_flank: job.ref_ctx.flanks(job.locus).0,
        ref_repeat: &job.ref_ctx.ref_bases,
        novel_floor: (
            p.mut_short_min_depth,
            p.mut_short_thin_min_alt,
            p.mut_short_thin_min_ln_bf,
        ),
    });
    gate_unresolved_length(&mut rep, alleles, p);
    rep
}
