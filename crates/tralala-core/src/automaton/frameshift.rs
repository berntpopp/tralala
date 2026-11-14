//! Copy-number-invariant VNTR intra-unit frameshift caller (`Opus C4` & `Opus I6`).

use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

use crate::automaton::frameshift_index::{FrameshiftTables, KmerRole, compile_tables};
use crate::catalog::LocusSpec;
use crate::num::{exact_binomial_tail_ln, f64_to_u32_clamped, ln_neg_binomial_pmf, usize_to_f64};
use crate::seq::for_each_canonical_kmer;

/// Negative Binomial overdispersion parameter (`phi = 0.05`) capturing VNTR dropout variance.
const NB_OVERDISPERSION_PHI: f64 = 0.05;

/// Exact binomial upper-tail p-value gate (`ln(1e-4)`) filtering low-count slippage noise.
const MAX_BINOMIAL_TAIL_LN: f64 = -9.210_340_371_976_182;

/// Forward 3' Illumina universal / transposase adapter prefixes marking insert read-through.
const FWD_ADAPTERS: [&[u8]; 2] = [b"AGATCGGAAGAGC", b"CTGTCTCTTATAC"];

/// Reverse-complemented Illumina universal / transposase adapter sequences in BAM records.
const RC_ADAPTERS: [&[u8]; 3] = [b"AGATGTGTATAAGAGACAG", b"GCTCTTCCGATCT", b"GTATAAGAGACAG"];

/// PCR-amplified library `+1` homopolymer slip floor (`1e-3`).
pub const PCR_SLIP_FLOOR: f64 = 1e-3;

/// PCR-free library `+1` homopolymer slip floor (`2e-4`).
pub const PCR_FREE_SLIP_FLOOR: f64 = 2e-4;

/// Configuration thresholds for `FrameshiftIndex` read-bag calling.
#[derive(Debug, Clone, PartialEq)]
pub struct FrameshiftConfig {
    /// `true` for PCR / hybrid-capture libraries (`1e-3` floor), `false` for PCR-free (`2e-4`).
    pub is_pcr_amplified: bool,
    /// Minimum Phred base quality required across all bases of a diagnostic `k`-mer (`25`).
    pub min_base_qual: u8,
    /// Minimum log Bayes factor `ln(P(D|m>=1) / P(D|m=0))` required to emit a call (`6.0`).
    pub min_ln_bf: f64,
    /// Require forward + reverse strand support when `mut_count >= 4`.
    pub require_strand_balance: bool,
    /// Optional explicit override for library `+1` slip floor.
    pub eps_plus_floor: Option<f64>,
}

impl Default for FrameshiftConfig {
    fn default() -> Self {
        Self {
            is_pcr_amplified: true,
            min_base_qual: 25,
            min_ln_bf: 6.0,
            require_strand_balance: true,
            eps_plus_floor: None,
        }
    }
}

/// Single read/mate observation passed into `FrameshiftIndex`.
///
/// Paired-end mates sharing `fragment_id` are deduplicated to 1 fragment using `max(q1, q2)`
/// across overlapping bases (**never** `q1 + q2`, `Opus C4`).
#[derive(Debug, Clone, Copy)]
pub struct FrameshiftFragment<'a> {
    /// Template molecule / QNAME identifier for mate deduplication.
    pub fragment_id: &'a [u8],
    /// Read bases (`ACGT`). Canonical `k`-mers match both orientations automatically.
    pub seq: &'a [u8],
    /// Per-base Phred quality scores (`0..=93`, same length as `seq`).
    pub quals: &'a [u8],
    /// Alignment reverse-strand flag (`SAM FLAG & 0x10 != 0`) for strand-bias filtering.
    pub is_reverse: bool,
}

/// Confident intra-unit VNTR variant call formatted for `FORMAT/FS`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FrameshiftCall {
    /// Registered variant identifier (e.g. `"dupC"`).
    pub variant_name: String,
    /// Called mutant copy count (`1` or `2`).
    pub copy_state: u8,
    /// Deduplicated high-quality (`q >= 25`) fragment count supporting the mutant junction.
    pub mut_count: u32,
    /// Deduplicated high-quality (`q >= 25`) fragment count supporting the wild-type counterpart.
    pub wt_count: u32,
    /// Empirical single-copy per-haplotype interior VNTR depth estimated from boundary junctions.
    pub d_hat_per_hap: f64,
    /// Calibrated `+1` slip rate used in the Negative Binomial null model.
    pub eps_plus: f64,
    /// Natural-log Bayes factor `ln(P(K_mut | m) / P(K_mut | m=0))`.
    pub ln_bayes_factor: f64,
    /// Phred-scaled call quality (`0..=999`).
    pub phred_qual: u32,
    /// Whether this variant causes a pathogenic frameshift under `LocusSpec` rules.
    pub is_frameshift_pathogenic: bool,
}

impl FrameshiftCall {
    /// Formats the call for VCF `FORMAT/FS` using `|` delimiter (`"dupC|14|68"`, NEVER `:`, `Opus I6`).
    #[must_use]
    pub fn format_vcf_fs(&self) -> String {
        format!("{}|{}|{}", self.variant_name, self.mut_count, self.wt_count)
    }
}

/// Precompiled diagnostic `k`-mer index for copy-number-invariant VNTR frameshift calling.
#[derive(Debug, Clone)]
pub struct FrameshiftIndex {
    tables: FrameshiftTables,
}

#[derive(Debug, Default, Clone)]
struct FragTally {
    bnd_max_q: Vec<u8>,
    mut_max_q: Vec<u8>,
    mut_strands: Vec<u8>,
    wt_max_q: Vec<u8>,
    minus_max_q: Vec<u8>,
    ctrl_plus_q: u8,
    ctrl_wt_q: u8,
}

impl FragTally {
    fn new(n_bnd: usize, n_var: usize) -> Self {
        Self {
            bnd_max_q: vec![0; n_bnd],
            mut_max_q: vec![0; n_var],
            mut_strands: vec![0; n_var],
            wt_max_q: vec![0; n_var],
            minus_max_q: vec![0; n_var],
            ctrl_plus_q: 0,
            ctrl_wt_q: 0,
        }
    }
}

fn window_min_quals(quals: &[u8], seq_len: usize, k: usize, out: &mut Vec<u8>) {
    out.clear();
    if seq_len < k {
        return;
    }
    let n_win = seq_len - k + 1;
    out.reserve(n_win);
    for start in 0..n_win {
        let min_q = if quals.len() >= seq_len {
            quals[start..start + k].iter().copied().min().unwrap_or(0)
        } else {
            30
        };
        out.push(min_q);
    }
}

fn find_subslice(haystack: &[u8], needle: &[u8]) -> Option<usize> {
    haystack.windows(needle.len()).position(|w| w == needle)
}

fn trim_adapter_readthrough<'a>(frag: &FrameshiftFragment<'a>) -> (&'a [u8], &'a [u8]) {
    let mut start = 0_usize;
    let mut end = frag.seq.len();
    for pat in FWD_ADAPTERS {
        if let Some(pos) = find_subslice(&frag.seq[start..end], pat) {
            end = start + pos;
        }
    }
    for pat in RC_ADAPTERS {
        if let Some(pos) = find_subslice(&frag.seq[start..end], pat) {
            if frag.is_reverse {
                start += pos + pat.len();
            } else {
                end = start + pos;
            }
            break;
        }
    }
    let clean_seq = &frag.seq[start..end];
    let clean_quals = if frag.quals.len() >= end {
        &frag.quals[start..end]
    } else {
        &[]
    };
    (clean_seq, clean_quals)
}

fn accumulate_fragment_read(
    tables: &FrameshiftTables,
    seq_info: (&[u8], bool, u8),
    win_quals: &[u8],
    tally: &mut FragTally,
) {
    let (clean_seq, is_reverse, min_q_thresh) = seq_info;
    let strand_bit = if is_reverse { 0b10_u8 } else { 0b01_u8 };
    for_each_canonical_kmer(clean_seq, tables.k, |pos, kmer, _| {
        let Some(roles) = tables.kmer_roles.get(&kmer) else {
            return;
        };
        let q_win = win_quals.get(pos).copied().unwrap_or(0);
        for &role in roles {
            // `Opus C4`: combine overlapping mate observations via `max(q1, q2)` — NEVER `q1 + q2`!
            match role {
                KmerRole::Boundary(g) => {
                    let slot = &mut tally.bnd_max_q[usize::from(g)];
                    *slot = (*slot).max(q_win);
                }
                KmerRole::Mutant(v) => {
                    let vi = usize::from(v);
                    tally.mut_max_q[vi] = tally.mut_max_q[vi].max(q_win);
                    if q_win >= min_q_thresh {
                        tally.mut_strands[vi] |= strand_bit;
                    }
                }
                KmerRole::WildType(v) => {
                    let slot = &mut tally.wt_max_q[usize::from(v)];
                    *slot = (*slot).max(q_win);
                }
                KmerRole::MinusSlip(v) => {
                    let slot = &mut tally.minus_max_q[usize::from(v)];
                    *slot = (*slot).max(q_win);
                }
                KmerRole::ControlPlus => tally.ctrl_plus_q = tally.ctrl_plus_q.max(q_win),
                KmerRole::ControlWt => tally.ctrl_wt_q = tally.ctrl_wt_q.max(q_win),
            }
        }
    });
}

#[derive(Debug, Default)]
struct LocusCounts {
    bnd_counts: Vec<u32>,
    mut_counts: Vec<u32>,
    fwd_counts: Vec<u32>,
    rev_counts: Vec<u32>,
    wt_counts: Vec<u32>,
    minus_counts: Vec<u32>,
    ctrl_plus: u32,
    ctrl_wt: u32,
    mean_read_len: f64,
}

fn summarize_tallies(
    tables: &FrameshiftTables,
    fragments: &[FrameshiftFragment<'_>],
    min_q: u8,
) -> LocusCounts {
    let n_bnd = tables.num_boundary_groups;
    let n_var = tables.variants.len();
    let mut frag_map: FxHashMap<&[u8], usize> = FxHashMap::default();
    let mut tallies: Vec<FragTally> = Vec::new();
    let mut win_quals = Vec::new();
    let mut total_bp = 0_usize;

    for f in fragments {
        let (clean_seq, clean_quals) = trim_adapter_readthrough(f);
        total_bp += clean_seq.len();
        let f_idx = if let Some(&existing) = frag_map.get(f.fragment_id) {
            existing
        } else {
            let idx = tallies.len();
            frag_map.insert(f.fragment_id, idx);
            tallies.push(FragTally::new(n_bnd, n_var));
            idx
        };
        window_min_quals(clean_quals, clean_seq.len(), tables.k, &mut win_quals);
        accumulate_fragment_read(
            tables,
            (clean_seq, f.is_reverse, min_q),
            &win_quals,
            &mut tallies[f_idx],
        );
    }

    let mut out = LocusCounts {
        bnd_counts: vec![0; n_bnd],
        mut_counts: vec![0; n_var],
        fwd_counts: vec![0; n_var],
        rev_counts: vec![0; n_var],
        wt_counts: vec![0; n_var],
        minus_counts: vec![0; n_var],
        ctrl_plus: 0,
        ctrl_wt: 0,
        mean_read_len: if fragments.is_empty() {
            150.0
        } else {
            usize_to_f64(total_bp) / usize_to_f64(fragments.len())
        },
    };
    tally_passing_fragments(&tallies, min_q, &mut out);
    out
}

fn tally_passing_fragments(tallies: &[FragTally], min_q: u8, out: &mut LocusCounts) {
    for t in tallies {
        for (g, &q) in t.bnd_max_q.iter().enumerate() {
            if q >= min_q {
                out.bnd_counts[g] += 1;
            }
        }
        for v in 0..out.mut_counts.len() {
            if t.mut_max_q[v] >= min_q {
                out.mut_counts[v] += 1;
                if (t.mut_strands[v] & 0b01) != 0 {
                    out.fwd_counts[v] += 1;
                }
                if (t.mut_strands[v] & 0b10) != 0 {
                    out.rev_counts[v] += 1;
                }
            }
            if t.wt_max_q[v] >= min_q {
                out.wt_counts[v] += 1;
            }
            if t.minus_max_q[v] >= min_q {
                out.minus_counts[v] += 1;
            }
        }
        if t.ctrl_plus_q >= min_q {
            out.ctrl_plus += 1;
        }
        if t.ctrl_wt_q >= min_q {
            out.ctrl_wt += 1;
        }
    }
}

fn estimate_per_hap_depth(counts: &LocusCounts, ploidy: usize) -> f64 {
    let p_f64 = usize_to_f64(ploidy);
    let mut non_zero: Vec<u32> = counts
        .bnd_counts
        .iter()
        .copied()
        .filter(|&c| c > 0)
        .collect();
    if !non_zero.is_empty() {
        non_zero.sort_unstable();
        let mid = non_zero.len() >> 1;
        let bnd_med = if (non_zero.len() & 1) == 1 {
            f64::from(non_zero[mid])
        } else {
            f64::midpoint(f64::from(non_zero[mid - 1]), f64::from(non_zero[mid]))
        };
        return (bnd_med / p_f64).max(0.5);
    }
    let max_wt = counts.wt_counts.iter().copied().max().unwrap_or(1);
    (f64::from(max_wt) / (p_f64 * 20.0)).max(1.0)
}

struct VariantScoreEnv<'a> {
    counts: &'a LocusCounts,
    ploidy: usize,
    d_hat_u: f64,
    floor: f64,
    eps_ctrl: f64,
    cfg: &'a FrameshiftConfig,
}

impl FrameshiftIndex {
    /// Compiles diagnostic boundary and variant `k`-mer tables from `locus`, if applicable.
    #[must_use]
    pub fn compile(locus: &LocusSpec) -> Option<Self> {
        Some(Self {
            tables: compile_tables(locus)?,
        })
    }

    /// Diagnostic canonical `k`-mer size (`24..=31`).
    #[must_use]
    pub const fn k(&self) -> usize {
        self.tables.k
    }

    /// Evaluates all registered intra-unit variants on `fragments`, returning passing calls.
    #[must_use]
    pub fn call_all_frameshifts(
        &self,
        fragments: &[FrameshiftFragment<'_>],
        ploidy: usize,
        cfg: &FrameshiftConfig,
    ) -> Vec<FrameshiftCall> {
        if ploidy == 0 || fragments.is_empty() {
            return Vec::new();
        }
        let counts = summarize_tallies(&self.tables, fragments, cfg.min_base_qual);
        let d_hat_u = estimate_per_hap_depth(&counts, ploidy);
        let floor = cfg.eps_plus_floor.unwrap_or(if cfg.is_pcr_amplified {
            PCR_SLIP_FLOOR
        } else {
            PCR_FREE_SLIP_FLOOR
        });
        let eps_ctrl = if counts.ctrl_wt >= 20 {
            f64::from(counts.ctrl_plus) / f64::from(counts.ctrl_wt)
        } else {
            0.0
        };

        let env = VariantScoreEnv {
            counts: &counts,
            ploidy,
            d_hat_u,
            floor,
            eps_ctrl,
            cfg,
        };
        let mut calls = Vec::new();
        for v_i in 0..self.tables.variants.len() {
            if let Some(call) = self.score_single_variant(v_i, &env) {
                calls.push(call);
            }
        }
        calls.sort_by(|a, b| b.ln_bayes_factor.total_cmp(&a.ln_bayes_factor));
        calls
    }

    /// Returns the highest-Bayes-factor intra-unit variant call on `fragments`, if any.
    #[must_use]
    pub fn call_frameshift(
        &self,
        fragments: &[FrameshiftFragment<'_>],
        ploidy: usize,
        cfg: &FrameshiftConfig,
    ) -> Option<FrameshiftCall> {
        self.call_all_frameshifts(fragments, ploidy, cfg)
            .into_iter()
            .next()
    }

    fn score_single_variant(
        &self,
        v_i: usize,
        env: &VariantScoreEnv<'_>,
    ) -> Option<FrameshiftCall> {
        let k_mut = env.counts.mut_counts[v_i];
        if k_mut == 0 || (env.d_hat_u > 3.5 && k_mut < 2) {
            return None;
        }
        if env.cfg.require_strand_balance
            && k_mut >= 4
            && (env.counts.fwd_counts[v_i] == 0 || env.counts.rev_counts[v_i] == 0)
        {
            return None;
        }
        let k_wt = env.counts.wt_counts[v_i];
        let eps_minus = if k_wt >= 10 {
            0.85 * (f64::from(env.counts.minus_counts[v_i]) / f64::from(k_wt))
        } else {
            0.0
        };
        let eps_plus = env.floor.max(env.eps_ctrl).max(eps_minus).clamp(1e-5, 0.25);

        let sig = &self.tables.variants[v_i];
        let k_f64 = usize_to_f64(self.tables.k);
        let eff_num = (env.counts.mean_read_len - k_f64 + sig.avg_mut_windows).max(1.0);
        let eff_den =
            (env.counts.mean_read_len - k_f64 + self.tables.avg_boundary_windows).max(1.0);
        let eff_k = (eff_num / eff_den).clamp(0.5, 1.5);

        let noise_mean = (eps_plus * f64::from(k_wt)).max(1e-3);
        let mean_1 = env.d_hat_u.mul_add(eff_k, noise_mean);
        let k64 = u64::from(k_mut);
        let ln_0 = ln_neg_binomial_pmf(k64, noise_mean, NB_OVERDISPERSION_PHI);
        let ln_1 = ln_neg_binomial_pmf(k64, mean_1, NB_OVERDISPERSION_PHI);
        if !ln_0.is_finite() || !ln_1.is_finite() {
            return None;
        }

        let (copy_state, ln_alt) = if env.ploidy >= 2 {
            let mean_2 = (2.0 * env.d_hat_u).mul_add(eff_k, noise_mean);
            let ln_2 = ln_neg_binomial_pmf(k64, mean_2, NB_OVERDISPERSION_PHI);
            if ln_2.is_finite() && ln_2 > ln_1 {
                (2_u8, ln_2)
            } else {
                (1_u8, ln_1)
            }
        } else {
            (1_u8, ln_1)
        };

        let ln_bf: f64 = ln_alt - ln_0;
        if ln_bf < env.cfg.min_ln_bf || !passes_binomial_tail_gate(k_mut, k_wt, eps_plus, env) {
            return None;
        }
        let post_err: f64 = 1.0 / (1.0 + ln_bf.min(230.0).exp());
        let phred = f64_to_u32_clamped((-10.0 * post_err.log10()).round()).min(999);

        Some(FrameshiftCall {
            variant_name: sig.name.clone(),
            copy_state,
            mut_count: k_mut,
            wt_count: k_wt,
            d_hat_per_hap: env.d_hat_u,
            eps_plus,
            ln_bayes_factor: ln_bf,
            phred_qual: phred,
            is_frameshift_pathogenic: sig.is_pathogenic,
        })
    }
}

fn passes_binomial_tail_gate(
    k_mut: u32,
    k_wt: u32,
    eps_plus: f64,
    env: &VariantScoreEnv<'_>,
) -> bool {
    let k64 = u64::from(k_mut);
    let hap_tot =
        u64::from(f64_to_u32_clamped((env.d_hat_u * usize_to_f64(env.ploidy)).round()).max(1));
    let d_tot = u64::from(k_wt).max(hap_tot);
    exact_binomial_tail_ln(k64, k64 + d_tot, eps_plus.clamp(1e-6, 0.5))
        .is_some_and(|ln_tail| ln_tail < MAX_BINOMIAL_TAIL_LN)
}
