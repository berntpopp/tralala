//! Discrete slip-kernel het-vs-hom test for an unphased, close long-read split (`"long_slip"`
//! JSON section, #106).
//!
//! Without haplotags or flank `SNV`s, only read lengths separate `n/n+1` from a hom whose reads
//! slip. Real HG002 slips are discrete, asymmetric (`ONT` expands, `HiFi` contracts) and set by
//! motif and length (`ONT` `AG`/`CT` slips 2-4x more than `AC`/`AT`). Each read is scored under
//! the fitted kernel `K(read units - allele units)`: hom `a` is `sum ln K(u - a)`, het `(a, b)`
//! is `sum ln(K(u - a) / 2 + K(u - b) / 2)`; the reads are het when the best het beats the best
//! hom by at least `tau` nats.

use serde::{Deserialize, Serialize};

use crate::catalog::LocusSpec;
use crate::genotype::long_phase::{PhaseAssignment, SpanningLongObs, margin_gq};
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::{AssayMode, TechMode};
use crate::num::{ln_add_exp, logsumexp, usize_to_f64};

/// Rows per technology table.
pub(crate) const SLIP_ROWS: usize = 20;
/// Points of the per-locus slip-odds grid.
pub(crate) const SLIP_THETAS: usize = 8;

/// A dinucleotide's motif class (both strands and rotations); `Any` for other periods.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SlipMotif {
    /// Any motif of the row's period.
    Any,
    /// `AC`, `CA`, `GT`, `TG` (and the rare `CG`, `GC`).
    Ac,
    /// `AG`, `GA`, `CT`, `TC`.
    Ag,
    /// `AT`, `TA`.
    At,
}

/// One kernel cell: a period, motif class and allele-length range.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SlipRow {
    /// Motif length.
    pub period: u32,
    /// Motif class (`any` unless period 2).
    pub motif: SlipMotif,
    /// Allele units the row covers, inclusive.
    pub min_units: u32,
    /// Upper end of that range; the last row of a class bounds the trained domain.
    pub max_units: u32,
    /// `P(slip)` for `<= -4`, `-3..=3`, `>= 4` units (read minus allele).
    pub probs: [f64; 9],
}

/// The `"long_slip"` JSON section.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct LongSlipParams {
    /// `ONT` log Bayes factor (nats) a het needs over the best hom (`2.5`, about the log prior
    /// odds of a hom against a one-unit het). Real HG002 hom-ref train loci, 2-fold CV, 10-45
    /// reads: 1.9-0.7 % false hets and 53-95 % one-unit pseudo-het recall (reads of a random
    /// half shifted one unit); the `BIC` rule 9-26 % and 10-74 %.
    pub ont_tau: f64,
    /// `HiFi` threshold (`2.5`; CV 0.8-0.2 % false hets, 86-100 % recall; `BIC` rule 2-6 % and
    /// 65-99 %).
    pub hifi_tau: f64,
    /// Log Bayes factor threshold (`0.5`) when `EM` already has phase evidence (`HP` tags or
    /// flanking `SNV`s) on a close `<= 2u` split: haplotypes are known independently of length
    /// (and `#95` guards shared-mode homs), so the unphased `2.5`-nat mixture penalty is omitted.
    pub phased_tau: f64,
    /// The kernel decides only when at least this share of the reads lies within the candidate
    /// window (`0.75`) and the two `EM` centres are within `candidate_units` of each other: a
    /// hom's stray reads stay inside, while two alleles 5+ units apart, an expansion or a small
    /// expanded minority (real ONT `C9orf72`, 3 of 64 reads) are left to the `BIC` rule.
    pub min_window_share: f64,
    /// Candidate alleles span the reads' median +- this many units (`4`).
    pub candidate_units: u32,
    /// Each unit past `+-4` keeps this share of the tail mass (`0.5`, real `P(>=5 | >=4)` 0.5-0.7).
    pub tail_decay: f64,
    /// Smallest probability of any slip (`1e-4`): one wild read cannot decide.
    pub floor: f64,
    /// Per-locus slip-odds multipliers (`0.5` to `8`): loci slip more or less than their row
    /// (real HG002 per-locus dispersion 1.2-1.4x binomial within a row), and a hom at a noisy
    /// locus must not pass for a het.
    pub thetas: [f64; SLIP_THETAS],
    /// `ONT` prior weight of each multiplier (`EM` fit on the train loci: 68 % at 1, 1.3 % at 3+).
    pub ont_theta_prior: [f64; SLIP_THETAS],
    /// `HiFi` prior weight of each multiplier (45 % at 1, 2.3 % at 3+).
    pub hifi_theta_prior: [f64; SLIP_THETAS],
    /// Chance a haplotagged read's `HP` names the other allele's haplotype (`0.1`). The kernel
    /// scores both untagged and phased close splits (`|mu0 - mu1| <= 2`): a het then needs each
    /// haplotype to hold its own length, so a phased hom's slips, alike on both haplotypes, cannot
    /// pass for one (sim ld250 ONT 15x tagged homs, #106 round 199).
    pub hp_mismatch: f64,
    /// Longest allele (units) covered by the slip kernel (`60`): longer alleles stay on somatic
    /// `EM`/`BIC` so somatic mosaicism is never split into fake germline hets.
    pub max_domain_units: u32,
    /// Linear `HiFi` off-rate growth past a class's last empirical row (`1.5`, fitted on real
    /// HG002 `chr1–18`): `off(u) = min(0.75, off_last * (1 + rate * (u - max_u) / max_u))`.
    /// `ONT` stays on a flat plateau past its last empirical row.
    pub hifi_tail_rate: f64,
    /// `ONT` rows (real HG002 `PAW71238` sup, 1.47 M spanning reads).
    pub ont: [SlipRow; SLIP_ROWS],
    /// `HiFi` rows (real HG002 Revio, 1.64 M spanning reads).
    pub hifi: [SlipRow; SLIP_ROWS],
}

impl Default for LongSlipParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

fn motif_class(motif: &[u8]) -> SlipMotif {
    let mut bases: Vec<u8> = motif.iter().map(u8::to_ascii_uppercase).collect();
    bases.sort_unstable();
    bases.dedup();
    match bases.as_slice() {
        _ if motif.len() != 2 => SlipMotif::Any,
        [b'A', b'T'] => SlipMotif::At,
        [b'A', b'G'] | [b'C', b'T'] => SlipMotif::Ag,
        _ => SlipMotif::Ac,
    }
}

fn table_period(period: u32) -> u32 {
    if matches!(period, 5 | 6) { 4 } else { period }
}

impl LongSlipParams {
    fn table(&self, tech: TechMode) -> Option<&[SlipRow; SLIP_ROWS]> {
        match tech {
            TechMode::Ont => Some(&self.ont),
            TechMode::HiFi => Some(&self.hifi),
            _ => None,
        }
    }

    /// `(tau, multiplier prior)` of an `ONT` or `HiFi` table.
    fn tech_terms(&self, tech: TechMode) -> (f64, &[f64; SLIP_THETAS]) {
        if matches!(tech, TechMode::Ont) {
            (self.ont_tau, &self.ont_theta_prior)
        } else {
            (self.hifi_tau, &self.hifi_theta_prior)
        }
    }

    fn class_rows<'a>(
        &'a self,
        tech: TechMode,
        motif: &[u8],
    ) -> impl Iterator<Item = &'a SlipRow> + use<'a> {
        let period = u32::try_from(motif.len()).ok().map(table_period);
        let class = motif_class(motif);
        let rows = self.table(tech).map_or(&[][..], |t| &t[..]);
        rows.iter()
            .filter(move |r| Some(r.period) == period && r.motif == class)
    }

    /// The row of an allele of `units` (clamped into the class's range); `None` without rows.
    pub(crate) fn row_for(&self, tech: TechMode, motif: &[u8], units: u32) -> Option<&SlipRow> {
        let mut last = None;
        for r in self.class_rows(tech, motif) {
            if units <= r.max_units {
                return Some(r);
            }
            last = Some(r);
        }
        last
    }

    /// Whether `units` lies inside the slip-kernel domain (`<= max_domain_units` for a supported
    /// `tech` and period `2..=6`, with `p5–6` mapped to `p4`; alleles `> max_domain_units` stay on
    /// somatic-aware `EM`/`BIC`).
    pub(crate) fn in_domain(&self, tech: TechMode, motif: &[u8], units: u32) -> bool {
        units <= self.max_domain_units && self.class_rows(tech, motif).next().is_some()
    }

    fn pmf(&self, row: &SlipRow, slip: i64) -> f64 {
        let p = match slip {
            ..=-4 => row.probs[0] * (1.0 - self.tail_decay) * self.tail_decay.powi(tail(slip)),
            4.. => row.probs[8] * (1.0 - self.tail_decay) * self.tail_decay.powi(tail(slip)),
            _ => row.probs[usize::try_from(slip + 4).unwrap_or(4)],
        };
        p.max(self.floor)
    }

    /// Effective off-allele slip probability at `allele_u`: flat plateau past `row.max_units` on
    /// `ONT`, linear off-rate tail on `HiFi` capped at `0.75`.
    fn base_off(&self, tech: TechMode, row: &SlipRow, allele_u: u32) -> f64 {
        let off0 = (1.0 - self.pmf(row, 0)).max(self.floor);
        if !matches!(tech, TechMode::HiFi) || allele_u <= row.max_units {
            return off0;
        }
        let excess = f64::from(allele_u - row.max_units) / f64::from(row.max_units.max(1));
        (off0 * self.hifi_tail_rate.mul_add(excess, 1.0)).min(0.75)
    }

    /// `ln K(slip)` at `allele_u` with the row's odds of slipping at all scaled by `theta`.
    pub(crate) fn ln_pmf(
        &self,
        (tech, row): (TechMode, &SlipRow),
        (allele_u, slip): (u32, i64),
        theta: f64,
    ) -> f64 {
        let off0 = (1.0 - self.pmf(row, 0)).max(self.floor);
        let off = self.base_off(tech, row, allele_u);
        let off_t = theta * off / (1.0 - off + theta * off);
        if slip == 0 {
            (1.0 - off_t).max(self.floor).ln()
        } else {
            (self.pmf(row, slip) * off_t / off0).ln()
        }
    }

    /// Validation rules.
    #[must_use]
    pub(crate) fn rules(&self) -> [(&'static str, bool); 7] {
        let rows_ok = self.ont.iter().chain(&self.hifi).all(|r| {
            let sum: f64 = r.probs.iter().sum();
            r.min_units <= r.max_units
                && r.probs.iter().all(|p| (0.0..=1.0).contains(p))
                && (sum - 1.0).abs() < 0.01
        });
        [
            (
                "long_slip rows: probs in [0, 1] summing to 1, min_units <= max_units",
                rows_ok,
            ),
            (
                "long_slip.tail_decay in (0, 1)",
                self.tail_decay > 0.0 && self.tail_decay < 1.0,
            ),
            (
                "long_slip.floor in (0, 0.1]",
                self.floor > 0.0 && self.floor <= 0.1,
            ),
            (
                "long_slip.min_window_share in [0, 1]",
                (0.0..=1.0).contains(&self.min_window_share),
            ),
            (
                "long_slip thetas > 0, priors >= 0 summing > 0",
                self.thetas_ok(),
            ),
            (
                "long_slip.hp_mismatch in (0, 0.5]",
                self.hp_mismatch > 0.0 && self.hp_mismatch <= 0.5,
            ),
            (
                "long_slip.max_domain_units >= 1, hifi_tail_rate in [0, 10], phased_tau >= 0",
                self.max_domain_units >= 1
                    && (0.0..=10.0).contains(&self.hifi_tail_rate)
                    && self.phased_tau >= 0.0,
            ),
        ]
    }

    fn thetas_ok(&self) -> bool {
        let prior_ok =
            |w: &[f64; SLIP_THETAS]| w.iter().all(|&x| x >= 0.0) && w.iter().sum::<f64>() > 0.0;
        self.thetas.iter().all(|&t| t > 0.0)
            && prior_ok(&self.ont_theta_prior)
            && prior_ok(&self.hifi_theta_prior)
    }
}

/// Units past `+-4`, as a `powi` exponent.
fn tail(slip: i64) -> i32 {
    i32::try_from(slip.unsigned_abs().saturating_sub(4)).unwrap_or(i32::MAX)
}

/// Per read, `ln K(u - a)` for each candidate allele `a`, at slip-odds multiplier `theta`.
fn read_lnk(
    obs: &[SpanningLongObs],
    (cands, rows): (&[u32], &[&SlipRow]),
    (tech, theta): (TechMode, f64),
    p: &LongSlipParams,
) -> Vec<Vec<f64>> {
    obs.iter()
        .map(|o| {
            let u = i64::from(o.decomp.repcn);
            let lnk =
                |(&a, r): (&u32, &&SlipRow)| p.ln_pmf((tech, r), (a, u - i64::from(a)), theta);
            cands.iter().zip(rows).map(lnk).collect()
        })
        .collect()
}

/// `(ln prior, per-read ln K)` of each multiplier.
type PerTheta = [(f64, Vec<Vec<f64>>)];

/// A genotype's log-likelihood over the multipliers' prior: `ln sum_t pi_t prod_i f_t(i)`.
fn genotype_ll(per_theta: &PerTheta, f: impl Fn(&[f64]) -> f64) -> f64 {
    let terms: Vec<f64> = per_theta
        .iter()
        .map(|(ln_pi, lnk)| ln_pi + lnk.iter().map(|r| f(r)).sum::<f64>())
        .collect();
    logsumexp(&terms)
}

/// Per-read normalized phase log-probabilities `(ln P(h=0|phase), ln P(h=1|phase))` from `HP`
/// tags or summed multi-`SNV` log-likelihoods across all phase-linked `o.snv_calls`.
struct HpTerms {
    ln_q: Vec<(f64, f64)>,
    phased: bool,
}

/// Orientation `(same, diff)` counts between two flank `SNV`s across reads covering both.
fn snv_pair_concordance(obs: &[SpanningLongObs], a: usize, b: usize) -> (usize, usize) {
    let (mut same, mut diff) = (0_usize, 0_usize);
    for o in obs {
        if let (Some(va), Some(vb)) = (
            o.snv_calls.get(a).copied().flatten(),
            o.snv_calls.get(b).copied().flatten(),
        ) {
            if va == vb {
                same += 1;
            } else {
                diff += 1;
            }
        }
    }
    (same, diff)
}

/// Picks the balanced flank `SNV` (`min(c0, c1) >= 2`) with the most phase-linked partner `SNV`s.
fn pick_primary_snv(obs: &[SpanningLongObs], num_snvs: usize) -> Option<usize> {
    let mut balanced = Vec::new();
    for s in 0..num_snvs {
        let (mut c0, mut c1) = (0_usize, 0_usize);
        for o in obs {
            match o.snv_calls.get(s).copied().flatten() {
                Some(0) => c0 += 1,
                Some(1) => c1 += 1,
                _ => {}
            }
        }
        let minor = c0.min(c1);
        if minor >= 2 {
            balanced.push((s, minor));
        }
    }
    balanced
        .iter()
        .max_by_key(|&&(s, minor)| {
            let partners = balanced
                .iter()
                .filter(|&&(t, _)| {
                    t != s && {
                        let (same, diff) = snv_pair_concordance(obs, s, t);
                        (same >= 2 && same >= 3 * diff) || (diff >= 2 && diff >= 3 * same)
                    }
                })
                .count();
            (partners, minor, std::cmp::Reverse(s))
        })
        .map(|&(s, _)| s)
}

/// Orients every phase-linked secondary `SNV` against the primary `SNV`, returning `(snv_idx, flip)`.
fn phased_snv_orientations(obs: &[SpanningLongObs]) -> Vec<(usize, bool)> {
    let num_snvs = obs.first().map_or(0, |o| o.snv_calls.len());
    let Some(primary) = pick_primary_snv(obs, num_snvs) else {
        return Vec::new();
    };
    let to_side = |a: Option<u8>, flip: bool| a.map(|v| (v == 0) ^ flip);
    let mut sides: Vec<Option<bool>> = obs
        .iter()
        .map(|o| to_side(o.snv_calls.get(primary).copied().flatten(), false))
        .collect();
    let mut linked = vec![(primary, false)];
    for s in (0..num_snvs).filter(|&s| s != primary) {
        let (mut same, mut diff) = (0_usize, 0_usize);
        for (o, &sd) in obs.iter().zip(&sides) {
            if let (Some(h1), Some(v)) = (sd, o.snv_calls.get(s).copied().flatten()) {
                if (v == 0) == h1 {
                    same += 1;
                } else {
                    diff += 1;
                }
            }
        }
        let flip = if same >= 2 && same >= 3 * diff {
            false
        } else if diff >= 2 && diff >= 3 * same {
            true
        } else {
            continue;
        };
        linked.push((s, flip));
        for (o, sd) in obs.iter().zip(&mut sides) {
            if sd.is_none() {
                *sd = to_side(o.snv_calls.get(s).copied().flatten(), flip);
            }
        }
    }
    linked
}

/// Per-read log-odds `ln P(snv_calls | h=0) - ln P(snv_calls | h=1)` summed across all
/// phase-linked flank `SNV`s, clamped to `[-6, 6]` so correlated artifacts cannot saturate.
fn snv_phase_log_odds(obs: &[SpanningLongObs], mismatch: f64) -> Vec<f64> {
    let linked = phased_snv_orientations(obs);
    if linked.is_empty() {
        return vec![0.0; obs.len()];
    }
    let step = ((1.0 - mismatch) / mismatch).ln();
    obs.iter()
        .map(|o| {
            let mut delta = 0.0_f64;
            for &(s, flip) in &linked {
                if let Some(v) = o.snv_calls.get(s).copied().flatten() {
                    delta += if (v == 0) ^ flip { step } else { -step };
                }
            }
            delta.clamp(-6.0, 6.0)
        })
        .collect()
}

fn odds_to_ln_q(delta: f64) -> (f64, f64) {
    let denom = ln_add_exp(0.0, -delta);
    (-denom, -delta - denom)
}

/// Aligns `snv_odds` sign to `HP=1/2` on partially-haplotagged BAMs (`+1.0` / `-1.0` when
/// concordant/anti-phased at `>= 3:1` with `>= 2` tagged reads; `0.0` if unlinked; `1.0` when no
/// `HP` tags exist).
fn align_snv_sign(obs: &[SpanningLongObs], snv_odds: &[f64]) -> f64 {
    if !obs.iter().any(|o| matches!(o.hp, Some(1 | 2))) {
        return 1.0;
    }
    let (mut same, mut diff) = (0_usize, 0_usize);
    for (o, &sd) in obs.iter().zip(snv_odds) {
        if sd.abs() <= 1e-9 {
            continue;
        }
        match o.hp {
            Some(1) => {
                if sd > 0.0 {
                    same += 1;
                } else {
                    diff += 1;
                }
            }
            Some(2) => {
                if sd < 0.0 {
                    same += 1;
                } else {
                    diff += 1;
                }
            }
            _ => {}
        }
    }
    if same >= 2 && same >= 3 * diff {
        1.0
    } else if diff >= 2 && diff >= 3 * same {
        -1.0
    } else {
        0.0
    }
}

impl HpTerms {
    fn new(obs: &[SpanningLongObs], mismatch: f64) -> Self {
        let step = ((1.0 - mismatch) / mismatch).ln();
        let snv_odds = snv_phase_log_odds(obs, mismatch);
        let snv_sign = align_snv_sign(obs, &snv_odds);
        let ln_q: Vec<(f64, f64)> = obs
            .iter()
            .zip(&snv_odds)
            .map(|(o, &sd)| {
                let delta = match o.hp {
                    Some(1) => step,
                    Some(2) => -step,
                    _ => sd * snv_sign,
                };
                odds_to_ln_q(delta)
            })
            .collect();
        let phased = ln_q.iter().any(|&(a, b)| (a - b).abs() > 1e-9);
        Self { ln_q, phased }
    }

    fn read_ll(r: &[f64], (a, b): (usize, usize), (lq0, lq1): (f64, f64), swap: bool) -> f64 {
        let (l0, l1) = if swap { (lq1, lq0) } else { (lq0, lq1) };
        ln_add_exp(l0 + r[a], l1 + r[b])
    }

    fn swap_ll(&self, per_theta: &PerTheta, ab: (usize, usize), swap: bool) -> f64 {
        let terms: Vec<f64> = per_theta
            .iter()
            .map(|(ln_pi, lnk)| {
                let ll: f64 = lnk
                    .iter()
                    .zip(&self.ln_q)
                    .map(|(r, &lq)| Self::read_ll(r, ab, lq, swap))
                    .sum();
                ln_pi + ll
            })
            .collect();
        logsumexp(&terms)
    }

    /// Het `(a, b)` log-likelihood over the multipliers and, with phased reads, both ways the
    /// haplotypes can carry the alleles (1/2 each), plus the winning orientation `best_swap`.
    fn het_ll(&self, per_theta: &PerTheta, ab: (usize, usize)) -> (f64, bool) {
        let ll_f = self.swap_ll(per_theta, ab, false);
        if !self.phased {
            return (ll_f, false);
        }
        let ll_t = self.swap_ll(per_theta, ab, true);
        (ln_add_exp(ll_f, ll_t) - std::f64::consts::LN_2, ll_t > ll_f)
    }
}

/// Best hom log-likelihood and best het `(ll, a, b, swap)` over `c` candidates (first best on ties).
fn best_genotypes(
    per_theta: &PerTheta,
    c: usize,
    hp: &HpTerms,
) -> (f64, (f64, usize, usize, bool)) {
    let mut hom = f64::NEG_INFINITY;
    let mut het = (f64::NEG_INFINITY, 0, 0, false);
    for a in 0..c {
        hom = hom.max(genotype_ll(per_theta, |r| r[a]));
        for b in a + 1..c {
            let (ll, swap) = hp.het_ll(per_theta, (a, b));
            if ll > het.0 {
                het = (ll, a, b, swap);
            }
        }
    }
    (hom, het)
}

fn joint_resp_h0(
    lnk: &[Vec<f64>],
    ln_q: &[(f64, f64)],
    (a, b, best_swap, is_het): (usize, usize, bool, bool),
) -> Vec<f64> {
    if !is_het {
        return vec![1.0; lnk.len()];
    }
    lnk.iter()
        .zip(ln_q)
        .map(|(r, &(lq0, lq1))| {
            let (l0, l1) = if best_swap {
                (lq1 + r[a], lq0 + r[b])
            } else {
                (lq0 + r[a], lq1 + r[b])
            };
            (l0 - ln_add_exp(l0, l1)).exp().clamp(1e-4, 1.0 - 1e-4)
        })
        .collect()
}

/// The kernel's phase of close splits (`<= max_domain_units`, period `2..=6`), or `None` outside
/// its domain (not `ONT`/`HiFi`, amplicon/capture, multi-motif, too few reads near median, `EM`
/// centres `mus` too far apart, median `> max_domain_units`): there the `BIC` rule stays.
pub(crate) fn kernel_phase(
    obs: &[SpanningLongObs],
    locus: &LocusSpec,
    ((tech, assay), mus, has_phase_evidence): ((TechMode, AssayMode), (f64, f64), bool),
    params: &ShortModelParams,
) -> Option<PhaseAssignment> {
    let p = &params.long_slip;
    let [motif] = locus.motifs_ref_oriented.as_slice() else {
        return None;
    };
    let mut units: Vec<u32> = obs.iter().map(|o| o.decomp.repcn).collect();
    units.sort_unstable();
    let med = *units.get((units.len().max(1) - 1) >> 1)?;
    let win_w = p.candidate_units.max(med >> 3);
    let (lo, hi) = (med.saturating_sub(win_w), med + win_w);
    let inside = units.iter().filter(|&&u| (lo..=hi).contains(&u)).count();
    let usable = !matches!(assay, AssayMode::Amplicon | AssayMode::Capture)
        && usize_to_f64(inside) >= p.min_window_share * usize_to_f64(units.len())
        && (mus.0 - mus.1).abs() <= f64::from(p.candidate_units)
        && p.in_domain(tech, motif, med);
    if !usable {
        return None;
    }
    let cands: Vec<u32> = (lo..=hi).collect();
    let rows: Option<Vec<&SlipRow>> = cands.iter().map(|&a| p.row_for(tech, motif, a)).collect();
    let rows = rows?;
    let grid = (cands.as_slice(), rows.as_slice());
    let (unphased_tau, prior) = p.tech_terms(tech);
    let hp = HpTerms::new(obs, p.hp_mismatch);
    let tau = if has_phase_evidence && hp.phased {
        p.phased_tau
    } else {
        unphased_tau
    };
    let per_theta: Vec<(f64, Vec<Vec<f64>>)> = (p.thetas.iter().zip(prior))
        .filter(|&(_, &w)| w > 0.0)
        .map(|(&t, &w)| (w.ln(), read_lnk(obs, grid, (tech, t), p)))
        .collect();
    let (ll_hom, (ll_het, a, b, best_swap)) = best_genotypes(&per_theta, cands.len(), &hp);
    let lbf = ll_het - ll_hom;
    let is_het = lbf >= tau;
    let lnk = read_lnk(obs, grid, (tech, 1.0), p);
    Some(PhaseAssignment {
        is_heterozygous: is_het,
        resp_h0: joint_resp_h0(&lnk, &hp.ln_q, (a, b, best_swap, is_het)),
        gq: margin_gq(lbf - tau, params.long_gq.margin_phred_scale),
    })
}

#[path = "long_slip_kernel_table.rs"]
mod table;

#[cfg(test)]
#[path = "long_slip_kernel_tests.rs"]
mod tests;
