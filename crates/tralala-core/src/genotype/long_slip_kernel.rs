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
    /// sees tagged reads only when the two length clusters do not differ in `HP`; a het then
    /// needs each haplotype to hold its own length, so a tagged hom's slips, alike on both
    /// haplotypes, cannot pass for one (sim ld250 ONT 15x tagged homs, #106 round 199).
    pub hp_mismatch: f64,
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
        let (period, class) = (u32::try_from(motif.len()).ok(), motif_class(motif));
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

    /// Whether `units` is at most the last row's `max_units` of this motif (shorter alleles
    /// slip less, so the first row covers them).
    pub(crate) fn in_domain(&self, tech: TechMode, motif: &[u8], units: u32) -> bool {
        self.class_rows(tech, motif)
            .last()
            .is_some_and(|r| units <= r.max_units)
    }

    fn pmf(&self, row: &SlipRow, slip: i64) -> f64 {
        let p = match slip {
            ..=-4 => row.probs[0] * (1.0 - self.tail_decay) * self.tail_decay.powi(tail(slip)),
            4.. => row.probs[8] * (1.0 - self.tail_decay) * self.tail_decay.powi(tail(slip)),
            _ => row.probs[usize::try_from(slip + 4).unwrap_or(4)],
        };
        p.max(self.floor)
    }

    /// `ln K(slip)` with the row's odds of slipping at all scaled by `theta`.
    fn ln_pmf(&self, row: &SlipRow, slip: i64, theta: f64) -> f64 {
        let off = (1.0 - self.pmf(row, 0)).max(self.floor);
        let off_t = theta * off / (1.0 - off + theta * off);
        if slip == 0 {
            (1.0 - off_t).max(self.floor).ln()
        } else {
            (self.pmf(row, slip) * off_t / off).ln()
        }
    }

    /// Validation rules.
    #[must_use]
    pub(crate) fn rules(&self) -> [(&'static str, bool); 6] {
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
    theta: f64,
    p: &LongSlipParams,
) -> Vec<Vec<f64>> {
    obs.iter()
        .map(|o| {
            let u = i64::from(o.decomp.repcn);
            let lnk = |(&a, r): (&u32, &&SlipRow)| p.ln_pmf(r, u - i64::from(a), theta);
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

/// Haplotags of the reads, for the het term: each read's side (`Some(true)` for `HP` 1), and
/// `ln(1 - e)`, `ln e` of a tag naming the other allele's haplotype.
struct HpTerms {
    sides: Vec<Option<bool>>,
    ln_keep: f64,
    ln_other: f64,
}

/// Haplotype sides from flank `o.snv_calls` when `o.hp` tags are absent: picks the most balanced
/// SNV (`min(c0, c1) >= 2`) and fills untagged reads from phase-linked secondary SNVs.
fn snv_sides(obs: &[SpanningLongObs]) -> Vec<Option<bool>> {
    let num_snvs = obs.first().map_or(0, |o| o.snv_calls.len());
    let mut best: Option<(usize, usize)> = None;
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
        if minor >= 2 && best.is_none_or(|(_, b)| minor > b) {
            best = Some((s, minor));
        }
    }
    let Some((primary, _)) = best else {
        return vec![None; obs.len()];
    };
    let to_side = |a: Option<u8>, flip: bool| a.map(|v| (v == 0) ^ flip);
    let mut sides: Vec<Option<bool>> = obs
        .iter()
        .map(|o| to_side(o.snv_calls.get(primary).copied().flatten(), false))
        .collect();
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
        for (o, sd) in obs.iter().zip(&mut sides) {
            if sd.is_none() {
                *sd = to_side(o.snv_calls.get(s).copied().flatten(), flip);
            }
        }
    }
    sides
}

impl HpTerms {
    fn new(obs: &[SpanningLongObs], mismatch: f64) -> Self {
        let hp_side = |o: &SpanningLongObs| match o.hp {
            Some(1) => Some(true),
            Some(2) => Some(false),
            _ => None,
        };
        let has_hp = obs.iter().any(|o| matches!(o.hp, Some(1 | 2)));
        let sides = if has_hp {
            obs.iter().map(hp_side).collect()
        } else {
            snv_sides(obs)
        };
        Self {
            sides,
            ln_keep: (1.0 - mismatch).ln(),
            ln_other: mismatch.ln(),
        }
    }

    /// One read's het log-likelihood: an untagged read is from either allele with chance 1/2;
    /// a tagged one from its haplotype's allele (`swap` says which haplotype carries `a`).
    fn read_ll(&self, r: &[f64], (a, b): (usize, usize), side: Option<bool>, swap: bool) -> f64 {
        match side {
            None => ln_add_exp(r[a], r[b]) - std::f64::consts::LN_2,
            Some(h1) => {
                let (own, other) = if h1 == swap { (b, a) } else { (a, b) };
                ln_add_exp(self.ln_keep + r[own], self.ln_other + r[other])
            }
        }
    }

    /// Het `(a, b)` log-likelihood over the multipliers and, with tagged reads, both ways the
    /// haplotypes can carry the alleles (1/2 each).
    fn het_ll(&self, per_theta: &PerTheta, ab: (usize, usize)) -> f64 {
        let tagged = self.sides.iter().any(Option::is_some);
        let swaps: &[bool] = if tagged { &[false, true] } else { &[false] };
        let ln_half = if tagged { -std::f64::consts::LN_2 } else { 0.0 };
        let mut terms = Vec::with_capacity(per_theta.len() * swaps.len());
        for (ln_pi, lnk) in per_theta {
            for &swap in swaps {
                let reads = lnk.iter().zip(&self.sides);
                let ll: f64 = reads.map(|(r, &s)| self.read_ll(r, ab, s, swap)).sum();
                terms.push(ln_pi + ln_half + ll);
            }
        }
        logsumexp(&terms)
    }
}

/// Best hom log-likelihood and best het `(ll, a, b)` over `c` candidates (first best on ties).
fn best_genotypes(per_theta: &PerTheta, c: usize, hp: &HpTerms) -> (f64, (f64, usize, usize)) {
    let mut hom = f64::NEG_INFINITY;
    let mut het = (f64::NEG_INFINITY, 0, 0);
    for a in 0..c {
        hom = hom.max(genotype_ll(per_theta, |r| r[a]));
        for b in a + 1..c {
            let ll = hp.het_ll(per_theta, (a, b));
            if ll > het.0 {
                het = (ll, a, b);
            }
        }
    }
    (hom, het)
}

/// The kernel's phase of unphased reads, or `None` outside its domain (not `ONT`/`HiFi`, an
/// amplicon or capture, not one motif, too few reads near the median, `EM` centres `mus` too
/// far apart, median past the trained lengths): there the `BIC` rule stays.
pub(crate) fn kernel_phase(
    obs: &[SpanningLongObs],
    locus: &LocusSpec,
    ((tech, assay), mus): ((TechMode, AssayMode), (f64, f64)),
    params: &ShortModelParams,
) -> Option<PhaseAssignment> {
    let p = &params.long_slip;
    let [motif] = locus.motifs_ref_oriented.as_slice() else {
        return None;
    };
    let mut units: Vec<u32> = obs.iter().map(|o| o.decomp.repcn).collect();
    units.sort_unstable();
    let med = *units.get((units.len().max(1) - 1) >> 1)?;
    let (lo, hi) = (
        med.saturating_sub(p.candidate_units),
        med + p.candidate_units,
    );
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
    let (tau, prior) = p.tech_terms(tech);
    let per_theta: Vec<(f64, Vec<Vec<f64>>)> = (p.thetas.iter().zip(prior))
        .filter(|&(_, &w)| w > 0.0)
        .map(|(&t, &w)| (w.ln(), read_lnk(obs, grid, t, p)))
        .collect();
    let hp = HpTerms::new(obs, p.hp_mismatch);
    let (ll_hom, (ll_het, a, b)) = best_genotypes(&per_theta, cands.len(), &hp);
    let lbf = ll_het - ll_hom;
    let is_het = lbf >= tau;
    // Read responsibilities from the row kernel itself (multiplier 1).
    let lnk = read_lnk(obs, grid, 1.0, p);
    let resp_h0 = lnk
        .iter()
        .map(|r| {
            let r0 = (r[a] - ln_add_exp(r[a], r[b]))
                .exp()
                .clamp(1e-4, 1.0 - 1e-4);
            if is_het { r0 } else { 1.0 }
        })
        .collect();
    Some(PhaseAssignment {
        is_heterozygous: is_het,
        resp_h0,
        gq: margin_gq(lbf - tau, params.long_gq.margin_phred_scale),
    })
}

#[path = "long_slip_kernel_table.rs"]
mod table;

#[cfg(test)]
#[path = "long_slip_kernel_tests.rs"]
mod tests;
