//! Motif-gated allele classes (`"class_motif"` JSON section, ws-15).
//!
//! A pack without length bands whose class is defined by a motif the default lacks (FAME
//! `TTTCA` insertions in a `TTTTA` repeat) is called from reads showing that motif, never from
//! length: the short-read branch posterior put pure 300-unit `TAAAA` alleles on the FAME1
//! pathogenic branch (its one-unit-length geometry fits partials better than the default's
//! mixed `TAAAA`/`TAA` one), and left FAME3/FAME8 carriers on the default branch.
//!
//! Only reads tied to the locus count (placed there, or a mate there): FAME1/3/8 and SCA37 share
//! the `AAATG`/`AAAAT` motifs, and pure class-motif reads also come from reference `(ATTTC)n`
//! tracts. A class segment deep in the repeat (SCA37 `GAAAT` behind >= 290 bp of `AAAAT`) is
//! then read only by pairs whose insert reaches it (`expected_class`).

use std::collections::BTreeSet;

use serde::{Deserialize, Serialize};

use crate::clinical::ClinicalSpec;
use crate::genotype::types::{CalledAllele, LocusJob, RawReadRecord};
use crate::num::usize_to_f64;
use crate::seq::revcomp_bytes;

/// The `"class_motif"` JSON section.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct ClassMotifParams {
    /// Consecutive class-motif units (either strand) a read must show to evidence the class (`5`).
    pub min_units: usize,
    /// Reads showing them that call the class (`2`): one chimeric or mismapped read does not.
    pub min_reads: usize,
    /// Class molecules a het carrier would show here (`expected_class`) for no motif read to
    /// resolve a sequence-less allele as the default class (`5.0`).
    pub absent_min_expected: f64,
    /// Share of those expected molecules the reads must show for a germline allele (`0.2`);
    /// fewer (but `min_reads`) are a mosaic minority. Sim carriers reach >= 0.29 (FAME8 4/14 at
    /// 30x), 2-5% class minorities <= 0.15.
    pub het_fraction_min: f64,
    /// Broken units (one base substituted, lost or added) a long-read run may hold (`1`).
    pub max_errors_long: usize,
}

impl ClassMotifParams {
    /// The defaults.
    pub const DEFAULT: Self = Self {
        min_units: 5,
        min_reads: 2,
        absent_min_expected: 5.0,
        het_fraction_min: 0.2,
        max_errors_long: 1,
    };

    /// Validation rules.
    #[must_use]
    pub(crate) fn rules(self) -> [(&'static str, bool); 3] {
        [
            ("class_motif.min_units >= 2", self.min_units >= 2),
            ("class_motif.min_reads >= 1", self.min_reads >= 1),
            (
                "0 <= class_motif.het_fraction_min <= 1",
                (0.0..=1.0).contains(&self.het_fraction_min),
            ),
        ]
    }
}

impl Default for ClassMotifParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

/// Sequencing context of the class dosage: haploid flank depth, mean read length and insert
/// size; long reads span the repeat, `insert_mean` infinite.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub(crate) struct MotifDepth {
    pub(crate) depth: f64,
    pub(crate) read_len: f64,
    pub(crate) insert_mean: f64,
    pub(crate) insert_sd: f64,
}

impl MotifDepth {
    /// From the sample profile: flank depth per haplotype of `ploidy`; long reads span all.
    pub(crate) fn of(profile: &crate::genotype::calibrate::SampleProfile, ploidy: usize) -> Self {
        let long = profile.tech.is_long_read();
        Self {
            depth: profile.flank_depth / usize_to_f64(ploidy.max(1)),
            read_len: profile.mean_read_len,
            insert_mean: if long {
                f64::INFINITY
            } else {
                profile.insert_mean
            },
            insert_sd: profile.insert_sd,
        }
    }

    /// These reads thinned to `ratio` of the molecules.
    pub(crate) fn thinned(self, ratio: f64) -> Self {
        Self {
            depth: self.depth * ratio,
            ..self
        }
    }

    fn long_reads(&self) -> bool {
        self.insert_mean.is_infinite()
    }

    /// `P(insert >= t)` under a normal insert size (Abramowitz-Stegun 7.1.26 `erfc`).
    fn insert_tail(&self, t: f64) -> f64 {
        if self.long_reads() || self.insert_sd <= 0.0 {
            return if self.insert_mean >= t { 1.0 } else { 0.0 };
        }
        let z = (t - self.insert_mean) / (self.insert_sd * std::f64::consts::SQRT_2);
        let u = 1.0 / (1.0 + 0.327_591_1 * z.abs());
        let poly = u
            * (0.254_829_592
                + u * (-0.284_496_736
                    + u * (1.421_413_741 + u * (-1.453_152_027 + u * 1.061_405_429))));
        let erfc = poly * (-z * z).exp();
        0.5 * if z >= 0.0 { erfc } else { 2.0 - erfc }
    }
}

/// A read's `(qname, seq)`.
type NamedSeq<'a> = (&'a [u8], &'a [u8]);

/// Whether units `need` of `unit` follow from `seq[i..]`: exact units, up to `errs` broken ones
/// (one base substituted, lost or added) between them; the last one exact.
fn run_at(seq: &[u8], i: usize, unit: &[u8], need: usize, errs: usize) -> bool {
    let k = unit.len();
    if seq.get(i..i + k) == Some(unit) {
        return need <= 1 || run_at(seq, i + k, unit, need - 1, errs);
    }
    errs > 0
        && need > 1
        && [k - 1, k, k + 1]
            .iter()
            .any(|&s| run_at(seq, i + s, unit, need - 1, errs - 1))
}

/// Whether `seq` holds `n` consecutive units of `motif` in any phase, on either strand, `errs`
/// of them broken.
fn has_run(seq: &[u8], motif: &[u8], n: usize, errs: usize) -> bool {
    let k = motif.len();
    if k == 0 || seq.len() < k * n {
        return false;
    }
    [motif.to_vec(), revcomp_bytes(motif)].iter().any(|m| {
        (0..k).any(|r| {
            let unit = [&m[r..], &m[..r]].concat();
            (0..=seq.len() - k).any(|i| run_at(seq, i, &unit, n, errs))
        })
    })
}

/// The first class of `spec` whose motif `seq` shows as a run of `n` units (`errs` broken).
fn class_in<'a>(spec: &'a ClinicalSpec, seq: &[u8], n: usize, errs: usize) -> Option<&'a str> {
    (spec.classes.iter())
        .find(|c| c.motifs.iter().any(|m| has_run(seq, m, n, errs)))
        .map(|c| c.id.as_str())
}

/// Whether `r` is locus evidence: placed in the window (uniquely, or with its mate there), or
/// an in-repeat read whose mate is there; unplaced pairs (FASTQ baiting) count too. Sink-tract
/// pairs placed elsewhere and `MAPQ` 0 reads of another `AAATG` locus do not.
fn at_locus(r: &RawReadRecord, (lo, hi): (i64, i64)) -> bool {
    let inside = |p: i64| p >= lo && p < hi;
    let placed_here = r.pos0 >= 0 && r.end0 > lo && r.pos0 < hi;
    (r.pos0 < 0 && r.next_pos0 < 0) || (placed_here && r.mapq > 0) || inside(r.next_pos0)
}

/// `(qname, seq)` of the non-duplicate locus-evidence reads in window `win`.
fn locus_reads(reads: &[RawReadRecord], win: (i64, i64)) -> Vec<NamedSeq<'_>> {
    (reads.iter())
        .filter(|r| !r.is_duplicate() && at_locus(r, win))
        .map(|r| (r.qname.as_slice(), r.seq.as_slice()))
        .collect()
}

/// What the motif evidence says beyond the alleles' classes.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum MotifCall {
    /// Nothing more.
    Clear,
    /// A shown class no allele can hold.
    Unplaced,
    /// A class shown by fewer molecules than a het carrier gives: a mosaic minority.
    Mosaic(String),
    /// A sequence-less allele past the default's range whose class the reads cannot tell.
    LongUnresolved,
}

impl MotifCall {
    /// `(STR_ZYG, CLASS_UNRESOLVED, mosaic flag)` after the motif call: a class shown but
    /// unplaced is `inconclusive` and unresolved; a long allele of untold class is never
    /// `unaffected`; a mosaic minority is `inconclusive` with its `MOSAIC_<BAND>` flag.
    pub(crate) fn settle(
        &self,
        spec: Option<&ClinicalSpec>,
        (zyg, unresolved): (Option<&'static str>, bool),
    ) -> (Option<&'static str>, bool, Option<String>) {
        match self {
            Self::Unplaced if zyg.is_some() => (Some("inconclusive"), true, None),
            Self::LongUnresolved if zyg == Some("unaffected") => (Some("inconclusive"), true, None),
            Self::Mosaic(class) => {
                let flag = spec.and_then(|s| crate::clinical::mosaic_flag(s, class, 0));
                (zyg.and(Some("inconclusive")), unresolved, flag.map(|f| f.0))
            }
            _ => (zyg, unresolved, None),
        }
    }
}

/// Locus-tied molecules of one carrier haplotype expected to show `n` consecutive units of a
/// `k`-bp class motif. `geometry` is the class's `[bp before, motif segment units, bp after]`
/// (pack minima). A read starting `x` bp past a flank edge holds `n` units of the segment for
/// `x` in `[d + nk - R, d + S - nk]` (`d` its distance from that flank); it is tied to the locus
/// when it reaches the flank (`x <= 0`), else when its mate does: half the pairs face that
/// flank, and their insert must reach `x + 2R`. Both flanks, capped at every such start.
pub(crate) fn expected_class(dp: MotifDepth, geometry: [u32; 3], k: usize, n: usize) -> f64 {
    let (len, run) = (dp.read_len, usize_to_f64(n * k));
    let seg = usize_to_f64(k) * f64::from(geometry[1]).max(usize_to_f64(n));
    if dp.depth <= 0.0 || len < run {
        return 0.0;
    }
    let side = |dist: f64| {
        let (first, last) = ((dist + run - len).ceil(), dist + seg - run);
        let at_flank = (last.min(0.0) - first + 1.0).max(0.0);
        let (mut start, mut inner) = (first.max(1.0), 0.0);
        while start <= last {
            inner += if dp.long_reads() {
                1.0
            } else {
                0.5 * dp.insert_tail(start + 2.0 * len)
            };
            start += 1.0;
        }
        at_flank + inner
    };
    let starts = side(f64::from(geometry[0])) + side(f64::from(geometry[2]));
    dp.depth / len * starts.min((len + seg - 2.0 * run + 1.0).max(0.0))
}

/// What [`assign_motif_classes`] weighs: locus reads, depth and the default class's most units.
pub(crate) struct Evidence<'a> {
    pub(crate) reads: &'a [NamedSeq<'a>],
    pub(crate) depth: MotifDepth,
    pub(crate) default_max: u32,
}

impl Evidence<'_> {
    /// Broken units a run may hold: `max_errors_long` on long reads, none on short ones.
    const fn errs(&self, p: &ClassMotifParams) -> usize {
        if self.depth.insert_mean.is_infinite() {
            p.max_errors_long
        } else {
            0
        }
    }
}

/// [`assign_motif_classes`] on `job`'s locus reads and depth.
pub(crate) fn apply(job: &LocusJob<'_>, alleles: &mut [CalledAllele]) -> MotifCall {
    let Some(spec) = job.locus.clinical.as_ref().filter(|c| c.motif_gated()) else {
        return MotifCall::Clear;
    };
    let [lo, hi] = [job.ref_ctx.win_start0, job.ref_ctx.win_end0]
        .map(|x| i64::try_from(x).unwrap_or(i64::MAX));
    let reads = locus_reads(job.reads, (lo, hi));
    let default_max = job
        .locus
        .branches
        .first()
        .map_or(u32::MAX, crate::catalog::ClassBranch::count_ceiling);
    let ev = Evidence {
        reads: &reads,
        depth: job.depth,
        default_max,
    };
    assign_motif_classes(alleles, spec, &ev, &job.class_motif)
}

/// Per class: `(id, molecules showing it, molecules a het carrier shows)`, and whether any read
/// shows a class motif at all.
fn class_dosage<'a>(
    spec: &'a ClinicalSpec,
    ev: &Evidence<'_>,
    p: &ClassMotifParams,
) -> (Vec<(&'a str, usize, f64)>, bool) {
    let errs = if ev.depth.long_reads() {
        p.max_errors_long
    } else {
        0
    };
    let hits: BTreeSet<(&str, &[u8])> = (ev.reads.iter())
        .filter_map(|&(q, s)| class_in(spec, s, p.min_units, errs).map(|c| (c, q)))
        .collect();
    let dose = (spec.classes.iter())
        .filter(|c| !c.motifs.is_empty())
        .map(|c| {
            let m = hits.iter().filter(|h| h.0 == c.id).count();
            let k = c.motifs.first().map_or(0, Vec::len);
            let geom = c.motif_geometry.unwrap_or([0, 0, 0]);
            (
                c.id.as_str(),
                m,
                expected_class(ev.depth, geom, k, p.min_units),
            )
        })
        .collect();
    (dose, !hits.is_empty())
}

/// Re-assigns the class of each allele of a motif-gated locus from motif evidence: a class needs
/// `min_reads` molecules (distinct `qname`s) showing its motif, and `het_fraction_min` of a het
/// carrier's expected molecules, else it is a [`MotifCall::Mosaic`] minority given to no allele.
/// An allele sequence showing the shown class takes it; one without a class motif is the
/// default, resolved; one showing an unshown class (a one-read medoid, a branch-guided
/// consensus) is the default, unresolved. A sequence-less allele keeps a shown class, else is
/// the default, resolved only when no read shows a class motif where a carrier would show
/// `absent_min_expected`; one past the default's range left unresolved is
/// [`MotifCall::LongUnresolved`]. A shown class no allele holds goes to the longest
/// sequence-less allele, else it is [`MotifCall::Unplaced`].
pub(crate) fn assign_motif_classes(
    alleles: &mut [CalledAllele],
    spec: &ClinicalSpec,
    ev: &Evidence<'_>,
    p: &ClassMotifParams,
) -> MotifCall {
    if !spec.motif_gated() {
        return MotifCall::Clear;
    }
    let (dose, any_hit) = class_dosage(spec, ev, p);
    let seen = dose.iter().find(|d| d.1 >= p.min_reads);
    let germline = |d: &&(&str, usize, f64)| usize_to_f64(d.1) >= p.het_fraction_min * d.2;
    let shown = seen.filter(germline).map(|d| d.0);
    let reach = dose.iter().map(|d| d.2).fold(0.0, f64::max);
    // ponytail: absence is judged over the whole locus, not per flank, so a carrier baited
    // from one flank only can still look absent; needs per-flank read counts.
    let absent = !any_hit && reach >= p.absent_min_expected;
    // Shorter than every motif class can be: the default (ws-13 class length bounds).
    let floor = (spec.classes.iter())
        .filter(|c| !c.motifs.is_empty())
        .map(|c| c.min_units.unwrap_or(0))
        .min()
        .unwrap_or(0);
    let too_short = |a: &CalledAllele| a.ci_hi.max(a.repcn) < floor;
    for a in alleles.iter_mut() {
        let own = (a.alt_seq.as_ref()).map(|s| class_in(spec, s, p.min_units, ev.errs(p)));
        let (class, resolved) = match own {
            Some(None) => (None, true),
            Some(Some(c)) => (shown.filter(|&s| s == c), shown == Some(c)),
            None => (
                shown.filter(|&s| s == a.branch_id),
                shown == Some(a.branch_id.as_str()) || absent || too_short(a),
            ),
        };
        class.unwrap_or("default").clone_into(&mut a.branch_id);
        a.class_resolved = resolved;
    }
    if let Some(d) = seen.filter(|d| !germline(d)) {
        return MotifCall::Mosaic(d.0.to_owned());
    }
    place_shown(alleles, shown, ev.default_max)
}

/// Gives a shown class no allele holds to the longest sequence-less allele; flags an unresolved
/// sequence-less allele past `default_max`.
fn place_shown(alleles: &mut [CalledAllele], shown: Option<&str>, default_max: u32) -> MotifCall {
    if let Some(c) = shown.filter(|&c| alleles.iter().all(|a| a.branch_id != c)) {
        let free = alleles.iter_mut().filter(|a| a.alt_seq.is_none());
        let Some(a) = free.max_by_key(|a| a.repcn) else {
            return MotifCall::Unplaced;
        };
        c.clone_into(&mut a.branch_id);
        a.class_resolved = true;
    }
    let open = |a: &CalledAllele| a.alt_seq.is_none() && !a.class_resolved && a.repcn > default_max;
    if alleles.iter().any(open) {
        MotifCall::LongUnresolved
    } else {
        MotifCall::Clear
    }
}

#[cfg(test)]
#[path = "class_motif_tests.rs"]
mod tests;
