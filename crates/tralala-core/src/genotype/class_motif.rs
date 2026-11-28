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
    /// Molecules, as a multiple of a het's expected, for two sequence-less alleles to keep one
    /// shown class (`1.5`): a het's count never makes a homozygote.
    pub hom_fraction_min: f64,
    /// Share of an allele's (or read's) k-mers that are default-motif units for default-motif
    /// evidence past the default's range (`0.7`).
    pub default_share_min: f64,
    /// Bases each side of the reference repeat still read as repeat (`30`): aligners shift an
    /// expansion's insertion a few bases into the flank (FAME1 ONT: 2 bp).
    pub repeat_pad_bp: u64,
    /// Periodicity (`periodicity`) a short-read stretch needs to count as a foreign repeat
    /// (`0.9`): a pure repeat is ~1, a padded flank-plus-repeat part well below.
    pub foreign_periodicity_min: f64,
    /// Share of each class segment-range bound an allele's `MC` may overshoot and still fit it
    /// (`0.1`), when several shown classes share its motifs (GOLGA8A `CCCTCT_exp` and
    /// `CT_CCCTCT_mixed`: `CT` <= 115 against >= 300).
    pub fit_tolerance: f64,
}

impl ClassMotifParams {
    /// The defaults.
    pub const DEFAULT: Self = Self {
        min_units: 5,
        min_reads: 2,
        absent_min_expected: 5.0,
        het_fraction_min: 0.2,
        max_errors_long: 1,
        hom_fraction_min: 1.5,
        default_share_min: 0.7,
        repeat_pad_bp: 30,
        foreign_periodicity_min: 0.9,
        fit_tolerance: 0.1,
    };

    /// Validation rules.
    #[must_use]
    pub(crate) fn rules(self) -> [(&'static str, bool); 8] {
        [
            ("class_motif.min_units >= 2", self.min_units >= 2),
            ("class_motif.min_reads >= 1", self.min_reads >= 1),
            (
                "0 <= class_motif.het_fraction_min <= 1",
                (0.0..=1.0).contains(&self.het_fraction_min),
            ),
            (
                "class_motif.absent_min_expected > 0",
                self.absent_min_expected > 0.0,
            ),
            (
                "class_motif.max_errors_long < class_motif.min_units - 1",
                self.max_errors_long + 1 < self.min_units,
            ),
            (
                "class_motif.hom_fraction_min >= 1",
                self.hom_fraction_min >= 1.0,
            ),
            (
                "0 <= class_motif.default_share_min, foreign_periodicity_min <= 1",
                (0.0..=1.0).contains(&self.default_share_min)
                    && (0.0..=1.0).contains(&self.foreign_periodicity_min),
            ),
            (
                "0 <= class_motif.fit_tolerance < 1",
                (0.0..1.0).contains(&self.fit_tolerance),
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
            // A run starts on an exact unit: a broken first unit would be any k bases.
            (0..=seq.len() - k).any(|i| {
                seq.get(i..i + k) == Some(unit.as_slice()) && run_at(seq, i, &unit, n, errs)
            })
        })
    })
}

/// Every class of `spec` whose every motif `seq` shows as a run of `n` units (`errs` broken):
/// a compound het's two single-motif alleles are not the two-motif complex.
fn classes_in<'a>(spec: &'a ClinicalSpec, seq: &[u8], n: usize, errs: usize) -> Vec<&'a str> {
    (spec.classes.iter())
        .filter(|c| !c.motifs.is_empty() && c.motifs.iter().all(|m| has_run(seq, m, n, errs)))
        .map(|c| c.id.as_str())
        .collect()
}

/// Whether `r` is locus evidence: placed in the window (uniquely, or with its mate there), or
/// an in-repeat read whose mate is there; unplaced pairs (FASTQ baiting) count too. Sink-tract
/// pairs placed elsewhere and `MAPQ` 0 reads of another `AAATG` locus do not.
fn at_locus(r: &RawReadRecord, (lo, hi): (i64, i64)) -> bool {
    let inside = |p: i64| p >= lo && p < hi;
    let placed_here = r.pos0 >= 0 && r.end0 > lo && r.pos0 < hi;
    (r.pos0 < 0 && r.next_pos0 < 0) || (placed_here && r.mapq > 0) || inside(r.next_pos0)
}

/// The bases of `r` over the repeat `span`: a read aligned over the window, over its alignment
/// to the repeat plus the soft clips beside it (the expansion's bases); any other (an in-repeat
/// mate placed elsewhere, an unplaced read) whole. Flank tracts are no class: RFC1's flank holds
/// an imperfect `AAGAG` run, and a long read's far bases other loci's.
fn repeat_part(r: &RawReadRecord, win: (i64, i64), span: (u64, u64)) -> &[u8] {
    let here = r.pos0 >= 0 && r.end0 > win.0 && r.pos0 < win.1;
    let len = r.seq.len();
    let [lead, trail] = [r.lead_soft_clip, r.trail_soft_clip].map(|c| (c as usize).min(len));
    // Aligned wholly beside the repeat: only the clip that reaches into it.
    if here && u64::try_from(r.end0).is_ok_and(|x| x <= span.0) {
        return r.seq.get(len - trail..).unwrap_or(&r.seq);
    }
    if here && u64::try_from(r.pos0).is_ok_and(|x| x >= span.1) {
        return r.seq.get(..lead).unwrap_or(&r.seq);
    }
    let Some((mut b, mut e)) = here
        .then(|| r.project_ref_span_to_query(span.0, span.1))
        .flatten()
    else {
        return &r.seq;
    };
    if u64::try_from(r.pos0).is_ok_and(|p| p >= span.0) {
        (b, e) = (0, e.max(lead));
    }
    if u64::try_from(r.end0).is_ok_and(|x| x <= span.1) {
        (b, e) = (b.min(len.saturating_sub(trail)), len);
    }
    r.seq.get(b..e).unwrap_or(&r.seq)
}

/// `(qname, repeat bases)` ([`repeat_part`]) of the non-duplicate locus-evidence reads of `win`.
fn locus_reads(reads: &[RawReadRecord], win: (i64, i64), span: (u64, u64)) -> Vec<NamedSeq<'_>> {
    (reads.iter())
        .filter(|r| !r.is_duplicate() && at_locus(r, win))
        .map(|r| (r.qname.as_slice(), repeat_part(r, win, span)))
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
            Self::LongUnresolved if matches!(zyg, Some("unaffected" | "carrier")) => {
                (Some("inconclusive"), true, None)
            }
            Self::Mosaic(class) => {
                let flag = spec.and_then(|s| crate::clinical::mosaic_flag(s, class, 0));
                (zyg.and(Some("inconclusive")), unresolved, flag.map(|f| f.0))
            }
            _ => (zyg, unresolved, None),
        }
    }
}

impl MotifCall {
    /// A shown class no allele holds leaves its carrier unknown: on a motif-gated pack the
    /// longest allele's `normal` (or missing) band becomes `uncertain`, flagged for review and
    /// never `pathogenic` (FAME7 TTTCA off the TATTA structure, #73).
    /// ponytail: assumes the longest allele carries the class; with two long alleles it may
    /// mark the wrong one, which the `CLASS_UNRESOLVED` flag already says.
    pub(crate) fn mark_unplaced(
        &self,
        spec: Option<&ClinicalSpec>,
        alleles: &[CalledAllele],
        bands: &mut [Option<String>],
    ) {
        if *self != Self::Unplaced || !spec.is_some_and(ClinicalSpec::motif_gated) {
            return;
        }
        let longest = (alleles.iter().enumerate()).max_by_key(|(_, a)| a.repcn);
        if let Some(b) = longest.and_then(|(i, _)| bands.get_mut(i))
            && b.as_deref().is_none_or(|l| l == "normal")
        {
            *b = Some("uncertain".to_owned());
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

/// Canonical repeat-unit motifs of `locus`'s default branch.
fn default_motifs(locus: &crate::catalog::LocusSpec) -> Vec<Vec<u8>> {
    let units = (locus.branches.first().into_iter())
        .flat_map(|b| &b.segments)
        .filter_map(|s| match s {
            crate::catalog::CompiledSegment::Repeat { units, .. } => Some(units),
            _ => None,
        })
        .flatten();
    let set: BTreeSet<Vec<u8>> = units.map(|u| crate::seq::canonical_motif(&u.seq)).collect();
    set.into_iter().collect()
}

/// Share of `seq`'s k-mer starts that begin a default-motif unit (any rotation, either strand).
/// Homopolymer k-mers that are no default unit count neither way: a poly-T tail beside a
/// `TTTTA` expansion (FAME7, #93) is no foreign motif.
fn default_share(seq: &[u8], motifs: &[Vec<u8>]) -> f64 {
    let units: Vec<Vec<u8>> = (motifs.iter())
        .flat_map(|m| [m.clone(), revcomp_bytes(m)])
        .flat_map(|m| (0..m.len()).map(move |r| [&m[r..], &m[..r]].concat()))
        .collect();
    let hit = |i: usize| {
        units
            .iter()
            .any(|u| seq.get(i..i + u.len()) == Some(u.as_slice()))
    };
    let k = motifs.iter().map(Vec::len).max().unwrap_or(0);
    let n = seq.len().saturating_sub(k) + 1;
    let homopolymer =
        |i: usize| (seq.get(i..i + k)).is_some_and(|w| k > 1 && w.iter().all(|&b| b == w[0]));
    let (hits, skipped) = (0..n).fold((0, 0), |(h, s), i| match (hit(i), homopolymer(i)) {
        (true, _) => (h + 1, s),
        (false, true) => (h, s + 1),
        (false, false) => (h, s),
    });
    usize_to_f64(hits) / usize_to_f64((n - skipped).max(1))
}

/// Best share of positions repeating at one period of 1-`max_period` bp: a tandem repeat is
/// near 1, random flank near 0.25.
pub(crate) fn periodicity(seq: &[u8], max_period: usize) -> f64 {
    (1..=max_period)
        .filter(|&k| seq.len() > k)
        .map(|k| {
            let same = (0..seq.len() - k).filter(|&i| seq[i] == seq[i + k]).count();
            usize_to_f64(same) / usize_to_f64(seq.len() - k)
        })
        .fold(0.0, f64::max)
}

/// What [`assign_motif_classes`] weighs: locus reads, depth and the default class's most units.
pub(crate) struct Evidence<'a> {
    pub(crate) reads: &'a [NamedSeq<'a>],
    pub(crate) depth: MotifDepth,
    pub(crate) default_max: u32,
    /// The locus reference window: a motif with a run there (at the long-read error
    /// allowance) is matched exactly only (RFC1's flank `AAGAG` tract).
    pub(crate) reference: &'a [u8],
    /// Canonical repeat-unit motifs of the default class (positive default evidence).
    pub(crate) default_motifs: Vec<Vec<u8>>,
    /// Canonical locus motifs, aligned to each allele's `motif_counts` (`MC`).
    pub(crate) motifs: Vec<Vec<u8>>,
}

impl Evidence<'_> {
    /// A foreign repeat past the default's range on short reads: `min_reads` molecules with a
    /// repeat stretch (periodic) longer than any default-range allele that is neither default
    /// units nor a class motif (an expansion of no listed motif); a normal the length model oversized shows none.
    fn foreign_reads(&self, spec: &ClinicalSpec, p: &ClassMotifParams) -> bool {
        let k = self.default_motifs.first().map_or(0, Vec::len);
        let past = (self.default_max as usize)
            .saturating_add(2)
            .saturating_mul(k);
        let foreign = |s: &[u8]| {
            s.len() > past
                && periodicity(s, 6) >= p.foreign_periodicity_min
                && default_share(s, &self.default_motifs) < p.default_share_min
                && classes_in(spec, s, p.min_units, 0).is_empty()
        };
        let names: BTreeSet<&[u8]> = (self.reads.iter())
            .filter(|r| foreign(r.1))
            .map(|r| r.0)
            .collect();
        k > 0 && names.len() >= p.min_reads
    }

    /// Broken units a run may hold: `max_errors_long` on long reads, none on short ones.
    fn errs(&self, p: &ClassMotifParams) -> usize {
        if self.depth.long_reads() {
            p.max_errors_long
        } else {
            0
        }
    }

    /// Broken units a run of `motif` may hold: none when the reference window holds such a run.
    fn motif_errs(&self, motif: &[u8], p: &ClassMotifParams) -> usize {
        let errs = self.errs(p);
        if errs > 0 && has_run(self.reference, motif, p.min_units, errs) {
            0
        } else {
            errs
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
    let pad = job.class_motif.repeat_pad_bp;
    let span = (job.locus.start0.saturating_sub(pad), job.locus.end + pad);
    let reads = locus_reads(job.reads, (lo, hi), span);
    let default_max = job
        .locus
        .branches
        .first()
        .map_or(u32::MAX, crate::catalog::ClassBranch::count_ceiling);
    let ev = Evidence {
        reads: &reads,
        depth: job.depth,
        default_max,
        reference: &job.ref_ctx.ref_window,
        default_motifs: default_motifs(job.locus),
        motifs: (job.locus.motifs_ref_oriented.iter())
            .map(|m| crate::seq::canonical_motif(m))
            .collect(),
    };
    assign_motif_classes(alleles, spec, &ev, &job.class_motif)
}

/// One motif class's evidence: id, molecules showing it, and the molecules a het carrier
/// shows on the shortest (`motif_geometry`) and longest (`absence_geometry`) layouts.
struct Dose<'a> {
    id: &'a str,
    seen: usize,
    het: f64,
    het_worst: f64,
}

/// [`Dose`] of every motif class, and whether any read shows a class motif at all.
fn class_dosage<'a>(
    spec: &'a ClinicalSpec,
    ev: &Evidence<'_>,
    p: &ClassMotifParams,
) -> (Vec<Dose<'a>>, bool) {
    // Molecules per motif: a class of several motifs (RFC1 `maori_complex`) needs each.
    let motifs: BTreeSet<&[u8]> = spec
        .classes
        .iter()
        .flat_map(|c| &c.motifs)
        .map(Vec::as_slice)
        .collect();
    let errs: Vec<(&[u8], usize)> = motifs.iter().map(|&m| (m, ev.motif_errs(m, p))).collect();
    let hits: BTreeSet<(&[u8], &[u8])> = (ev.reads.iter())
        .flat_map(|&(q, s)| {
            let found = errs.iter().filter(|(m, e)| has_run(s, m, p.min_units, *e));
            found.map(move |&(m, _)| (m, q)).collect::<Vec<_>>()
        })
        .collect();
    let names: BTreeSet<&[u8]> = hits.iter().map(|h| h.1).collect();
    // A molecule shows a class when it holds every motif of it (`maori_complex`: both).
    let molecules = |ms: &[Vec<u8>]| {
        let all = |q: &&&[u8]| ms.iter().all(|m| hits.contains(&(m.as_slice(), **q)));
        names.iter().filter(all).count()
    };
    let dose = (spec.classes.iter())
        .filter(|c| !c.motifs.is_empty())
        .map(|c| {
            let k = c.motifs.first().map_or(0, Vec::len);
            let geom = c.motif_geometry.unwrap_or([0, 0, 0]);
            let worst = c.absence_geometry.unwrap_or(geom);
            Dose {
                id: c.id.as_str(),
                seen: molecules(&c.motifs),
                het: expected_class(ev.depth, geom, k, p.min_units),
                het_worst: expected_class(ev.depth, worst, k, p.min_units),
            }
        })
        .collect();
    (dose, !hits.is_empty())
}

/// Re-assigns the class of each allele of a motif-gated locus from motif evidence. A class is
/// shown by `min_reads` molecules (distinct `qname`s) with its motif and `het_fraction_min` of
/// a het carrier's expected molecules; fewer is a [`MotifCall::Mosaic`] minority. An allele
/// sequence takes a shown class it holds; one with no class motif is the default, resolved; one
/// with an unshown class (a one-read medoid) the default, unresolved. A sequence-less allele
/// keeps a shown class, else is the default, resolved when no read shows a class motif where a
/// carrier would show `absent_min_expected` even on the longest layout, or when it is within the
/// default's range and too short for every class; else past the default's range it is
/// [`MotifCall::LongUnresolved`]. A shown class no allele holds goes to the longest free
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
    let seen = || dose.iter().filter(|d| d.seen >= p.min_reads);
    let germline = |d: &&Dose<'_>| usize_to_f64(d.seen) >= p.het_fraction_min * d.het;
    let shown = explained_dropped(
        spec,
        &seen().filter(germline).map(|d| d.id).collect::<Vec<_>>(),
    );
    let reach = dose
        .iter()
        .map(|d| d.het_worst)
        .fold(f64::INFINITY, f64::min);
    // ponytail: absence is judged over the whole locus, not per flank, so a carrier baited
    // from one flank only can still look absent; needs per-flank read counts.
    // Class reads all one haplotype's (shown, het dosage) leave the other alleles as quiet as none.
    let one_hap =
        |d: &Dose<'_>| shown.contains(&d.id) && usize_to_f64(d.seen) < p.hom_fraction_min * d.het;
    let explained = !shown.is_empty() && dose.iter().filter(|d| d.seen > 0).all(one_hap);
    let absent = (!any_hit || explained) && reach.is_finite() && reach >= p.absent_min_expected;
    let floor = (spec.classes.iter())
        .filter(|c| !c.motifs.is_empty())
        .map(|c| c.min_units.unwrap_or(0))
        .min()
        .unwrap_or(0);
    // Too short for every motif class, and within the default's range (ws-13 length bounds).
    let short = |a: &CalledAllele| a.ci_hi.max(a.repcn) < floor && a.repcn <= ev.default_max;
    let foreign = ev.foreign_reads(spec, p);
    for a in alleles.iter_mut() {
        let own = (a.alt_seq.as_ref()).map(|s| classes_in(spec, s, p.min_units, ev.errs(p)));
        let held = |c: &&str| own.as_ref().map_or(*c == a.branch_id, |o| o.contains(c));
        let mc: Vec<(Vec<u8>, u32)> = ev
            .motifs
            .iter()
            .cloned()
            .zip(a.motif_counts.clone())
            .collect();
        let class = spec.best_fit(
            shown.iter().copied().filter(|c| held(c)),
            &mc,
            p.fit_tolerance,
        );
        // Past the default's range the default needs default-motif evidence, not just no class.
        let within = a.repcn <= ev.default_max;
        let resolved = match (&own, &a.alt_seq) {
            (Some(o), Some(seq)) => {
                let default = default_share(seq, &ev.default_motifs) >= p.default_share_min;
                class.is_some() || (o.is_empty() && (within || default))
            }
            _ => class.is_some() || short(a) || (absent && (within || !foreign)),
        };
        class.unwrap_or("default").clone_into(&mut a.branch_id);
        a.class_resolved = resolved;
    }
    split_het_holders(alleles, &dose, p);
    if let Some(d) = seen().find(|d| !germline(d)).filter(|_| shown.is_empty()) {
        return MotifCall::Mosaic(d.id.to_owned());
    }
    place_shown(alleles, spec, &shown, ev.default_max)
}

/// `shown` without the classes another shown class explains: its motifs a strict subset of
/// the other's (RFC1 `AAAGG_exp` and `AAGGG_exp` under a shown `maori_complex`).
fn explained_dropped<'a>(spec: &ClinicalSpec, shown: &[&'a str]) -> Vec<&'a str> {
    let motifs = |id: &str| spec.classes.iter().find(|c| c.id == id).map(|c| &c.motifs);
    let within = |a: &str, b: &str| {
        let (Some(x), Some(y)) = (motifs(a), motifs(b)) else {
            return false;
        };
        x.len() < y.len() && x.iter().all(|m| y.contains(m))
    };
    (shown.iter().copied())
        .filter(|&a| !shown.iter().any(|&b| within(a, b)))
        .collect()
}

/// A shown class two sequence-less alleles hold (their posterior branches) on less than a
/// homozygote's dosage (`hom_fraction_min` x a het's expected molecules) stays only on the
/// longer: the shorter is the default, unresolved (`AAGGG`/`AAAGGG x300` read as `AAGGG` twice).
fn split_het_holders(alleles: &mut [CalledAllele], dose: &[Dose<'_>], p: &ClassMotifParams) {
    for d in dose
        .iter()
        .filter(|d| usize_to_f64(d.seen) < p.hom_fraction_min * d.het)
    {
        let holds = |a: &CalledAllele| a.alt_seq.is_none() && a.branch_id == d.id;
        let longest = alleles.iter().filter(|a| holds(a)).map(|a| a.repcn).max();
        let mut kept = false;
        for a in alleles.iter_mut().filter(|a| holds(a)) {
            if !kept && Some(a.repcn) == longest {
                kept = true;
                continue;
            }
            "default".clone_into(&mut a.branch_id);
            a.class_resolved = false;
        }
    }
}

/// A shown class found no allele: a second allele identical to the first in class and count
/// (a length call collapsed onto one allele, RFC1 800/300 called 800/800) is the unresolved
/// default rather than that class again.
fn unresolve_duplicate(alleles: &mut [CalledAllele]) {
    if let [a, b] = alleles
        && a.branch_id == b.branch_id
        && a.repcn == b.repcn
        && a.branch_id != "default"
    {
        "default".clone_into(&mut b.branch_id);
        b.class_resolved = false;
    }
}

/// Gives each shown class no allele holds to the longest free sequence-less allele; flags an
/// unresolved sequence-less allele past `default_max`.
/// A class of the same motifs as an allele's is that allele's.
fn place_shown(
    alleles: &mut [CalledAllele],
    spec: &ClinicalSpec,
    shown: &[&str],
    default_max: u32,
) -> MotifCall {
    for &c in shown {
        if (alleles.iter()).any(|a| a.branch_id == c || spec.same_motifs(&a.branch_id, c)) {
            continue;
        }
        let free = (alleles.iter_mut()).filter(|a| a.alt_seq.is_none() && a.branch_id == "default");
        let Some(a) = free.max_by_key(|a| a.repcn) else {
            unresolve_duplicate(alleles);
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

#[cfg(test)]
#[path = "class_motif_rfc1_tests.rs"]
mod rfc1_tests;
