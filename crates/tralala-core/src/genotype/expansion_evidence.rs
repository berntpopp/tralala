//! Capture expansion evidence (ws-14): distinct molecules whose read carries a pure repeat tract
//! past the locus's normal band, or anchored `IRR`s once a read is longer than that band. A
//! capture expansion drops out of its own bait, so a carrier's call is thin; such evidence keeps
//! it from the thin-call no-call (`pool_only::capture_not_assessable`).

use std::collections::BTreeSet;

use crate::catalog::{BandMasses, CompiledSegment, LocusSpec, SegmentLengthPrior};
use crate::degenerate::{class_run, degenerate_family};
use crate::genotype::fragment::AnchoredIrrFrag;
use crate::genotype::motif_tally::counted_repeat_units;
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::{LocusJob, RawReadRecord};
use crate::num::usize_to_f64;

/// `STR_FLAGS` entry of a thin capture call kept on expansion evidence.
pub const EXPANSION_EVIDENCE_FLAG: &str = "EXPANSION_EVIDENCE";

/// `VCF` header line for [`EXPANSION_EVIDENCE_FLAG`] (written when a call carries it).
pub const EXPANSION_EVIDENCE_META: &str = "##tralala_str_flag=<ID=EXPANSION_EVIDENCE,Description=\"Capture: a thin inconclusive call kept (not a no-call) because at least sink_gate.pool_only.capture_min_expansion_molecules distinct molecules carry a pure repeat tract past the normal band (or are anchored in-repeat reads longer than it)\">";

/// Expansion evidence of `job` in molecules: distinct mapped molecules
/// ([`distinct_molecules`]) with a pure tract past the normal band ([`min_tract_units`]), or the
/// [`long_irrs`] among `irrs` when more. An anchored in-repeat read is the evidence that still
/// shows where the tract limit is longer than any read (C9 on 2x100 bp). Where neither can show,
/// the call is not kept: an unconditional keep there made 29 % of real controls inconclusive at
/// `SCA10` (ws-14).
pub(crate) fn evidence(
    job: &LocusJob<'_>,
    irrs: &[AnchoredIrrFrag],
    model: &ShortModelParams,
) -> usize {
    let irr = long_irrs(
        irrs,
        job.locus,
        model.sink_gate.pool_only.capture_irr_tail_max,
    );
    tract_molecules(job, model).map_or(irr, |m| m.len().max(irr))
}

/// One read per distinct mapped molecule ([`distinct_molecules`]) with a pure tract past the
/// normal band ([`min_tract_units`]), with that tract's units and class (a counted unit or its
/// degenerate family); `None` where the locus has no normal band.
pub(crate) fn tract_molecules<'a>(
    job: &LocusJob<'a>,
    model: &ShortModelParams,
) -> Option<Vec<(&'a RawReadRecord, usize, Vec<u8>)>> {
    let classes = classes(job.locus);
    let margin = model.sink_gate.pool_only.capture_expansion_margin;
    let min_units = min_tract_units(job, &classes, margin)?;
    let run = |r: &RawReadRecord| {
        (classes.iter())
            .map(|c| (class_run(&r.seq, c), c))
            .max_by_key(|x| x.0)
    };
    let long = |r: &&RawReadRecord| {
        !r.is_duplicate()
            && !r.is_secondary()
            && !r.is_qc_fail()
            && !r.is_unmapped()
            && r.mapq >= model.min_irr_anchor_mapq
            && run(r).is_some_and(|x| x.0 >= min_units)
    };
    let reads = distinct_molecules(job.reads.iter().filter(long));
    let with_run = |r: &'a RawReadRecord| run(r).map(|(n, c)| (r, n, c.clone()));
    Some(reads.into_iter().filter_map(with_run).collect())
}

/// Whether `job`'s expansion evidence lifts the capture own-read bar (`no_reads::gate`): at
/// least `capture_min_expansion_molecules` molecules at a locus with a population pmf, else
/// `capture_gate_molecules_without_pmf`.
pub(crate) fn lifts_gate(
    job: &LocusJob<'_>,
    irrs: &[AnchoredIrrFrag],
    model: &ShortModelParams,
) -> bool {
    let po = model.sink_gate.pool_only;
    let pmf = job.locus.branches.first().and_then(counted_pmf).is_some();
    let need = if pmf {
        po.capture_min_expansion_molecules
    } else {
        po.capture_gate_molecules_without_pmf
    };
    evidence(job, irrs, model) >= usize::try_from(need).unwrap_or(usize::MAX)
}

/// A counted segment's population pmf and the mass the pack cut from it.
type CountedPmf<'a> = (&'a [(u32, f64)], Option<BandMasses>);

/// The one non-empty population pmf among `branch`'s counted repeat segments, with the mass
/// the pack cut from it.
fn counted_pmf(branch: &crate::catalog::ClassBranch) -> Option<CountedPmf<'_>> {
    let pmfs: Vec<_> = (branch.segments.iter().zip(&branch.counted_mask))
        .filter_map(|(s, &counted)| match s {
            CompiledSegment::Repeat {
                length_prior: SegmentLengthPrior::Empirical { pmf, masses },
                ..
            } if counted => Some((pmf.as_slice(), *masses)),
            _ => None,
        })
        .collect();
    match pmfs.as_slice() {
        [(pmf, masses)] if pmf.iter().any(|e| e.1 > 0.0) => Some((pmf, *masses)),
        _ => None,
    }
}

/// Anchored `IRR`s of `irrs` that are expansion evidence: a unique anchor (the locus's own read,
/// as `NoReads` counts it) and at least [`irr_min_bp`] in-repeat bases.
pub(crate) fn long_irrs(irrs: &[AnchoredIrrFrag], locus: &LocusSpec, tail_max: f64) -> usize {
    irr_min_bp(locus, tail_max).map_or(0, |min| {
        (irrs.iter())
            .filter(|a| a.unique_anchor && a.irr_repeat_bp >= min)
            .count()
    })
}

/// In-repeat bases a normal allele reaches with probability under `tail_max`: the pack's
/// population length pmf of its one counted repeat segment ([`pmf_tail_start`]) times its unit
/// length, else (no pmf, or curation marks its above-band mass an artefact) the normal-band
/// maximum; `None` with neither. Long normal alleles (`SCA3` 40
/// `CAG`) fill a read too, so their `IRR`s are not an expansion's. The uncounted repeat tracts'
/// longest normal bases are added ([`uncounted_bp`]): a `CNBP` read runs on into its `TCTG`
/// tract (ws-14: 9 % of real controls flagged without them).
fn irr_min_bp(locus: &LocusSpec, tail_max: f64) -> Option<u32> {
    let branch = locus.branches.first()?;
    let unit_bp = (counted_repeat_units(branch).flatten())
        .map(|u| u.seq.len())
        .max()?;
    let pmf = counted_pmf(branch).filter(|(_, m)| !m.is_some_and(|m| m.above_artefact));
    let units = match pmf {
        Some((pmf, masses)) => pmf_tail_start(pmf, masses, tail_max, normal_max(locus)),
        None => normal_max(locus)?,
    };
    // ponytail: L follows the population tail, not the band maximum, so a rare long normal near
    // it (CBL 45-52 units against L = 23) can keep an inconclusive call; upgrade if real
    // controls are hit.
    // ponytail: L can exceed the read length (CNBP 186 bp, TBC1D7 180 bp); there no IRR counts
    // and tract reads are the only evidence. Upgrade if such loci lose dropout carriers.
    let counted = units.checked_mul(u32::try_from(unit_bp).ok()?)?;
    Some(counted.saturating_add(uncounted_bp(branch)))
}

/// Longest normal bases of the uncounted repeat segments of `branch` (each prior's maximum
/// times its longest unit; an unbounded prior adds none).
fn uncounted_bp(branch: &crate::catalog::ClassBranch) -> u32 {
    let segs = branch.segments.iter().zip(&branch.counted_mask);
    segs.filter_map(|(s, &counted)| match s {
        CompiledSegment::Repeat {
            units,
            length_prior,
            ..
        } if !counted => {
            let unit = units.iter().map(|u| u.seq.len()).max().unwrap_or(0);
            let max = match length_prior {
                SegmentLengthPrior::Fixed(n) => *n,
                SegmentLengthPrior::Uniform { max, .. }
                | SegmentLengthPrior::TruncatedNormal { max, .. } => *max,
                SegmentLengthPrior::Empirical { pmf, .. } => {
                    pmf.iter().map(|e| e.0).max().unwrap_or(0)
                }
                SegmentLengthPrior::Unbounded => 0,
            };
            Some(max.saturating_mul(u32::try_from(unit).unwrap_or(u32::MAX)))
        }
        _ => None,
    })
    .fold(0, u32::saturating_add)
}

/// The smallest count whose upper tail `P(len >= count)` in the sorted `pmf` is under
/// `tail_max`, at least one past the pmf's mode (a trivial `{N: 1}` pmf, or one keeping little of
/// the population, never puts the limit among its own alleles). With the pack's cut `masses`
/// (sim `docs/locus-pack.md`): `P(len >= x) = above_band_mass + kept * pmf_tail(x)`, `kept = 1 -
/// below - above - dropped`. Without them, the [`phantom`] bound stands in at `band_max`.
fn pmf_tail_start(
    pmf: &[(u32, f64)],
    masses: Option<BandMasses>,
    tail_max: f64,
    band_max: Option<u32>,
) -> u32 {
    let total: f64 = pmf.iter().map(|e| e.1).sum();
    let band = band_max.unwrap_or(0);
    // (tail past every count, weight of a pmf unit, mass placed at `band`)
    let (base, unit, at_band) = if let Some(m) = masses {
        (m.above, m.kept() / total, 0.0)
    } else {
        let ph = phantom(pmf, band);
        (0.0, 1.0 / (total + ph), ph / (total + ph))
    };
    let (lo, hi) = (
        pmf.first().map_or(0, |e| e.0),
        pmf.last().map_or(0, |e| e.0),
    );
    let top = hi.max(band);
    let (mut out, mut tail) = (top.saturating_add(1), base);
    let mut bins = pmf.iter().rev().peekable();
    for count in (lo..=top).rev() {
        while let Some(&(_, p)) = bins.next_if(|e| e.0 >= count) {
            tail += unit * p;
        }
        if count == band {
            tail += at_band;
        }
        if tail >= tail_max {
            break;
        }
        out = count;
    }
    let mode = pmf
        .iter()
        .max_by(|a, b| a.1.total_cmp(&b.1))
        .map_or(0, |e| e.0);
    out.max(mode.saturating_add(1))
}

/// Fallback for packs without cut masses (bins under 5 alleles dropped): each count missing from
/// `pmf` up to `band` may hold 0.8 of the smallest kept bin, all placed at `band` (the worst case
/// for the tail).
fn phantom(pmf: &[(u32, f64)], band: u32) -> f64 {
    let lo = pmf.first().map_or(0, |e| e.0);
    let floor = (pmf.iter().map(|e| e.1).filter(|&p| p > 0.0)).fold(f64::INFINITY, f64::min);
    let missing = (lo..=band)
        .filter(|c| !pmf.iter().any(|e| e.0 == *c))
        .count();
    0.8 * floor * usize_to_f64(missing)
}

/// The normal band's maximum of `locus`'s clinical bands.
fn normal_max(locus: &LocusSpec) -> Option<u32> {
    let spec = locus.clinical.as_ref()?;
    (spec.bands.iter().filter(|b| b.label == "normal"))
        .filter_map(|b| b.max)
        .max()
}

/// Distinct molecules among `reads`, the first read of each: one per qname, and a read starting
/// where an earlier one did on the same strand is its `PCR` copy (unmarked duplicates, `FASTQ`).
fn distinct_molecules<'a>(
    reads: impl Iterator<Item = &'a RawReadRecord>,
) -> Vec<&'a RawReadRecord> {
    let (mut names, mut starts) = (BTreeSet::new(), BTreeSet::new());
    let mut out = Vec::new();
    for r in reads {
        let fresh_name = names.insert(r.qname.as_slice());
        if fresh_name && starts.insert((r.ref_id, r.pos0, r.is_reverse())) {
            out.push(r);
        }
    }
    out
}

/// The shortest pure tract (units) past the normal band: its maximum plus `margin` (stutter of
/// a normal allele reaches one unit past it), capped at the smallest pathogenic band minimum
/// (`COMP` 5 -> 6, `VWA1` 2 -> 3), plus the units the reference window's longest tract has over
/// the locus's own (pure flank codons lengthen every read's tract; a neighbouring longer tract,
/// `HOXA13`'s, reaches the window's reads).
fn min_tract_units(job: &LocusJob<'_>, classes: &[Vec<u8>], margin: u32) -> Option<usize> {
    let normal = normal_max(job.locus)?;
    let pathogenic = (job.locus.clinical.iter().flat_map(|c| &c.bands))
        .filter(|b| b.label == "pathogenic")
        .map(|b| b.min)
        .min();
    let limit = normal
        .saturating_add(margin)
        .min(pathogenic.unwrap_or(u32::MAX));
    let run = |seq: &[u8]| classes.iter().map(|c| class_run(seq, c)).max().unwrap_or(0);
    let (win, w0) = (&job.ref_ctx.ref_window, job.ref_ctx.win_start0);
    let at = |x: u64| usize::try_from(x.saturating_sub(w0)).unwrap_or(usize::MAX);
    let own = win
        .get(at(job.locus.start0)..at(job.locus.end))
        .map_or(0, run);
    let extra = run(win).saturating_sub(own);
    Some(
        usize::try_from(limit)
            .unwrap_or(usize::MAX)
            .saturating_add(extra),
    )
}

/// The classes of the counted repeat segments of `locus` (the units its bands count): a
/// segment's degenerate family (`CNG`), else its units. `RUNX2`'s uncounted polyQ is none.
fn classes(locus: &LocusSpec) -> Vec<Vec<u8>> {
    let mut out = BTreeSet::new();
    for units in locus.branches.iter().flat_map(counted_repeat_units) {
        let seqs: Vec<Vec<u8>> = units.iter().map(|u| u.seq.clone()).collect();
        match degenerate_family(&seqs) {
            Some(family) => {
                out.insert(family);
            }
            None => out.extend(seqs),
        }
    }
    out.into_iter().collect()
}

#[cfg(test)]
mod tests {
    use super::evidence;
    use crate::catalog::BandMasses;
    use crate::catalog::{CompiledSegment, LocusSpec, SegmentLengthPrior};
    use crate::clinical::{Band, ClinicalSpec};
    use crate::genotype::GenotypeConfig;
    use crate::genotype::fragment::AnchoredIrrFrag;
    use crate::genotype::params::ShortModelParams;
    use crate::genotype::types::{LocusJob, LocusRefContext, RawReadRecord};

    const FLANK: usize = 300;

    /// A change to the test locus.
    type Tweak<'a> = &'a dyn Fn(&mut LocusSpec);

    fn flank(n: usize, salt: usize) -> Vec<u8> {
        (0..n)
            .map(|i| b"ACT"[(i * 7 + (i >> 2) + salt) % 3])
            .collect()
    }

    fn gcn(units: usize) -> Vec<u8> {
        b"GCAGCCGCGGCT"
            .iter()
            .copied()
            .cycle()
            .take(units * 3)
            .collect()
    }

    fn read(qname: &str, units: usize, flag: u16) -> RawReadRecord {
        tract_read(qname, gcn(units), flag)
    }

    fn tract_read(qname: &str, tract: Vec<u8>, flag: u16) -> RawReadRecord {
        let seq = [flank(40, 0), tract].concat();
        RawReadRecord {
            qname: qname.as_bytes().to_vec(),
            qual: vec![37; seq.len()],
            pos0: i64::try_from(FLANK - 40 - usize::from(qname.as_bytes()[0] % 16)).unwrap_or(0),
            end0: i64::try_from(FLANK + 60).unwrap_or(0),
            mapq: 60,
            flag,
            seq,
            ..RawReadRecord::default()
        }
    }

    /// A `GCN` locus of 20 units (normal band up to 20): count the molecules among `reads`.
    fn count(reads: &[RawReadRecord]) -> Result<usize, String> {
        evidence_at(
            ("MOTIFS=GCN;STRUC=(GCN)n", &gcn(20), 20),
            (&|_| {}, &[]),
            reads,
        )
    }

    fn count_at(
        locus: (&str, &[u8], u32),
        counted: Option<Vec<bool>>,
        reads: &[RawReadRecord],
    ) -> Result<usize, String> {
        let mask = move |l: &mut LocusSpec| {
            if let Some(mask) = &counted {
                for b in &mut l.branches {
                    b.counted_mask.clone_from(mask);
                }
            }
        };
        evidence_at(locus, (&mask, &[]), reads)
    }

    /// An anchored `IRR` with `bp` in-repeat bases, its anchor `unique` or not.
    fn irr(unique: bool, bp: u32) -> AnchoredIrrFrag {
        AnchoredIrrFrag {
            anchor_dist_bp: 0,
            irr_repeat_bp: bp,
            anchored_left: true,
            read_len: 150,
            end_llrs: Vec::new(),
            anchor_mapq: 60,
            canonical_motif: b"CNG".to_vec(),
            unique_anchor: unique,
            irr_seq: Vec::new(),
            kmer_branches: Vec::new(),
        }
    }

    /// Evidence among `reads` and `irrs` at a locus `(trgt fields, reference tract, normal max)`
    /// changed by `tweak`.
    fn evidence_at(
        (fields, tract, normal_max): (&str, &[u8], u32),
        (tweak, irrs): (Tweak<'_>, &[AnchoredIrrFrag]),
        reads: &[RawReadRecord],
    ) -> Result<usize, String> {
        let end = FLANK + tract.len();
        let bed = format!("chr1\t{FLANK}\t{end}\tID=A;{fields}\n");
        let mut locus = crate::catalog::parse_trgt_catalog(&bed)
            .map_err(|e| e.to_string())?
            .remove(0);
        locus.clinical = Some(ClinicalSpec {
            bands: vec![band("normal", 1, Some(normal_max))],
            ..ClinicalSpec::default()
        });
        tweak(&mut locus);
        let win = [flank(FLANK, 1), tract.to_vec(), flank(FLANK, 2)].concat();
        let ref_ctx = LocusRefContext::from_window(&locus, 0, &win).map_err(|e| e.to_string())?;
        let job = LocusJob {
            locus: &locus,
            ref_ctx: &ref_ctx,
            reads,
            ploidy: 2,
            sex: GenotypeConfig::default().sex,
            max_long_reads: 0,
            depth: crate::genotype::class_motif::MotifDepth::default(),
            class_motif: crate::genotype::class_motif::ClassMotifParams::DEFAULT,
        };
        Ok(evidence(&job, irrs, &ShortModelParams::default()))
    }

    fn band(label: &str, min: u32, max: Option<u32>) -> Band {
        Band {
            label: label.to_owned(),
            min,
            max,
        }
    }

    /// Only counted segments' tracts are evidence: a `RUNX2`-like locus whose normal band
    /// counts its `GCN` units ignores reads of its longer, uncounted `CAR` (polyQ) tract.
    #[test]
    fn uncounted_segments_are_not_evidence() -> Result<(), String> {
        let ref_tract = [b"CAACAG".repeat(12), gcn(17)].concat();
        let locus = (
            "MOTIFS=CAR,GCN;STRUC=(CAR)n(GCN)n",
            ref_tract.as_slice(),
            18,
        );
        let mask = || Some(vec![false, true]);
        let caa = |q| tract_read(q, b"CAACAG".repeat(15), 0);
        let n = |r: &[RawReadRecord]| count_at(locus, mask(), r);
        assert_eq!(n(&[caa("a"), caa("b")])?, 0);
        assert_eq!(n(&[read("a", 20, 0), read("b", 20, 0)])?, 2);
        Ok(())
    }

    /// Two molecules with a 25-unit pure tract count; one, or duplicate-flagged copies, or a
    /// mate pair, or normal-length tracts count as one or none.
    #[test]
    fn distinct_molecules_with_a_supra_normal_tract_count() -> Result<(), String> {
        assert_eq!(count(&[read("a", 25, 0), read("b", 25, 0)])?, 2);
        assert_eq!(count(&[read("a", 25, 0)])?, 1);
        assert_eq!(count(&[read("a", 25, 0), read("b", 25, 0x400)])?, 1);
        assert_eq!(count(&[read("a", 25, 0x40), read("a", 25, 0x80)])?, 1);
        assert_eq!(count(&[read("a", 20, 0), read("b", 20, 0)])?, 0);
        // Stutter: one unit past the normal band is not evidence (margin 2).
        assert_eq!(count(&[read("a", 21, 0), read("b", 21, 0)])?, 0);
        assert_eq!(count(&[read("a", 22, 0), read("b", 22, 0)])?, 2);
        Ok(())
    }

    /// Unmarked `PCR` copies (another qname, same start and strand) are one molecule.
    #[test]
    fn unmarked_pcr_copies_are_one_molecule() -> Result<(), String> {
        let copy = |q: &str| {
            let mut r = read(q, 25, 0);
            r.pos0 = 7;
            r
        };
        assert_eq!(count(&[copy("a"), copy("b")])?, 1);
        let mut rev = copy("b");
        rev.flag |= 0x10;
        assert_eq!(count(&[copy("a"), rev])?, 2);
        Ok(())
    }

    /// Anchored `IRR`s with a unique anchor and past the normal band (no pmf: its 20 units,
    /// 60 bp) are evidence, also where every read is within the band (C9 on 2x100 bp); a
    /// non-unique or common-length one is not, and they count once with their reads' tracts.
    #[test]
    fn long_unique_irrs_are_evidence() -> Result<(), String> {
        let tract = gcn(20);
        let locus = ("MOTIFS=GCN;STRUC=(GCN)n", tract.as_slice(), 20);
        let at = |irrs: &[AnchoredIrrFrag], reads: &[RawReadRecord]| {
            evidence_at(locus, (&|_| {}, irrs), reads)
        };
        let normal = [read("a", 20, 0)];
        assert_eq!(at(&[irr(true, 75), irr(true, 60)], &normal)?, 2);
        assert_eq!(at(&[irr(false, 75)], &normal)?, 0);
        assert_eq!(at(&[irr(true, 45)], &normal)?, 0);
        let long = [read("a", 25, 0), read("b", 25, 0)];
        assert_eq!(at(&[irr(true, 75)], &long)?, 2);
        Ok(())
    }

    /// With a population pmf, an `IRR` must reach the length normal alleles reach under 1 % of
    /// the time (here 31 units, 93 bp: `P(len >= 31)` is 0.005), not just the band maximum.
    #[test]
    fn irr_length_comes_from_the_population_pmf() -> Result<(), String> {
        let pmf = |l: &mut LocusSpec| {
            for b in &mut l.branches {
                for seg in &mut b.segments {
                    if let CompiledSegment::Repeat { length_prior, .. } = seg {
                        let pmf = vec![(10, 0.6), (30, 0.395), (40, 0.005)];
                        *length_prior = SegmentLengthPrior::Empirical { pmf, masses: None };
                    }
                }
            }
        };
        let tract = gcn(20);
        let locus = ("MOTIFS=GCN;STRUC=(GCN)n", tract.as_slice(), 20);
        let at = |bp| evidence_at(locus, (&pmf, &[irr(true, bp)]), &[]);
        assert_eq!(at(90)?, 0);
        assert_eq!(at(93)?, 1);
        Ok(())
    }

    /// An `IRR`'s in-repeat bases also cover the uncounted tracts next to the counted one: a
    /// `CNBP`-like locus (counted `CAGG` to 26, uncounted `CAGA` to 10) needs 26 * 4 + 10 * 4 bp.
    #[test]
    fn uncounted_tracts_lengthen_the_irr_limit() -> Result<(), String> {
        let tweak = |l: &mut LocusSpec| {
            for b in &mut l.branches {
                b.counted_mask = vec![true, false];
                if let Some(CompiledSegment::Repeat { length_prior, .. }) = b.segments.get_mut(1) {
                    *length_prior = SegmentLengthPrior::Uniform { min: 7, max: 10 };
                }
            }
        };
        let tract = [b"CAGG".repeat(20), b"CAGA".repeat(8)].concat();
        let locus = (
            "MOTIFS=CAGG,CAGA;STRUC=(CAGG)n(CAGA)n",
            tract.as_slice(),
            26,
        );
        let at = |bp| evidence_at(locus, (&tweak, &[irr(true, bp)]), &[]);
        assert_eq!(at(140)?, 0);
        assert_eq!(at(144)?, 1);
        Ok(())
    }

    /// The real C9 pack: L = 16 units (96 bp), so a 2x100 bp `IRR` at purity 0.97 (97 bp in
    /// repeat) counts and one at 0.95 does not.
    #[test]
    fn c9_pack_irrs_count_at_2x100() -> Result<(), String> {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../packs/FTDALS1_C9orf72/pack.json");
        let json = std::fs::read_to_string(path).map_err(|e| e.to_string())?;
        let locus = crate::catalog::load_pack_json(&json, "hg38").map_err(|e| e.to_string())?;
        assert_eq!(super::irr_min_bp(&locus, 0.01), Some(96));
        assert_eq!(super::long_irrs(&[irr(true, 97)], &locus, 0.01), 1);
        assert_eq!(super::long_irrs(&[irr(true, 95)], &locus, 0.01), 0);
        Ok(())
    }

    /// Dropped small bins (under 5 alleles) are bounded: every count missing up to the band
    /// maximum may hold 0.8 of the smallest kept bin, all placed at that maximum. An empty or
    /// all-zero pmf has no tail.
    #[test]
    fn pmf_tail_bounds_dropped_bins() {
        assert_eq!(
            super::pmf_tail_start(&[(10, 0.6), (30, 0.395), (40, 0.005)], None, 0.01, Some(20)),
            31
        );
        let pmf = [(10, 0.5), (12, 0.48), (13, 0.02)];
        assert_eq!(super::pmf_tail_start(&pmf, None, 0.01, None), 14);
        // 7 missing counts (11, 14..=19) * 0.8 * 0.02 = 0.112 at 19: the tail reaches 20.
        assert_eq!(super::pmf_tail_start(&pmf, None, 0.01, Some(19)), 20);
        let thin = [(10, 0.9), (11, 0.099), (12, 0.001)];
        // No count is missing up to 12: no bound, and the tail at 12 is under 1 %.
        assert_eq!(super::pmf_tail_start(&thin, None, 0.01, Some(12)), 12);
    }

    fn masses(below: f64, above: f64, dropped: f64) -> BandMasses {
        BandMasses {
            below,
            above,
            dropped,
            above_artefact: false,
        }
    }

    /// With the pack's cut masses, `P(len >= x) = above + kept * pmf_tail(x)` replaces the
    /// dropped-bin bound.
    #[test]
    fn pmf_tail_uses_the_packs_band_masses() {
        let pmf = [(10, 0.5), (12, 0.48), (13, 0.02)];
        // Bound: 20 (above). Masses: P(>= 14) = 0.001, P(>= 13) = 0.001 + 0.989 * 0.02.
        assert_eq!(
            super::pmf_tail_start(&pmf, Some(masses(0.01, 0.001, 0.0)), 0.01, Some(19)),
            14
        );
        let wide = [(10, 0.6), (30, 0.395), (40, 0.005)];
        // P(>= 40) = 0.003 + 0.897 * 0.005 = 0.0075 < 0.01; with 0.006 above it is 0.0105.
        assert_eq!(
            super::pmf_tail_start(&wide, Some(masses(0.1, 0.003, 0.0)), 0.01, Some(20)),
            31
        );
        assert_eq!(
            super::pmf_tail_start(&wide, Some(masses(0.1, 0.006, 0.0)), 0.01, Some(20)),
            41
        );
        // Above-band mass alone past the tail: one past the band (and pmf) maximum.
        assert_eq!(
            super::pmf_tail_start(&pmf, Some(masses(0.0, 0.02, 0.0)), 0.01, Some(19)),
            20
        );
    }

    /// A trivial `{N: 1}` pmf, or one keeping almost none of the population, never puts the
    /// limit at or below its mode.
    #[test]
    fn trivial_pmf_limit_stays_past_its_mode() {
        let point = [(12, 1.0)];
        for m in [
            None,
            Some(masses(0.001, 0.005, 0.0)),
            Some(masses(0.0, 0.05, 0.0)),
        ] {
            assert_eq!(super::pmf_tail_start(&point, m, 0.01, Some(12)), 13);
        }
        let near = [(10, 0.9), (11, 0.1)];
        // kept 0.005: P(>= 10) = 0.005 < 0.01 would put the limit at 10.
        assert_eq!(
            super::pmf_tail_start(&near, Some(masses(0.995, 0.0, 0.0)), 0.01, Some(11)),
            11
        );
        assert_eq!(
            super::pmf_tail_start(&near, Some(masses(1.0, 0.0, 0.0)), 0.01, Some(11)),
            11
        );
    }

    /// `above_band_artefact`: the IRR limit is the normal-band maximum (20 units, 60 bp), not
    /// the pmf tail (31 units, 93 bp).
    #[test]
    fn artefact_above_band_mass_uses_the_normal_max() -> Result<(), String> {
        let at = |artefact: bool, bp: u32| {
            let tweak = move |l: &mut LocusSpec| {
                for seg in l.branches.iter_mut().flat_map(|b| &mut b.segments) {
                    if let CompiledSegment::Repeat { length_prior, .. } = seg {
                        let pmf = vec![(10, 0.6), (30, 0.395), (40, 0.005)];
                        let masses = Some(BandMasses {
                            above_artefact: artefact,
                            ..masses(0.0, 0.003, 0.0)
                        });
                        *length_prior = SegmentLengthPrior::Empirical { pmf, masses };
                    }
                }
            };
            let tract = gcn(20);
            let locus = ("MOTIFS=GCN;STRUC=(GCN)n", tract.as_slice(), 20);
            evidence_at(locus, (&tweak, &[irr(true, bp)]), &[])
        };
        assert_eq!((at(false, 90)?, at(false, 93)?), (0, 1));
        assert_eq!((at(true, 59)?, at(true, 60)?), (0, 1));
        Ok(())
    }

    /// Real artefact packs (`PRTS` polyAla 12, `HOXA13`-I 14 `GCN` units) use their band maximum.
    #[test]
    fn artefact_packs_use_the_normal_max() -> Result<(), String> {
        for (pack, units) in [("PRTS_ARX", 12), ("HFG_HOXA13-I", 14)] {
            let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
                .join(format!("../../packs/{pack}/pack.json"));
            let json = std::fs::read_to_string(path).map_err(|e| e.to_string())?;
            let locus = crate::catalog::load_pack_json(&json, "hg38").map_err(|e| e.to_string())?;
            assert_eq!(super::normal_max(&locus), Some(units), "{pack}");
            assert_eq!(super::irr_min_bp(&locus, 0.01), Some(units * 3), "{pack}");
        }
        Ok(())
    }

    /// An all-zero pmf falls back to the normal maximum (20 units, 60 bp).
    #[test]
    fn zero_pmf_falls_back_to_the_normal_max() -> Result<(), String> {
        let zero = |l: &mut LocusSpec| {
            for b in &mut l.branches {
                for seg in &mut b.segments {
                    if let CompiledSegment::Repeat { length_prior, .. } = seg {
                        let pmf = vec![(5, 0.0)];
                        *length_prior = SegmentLengthPrior::Empirical { pmf, masses: None };
                    }
                }
            }
        };
        let tract = gcn(20);
        let locus = ("MOTIFS=GCN;STRUC=(GCN)n", tract.as_slice(), 20);
        assert_eq!(evidence_at(locus, (&zero, &[irr(true, 59)]), &[])?, 0);
        assert_eq!(evidence_at(locus, (&zero, &[irr(true, 60)]), &[])?, 1);
        Ok(())
    }

    /// The tract limit stops at the smallest pathogenic minimum (`COMP` 5 -> 6), and tract
    /// reads must be mapped at `min_irr_anchor_mapq`.
    #[test]
    fn tract_limit_caps_at_pathogenic_and_needs_mapped_reads() -> Result<(), String> {
        let bands = |l: &mut LocusSpec| {
            if let Some(c) = l.clinical.as_mut() {
                c.bands.push(band("pathogenic", 6, None));
            }
        };
        let tract = gcn(5);
        let locus = ("MOTIFS=GCN;STRUC=(GCN)n", tract.as_slice(), 5);
        let six = [read("a", 6, 0)];
        assert_eq!(evidence_at(locus, (&bands, &[]), &six)?, 1);
        assert_eq!(evidence_at(locus, (&|_| {}, &[]), &six)?, 0);
        let mut low = read("a", 25, 0);
        low.mapq = 0;
        let unmapped = read("b", 25, 0x4);
        assert_eq!(count(&[low, unmapped])?, 0);
        Ok(())
    }
}

#[cfg(test)]
#[path = "expansion_evidence_tests.rs"]
mod e2e_tests;
