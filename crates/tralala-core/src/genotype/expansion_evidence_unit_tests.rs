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
