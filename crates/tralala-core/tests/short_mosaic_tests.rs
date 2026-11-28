//! Mosaic convention (WS-3F): `GT` is the majority genotype; an expanded minority allele held by
//! a small share of the molecules goes to `INFO/MOSAIC_REPCN` / `MOSAIC_FRAC`, not into `GT`.

use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::clinical::{Band, ClinicalSpec};
use tralala_core::genotype::{
    GenotypeConfig, LocusCall, LocusRefContext, RawReadRecord, ShortModelParams, genotype_locus,
};
use tralala_core::rng::RngStream;
use tralala_core::vcf::{write_json_report, write_vcf};

type TestResult = Result<(), Box<dyn std::error::Error>>;

const FLANK: usize = 2_000;
const READ_LEN: usize = 150;
const REF_UNITS: usize = 19;
const UNIT: &[u8] = b"CAG";

fn random_seq(len: usize, rng: &mut RngStream) -> Vec<u8> {
    (0..len)
        .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
        .collect()
}

fn read(seq: &[u8], pos0: i64, flag: u16, mate: (i64, i32)) -> RawReadRecord {
    let len = u32::try_from(seq.len()).unwrap_or(150);
    RawReadRecord {
        seq: seq.to_vec(),
        qual: vec![37; seq.len()],
        ref_id: 0,
        pos0,
        end0: pos0 + i64::from(len),
        mapq: 60,
        flag,
        next_ref_id: 0,
        next_pos0: mate.0,
        tlen: mate.1,
        cigar_ops: vec![len << 4],
        ..RawReadRecord::default()
    }
}

/// `units` of `CAG`, ATXN1-like `CAT` interruptions at units 13 and 15 when `cat` (and long
/// enough to hold them).
fn tract(units: usize, cat: bool) -> Vec<u8> {
    let unit = |i: usize| {
        if cat && units > 15 && (i == 12 || i == 14) {
            b"CAT"
        } else {
            UNIT
        }
    };
    (0..units).flat_map(|i| unit(i).iter().copied()).collect()
}

/// Error-free pairs (1–10 bp steps, insert 380–459 bp, ~55x per copy) over one haplotype of
/// `units` (`tract`), each kept with probability `keep_per_1e8 / 1e8`; reads starting inside
/// the repeat are placed at the repeat start, as an aligner would.
fn tile(
    flanks: (&[u8], &[u8]),
    (units, keep_per_1e8, cat): (usize, u64, bool),
    tag: &str,
    rng: &mut RngStream,
) -> Vec<RawReadRecord> {
    let hap = [flanks.0, &tract(units, cat), flanks.1].concat();
    let rep = (FLANK, FLANK + UNIT.len() * units);
    let to_ref = |h: usize| {
        let r = if h < rep.0 {
            h
        } else if h >= rep.1 {
            h - rep.1 + FLANK + UNIT.len() * REF_UNITS
        } else {
            rep.0
        };
        i64::try_from(r).unwrap_or(0)
    };
    let mut out = Vec::new();
    let mut h = 200_usize;
    while h + 460 < hap.len() - 200 {
        let ins = 380 + usize::try_from(rng.below(80)).unwrap_or(0);
        let keep = rng.below(100_000_000) < keep_per_1e8;
        let r2s = h + ins - READ_LEN;
        let (p1, p2) = (to_ref(h), to_ref(r2s));
        let tlen = i32::try_from(p2 + 150 - p1).unwrap_or(400);
        let mut a = read(&hap[h..h + READ_LEN], p1, 0x63, (p2, tlen));
        let mut b = read(&hap[r2s..r2s + READ_LEN], p2, 0x93, (p1, -tlen));
        a.qname = format!("{tag}_{h}").into_bytes();
        b.qname.clone_from(&a.qname);
        if keep {
            out.extend([a, b]);
        }
        h += 1 + usize::try_from(rng.below(10)).unwrap_or(0);
    }
    out
}

/// Read sampling: per-mille share of copy 2 carrying the minority, per-mille kept of every
/// copy (1000: ~55x per copy), and percent of that kept on copy 2 (allelic bias).
type Sampling = (u64, u64, u64);

/// HTT-like clinical bands (`normal` to 26, `pathogenic` from 40), monoallelic rule.
fn htt_like_spec() -> ClinicalSpec {
    let band = |label: &str, min: u32, max: Option<u32>| Band {
        label: label.to_owned(),
        min,
        max,
    };
    ClinicalSpec {
        bands: vec![
            band("normal", 0, Some(26)),
            band("intermediate", 27, Some(35)),
            band("reduced_penetrance", 36, Some(39)),
            band("pathogenic", 40, None),
        ],
        zygosity_rule: Some("monoallelic".to_owned()),
        ..ClinicalSpec::default()
    }
}

/// Calls copy 1 at `units.0` and copy 2 at `units.1`, a share of whose molecules carry
/// `units.2` instead; `clinical` attaches the HTT-like bands.
fn call_with(
    units: (usize, usize, usize),
    sampling: Sampling,
    clinical: bool,
    seed: u64,
) -> Result<LocusCall, Box<dyn std::error::Error>> {
    call_tract(units, sampling, (clinical, false), seed)
}

/// `call_with` whose alleles carry `CAT` interruptions when `cat` (`tract`).
fn call_tract(
    units: (usize, usize, usize),
    (per_mille, keep, copy2_pct): Sampling,
    (clinical, cat): (bool, bool),
    seed: u64,
) -> Result<LocusCall, Box<dyn std::error::Error>> {
    let end = FLANK + UNIT.len() * REF_UNITS;
    let bed = format!("chr19\t{FLANK}\t{end}\tID=MOS;MOTIFS=CAG;STRUC=(CAG)n\n");
    let mut locus = parse_trgt_catalog(&bed)?.remove(0);
    locus.clinical = clinical.then(htt_like_spec);
    let mut rng = RngStream::new(seed, "tralala-caller/1\0");
    let (left, right) = (random_seq(FLANK, &mut rng), random_seq(FLANK, &mut rng));
    locus.start0 = FLANK as u64;
    locus.end = end as u64;
    let window = [left.as_slice(), &UNIT.repeat(REF_UNITS), &right].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    let mut rr = RngStream::new(seed, "MOSAIC_READS");
    let fl = (left.as_slice(), right.as_slice());
    let kept2 = keep * copy2_pct;
    let mut reads = tile(fl, (units.0, keep * 100_000, cat), "c1", &mut rr);
    reads.extend(tile(
        fl,
        (units.1, kept2 * (1_000 - per_mille), cat),
        "c2",
        &mut rr,
    ));
    reads.extend(tile(fl, (units.2, kept2 * per_mille, cat), "c2m", &mut rr));
    let cfg = GenotypeConfig::default();
    Ok(genotype_locus(&locus, &ref_ctx, &reads, &cfg, None))
}

fn call(
    units: (usize, usize, usize),
    per_mille: u64,
    seed: u64,
) -> Result<LocusCall, Box<dyn std::error::Error>> {
    call_with(units, (per_mille, 1_000, 100), false, seed)
}

fn repcns(c: &LocusCall) -> Vec<u32> {
    c.alleles.iter().map(|a| a.repcn).collect()
}

#[test]
fn ten_percent_mosaic_expansion_is_majority_hom_plus_mosaic_info() -> TestResult {
    for seed in [1_u64, 2, 3] {
        // 10 % of the molecules: a fifth of copy 2 carries the 34-unit expansion.
        let c = call((19, 19, 34), 200, seed)?;
        assert_eq!(repcns(&c), [19, 19], "seed {seed}: GT is the majority");
        assert_eq!(
            c.mosaic_repcn.len(),
            1,
            "seed {seed}: one minority component"
        );
        assert!(
            c.mosaic_repcn[0].abs_diff(34) <= 1,
            "seed {seed}: {:?}",
            c.mosaic_repcn
        );
        assert!(
            (0.03..=0.2).contains(&c.mosaic_frac[0]),
            "seed {seed}: {:?}",
            c.mosaic_frac
        );
        let switched = c.mosaic_switch;
        let mut json = Vec::new();
        write_json_report(&mut json, "S", std::slice::from_ref(&c))?;
        let json = String::from_utf8(json)?;
        assert!(json.contains("\"mosaic_repcn\"") && json.contains("\"mosaic_frac\""));
        let mut buf = Vec::new();
        write_vcf(&mut buf, "S", &[("chr19".to_owned(), 10_000)], &[c])?;
        let vcf = String::from_utf8(buf)?;
        assert!(vcf.contains("##INFO=<ID=MOSAIC_REPCN,Number=.,Type=Integer"));
        assert!(vcf.contains("##INFO=<ID=MOSAIC_FRAC,Number=.,Type=Float"));
        assert!(vcf.contains(";MOSAIC_REPCN=3"), "{vcf}");
        assert!(vcf.contains(";MOSAIC_FRAC=0."), "{vcf}");
        // A research-locus switch from a het MAP is never PASS.
        assert_eq!(
            switched,
            vcf.contains("\tMosaicSwitch\t"),
            "seed {seed}: {vcf}"
        );
    }
    Ok(())
}

#[test]
fn balanced_expanded_het_stays_het_without_mosaic() -> TestResult {
    for seed in [1_u64, 2, 3] {
        let c = call((19, 34, 34), 0, seed)?;
        assert_eq!(repcns(&c), [19, 34], "seed {seed}");
        assert!(
            c.mosaic_repcn.is_empty() && c.mosaic_frac.is_empty(),
            "seed {seed}"
        );
    }
    Ok(())
}

#[test]
fn pure_homozygote_has_no_mosaic() -> TestResult {
    for seed in [1_u64, 2, 3] {
        let c = call((19, 19, 19), 0, seed)?;
        assert_eq!(repcns(&c), [19, 19], "seed {seed}");
        assert!(c.mosaic_repcn.is_empty(), "seed {seed}");
    }
    Ok(())
}

#[test]
fn clinical_het_with_undersampled_long_allele_keeps_het_and_band() -> TestResult {
    // HTT-like 19/42 whose long allele gets 45 % of its reads (PCR / alignment bias): a
    // clinical locus never rewrites GT, so the pathogenic band survives.
    for seed in 1_u64..=6 {
        let c = call_with((19, 42, 42), (0, 1_000, 45), true, seed)?;
        assert_eq!(repcns(&c), [19, 42], "seed {seed}");
        assert_eq!(c.str_band[1].as_deref(), Some("pathogenic"), "seed {seed}");
        assert_eq!(c.str_zyg.as_deref(), Some("affected"), "seed {seed}");
        assert!(!c.mosaic_switch, "seed {seed}");
    }
    Ok(())
}

#[test]
fn evenly_sampled_het_at_15x_stays_het() -> TestResult {
    for long in [42_u32, 48] {
        for seed in 1_u64..=5 {
            let units = (19, long as usize, long as usize);
            let c = call_with(units, (0, 273, 100), false, seed)?;
            assert_eq!(repcns(&c), [19, long], "long {long} seed {seed}");
            assert!(c.mosaic_repcn.is_empty(), "long {long} seed {seed}");
        }
    }
    Ok(())
}

#[test]
fn clinical_hom_with_mosaic_expansion_flags_its_band() -> TestResult {
    for seed in [1_u64, 2, 3] {
        // 5 % of the molecules carry a 45-unit (pathogenic) expansion on a 19/19 normal.
        let c = call_with((19, 19, 45), (100, 1_000, 100), true, seed)?;
        assert_eq!(repcns(&c), [19, 19], "seed {seed}");
        assert_eq!(c.mosaic_repcn.len(), 1, "seed {seed}");
        assert!(
            c.str_flags.iter().any(|f| f == "MOSAIC_PATHOGENIC"),
            "seed {seed}: {:?}",
            c.str_flags
        );
        assert_ne!(c.str_zyg.as_deref(), Some("unaffected"), "seed {seed}");
        // One rounding: the JSON share is the VCF's 4-decimal value.
        let f = c.mosaic_frac[0];
        assert!(
            (f * 1e4 - (f * 1e4).round()).abs() < 1e-6,
            "seed {seed}: {f}"
        );
    }
    Ok(())
}

#[test]
fn mosaic_knobs_are_validated() {
    let d = ShortModelParams::default();
    assert!(d.validate().is_ok());
    let bad = vec![
        ShortModelParams {
            mosaic_min_llr: -1.0,
            ..d
        },
        ShortModelParams {
            mosaic_switch_min_llr: -0.5,
            ..d
        },
        ShortModelParams {
            mosaic_switch_min_read_llr: -0.5,
            ..d
        },
        ShortModelParams {
            mosaic_read_min_ratio: 0.5,
            ..d
        },
        ShortModelParams {
            mosaic_min_reads: 0,
            ..d
        },
        ShortModelParams {
            mosaic_frac_step: 0.0,
            ..d
        },
    ];
    for p in bad {
        assert!(p.validate().is_err(), "{p:?}");
    }
}

#[test]
fn clinical_quarter_mosaic_read_as_het_is_not_confident() -> TestResult {
    // HTT-like 19/19 with 25 % of the molecules at 42 (half of copy 2), ~15x per copy: a clinical
    // locus keeps a het GT, but its GQ must count the mosaic alternative (WS-3H).
    for seed in 1_u64..=10 {
        let c = call_with((19, 19, 42), (500, 273, 100), true, seed)?;
        if repcns(&c) == [19, 42] {
            assert!(c.gq < 20, "seed {seed}: het GQ {} ignores the mosaic", c.gq);
        }
    }
    Ok(())
}

#[test]
fn balanced_clinical_het_at_30x_stays_confident() -> TestResult {
    for seed in 1_u64..=10 {
        let c = call_with((19, 42, 42), (0, 545, 100), true, seed)?;
        assert_eq!(repcns(&c), [19, 42], "seed {seed}");
        assert!(c.gq >= 20, "seed {seed}: GQ {}", c.gq);
    }
    Ok(())
}

#[test]
fn balanced_long_allele_hets_at_30x_stay_hets() -> TestResult {
    // Smoke test (WS-3I; the switch rule itself is unit-tested in `short_mosaic`): SCA12-like
    // 18/33 CAG (99 bp) and SCA1-like CAT-interrupted 20/40 (120 bp) at 30x stay balanced hets.
    for (units, cat) in [((18, 33, 33), false), ((20, 40, 40), true)] {
        for seed in 1_u64..=3 {
            let c = call_tract(units, (0, 273, 100), (false, cat), seed)?;
            assert!(!c.mosaic_switch, "{units:?} seed {seed}: {:?}", repcns(&c));
            assert_eq!(
                repcns(&c),
                [u32::try_from(units.0)?, u32::try_from(units.1)?],
                "seed {seed}"
            );
        }
    }
    Ok(())
}
