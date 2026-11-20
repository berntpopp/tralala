//! End-to-end capture calls of thin carriers (ws-14): long partial reads (polyalanine) or a long
//! anchored `IRR` (C9 dropout) keep the call, flagged `EXPANSION_EVIDENCE`, and the `VCF`
//! header declares the flag.

use std::collections::BTreeMap;

use crate::catalog::{CompiledSegment, SegmentLengthPrior, parse_trgt_catalog};
use crate::clinical::{Band, ClinicalSpec};
use crate::genotype::GenotypeConfig;
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::short::{AllocatedIrrEvidence, genotype_short_locus};
use crate::genotype::types::{AssayMode, LocusCall, LocusJob, LocusRefContext, RawReadRecord};
use crate::rng::RngStream;

type TestResult = Result<(), Box<dyn std::error::Error>>;

const FLANK: usize = 2_000;

/// Read sequences and starts from the left flank and the reference window.
type ReadsFn = dyn Fn(&[u8], &[u8]) -> Vec<(Vec<u8>, usize)>;

fn band(label: &str, min: u32, max: Option<u32>) -> Band {
    Band {
        label: label.to_owned(),
        min,
        max,
    }
}

fn gcn(units: usize) -> Vec<u8> {
    b"GCAGCCGCGGCT"
        .iter()
        .copied()
        .cycle()
        .take(units * 3)
        .collect()
}

/// A 150 bp read pair: `seq` at `pos0`, its mate 300 bp upstream in the left flank.
fn pair(left: &[u8], (seq, pos0): (Vec<u8>, usize), i: usize) -> [RawReadRecord; 2] {
    let q = format!("m{i}");
    let m0 = FLANK - 400 - 7 * i;
    let rec = |seq: &[u8], pos0: usize, flag: u16, mate: usize| RawReadRecord {
        qname: q.as_bytes().to_vec(),
        seq: seq.to_vec(),
        qual: vec![37; seq.len()],
        pos0: i64::try_from(pos0).unwrap_or(0),
        end0: i64::try_from(pos0 + seq.len()).unwrap_or(0),
        mapq: 60,
        flag,
        next_pos0: i64::try_from(mate).unwrap_or(0),
        cigar_ops: vec![u32::try_from(seq.len()).unwrap_or(150) << 4],
        ..RawReadRecord::default()
    };
    [
        rec(&seq, pos0, 0x93, m0),
        rec(&left[m0..m0 + 150], m0, 0x63, pos0),
    ]
}

/// A locus: its motif, reference tract, normal/uncertain/pathogenic band edges, and a
/// population length pmf when it has one.
struct Spec<'a> {
    motif: &'a str,
    tract: Vec<u8>,
    edges: (u32, u32, u32),
    pmf: Option<Vec<(u32, f64)>>,
}

/// A capture call at `spec` from read pairs `reads(left flank, window)` makes, keeping thin
/// calls at `min` molecules.
fn capture_call(
    spec: &Spec<'_>,
    reads: &ReadsFn,
    min: u32,
) -> Result<LocusCall, Box<dyn std::error::Error>> {
    let end = FLANK + spec.tract.len();
    let m = spec.motif;
    let bed = format!("chr1\t{FLANK}\t{end}\tID=A;MOTIFS={m};STRUC=({m})n\n");
    let mut locus = parse_trgt_catalog(&bed)?.remove(0);
    let (normal, uncertain, pathogenic) = spec.edges;
    locus.clinical = Some(ClinicalSpec {
        bands: vec![
            band("normal", 1, Some(normal)),
            band("uncertain", normal + 1, Some(uncertain)),
            band("pathogenic", pathogenic, None),
        ],
        zygosity_rule: Some("monoallelic".to_owned()),
        ..ClinicalSpec::default()
    });
    for seg in locus.branches.iter_mut().flat_map(|b| &mut b.segments) {
        if let (Some(pmf), CompiledSegment::Repeat { length_prior, .. }) = (&spec.pmf, seg) {
            *length_prior = SegmentLengthPrior::Empirical {
                pmf: pmf.clone(),
                masses: None,
            };
        }
    }
    let mut rng = RngStream::new(11, "EXPANSION_EVIDENCE_UNIT");
    let mut flank = || -> Vec<u8> {
        (0..FLANK)
            .map(|_| b"ACT"[usize::try_from(rng.below(3)).unwrap_or(0)])
            .collect()
    };
    let (left, right) = (flank(), flank());
    let window = [left.as_slice(), &spec.tract, &right].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    let reads: Vec<RawReadRecord> = (reads(&left, &window).into_iter().enumerate())
        .flat_map(|(i, r)| pair(&left, r, i))
        .collect();
    let cfg = GenotypeConfig::default();
    let mut profile = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &cfg);
    profile.assay = AssayMode::Capture;
    profile
        .short_model
        .sink_gate
        .pool_only
        .capture_min_expansion_molecules = min;
    let job = LocusJob {
        locus: &locus,
        ref_ctx: &ref_ctx,
        reads: &reads,
        ploidy: 2,
        sex: cfg.sex,
        max_long_reads: 0,
        depth: crate::genotype::class_motif::MotifDepth::default(),
        class_motif: crate::genotype::class_motif::ClassMotifParams::DEFAULT,
    };
    let alloc = AllocatedIrrEvidence {
        extra_counts: BTreeMap::new(),
        capture_efficiency: 1.0,
    };
    Ok(genotype_short_locus(&job, &profile, &alloc, None))
}

fn carrier(long: usize, min: u32) -> Result<LocusCall, Box<dyn std::error::Error>> {
    carrier_with((6, long), min, false)
}

/// A 20-unit `GCN` locus (normal up to 20; with `pmf`, a population pmf) from `normal` enclosing
/// normal pairs and `long` pairs whose read runs from the left flank 30 units into the repeat.
fn carrier_with(
    (normal, long): (usize, usize),
    min: u32,
    pmf: bool,
) -> Result<LocusCall, Box<dyn std::error::Error>> {
    let spec = Spec {
        motif: "GCN",
        tract: gcn(20),
        edges: (20, 24, 25),
        pmf: pmf.then(|| vec![(15, 0.2), (20, 0.8)]),
    };
    let reads = move |left: &[u8], window: &[u8]| {
        let normal = (0..normal).map(|i| {
            let s = FLANK - 40 - 3 * i;
            (window[s..s + 150].to_vec(), s)
        });
        let expanded = (0..long).map(|i| {
            let s = FLANK - 60 + 2 * i;
            let seq = [&left[s..], gcn(40).as_slice()].concat();
            (seq[..150].to_vec(), s)
        });
        normal.chain(expanded).collect()
    };
    capture_call(&spec, &reads, min)
}

/// A 10-unit `GGGGCC` locus (normal up to 24) from 3 enclosing normal pairs and, with `irr`,
/// one pair whose read lies wholly in the repeat (a dropout carrier's anchored `IRR`).
fn c9(irr: bool) -> Result<LocusCall, Box<dyn std::error::Error>> {
    let spec = Spec {
        motif: "GGGGCC",
        tract: b"GGGGCC".repeat(10),
        edges: (24, 60, 61),
        // C9-like: P(>= 16 units) = 0.001, so L = 16 units (96 bp).
        pmf: Some(
            (2..=16)
                .map(|c| (c, if c == 16 { 0.001 } else { 0.07 }))
                .collect(),
        ),
    };
    let reads = move |_: &[u8], window: &[u8]| {
        let normal = (0..3).map(|i| {
            let s = FLANK - 40 - 3 * i;
            (window[s..s + 150].to_vec(), s)
        });
        let long = (0..usize::from(irr)).map(|_| (b"GGGGCC".repeat(25), FLANK));
        normal.chain(long).collect()
    };
    capture_call(&spec, &reads, 1)
}

/// One long partial molecule keeps a thin carrier's call (`capture_min_expansion_molecules`
/// 1), flagged and declared in the header; at 2 it takes two; none is not kept.
#[test]
fn thin_capture_carrier_with_long_partials_is_kept() -> TestResult {
    let flag = super::EXPANSION_EVIDENCE_FLAG;
    for (long, min) in [(1, 1), (2, 1), (2, 2)] {
        let call = carrier(long, min)?;
        assert!(
            call.str_flags.iter().any(|f| f == flag),
            "{long} {min}: {call:?}"
        );
        assert_eq!(call.str_zyg.as_deref(), Some("inconclusive"));
        let meta = crate::genotype::pool_shared::header_meta(&[], std::slice::from_ref(&call));
        assert!(meta.iter().any(|m| m == super::EXPANSION_EVIDENCE_META));
    }
    for (long, min) in [(1, 2), (0, 1)] {
        let call = carrier(long, min)?;
        assert!(!call.str_flags.iter().any(|f| f == flag), "{call:?}");
        assert_ne!(call.str_zyg.as_deref(), Some("inconclusive"), "{call:?}");
        let meta = crate::genotype::pool_shared::header_meta(&[], &[call]);
        assert_eq!(meta, Vec::<String>::new());
    }
    Ok(())
}

/// A polyalanine dropout carrier with 3 enclosing reads and one long partial (4 own reads,
/// under the capture bar of 5) passes the own-read bar on its tract and is kept, flagged, at a
/// locus with a population pmf; without one (`CANVAS_RFC1`) it takes two molecules.
#[test]
fn dropout_carrier_with_one_long_partial_passes_the_gate() -> TestResult {
    let flag = super::EXPANSION_EVIDENCE_FLAG;
    for (long, pmf) in [(1, true), (2, false)] {
        let call = carrier_with((3, long), 1, pmf)?;
        assert!(call.str_flags.iter().any(|f| f == flag), "{call:?}");
        assert_eq!(call.str_zyg.as_deref(), Some("inconclusive"));
    }
    let lone = carrier_with((3, 1), 1, false)?;
    assert!(
        lone.alleles.is_empty() && lone.str_zyg.is_none(),
        "{lone:?}"
    );
    Ok(())
}

/// A C9 dropout carrier with 3 enclosing reads and one long anchored `IRR` passes the own-read
/// bar and is kept, flagged; without the `IRR` it is a `NoReads` no-call.
#[test]
fn c9_dropout_carrier_with_one_irr_is_kept() -> TestResult {
    let call = c9(true)?;
    assert_eq!(call.read_counts.anchored_irr, 1, "{:?}", call.read_counts);
    let flag = super::EXPANSION_EVIDENCE_FLAG;
    assert!(call.str_flags.iter().any(|f| f == flag), "{call:?}");
    assert_eq!(call.str_zyg.as_deref(), Some("inconclusive"));
    let none = c9(false)?;
    assert!(
        none.alleles.is_empty() && none.str_zyg.is_none(),
        "{none:?}"
    );
    Ok(())
}
