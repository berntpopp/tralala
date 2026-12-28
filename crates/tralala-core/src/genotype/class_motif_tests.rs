use super::{
    ClassMotifParams, Evidence, MotifCall, MotifDepth, assign_motif_classes, expected_class,
    has_run, locus_reads,
};
use crate::clinical::{ClassClinical, ClinicalSpec, locus_fields};
use crate::genotype::types::{AssayMode, CalledAllele, RawReadRecord};

pub(super) fn fame() -> ClinicalSpec {
    ClinicalSpec {
        bands: Vec::new(),
        classes: vec![ClassClinical {
            id: "pathogenic".to_owned(),
            label: Some("pathogenic".to_owned()),
            bands: Vec::new(),
            min_units: Some(27),
            motifs: vec![b"AAATG".to_vec()],
            motif_geometry: Some([0, 5, 0]),
            absence_geometry: Some([0, 5, 0]),
            motif_ranges: Vec::new(),
        }],
        zygosity_rule: Some("monoallelic".to_owned()),
        risk_zygosity_rule: None,
    }
}

pub(super) fn allele(
    repcn: u32,
    branch: &str,
    seq: Option<Vec<u8>>,
    resolved: bool,
) -> CalledAllele {
    CalledAllele {
        repcn,
        ci_lo: repcn,
        ci_hi: repcn,
        allele_bp: 5 * repcn,
        motif_counts: vec![repcn],
        branch_id: branch.to_owned(),
        alt_seq: seq,
        class_resolved: resolved,
        purity: None,
        somatic_sd: None,
        cpg_meth: None,
        spread: None,
        km_sized: false,
    }
}

pub(super) type Called = (Option<&'static str>, Vec<Option<String>>, bool);

/// 15x haploid 150 bp reads, inserts 450 +- 100 (the FAME3-like class then expects ~12.6).
pub(super) const DEEP: MotifDepth = MotifDepth {
    depth: 15.0,
    read_len: 150.0,
    insert_mean: 450.0,
    insert_sd: 100.0,
    assay: AssayMode::Wgs,
};
/// No depth estimate: no dosage gate, no absence.
pub(super) const NONE: MotifDepth = MotifDepth {
    depth: 0.0,
    read_len: 0.0,
    insert_mean: 0.0,
    insert_sd: 0.0,
    assay: AssayMode::Wgs,
};

pub(super) fn run(
    al: &mut [CalledAllele],
    spec: &ClinicalSpec,
    r: &[(&[u8], &[u8])],
    d: MotifDepth,
) -> MotifCall {
    let ev = Evidence {
        reads: r,
        depth: d,
        default_max: 21,
        reference: b"",
        default_motifs: vec![b"AAAAT".to_vec(), b"AAAAG".to_vec()],
        motifs: Vec::new(),
    };
    assign_motif_classes(al, spec, &ev, &ClassMotifParams::DEFAULT)
}

/// `(STR_ZYG, STR_BAND, shown but unplaced)` after the gate over `(qname, seq)` reads.
pub(super) fn call(
    alleles: &mut [CalledAllele],
    reads: &[(&[u8], &[u8])],
    d: MotifDepth,
) -> Called {
    let out = run(alleles, &fame(), reads, d);
    let (bands, zyg, _) = locus_fields(&fame(), alleles, 2);
    (zyg, bands, out == MotifCall::Unplaced)
}

pub(super) fn motif_read() -> Vec<u8> {
    [b"TTTAT".repeat(10), b"TTCAT".repeat(6)].concat()
}

#[test]
fn runs_are_found_in_any_phase_on_either_strand() {
    let ins = b"GGTTTTATTCATTTCATTTCATTTCATTTCATTTTACC";
    assert!(has_run(ins, b"AAATG", 5, 0));
    assert!(has_run(&crate::seq::revcomp_bytes(ins), b"AAATG", 5, 0));
    assert!(!has_run(ins, b"AAATG", 6, 0));
    assert!(!has_run(&b"TTTTA".repeat(40), b"AAATG", 5, 0));
}

#[test]
fn long_default_motif_allele_is_never_the_class() {
    let normal = Some(b"TAAAA".repeat(21));
    let mut al = [
        allele(21, "default", normal, true),
        allele(300, "pathogenic", None, false),
    ];
    let plain = b"TAAAA".repeat(30);
    let reads: [(&[u8], &[u8]); 2] = [(b"a", &plain), (b"b", &plain)];
    assert_eq!(call(&mut al, &reads, DEEP).0, Some("unaffected"));
    assert_eq!(al[1].branch_id, "default");
    // Too shallow to expect the motif: default but unresolved: `uncertain`, never `pathogenic`.
    let mut al = [
        allele(21, "default", None, false),
        allele(300, "pathogenic", None, true),
    ];
    let (zyg, bands, _) = call(&mut al, &[], NONE);
    assert_eq!(zyg, Some("inconclusive"));
    assert_eq!(bands[1].as_deref(), Some("uncertain"));
    assert!(!al[1].class_resolved && al[1].branch_id == "default");
}

/// Review 1: the length posterior's `resolved` does not survive one motif read.
#[test]
fn posterior_resolution_is_dropped_without_enough_reads() {
    let m = motif_read();
    let mut al = [
        allele(13, "default", None, true),
        allele(400, "default", None, true),
    ];
    let (zyg, _, _) = call(&mut al, &[(b"a", &m)], DEEP);
    assert_eq!(zyg, Some("inconclusive"));
    assert!(!al[1].class_resolved);
}

#[test]
fn class_motif_reads_make_the_long_allele_the_class() {
    let normal = Some(b"TTTAT".repeat(13));
    let mut al = [
        allele(13, "default", normal, true),
        allele(400, "default", None, false),
    ];
    let m = motif_read();
    assert_eq!(
        call(&mut al, &[(b"a", &m), (b"b", &m)], NONE).0,
        Some("affected")
    );
    assert_eq!(al[1].branch_id, "pathogenic");
}

/// Review 2: two records of one molecule (mates) are one read.
#[test]
fn mates_count_once() {
    let m = motif_read();
    let mut al = [
        allele(13, "default", None, true),
        allele(400, "default", None, false),
    ];
    assert_ne!(
        call(&mut al, &[(b"a", &m), (b"a", &m)], NONE).0,
        Some("affected")
    );
}

/// Review 2 and 4: duplicates and MAPQ-0 reads without a mate at the locus are no evidence.
#[test]
fn locus_reads_drop_duplicates_and_unanchored_mapq0() {
    let rec = |q: &[u8], flag: u16, mapq: u8, mate: i64| RawReadRecord {
        qname: q.to_vec(),
        seq: motif_read(),
        pos0: 1_100,
        end0: 1_250,
        mapq,
        flag,
        next_pos0: mate,
        ..RawReadRecord::default()
    };
    let reads = [
        rec(b"a", 0, 60, 1_400),
        rec(b"b", 0x400, 60, 1_400),
        rec(b"c", 0, 0, 900_000),
        rec(b"d", 0x1 | 0x40, 0, 1_400),
        RawReadRecord {
            pos0: 1_400,
            end0: 1_550,
            ..rec(b"d", 0x1 | 0x80, 60, 1_100)
        },
    ];
    let kept: Vec<&[u8]> = locus_reads((&reads, AssayMode::Wgs), (1_000, 3_000), (1_000, 3_000))
        .iter()
        .map(|r| r.0)
        .collect();
    assert_eq!(kept, [b"a".as_slice(), b"d", b"d"]);
}

/// Supplementary reads, `MAPQ=0` pairs parked in the window, and `MAPQ=0` reads with unmapped
/// mates (`0x8`) must not leak into motif-class evidence; a `MAPQ=0` read whose mate IS placed
/// in the window with `MAPQ > 0` stays.
#[test]
fn locus_reads_drop_supplementary_and_mapq0_pairs_and_unmapped_mates() {
    let rec = |q: &[u8], flag: u16, mapq: u8, pos0: i64, mate: i64| RawReadRecord {
        qname: q.to_vec(),
        seq: motif_read(),
        pos0,
        end0: pos0 + 150,
        mapq,
        flag,
        next_pos0: mate,
        ..RawReadRecord::default()
    };
    let reads = [
        // Supplementary alignment: dropped.
        rec(b"supp", 0x800, 60, 1_100, 1_400),
        // MAPQ=0 pair both parked in the window: both dropped.
        rec(b"m0pair", 0x1 | 0x40, 0, 1_100, 1_400),
        rec(b"m0pair", 0x1 | 0x80, 0, 1_400, 1_100),
        // MAPQ=0 read with unmapped mate (0x8) whose next_pos0 mirrors pos0: dropped.
        rec(b"unm_mate", 0x1 | 0x8, 0, 1_100, 1_100),
        // MAPQ=0 IRR paired with a MAPQ=60 mate in the window: both kept.
        rec(b"good_pair", 0x1 | 0x40, 60, 1_100, 900_000),
        rec(b"good_pair", 0x1 | 0x80, 0, 900_000, 1_100),
    ];
    let kept: Vec<&[u8]> = locus_reads((&reads, AssayMode::Wgs), (1_000, 3_000), (1_000, 3_000))
        .iter()
        .map(|r| r.0)
        .collect();
    assert_eq!(kept, [b"good_pair".as_slice(), b"good_pair"]);
}

/// Review 3: an allele sequence showing the motif that too few reads show (a single-read
/// medoid, a branch-guided consensus filling unread units) is no class call.
#[test]
fn sequence_motif_needs_read_support() {
    let mut al = [
        allele(13, "default", Some(b"TTTAT".repeat(13)), true),
        allele(60, "pathogenic", Some(motif_read()), true),
    ];
    let (zyg, _, _) = call(&mut al, &[], DEEP);
    assert_ne!(zyg, Some("affected"));
    assert_ne!(zyg, Some("unaffected"));
    assert!(al[1].branch_id == "default" && !al[1].class_resolved);
    let m = motif_read();
    let mut al = [allele(60, "default", Some(motif_read()), true)];
    assert_eq!(
        call(&mut al, &[(b"a", &m), (b"b", &m)], NONE).0,
        Some("affected")
    );
}

/// Review 5: a motif no allele can hold (all sequence-resolved without it) is reported.
#[test]
fn shown_but_unplaced_is_flagged() {
    let normal = || Some(b"TTTAT".repeat(13));
    let mut al = [
        allele(13, "default", normal(), true),
        allele(13, "default", normal(), true),
    ];
    let m = motif_read();
    assert!(call(&mut al, &[(b"a", &m), (b"b", &m)], NONE).2);
}

/// #73: the class motif is in the reads but on no allele (FAME7 TTTCA inside TTTTA, off the
/// TATTA structure). Its carrier is unknown, so the longer allele is `uncertain` for review,
/// never `normal` and never `pathogenic`.
#[test]
fn unplaced_class_makes_the_longer_allele_uncertain() {
    let mut al = [
        allele(18, "default", Some(b"TTTAT".repeat(18)), true),
        allele(312, "default", Some(b"TTTAT".repeat(312)), true),
    ];
    let m = motif_read();
    let out = run(&mut al, &fame(), &[(b"a", &m), (b"b", &m)], NONE);
    let (mut bands, _, _) = locus_fields(&fame(), &al, 2);
    assert_eq!(
        bands,
        [Some("normal".to_owned()), Some("normal".to_owned())]
    );
    out.mark_unplaced(Some(&fame()), &al, &mut bands);
    assert_eq!(
        bands,
        [Some("normal".to_owned()), Some("uncertain".to_owned())]
    );
    MotifCall::Clear.mark_unplaced(Some(&fame()), &al, &mut bands);
    assert_eq!(
        bands[1].as_deref(),
        Some("uncertain"),
        "Clear leaves bands alone"
    );
}

/// Round 3: attributable molecules. A class segment next to a flank (FAME3 `TTCAT` 5 units)
/// is read by every start reaching it, `R + S - 2nk + 1` per `R` bp (~12.6 at 15x); one
/// deep in the repeat (SCA37 `GAAAT` behind >= 290 bp) only by pairs whose insert reaches it.
/// Long reads reach every base.
#[test]
fn expected_class_molecules_follow_geometry_and_reach() {
    let e = expected_class(DEEP, [1_940, 5, 0], 5, 5);
    assert!((e - 12.6).abs() < 1e-9, "{e}");
    assert!(expected_class(DEEP, [0, 26, 5], 5, 5) > e);
    let deep = expected_class(DEEP, [290, 31, 300], 5, 5);
    let naive = 15.0 / 150.0 * (150.0 + 155.0 - 50.0 + 1.0);
    assert!(deep > 0.0 && deep < naive / 2.0, "{deep} vs {naive}");
    let long = MotifDepth {
        read_len: 5_000.0,
        insert_mean: f64::INFINITY,
        ..DEEP
    };
    let e = expected_class(long, [290, 31, 300], 5, 5);
    assert!(
        (e - 15.0 * (5_000.0 + 155.0 - 50.0 + 1.0) / 5_000.0).abs() < 1e-9,
        "{e}"
    );
    assert!(expected_class(NONE, [0, 5, 0], 5, 5).abs() < 1e-12);
}

/// Round 3: no motif read is absence only where a carrier would show some; a long
/// sequence-less default allele without that is unresolved, never `unaffected`.
#[test]
fn absence_needs_an_expectation() {
    let short = MotifDepth { depth: 4.0, ..DEEP };
    let mut al = [
        allele(21, "default", Some(b"TAAAA".repeat(21)), true),
        allele(400, "default", None, false),
    ];
    assert_eq!(run(&mut al, &fame(), &[], short), MotifCall::LongUnresolved);
    assert!(!al[1].class_resolved);
    let mut al = [
        allele(21, "default", Some(b"TAAAA".repeat(21)), true),
        allele(400, "default", None, false),
    ];
    // Round 7: past its range the default needs no foreign repeat: reads with a long stretch of
    // no listed motif (an unlisted expansion) leave it unresolved; a normal the length model oversized shows none.
    assert_eq!(run(&mut al, &fame(), &[], DEEP), MotifCall::Clear);
    assert!(al[1].class_resolved);
    let foreign = b"AACCT".repeat(30);
    let reads: [(&[u8], &[u8]); 2] = [(b"a", &foreign), (b"b", &foreign)];
    let mut al = [
        allele(21, "default", Some(b"TAAAA".repeat(21)), true),
        allele(400, "default", None, false),
    ];
    assert_eq!(
        run(&mut al, &fame(), &reads, DEEP),
        MotifCall::LongUnresolved
    );
    assert!(!al[1].class_resolved);
    // A short sequence-less allele within the default's range stays as it is.
    let mut al = [
        allele(20, "default", None, false),
        allele(21, "default", None, false),
    ];
    assert_eq!(run(&mut al, &fame(), &[], short), MotifCall::Clear);
}

/// Round 3: long reads tolerate one broken unit (`max_errors_long`); short reads none. A
/// pure default repeat with isolated class-like units is no run either way.
#[test]
fn long_read_runs_tolerate_one_broken_unit() {
    let sub = [
        b"TTTAT".repeat(4),
        b"TTCAT".repeat(2),
        b"TTGAT".to_vec(),
        b"TTCAT".repeat(2),
    ]
    .concat();
    let del = [
        b"TTTAT".repeat(4),
        b"TTCAT".repeat(2),
        b"TTAT".to_vec(),
        b"TTCAT".repeat(2),
    ]
    .concat();
    for s in [&sub, &del] {
        assert!(has_run(s, b"AAATG", 5, 1) && !has_run(s, b"AAATG", 5, 0));
    }
    let noisy: Vec<u8> = (0..120)
        .flat_map(|i| if i % 7 == 3 { *b"TTCAT" } else { *b"TTTAT" })
        .collect();
    assert!(!has_run(&noisy, b"AAATG", 5, 1));
}

/// Round 3: motif molecules far below a het's dosage are a mosaic minority, not an allele.
#[test]
fn low_dosage_motif_is_mosaic_not_affected() {
    let spec = fame();
    let m = motif_read();
    let names: Vec<Vec<u8>> = (0..13_u8).map(|i| vec![b'q', i]).collect();
    let reads: Vec<(&[u8], &[u8])> = names.iter().map(|q| (q.as_slice(), m.as_slice())).collect();
    let mut al = [
        allele(13, "default", None, true),
        allele(400, "default", None, false),
    ];
    let out = run(&mut al, &spec, &reads[..2], DEEP);
    assert_eq!(out, MotifCall::Mosaic("pathogenic".to_owned()));
    assert!(al.iter().all(|a| a.branch_id == "default"));
    assert_ne!(locus_fields(&spec, &al, 2).1, Some("affected"));
    let mut al = [
        allele(13, "default", None, true),
        allele(400, "default", None, false),
    ];
    assert_eq!(run(&mut al, &spec, &reads[..4], DEEP), MotifCall::Clear);
    assert_eq!(locus_fields(&spec, &al, 2).1, Some("affected"));
}

/// Round 3 (harsh ONT, FAME3 `TTCAT` x5 with a broken unit): the allele's own long-read
/// consensus is read with the long-read error allowance too, or the shown class is unplaced.
#[test]
fn long_read_allele_sequence_tolerates_a_broken_unit() {
    let broken = [
        b"TTTAT".repeat(20),
        b"TTCAT".repeat(2),
        b"TTAT".to_vec(),
        b"TTCAT".repeat(2),
    ]
    .concat();
    let names: Vec<Vec<u8>> = (0..12_u8).map(|i| vec![b'q', i]).collect();
    let reads: Vec<(&[u8], &[u8])> = names
        .iter()
        .map(|q| (q.as_slice(), broken.as_slice()))
        .collect();
    let long = MotifDepth {
        read_len: 5_000.0,
        insert_mean: f64::INFINITY,
        ..DEEP
    };
    let mut al = [
        allele(13, "default", Some(b"TTTAT".repeat(13)), true),
        allele(405, "default", Some(broken.clone()), true),
    ];
    assert_eq!(run(&mut al, &fame(), &reads, long), MotifCall::Clear);
    assert_eq!(locus_fields(&fame(), &al, 2).1, Some("affected"));
}

/// Round 3/4: a sequence-less allele shorter than every motif class's minimum (FAME1 27
/// units) and within the default's range is the default; one above the default's range is
/// not (pack lengths are placeholders: an underestimated carrier) and stays unresolved.
#[test]
fn allele_too_short_for_the_class_is_resolved() {
    let mut al = [
        allele(20, "default", None, false),
        allele(21, "default", None, false),
    ];
    assert_eq!(run(&mut al, &fame(), &[], NONE), MotifCall::Clear);
    assert!(al.iter().all(|a| a.class_resolved));
    let mut al = [
        allele(20, "default", None, false),
        allele(26, "default", None, false),
    ];
    assert_eq!(run(&mut al, &fame(), &[], NONE), MotifCall::LongUnresolved);
    assert!(!al[1].class_resolved);
}

/// Round 4: a run starts on an exact unit; a broken first unit plus 4 exact is no 5-unit run.
#[test]
fn runs_start_on_an_exact_unit() {
    let s = [b"GGGGG".to_vec(), b"TTCAT".repeat(4)].concat();
    assert!(!has_run(&s, b"AAATG", 5, 1));
}

/// Round 4: short reads never get the long-read error allowance.
#[test]
fn short_reads_get_no_error_allowance() {
    let broken = [
        b"TTTAT".repeat(20),
        b"TTCAT".repeat(2),
        b"TTAT".to_vec(),
        b"TTCAT".repeat(2),
    ]
    .concat();
    let names: Vec<Vec<u8>> = (0..12_u8).map(|i| vec![b'q', i]).collect();
    let reads: Vec<(&[u8], &[u8])> = names
        .iter()
        .map(|q| (q.as_slice(), broken.as_slice()))
        .collect();
    let mut al = [
        allele(13, "default", None, true),
        allele(400, "default", None, false),
    ];
    run(&mut al, &fame(), &reads, DEEP);
    assert!(al.iter().all(|a| a.branch_id == "default"));
    assert_ne!(locus_fields(&fame(), &al, 2).1, Some("affected"));
}

/// Round 4: unusable `class_motif` values are rejected.
#[test]
fn params_reject_unusable_values() {
    let ok = |p: ClassMotifParams| p.rules().iter().all(|r| r.1);
    let d = ClassMotifParams::DEFAULT;
    assert!(ok(d));
    for bad in [0.0, -1.0, f64::NAN] {
        assert!(!ok(ClassMotifParams {
            absent_min_expected: bad,
            ..d
        }));
    }
    assert!(!ok(ClassMotifParams {
        max_errors_long: 4,
        ..d
    }));
}

/// Round 4: absence is judged on the least favourable class layout (SCA37 GAAAT behind the
/// pack's longest flanking AAAAT), the dosage gate on the shortest.
#[test]
fn absence_uses_the_longest_flank_layout() {
    let mut spec = fame();
    spec.classes[0].motif_geometry = Some([290, 31, 300]);
    spec.classes[0].absence_geometry = Some([450, 31, 395]);
    spec.classes[0].min_units = Some(149);
    let deep60 = MotifDepth {
        depth: 30.0,
        ..DEEP
    };
    let mut al = [
        allele(18, "default", Some(b"AAAAT".repeat(18)), true),
        allele(250, "default", None, false),
    ];
    assert_eq!(run(&mut al, &spec, &[], deep60), MotifCall::LongUnresolved);
    assert!(!al[1].class_resolved);
}
