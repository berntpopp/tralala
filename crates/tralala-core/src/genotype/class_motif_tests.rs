use super::{
    ClassMotifParams, Evidence, MotifCall, MotifDepth, assign_motif_classes, expected_class,
    has_run, locus_reads,
};
use crate::clinical::{ClassClinical, ClinicalSpec, locus_fields};
use crate::genotype::types::{CalledAllele, RawReadRecord};

fn fame() -> ClinicalSpec {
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
        }],
        zygosity_rule: Some("monoallelic".to_owned()),
        risk_zygosity_rule: None,
    }
}

fn allele(repcn: u32, branch: &str, seq: Option<Vec<u8>>, resolved: bool) -> CalledAllele {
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
    }
}

type Called = (Option<&'static str>, Vec<Option<String>>, bool);

/// 15x haploid 150 bp reads, inserts 450 +- 100 (the FAME3-like class then expects ~12.6).
const DEEP: MotifDepth = MotifDepth {
    depth: 15.0,
    read_len: 150.0,
    insert_mean: 450.0,
    insert_sd: 100.0,
};
/// No depth estimate: no dosage gate, no absence.
const NONE: MotifDepth = MotifDepth {
    depth: 0.0,
    read_len: 0.0,
    insert_mean: 0.0,
    insert_sd: 0.0,
};

fn run(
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
    };
    assign_motif_classes(al, spec, &ev, &ClassMotifParams::DEFAULT)
}

/// `(STR_ZYG, STR_BAND, shown but unplaced)` after the gate over `(qname, seq)` reads.
fn call(alleles: &mut [CalledAllele], reads: &[(&[u8], &[u8])], d: MotifDepth) -> Called {
    let out = run(alleles, &fame(), reads, d);
    let (bands, zyg, _) = locus_fields(&fame(), alleles, 2);
    (zyg, bands, out == MotifCall::Unplaced)
}

fn motif_read() -> Vec<u8> {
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
        rec(b"d", 0, 0, 1_400),
    ];
    let kept: Vec<&[u8]> = locus_reads(&reads, (1_000, 3_000), (1_000, 3_000))
        .iter()
        .map(|r| r.0)
        .collect();
    assert_eq!(kept, [b"a".as_slice(), b"d"]);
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
    assert_eq!(run(&mut al, &fame(), &[], DEEP), MotifCall::Clear);
    assert!(al[1].class_resolved);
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

/// Round 4 (RFC1 HiFi): a placed read counts only over its alignment to the repeat itself; a
/// flank tract (RFC1's imperfect `AAGAG` run, a 1-error match on long reads) is no class.
#[test]
fn placed_reads_are_read_over_the_repeat_only() {
    let flank = b"GAAGAGAAGAGAAGAGCTAGAGAAGAAG";
    let seq = [
        b"C".repeat(400),
        flank.to_vec(),
        b"C".repeat(72),
        b"AAAAG".repeat(20),
        b"C".repeat(400),
    ]
    .concat();
    let rec = RawReadRecord {
        qname: b"long".to_vec(),
        seq,
        pos0: 0,
        end0: 1_000,
        mapq: 60,
        cigar_ops: vec![1_000 << 4],
        next_pos0: -1,
        ..RawReadRecord::default()
    };
    let reads = [rec];
    let kept = locus_reads(&reads, (0, 1_000), (500, 600));
    assert_eq!(kept.len(), 1);
    assert_eq!(kept[0].1, b"AAAAG".repeat(20).as_slice());
    assert!(has_run(&reads[0].seq, b"AAGAG", 5, 1));
    assert!(!has_run(kept[0].1, b"AAGAG", 5, 1));
}

/// Round 4 (RFC1 AAGGG/ACAGG): two shown classes go to two sequence-less alleles.
#[test]
fn two_shown_classes_take_two_alleles() {
    let mut spec = fame();
    let mut other = spec.classes[0].clone();
    other.id = "other".to_owned();
    other.motifs = vec![b"AAGGG".to_vec()];
    spec.classes.push(other);
    spec.zygosity_rule = Some("biallelic".to_owned());
    let a = motif_read();
    let b = b"AAGGG".repeat(20);
    let reads: [(&[u8], &[u8]); 4] = [(b"1", &a), (b"2", &a), (b"3", &b), (b"4", &b)];
    let mut al = [
        allele(300, "default", None, false),
        allele(500, "default", None, false),
    ];
    assert_eq!(run(&mut al, &spec, &reads, NONE), MotifCall::Clear);
    let mut got: Vec<&str> = al.iter().map(|x| x.branch_id.as_str()).collect();
    got.sort_unstable();
    assert_eq!(got, ["other", "pathogenic"]);
    assert_eq!(locus_fields(&spec, &al, 2).1, Some("affected"));
}

/// Round 4 (RFC1 `maori_complex` = `AAAGG` + `AAGGG`): a class of several motifs is shown only
/// when each of its motifs is; pure `AAGGG` reads show `AAGGG_exp`, not the complex.
#[test]
fn multi_motif_class_needs_every_motif() {
    let mut spec = fame();
    spec.classes[0].motifs = vec![b"AAGGG".to_vec()];
    let mut complex = spec.classes[0].clone();
    complex.id = "complex".to_owned();
    complex.motifs = vec![b"AAAGG".to_vec(), b"AAGGG".to_vec()];
    spec.classes.push(complex);
    let b = b"AAGGG".repeat(20);
    let reads: [(&[u8], &[u8]); 2] = [(b"1", &b), (b"2", &b)];
    let mut al = [
        allele(10, "default", Some(b"AAAAG".repeat(10)), true),
        allele(500, "default", None, false),
    ];
    assert_eq!(run(&mut al, &spec, &reads, NONE), MotifCall::Clear);
    assert_eq!(al[1].branch_id, "pathogenic");
}

/// Round 4 regression (6 FN): an in-repeat mate placed elsewhere (mate in the window) is read
/// whole, and a read aligned past the repeat keeps its clipped repeat bases.
#[test]
fn mates_elsewhere_and_clipped_repeat_bases_are_kept() {
    let m = motif_read();
    let elsewhere = RawReadRecord {
        qname: b"irr".to_vec(),
        seq: m.clone(),
        pos0: 900_000,
        end0: 900_080,
        mapq: 0,
        cigar_ops: vec![80 << 4],
        next_pos0: 1_200,
        ..RawReadRecord::default()
    };
    let clipped = RawReadRecord {
        qname: b"clip".to_vec(),
        seq: [m.clone(), b"C".repeat(50)].concat(),
        pos0: 2_000,
        end0: 2_050,
        mapq: 60,
        lead_soft_clip: u32::try_from(m.len()).unwrap_or(0),
        cigar_ops: vec![(u32::try_from(m.len()).unwrap_or(0) << 4) | 4, 50 << 4],
        next_pos0: -1,
        ..RawReadRecord::default()
    };
    let reads = [elsewhere, clipped];
    let kept = locus_reads(&reads, (1_000, 3_000), (1_500, 2_000));
    assert_eq!(kept.len(), 2);
    assert!(
        kept.iter().all(|r| has_run(r.1, b"AAATG", 5, 0)),
        "{kept:?}"
    );
}

/// Round 4 (RFC1 ONT): a motif whose 1-error run the reference flank holds (RFC1's imperfect
/// `AAGAG` tract) is matched exactly only: flank bases clipped into a read are no class.
#[test]
fn flank_like_motifs_are_matched_exactly() {
    let flank = b"GAAGAGAAGAGAAGAGCTAGAGAAGAAG";
    let mut spec = fame();
    spec.classes[0].motifs = vec![b"AAGAG".to_vec()];
    let read = [b"AAGGG".repeat(30), flank.to_vec()].concat();
    let names: Vec<Vec<u8>> = (0..12_u8).map(|i| vec![b'q', i]).collect();
    let reads: Vec<(&[u8], &[u8])> = names
        .iter()
        .map(|q| (q.as_slice(), read.as_slice()))
        .collect();
    let long = MotifDepth {
        read_len: 5_000.0,
        insert_mean: f64::INFINITY,
        ..DEEP
    };
    let reference = [b"C".repeat(100), flank.to_vec(), b"C".repeat(100)].concat();
    let ev = Evidence {
        reads: &reads,
        depth: long,
        default_max: 21,
        reference: &reference,
    };
    let mut al = [
        allele(11, "default", Some(b"AAAAG".repeat(11)), true),
        allele(800, "default", Some(b"AAGGG".repeat(800)), true),
    ];
    assert_eq!(
        assign_motif_classes(&mut al, &spec, &ev, &ClassMotifParams::DEFAULT),
        MotifCall::Clear
    );
    assert!(al.iter().all(|a| a.branch_id == "default"));
}

/// Round 4 (RFC1 maori): a shown class whose motifs another shown class holds too is explained
/// by it: the complex takes the allele, the single-motif classes are not unplaced.
#[test]
fn a_shown_superset_class_explains_its_parts() {
    let mut spec = fame();
    spec.classes[0].motifs = vec![b"AAGGG".to_vec()];
    let mut part = spec.classes[0].clone();
    part.id = "part".to_owned();
    part.motifs = vec![b"AAAGG".to_vec()];
    let mut complex = spec.classes[0].clone();
    complex.id = "complex".to_owned();
    complex.motifs = vec![b"AAAGG".to_vec(), b"AAGGG".to_vec()];
    spec.classes.push(part);
    spec.classes.push(complex);
    let r = [b"AAAGG".repeat(15), b"AAGGG".repeat(15)].concat();
    let reads: [(&[u8], &[u8]); 2] = [(b"1", &r), (b"2", &r)];
    let mut al = [
        allele(10, "default", Some(b"AAAAG".repeat(10)), true),
        allele(500, "default", None, false),
    ];
    assert_eq!(run(&mut al, &spec, &reads, NONE), MotifCall::Clear);
    assert_eq!(al[1].branch_id, "complex");
}
