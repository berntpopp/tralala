//! RFC1-shaped `class_motif` tests (rounds 4-5): flank tracts, multi-motif classes, compound
//! hets and dosage.

use super::tests::{DEEP, NONE, allele, fame, motif_read, run};
use super::{
    ClassMotifParams, Evidence, MotifCall, MotifDepth, assign_motif_classes, has_run, locus_reads,
};
use crate::clinical::{ClinicalSpec, locus_fields};
use crate::genotype::types::{AssayMode, RawReadRecord};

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
    let kept = locus_reads((&reads, AssayMode::Wgs), (0, 1_000), (500, 600));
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
    let mate = RawReadRecord {
        qname: b"irr".to_vec(),
        seq: b"C".repeat(80),
        pos0: 1_200,
        end0: 1_280,
        mapq: 60,
        cigar_ops: vec![80 << 4],
        next_pos0: 900_000,
        ..RawReadRecord::default()
    };
    let reads = [elsewhere, mate, clipped];
    let kept = locus_reads((&reads, AssayMode::Wgs), (1_000, 3_000), (1_500, 2_000));
    assert_eq!(kept.len(), 3);
    assert_eq!(
        kept.iter().filter(|r| has_run(r.1, b"AAATG", 5, 0)).count(),
        2,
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
        default_motifs: vec![b"AAAAG".to_vec()],
        motifs: Vec::new(),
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

/// RFC1-like spec: `AAGGG_exp` pathogenic, `AAAGG_exp` uncertain, `maori` both motifs.
fn rfc1() -> ClinicalSpec {
    let mut spec = fame();
    spec.zygosity_rule = Some("biallelic".to_owned());
    spec.classes[0].motifs = vec![b"AAGGG".to_vec()];
    let mut aaagg = spec.classes[0].clone();
    aaagg.id = "aaagg".to_owned();
    aaagg.label = Some("uncertain".to_owned());
    aaagg.motifs = vec![b"AAAGG".to_vec()];
    let mut maori = spec.classes[0].clone();
    maori.id = "maori".to_owned();
    maori.motifs = vec![b"AAAGG".to_vec(), b"AAGGG".to_vec()];
    spec.classes.push(aaagg);
    spec.classes.push(maori);
    spec
}

/// Round 5 #1: a compound het `AAGGG` + `AAAGG` (each motif in its own reads) is no complex:
/// a multi-motif class needs reads, and allele sequences, holding every motif.
#[test]
fn compound_het_is_not_the_complex() {
    let (g, a) = (b"AAGGG".repeat(30), b"AAAGG".repeat(30));
    let names: Vec<Vec<u8>> = (0..16_u8).map(|i| vec![b'q', i]).collect();
    let reads: Vec<(&[u8], &[u8])> = (names.iter().enumerate())
        .map(|(i, q)| {
            (
                q.as_slice(),
                if i % 2 == 0 {
                    g.as_slice()
                } else {
                    a.as_slice()
                },
            )
        })
        .collect();
    let long = MotifDepth {
        read_len: 5_000.0,
        insert_mean: f64::INFINITY,
        ..DEEP
    };
    let mut al = [
        allele(300, "default", Some(b"AAAGG".repeat(300)), true),
        allele(800, "default", Some(b"AAGGG".repeat(800)), true),
    ];
    run(&mut al, &rfc1(), &reads, long);
    assert_eq!(
        [al[0].branch_id.as_str(), al[1].branch_id.as_str()],
        ["aaagg", "pathogenic"]
    );
    assert_ne!(locus_fields(&rfc1(), &al, 2).1, Some("affected"));
}

/// Round 5 #2: a long allele of untold class makes a recessive `carrier` inconclusive too.
#[test]
fn long_unresolved_is_never_carrier() {
    let out = MotifCall::LongUnresolved.settle(None, (Some("carrier"), false));
    assert_eq!(out.0, Some("inconclusive"));
}

/// Round 5 #3 / round 7: two sequence-less alleles keep one shown class only on a
/// homozygote's dosage (`hom_fraction_min` x a het's); a het's count (13 vs 12.6) splits them.
#[test]
fn two_alleles_share_a_class_only_on_hom_dosage() {
    let m = motif_read();
    let names: Vec<Vec<u8>> = (0..24_u8).map(|i| vec![b'q', i]).collect();
    let reads: Vec<(&[u8], &[u8])> = names.iter().map(|q| (q.as_slice(), m.as_slice())).collect();
    for n in [4, 13] {
        let mut al = [
            allele(300, "pathogenic", None, false),
            allele(800, "pathogenic", None, false),
        ];
        run(&mut al, &fame(), &reads[..n], DEEP);
        assert_eq!(
            [al[0].branch_id.as_str(), al[1].branch_id.as_str()],
            ["default", "pathogenic"],
            "{n}"
        );
        assert!(!al[0].class_resolved);
    }
    let mut al = [
        allele(300, "pathogenic", None, false),
        allele(800, "pathogenic", None, false),
    ];
    run(&mut al, &fame(), &reads, DEEP);
    assert!(al.iter().all(|a| a.branch_id == "pathogenic"));
}

/// Round 7 (a): a het `AAGGG` at ~1x and a sequence-less 300 the posterior also put on
/// `AAGGG_exp` (an `AAAAG` past `AAAAG_exp`, or an unlisted motif) is never affected.
#[test]
fn het_dosage_with_two_posterior_holders_is_not_affected() {
    let g = b"AAGGG".repeat(30);
    let names: Vec<Vec<u8>> = (0..13_u8).map(|i| vec![b'q', i]).collect();
    let reads: Vec<(&[u8], &[u8])> = names.iter().map(|q| (q.as_slice(), g.as_slice())).collect();
    let mut al = [
        allele(300, "pathogenic", None, false),
        allele(1_000, "pathogenic", None, false),
    ];
    run(&mut al, &rfc1(), &reads, DEEP);
    assert_ne!(locus_fields(&rfc1(), &al, 2).1, Some("affected"));
}

/// Round 7 (b): past the default's range an allele is the default only on default-motif
/// evidence: a long-read 400-unit repeat of no listed motif is not `normal`; pure `AAAAG` is.
#[test]
fn long_allele_of_no_listed_motif_is_not_the_default() {
    let mut spec = rfc1();
    spec.bands = vec![crate::clinical::Band {
        label: "normal".to_owned(),
        min: 1,
        max: Some(11),
    }];
    let mut benign = spec.classes[0].clone();
    benign.id = "aaaag_exp".to_owned();
    benign.label = Some("benign".to_owned());
    benign.motifs = Vec::new();
    spec.classes.push(benign);
    let long = MotifDepth {
        read_len: 5_000.0,
        insert_mean: f64::INFINITY,
        ..DEEP
    };
    for (seq, normal) in [(b"AACCT".repeat(400), false), (b"AAAAG".repeat(400), true)] {
        let mut al = [
            allele(11, "default", Some(b"AAAAG".repeat(11)), true),
            allele(400, "default", Some(seq), true),
        ];
        let out = run(&mut al, &spec, &[], long);
        let (bands, zyg, _) = locus_fields(&spec, &al, 2);
        let zyg = out.settle(Some(&spec), (zyg, false)).0;
        assert_eq!(bands[1].as_deref() == Some("normal"), normal);
        assert_eq!(zyg == Some("unaffected"), normal);
    }
}

/// Round 7 #3: an `AAAAG` 60 beside a het `AAGGG` expansion is the default when the class
/// reads are one haplotype's (het dosage, placed on the other allele) and in-repeat reads show
/// the default motif: the carrier stays a carrier (not by class minimum lengths: placeholders).
#[test]
fn het_class_elsewhere_and_default_reads_resolve_the_other_allele() {
    let spec = rfc1();
    let (g, a) = (b"AAGGG".repeat(30), b"AAAAG".repeat(30));
    let names: Vec<Vec<u8>> = (0..15_u8).map(|i| vec![b'q', i]).collect();
    let reads: Vec<(&[u8], &[u8])> = (names.iter().enumerate())
        .map(|(i, q)| {
            (
                q.as_slice(),
                if i < 13 { g.as_slice() } else { a.as_slice() },
            )
        })
        .collect();
    let mut al = [
        allele(60, "default", None, false),
        allele(1_000, "default", None, false),
    ];
    let out = run(&mut al, &spec, &reads, DEEP);
    assert_eq!(out, MotifCall::Clear);
    assert_eq!(locus_fields(&spec, &al, 2).1, Some("carrier"));
}

/// Round 5 #4: a read aligned before the repeat counts only its trailing clip.
#[test]
fn read_ending_before_the_repeat_counts_its_trailing_clip() {
    let m = motif_read();
    let rec = RawReadRecord {
        qname: b"r".to_vec(),
        seq: [
            b"AAATGAAATGAAATGAAATGAAATGAAATG".to_vec(),
            b"C".repeat(70),
            m.clone(),
        ]
        .concat(),
        pos0: 1_397,
        end0: 1_497,
        mapq: 60,
        trail_soft_clip: u32::try_from(m.len()).unwrap_or(0),
        cigar_ops: vec![100 << 4, (u32::try_from(m.len()).unwrap_or(0) << 4) | 4],
        next_pos0: -1,
        ..RawReadRecord::default()
    };
    let reads = [rec];
    let kept = locus_reads((&reads, AssayMode::Wgs), (1_000, 3_000), (1_500, 2_000));
    assert_eq!(kept[0].1, m.as_slice());
}

/// Round 7 add-on (lr2o FAME1 ONT): an aligner left-shifts the expansion insertion a few bases
/// into the flank (`I` at repeat start - 2): the padded repeat span keeps it.
#[test]
fn insertions_shifted_just_before_the_repeat_are_kept() {
    let ins = motif_read();
    let n = u32::try_from(ins.len()).unwrap_or(0);
    let rec = RawReadRecord {
        qname: b"ont".to_vec(),
        seq: [b"C".repeat(98), ins.clone(), b"C".repeat(102)].concat(),
        pos0: 1_400,
        end0: 1_600,
        mapq: 60,
        cigar_ops: vec![98 << 4, (n << 4) | 1, 102 << 4],
        next_pos0: -1,
        ..RawReadRecord::default()
    };
    let reads = [rec];
    let pad = ClassMotifParams::DEFAULT.repeat_pad_bp;
    let kept = locus_reads(
        (&reads, AssayMode::Wgs),
        (1_000, 3_000),
        (1_500 - pad, 1_550 + pad),
    );
    assert!(has_run(kept[0].1, b"AAATG", 5, 0));
}

/// Round 7 add-on (fame7 ONT (a)): a length call collapsed to two identical alleles while a
/// second shown class finds no allele reports the duplicate as unresolved, not that class twice.
#[test]
fn collapsed_duplicate_allele_is_reported_unresolved() {
    let (g, a) = (b"AAGGG".repeat(30), b"AAAGG".repeat(30));
    let names: Vec<Vec<u8>> = (0..16_u8).map(|i| vec![b'q', i]).collect();
    let reads: Vec<(&[u8], &[u8])> = (names.iter().enumerate())
        .map(|(i, q)| {
            (
                q.as_slice(),
                if i % 2 == 0 {
                    g.as_slice()
                } else {
                    a.as_slice()
                },
            )
        })
        .collect();
    let long = MotifDepth {
        read_len: 5_000.0,
        insert_mean: f64::INFINITY,
        ..DEEP
    };
    let mut al = [
        allele(800, "default", Some(b"AAGGG".repeat(800)), true),
        allele(800, "default", Some(b"AAGGG".repeat(800)), true),
    ];
    assert_eq!(run(&mut al, &rfc1(), &reads, long), MotifCall::Unplaced);
    let classes: Vec<&str> = al.iter().map(|x| x.branch_id.as_str()).collect();
    assert_eq!(classes, ["pathogenic", "default"]);
    assert!(!al[1].class_resolved);
}
