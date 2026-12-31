//! Unit tests for `tralala-core::trio` covering all mandatory clinical guards.

use std::collections::BTreeMap;

use super::*;
use crate::vcf::CALL_JSON_SCHEMA;

fn sex_ok(value: &str) -> TrioSex {
    TrioSex {
        value: value.to_owned(),
        source: "user".to_owned(),
    }
}

fn sex_fallback() -> TrioSex {
    TrioSex {
        value: "XX".to_owned(),
        source: "fallback".to_owned(),
    }
}

fn al(repcn: u32, lo: u32, hi: Option<u32>, bp: u32, branch: &str) -> TrioAllele {
    TrioAllele {
        repcn,
        ci_lo: lo,
        ci_hi: hi,
        allele_bp: bp,
        branch_id: branch.to_owned(),
        class_resolved: true,
    }
}

fn loc(id: &str, chrom: &str, pos: u64, alleles: Vec<TrioAllele>) -> TrioLocus {
    TrioLocus {
        locus_id: id.to_owned(),
        chrom: chrom.to_owned(),
        pos_1based: pos,
        end_1based: pos + 60,
        filter: Some("PASS".to_owned()),
        alleles,
        pack_gene: Some("GENE1".to_owned()),
        ..TrioLocus::default()
    }
}

fn doc(sample: &str, sex: TrioSex, loci: Vec<TrioLocus>) -> TrioCallDoc {
    TrioCallDoc {
        schema: Some(CALL_JSON_SCHEMA.to_owned()),
        sample: sample.to_owned(),
        sex: Some(sex),
        contigs: vec![
            ("chr1".to_owned(), 248_956_422),
            ("chr4".to_owned(), 190_214_555),
            ("chrX".to_owned(), 156_040_895),
            ("chrY".to_owned(), 57_227_415),
        ],
        loci,
    }
}

fn run_one(p: &TrioCallDoc, m: &TrioCallDoc, f: &TrioCallDoc) -> TrioRow {
    analyze_trio(p, m, f, &BTreeMap::new()).remove(0)
}

#[test]
fn parse_call_json_validates_schema_and_required_fields() {
    assert!(
        parse_call_json(r#"{"schema":"tralala-call/99","version":"1","sample":"S","loci":[]}"#)
            .is_err()
    );
    assert!(
        parse_call_json(
            r#"{"schema":"tralala-call/1","version":"0.9","sample":"S","loci":[{"locus_id":"L1"}]}"#
        )
        .is_err()
    );
    let valid = r#"{"schema":"tralala-call/1","version":"0.9.0","sample":"PRO",
        "sex":{"value":"XY","source":"auto","method":"index_counts"},"contigs":[["chrX",156040895]],
        "loci":[{"locus_id":"HTT","chrom":"chr4","pos_1based":3074877,"end_1based":3074933,
        "motifs":["CAG"],"ploidy":2,"gq":99,"filter":"PASS",
        "alleles":[{"repcn":18,"ci_lo":18,"ci_hi":18,"allele_bp":54,"branch_id":"default"}],
        "pack_gene":"HTT","str_band":["normal"],"str_zyg":"unaffected","str_flags":[],
        "biallelic_ridge":false,"both_alleles_ge":null,"capture_lower_bound":false,"low_support":false}]}"#;
    let parsed = parse_call_json(valid).expect("valid tralala-call/1 JSON");
    assert_eq!(parsed.sample, "PRO");
    assert_eq!(parsed.sex.as_ref().map(|s| s.value.as_str()), Some("XY"));
    assert_eq!(parsed.loci.len(), 1);
}

#[test]
fn autosomal_concordant_and_size_shift_exceeds_ci() {
    let htt = |a: Vec<TrioAllele>| loc("HTT", "chr4", 3_074_877, a);
    let m = doc(
        "M",
        sex_ok("XX"),
        vec![htt(vec![
            al(17, 16, Some(18), 51, "default"),
            al(20, 19, Some(21), 60, "default"),
        ])],
    );
    let f = doc(
        "F",
        sex_ok("XY"),
        vec![htt(vec![
            al(22, 21, Some(23), 66, "default"),
            al(42, 40, Some(44), 126, "default"),
        ])],
    );
    let p_ok = doc(
        "P",
        sex_ok("XY"),
        vec![htt(vec![
            al(18, 17, Some(19), 54, "default"),
            al(42, 41, Some(43), 126, "default"),
        ])],
    );
    let r_ok = run_one(&p_ok, &m, &f);
    assert_eq!(r_ok.verdict, TrioVerdict::Concordant);
    assert_eq!(r_ok.parent_of_origin, ParentOfOrigin::Biparental);
    assert_eq!(r_ok.delta_units, None);

    let p_shift = doc(
        "P",
        sex_ok("XY"),
        vec![htt(vec![
            al(18, 17, Some(19), 54, "default"),
            al(55, 53, Some(57), 165, "default"),
        ])],
    );
    let r_sh = run_one(&p_shift, &m, &f);
    assert_eq!(r_sh.verdict, TrioVerdict::SizeShiftExceedsCi);
    assert_eq!(r_sh.parent_of_origin, ParentOfOrigin::Paternal);
    assert_eq!(r_sh.delta_units, Some(9));
    assert!(r_sh.flags.iter().any(|fl| fl == "DROPOUT_CAVEAT"));
}

#[test]
fn lower_bound_size_and_bp_lift_finite_ci_hi_to_inf() {
    let c9 = |a: Vec<TrioAllele>| loc("C9", "chr9", 27_573_529, a);
    let mut m_loc = c9(vec![
        al(20, 19, Some(21), 120, "default"),
        al(80, 70, Some(90), 480, "default"),
    ]);
    m_loc.str_flags.push("LOWER_BOUND_SIZE".to_owned());
    let f_doc = doc(
        "F",
        sex_ok("XY"),
        vec![c9(vec![
            al(20, 19, Some(21), 120, "default"),
            al(25, 24, Some(26), 150, "default"),
        ])],
    );
    let p_exp = doc(
        "P",
        sex_ok("XY"),
        vec![c9(vec![
            al(20, 19, Some(21), 120, "default"),
            al(250, 240, Some(260), 1500, "default"),
        ])],
    );
    let mother = doc("M", sex_ok("XX"), vec![m_loc]);

    let r1 = run_one(&p_exp, &mother, &f_doc);
    assert_eq!(r1.verdict, TrioVerdict::UnresolvableBound);
    assert!(r1.mother.1.contains("70-inf"));
    assert!(r1.flags.iter().any(|fl| fl == "LOWER_BOUND_LIFTED"));

    let mut m_bp = c9(vec![
        al(20, 19, Some(21), 120, "default"),
        al(80, 70, Some(90), 480, "default"),
    ]);
    m_bp.lower_bound_bp = Some(300);
    assert_eq!(
        run_one(&p_exp, &doc("M", sex_ok("XX"), vec![m_bp]), &f_doc).verdict,
        TrioVerdict::UnresolvableBound
    );

    let p_norm = doc(
        "P",
        sex_ok("XY"),
        vec![c9(vec![
            al(20, 19, Some(21), 120, "default"),
            al(20, 19, Some(21), 120, "default"),
        ])],
    );
    assert_eq!(
        run_one(&p_norm, &mother, &f_doc).verdict,
        TrioVerdict::Concordant
    );
}

#[test]
fn biallelic_ridge_routes_to_unresolvable_bound() {
    let frda = |a: Vec<TrioAllele>| loc("FRDA", "chr9", 69_037_287, a);
    let mut m_loc = frda(vec![
        al(120, 100, Some(140), 360, "default"),
        al(180, 160, Some(200), 540, "default"),
    ]);
    m_loc.biallelic_ridge = true;
    let f_doc = doc(
        "F",
        sex_ok("XY"),
        vec![frda(vec![
            al(10, 9, Some(11), 30, "default"),
            al(10, 9, Some(11), 30, "default"),
        ])],
    );
    let p_doc = doc(
        "P",
        sex_ok("XY"),
        vec![frda(vec![
            al(10, 9, Some(11), 30, "default"),
            al(260, 250, Some(270), 780, "default"),
        ])],
    );
    let row = run_one(&p_doc, &doc("M", sex_ok("XX"), vec![m_loc]), &f_doc);
    assert_eq!(row.verdict, TrioVerdict::UnresolvableBound);
    assert!(row.flags.iter().any(|fl| fl == "BIALLELIC_RIDGE"));
}

#[test]
fn sex_fallback_rejected_on_sex_chroms_but_allowed_on_autosomes() {
    let x = |a: Vec<TrioAllele>| loc("FXS_FMR1", "chrX", 147_912_051, a);
    let au = |a: Vec<TrioAllele>| loc("HTT", "chr4", 3_074_877, a);
    let p = doc(
        "P",
        sex_ok("XX"),
        vec![
            x(vec![
                al(30, 29, Some(31), 90, "default"),
                al(32, 31, Some(33), 96, "default"),
            ]),
            au(vec![
                al(18, 17, Some(19), 54, "default"),
                al(20, 19, Some(21), 60, "default"),
            ]),
        ],
    );
    let m = doc(
        "M",
        sex_ok("XX"),
        vec![
            x(vec![
                al(30, 29, Some(31), 90, "default"),
                al(35, 34, Some(36), 105, "default"),
            ]),
            au(vec![
                al(18, 17, Some(19), 54, "default"),
                al(18, 17, Some(19), 54, "default"),
            ]),
        ],
    );
    let f = doc(
        "F",
        sex_fallback(),
        vec![
            x(vec![
                al(32, 31, Some(33), 96, "default"),
                al(32, 31, Some(33), 96, "default"),
            ]),
            au(vec![
                al(20, 19, Some(21), 60, "default"),
                al(20, 19, Some(21), 60, "default"),
            ]),
        ],
    );
    let rows = analyze_trio(&p, &m, &f, &BTreeMap::new());
    let by_id: BTreeMap<&str, &TrioRow> = rows.iter().map(|r| (r.locus_id.as_str(), r)).collect();
    assert_eq!(by_id["FXS_FMR1"].verdict, TrioVerdict::UnresolvableSex);
    assert!(
        by_id["FXS_FMR1"]
            .flags
            .iter()
            .any(|fl| fl == "SEX_FALLBACK")
    );
    assert_eq!(by_id["HTT"].verdict, TrioVerdict::Concordant);
}

#[test]
fn fxs_fmr1_xy_vs_xx_inheritance() {
    let fmr1 = |a: Vec<TrioAllele>| loc("FXS_FMR1", "chrX", 147_912_051, a);
    let m = doc(
        "M",
        sex_ok("XX"),
        vec![fmr1(vec![
            al(30, 29, Some(31), 90, "default"),
            al(80, 78, Some(82), 240, "default"),
        ])],
    );
    let f = doc(
        "F",
        sex_ok("XY"),
        vec![fmr1(vec![al(22, 21, Some(23), 66, "default")])],
    );
    let son = doc(
        "SON",
        sex_ok("XY"),
        vec![fmr1(vec![al(80, 78, Some(82), 240, "default")])],
    );
    let son_row = run_one(&son, &m, &f);
    assert_eq!(son_row.verdict, TrioVerdict::Concordant);
    assert_eq!(son_row.parent_of_origin, ParentOfOrigin::Maternal);
    assert_eq!(son_row.chrom_class, ChromClass::X);

    let dau = doc(
        "DAU",
        sex_ok("XX"),
        vec![fmr1(vec![
            al(22, 21, Some(23), 66, "default"),
            al(80, 78, Some(82), 240, "default"),
        ])],
    );
    let dau_row = run_one(&dau, &m, &f);
    assert_eq!(dau_row.verdict, TrioVerdict::Concordant);
    assert_eq!(dau_row.parent_of_origin, ParentOfOrigin::Biparental);
}

#[test]
fn chry_and_par_inheritance() {
    let y = |a: Vec<TrioAllele>| loc("DYS393", "chrY", 3_131_152, a);
    let m_y = doc("M", sex_ok("XX"), vec![y(vec![])]);
    let f_y = doc(
        "F",
        sex_ok("XY"),
        vec![y(vec![al(13, 13, Some(13), 52, "default")])],
    );
    let r_y = run_one(
        &doc(
            "SON",
            sex_ok("XY"),
            vec![y(vec![al(13, 13, Some(13), 52, "default")])],
        ),
        &m_y,
        &f_y,
    );
    assert_eq!(r_y.verdict, TrioVerdict::Concordant);
    assert_eq!(r_y.parent_of_origin, ParentOfOrigin::Paternal);
    assert_eq!(r_y.chrom_class, ChromClass::Y);
    assert_eq!(
        run_one(&doc("DAU", sex_ok("XX"), vec![y(vec![])]), &m_y, &f_y).verdict,
        TrioVerdict::NotApplicable
    );

    let par = |a: Vec<TrioAllele>| loc("PAR1_STR", "chrX", 500_000, a);
    let r_par = run_one(
        &doc(
            "SON",
            sex_ok("XY"),
            vec![par(vec![
                al(15, 15, Some(15), 45, "default"),
                al(21, 21, Some(21), 63, "default"),
            ])],
        ),
        &doc(
            "M",
            sex_ok("XX"),
            vec![par(vec![
                al(15, 15, Some(15), 45, "default"),
                al(18, 18, Some(18), 54, "default"),
            ])],
        ),
        &doc(
            "F",
            sex_ok("XY"),
            vec![par(vec![
                al(19, 19, Some(19), 57, "default"),
                al(21, 21, Some(21), 63, "default"),
            ])],
        ),
    );
    assert_eq!(r_par.chrom_class, ChromClass::Par);
    assert_eq!(r_par.verdict, TrioVerdict::Concordant);
    assert_eq!(r_par.parent_of_origin, ParentOfOrigin::Biparental);
}

#[test]
fn possible_null_or_dropout_for_aa_bb_bb_and_hemizygous_suspect() {
    let atxn = |a: Vec<TrioAllele>| loc("ATXN1", "chr6", 16_327_865, a);
    let m = doc(
        "M",
        sex_ok("XX"),
        vec![atxn(vec![
            al(20, 19, Some(21), 60, "default"),
            al(20, 19, Some(21), 60, "default"),
        ])],
    );
    let f = doc(
        "F",
        sex_ok("XY"),
        vec![atxn(vec![
            al(30, 29, Some(31), 90, "default"),
            al(30, 29, Some(31), 90, "default"),
        ])],
    );
    let p = doc(
        "P",
        sex_ok("XY"),
        vec![atxn(vec![
            al(30, 29, Some(31), 90, "default"),
            al(30, 29, Some(31), 90, "default"),
        ])],
    );
    assert_eq!(
        run_one(&p, &m, &f).verdict,
        TrioVerdict::PossibleNullOrDropout
    );

    let mut p_hemi = atxn(vec![
        al(30, 29, Some(31), 90, "default"),
        al(30, 29, Some(31), 90, "default"),
    ]);
    p_hemi.str_flags.push("HEMIZYGOUS_SUSPECT".to_owned());
    let m_het = doc(
        "M",
        sex_ok("XX"),
        vec![atxn(vec![
            al(20, 19, Some(21), 60, "default"),
            al(24, 23, Some(25), 72, "default"),
        ])],
    );
    let r_hemi = run_one(&doc("P", sex_ok("XY"), vec![p_hemi]), &m_het, &f);
    assert_eq!(r_hemi.verdict, TrioVerdict::PossibleNullOrDropout);
    assert!(r_hemi.flags.iter().any(|fl| fl == "HEMIZYGOUS_SUSPECT"));
}

#[test]
fn parental_mosaic_transmission_detected() {
    let dmpk = |a: Vec<TrioAllele>| loc("DMPK", "chr19", 45_770_205, a);
    let mut m_mos = dmpk(vec![
        al(12, 11, Some(13), 36, "default"),
        al(12, 11, Some(13), 36, "default"),
    ]);
    m_mos.mosaic_repcn = vec![85];
    let f_doc = doc(
        "F",
        sex_ok("XY"),
        vec![dmpk(vec![
            al(15, 14, Some(16), 45, "default"),
            al(20, 19, Some(21), 60, "default"),
        ])],
    );
    let p_doc = doc(
        "P",
        sex_ok("XY"),
        vec![dmpk(vec![
            al(15, 14, Some(16), 45, "default"),
            al(85, 83, Some(87), 255, "default"),
        ])],
    );
    let row = run_one(&p_doc, &doc("M", sex_ok("XX"), vec![m_mos]), &f_doc);
    assert_eq!(row.verdict, TrioVerdict::ParentalMosaicTransmission);
    assert_eq!(row.parent_of_origin, ParentOfOrigin::Maternal);
    assert!(row.flags.iter().any(|fl| fl == "MOSAIC_MATCH"));
}

#[test]
fn canvas_rfc1_class_transition_detected() {
    let rfc = |a: Vec<TrioAllele>| loc("CANVAS_RFC1", "chr4", 39_348_425, a);
    let m = doc(
        "M",
        sex_ok("XX"),
        vec![rfc(vec![
            al(11, 11, Some(11), 55, "default"),
            al(11, 11, Some(11), 55, "default"),
        ])],
    );
    let f = doc(
        "F",
        sex_ok("XY"),
        vec![rfc(vec![
            al(11, 11, Some(11), 55, "default"),
            al(11, 11, Some(11), 55, "default"),
        ])],
    );
    let p = doc(
        "P",
        sex_ok("XY"),
        vec![rfc(vec![
            al(11, 11, Some(11), 55, "default"),
            al(11, 11, Some(11), 55, "pathogenic"),
        ])],
    );
    let row = run_one(&p, &m, &f);
    assert_eq!(row.verdict, TrioVerdict::ClassTransition);
    assert!(row.flags.iter().any(|fl| fl == "CLASS_SWITCH"));
}

#[test]
fn muc1_vntrmut_transmission_states() {
    let dup_c = || TrioRepeatMut {
        status: "detected".to_owned(),
        calls: vec![TrioRepeatMutCall {
            canonical_name: "X:59dupC".to_owned(),
        }],
    };
    let absent = || TrioRepeatMut {
        status: "not_detected".to_owned(),
        calls: vec![],
    };
    let inc = || TrioRepeatMut {
        status: "inconclusive".to_owned(),
        calls: vec![],
    };
    let mk = |rm: TrioRepeatMut| {
        let mut l = loc(
            "MUC1_VNTR",
            "chr1",
            155_188_487,
            vec![
                al(40, 38, Some(42), 2400, "default"),
                al(45, 43, Some(47), 2700, "default"),
            ],
        );
        l.repeat_mut = Some(rm);
        l
    };
    let check = |p: TrioRepeatMut, m: TrioRepeatMut, f: TrioRepeatMut| {
        run_one(
            &doc("P", sex_ok("XY"), vec![mk(p)]),
            &doc("M", sex_ok("XX"), vec![mk(m)]),
            &doc("F", sex_ok("XY"), vec![mk(f)]),
        )
        .vntrmut_transmission
    };
    assert_eq!(
        check(dup_c(), dup_c(), absent()),
        VntrMutTransmission::MaternalTransmission
    );
    assert_eq!(
        check(dup_c(), absent(), absent()),
        VntrMutTransmission::ProbandOnlyVmut
    );
    assert_eq!(
        check(dup_c(), inc(), absent()),
        VntrMutTransmission::UnresolvableParentalVmut
    );
    assert_eq!(
        check(absent(), dup_c(), absent()),
        VntrMutTransmission::NotTransmitted
    );
}

#[test]
fn low_quality_discordant_call_routes_to_low_quality_and_tsv_writes_16_columns() {
    let htt = |a: Vec<TrioAllele>| loc("HTT", "chr4", 3_074_877, a);
    let mut p_loc = htt(vec![
        al(18, 17, Some(19), 54, "default"),
        al(55, 53, Some(57), 165, "default"),
    ]);
    p_loc.filter = Some("LowGQ".to_owned());
    let rows = analyze_trio(
        &doc("P", sex_ok("XY"), vec![p_loc]),
        &doc(
            "M",
            sex_ok("XX"),
            vec![htt(vec![
                al(18, 17, Some(19), 54, "default"),
                al(20, 19, Some(21), 60, "default"),
            ])],
        ),
        &doc(
            "F",
            sex_ok("XY"),
            vec![htt(vec![
                al(22, 21, Some(23), 66, "default"),
                al(25, 24, Some(26), 75, "default"),
            ])],
        ),
        &BTreeMap::new(),
    );
    assert_eq!(rows[0].verdict, TrioVerdict::LowQuality);

    let mut out = Vec::new();
    write_trio_tsv(&mut out, &rows).expect("write tsv");
    let text = String::from_utf8(out).expect("utf8");
    let lines: Vec<&str> = text.lines().collect();
    assert_eq!(lines.len(), 2);
    assert_eq!(lines[0].split('\t').count(), 16);
    assert_eq!(lines[1].split('\t').count(), 16);
}

/// A 45,X daughter's one X can be the father's; only a size neither parent has is a shift.
#[test]
fn x0_proband_is_compared_with_both_parents() {
    let one = |n: u32| al(n, n, Some(n), n * 3, "default");
    let l = |a| loc("AR", "chrX", 67_545_316, a);
    let m = doc("M", sex_ok("XX"), vec![l(vec![one(20), one(20)])]);
    let f = doc("F", sex_ok("XY"), vec![l(vec![one(25)])]);
    let verdict =
        |n, f: &TrioCallDoc| run_one(&doc("P", sex_ok("X0"), vec![l(vec![one(n)])]), &m, f).verdict;
    assert_eq!(verdict(25, &f), TrioVerdict::Concordant);
    assert_eq!(verdict(20, &f), TrioVerdict::Concordant);
    assert_eq!(verdict(40, &f), TrioVerdict::SizeShiftExceedsCi);
    let no_call = doc("F", sex_ok("XY"), vec![l(vec![])]);
    assert_eq!(verdict(25, &no_call), TrioVerdict::MissingCall);
}
