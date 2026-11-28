//! Integration tests for sibling `<VNTRMUT>` `VCFv4.2` rows, clinical `FILTER`s, and ridge `INFO` tags.

use tralala_core::automaton::FrameshiftCall;
use tralala_core::catalog::{Karyotype, SexReport};
use tralala_core::genotype::pass_gq::PassGqParams;
use tralala_core::genotype::{CalledAllele, EvidenceCounts, LocusCall, TechMode, UnitSpread};
use tralala_core::repeat_mut::{
    RepeatMutReport, RepeatMutStatus, VntrMutFilter, VntrMutTier, VntrMutationCall,
};
use tralala_core::vcf::{
    write_json_report_with_contigs, write_json_report_with_sinks, write_tsv_report, write_vcf,
    write_vcf_filtered,
};

type TestResult = Result<(), Box<dyn std::error::Error>>;

fn make_called_allele(repcn: u32, allele_bp: u32) -> CalledAllele {
    CalledAllele {
        repcn,
        ci_lo: repcn,
        ci_hi: repcn,
        allele_bp,
        motif_counts: vec![repcn],
        branch_id: "default".to_owned(),
        alt_seq: None,
        class_resolved: false,
        purity: Some(1.0),
        somatic_sd: None,
        cpg_meth: None,
        spread: None,
        km_sized: false,
    }
}

fn make_base_tr_call(id: &str, pos_1based: u64) -> LocusCall {
    LocusCall {
        locus_id: id.to_owned(),
        read_tech: TechMode::ShortRead,
        chrom: "chr1".to_owned(),
        pos_1based,
        end_1based: pos_1based + 1_200,
        ref_bases: b"GCCCACGGTGTC".to_vec(),
        has_pad_base: true,
        motifs_ref: vec![b"GCCCAC".to_vec()],
        struc: "(GCCCAC)n".to_owned(),
        ploidy: 2,
        alleles: vec![make_called_allele(20, 1_200), make_called_allele(38, 2_280)],
        gq: 99,
        biallelic_ridge: false,
        sum_repcn_ci: None,
        both_alleles_ge: None,
        capture_lower_bound: false,
        lower_bound_bp: None,
        frameshift: None,
        repeat_mut: RepeatMutReport::default(),
        read_counts: EvidenceCounts {
            enclosing: 24,
            ..EvidenceCounts::default()
        },
        pack_gene: None,
        str_band: Vec::new(),
        str_zyg: None,
        str_flags: Vec::new(),
        low_support: false,
        mosaic_repcn: Vec::new(),
        mosaic_frac: Vec::new(),
        mosaic_switch: false,
        read_evidence: None,
        pool_evidence: None,
        hemi_test: None,
    }
}

#[test]
fn pack_loci_carry_str_band_zyg_and_flags() -> TestResult {
    let mut call = make_base_tr_call("SCA1_ATXN1", 1_000);
    call.pack_gene = Some("ATXN1".to_owned());
    call.str_band = vec![Some("normal".to_owned()), Some("pathogenic".to_owned())];
    call.str_zyg = Some("affected".to_owned());
    call.str_flags = vec!["CLASS_UNRESOLVED".to_owned()];
    let catalog_line = make_base_tr_call("PLAIN", 9_000);
    let mut buf = Vec::new();
    write_vcf(
        &mut buf,
        "S",
        &[("chr1".to_owned(), 250_000_000)],
        &[call, catalog_line],
    )?;
    let vcf = String::from_utf8(buf)?;
    for meta in [
        "##INFO=<ID=STR_BAND,",
        "##INFO=<ID=STR_ZYG,",
        "##INFO=<ID=STR_FLAGS,",
    ] {
        assert!(vcf.contains(meta), "{meta}");
    }
    let rows = non_header_lines(&vcf);
    let want = ";STR_BAND=normal,pathogenic;STR_ZYG=affected;STR_FLAGS=CLASS_UNRESOLVED";
    assert!(rows[0].contains(want), "{}", rows[0]);
    assert!(!rows[1].contains("STR_"), "{}", rows[1]);
    Ok(())
}

#[test]
fn unmatched_multi_motif_catalog_lines_are_flagged_summed_motifs() -> TestResult {
    // #7 / design §4.4: a multi-motif catalog line without a pack sums its motifs; say so.
    let mut catalog_line = make_base_tr_call("SCA8_LINE", 1_000);
    catalog_line.motifs_ref = vec![b"CTA".to_vec(), b"CTG".to_vec()];
    let mut pack_locus = catalog_line.clone();
    pack_locus.locus_id = "SCA8_ATXN8OS".to_owned();
    pack_locus.pos_1based = 5_000;
    pack_locus.pack_gene = Some("ATXN8OS".to_owned());
    let mut buf = Vec::new();
    let contigs = [("chr1".to_owned(), 250_000_000)];
    write_vcf(&mut buf, "S", &contigs, &[catalog_line, pack_locus])?;
    let vcf = String::from_utf8(buf)?;
    assert!(vcf.contains("##INFO=<ID=SUMMED_MOTIFS,"));
    let rows = non_header_lines(&vcf);
    assert!(rows[0].contains(";SUMMED_MOTIFS"), "{}", rows[0]);
    assert!(!rows[1].contains("SUMMED_MOTIFS"), "{}", rows[1]);
    Ok(())
}

#[test]
fn low_support_second_allele_sets_filter() -> TestResult {
    let mut call = make_base_tr_call("HTT", 3_074_877);
    call.gq = 3;
    call.low_support = true;
    let mut vcf_buf = Vec::new();
    write_vcf(
        &mut vcf_buf,
        "S1",
        &[("chr1".to_owned(), 250_000_000)],
        &[call],
    )?;
    let vcf_s = String::from_utf8(vcf_buf)?;
    assert!(vcf_s.contains("##FILTER=<ID=LowSupport,"));
    assert_eq!(
        non_header_lines(&vcf_s)[0].split('\t').nth(6),
        Some("LowGQ;LowSupport")
    );
    Ok(())
}

fn non_header_lines(vcf: &str) -> Vec<&str> {
    vcf.lines().filter(|l| !l.starts_with('#')).collect()
}

fn make_detected_muc1_call() -> LocusCall {
    let mut muc1 = make_base_tr_call("ADTKD_MUC1", 155_188_487);
    let mut_call = VntrMutationCall {
        canonical_name: "X:59dupC".to_owned(),
        catalog_id: Some("dupC".to_owned()),
        tier: VntrMutTier::Catalog,
        unit_symbol: "X".to_owned(),
        pos_1based: 59,
        net_len: 1,
        copy_state: 1,
        haplotype: Some(2),
        unit_idx5: Some(10),
        unit_idx3: Some(28),
        mut_count: 14,
        wt_count: 13,
        fwd_count: 7,
        rev_count: 7,
        hap_depth: 13.5,
        eps_slip: 1e-4,
        ln_bayes_factor: 42.0,
        phred_qual: 182,
        is_pathogenic: true,
    };
    muc1.frameshift = Some(FrameshiftCall {
        variant_name: "dupC".to_owned(),
        copy_state: 1,
        mut_count: 14,
        wt_count: 13,
        d_hat_per_hap: 13.5,
        eps_plus: 1e-4,
        ln_bayes_factor: 42.0,
        phred_qual: 182,
        is_frameshift_pathogenic: true,
    });
    muc1.repeat_mut = RepeatMutReport {
        status: RepeatMutStatus::Detected,
        filters: Vec::new(),
        hap_depth: 13.5,
        wt_depth: 13,
        spanning_reads: 27,
        minor_hap_reads: Some(13),
        calls: vec![mut_call],
    };
    muc1
}

fn assert_detected_vntrmut_row(row: &str) {
    let cols: Vec<&str> = row.split('\t').collect();
    assert_eq!(
        cols[..7],
        [
            "chr1",
            "155188487",
            "ADTKD_MUC1:VNTRMUT",
            "G",
            "<VNTRMUT>",
            "182",
            "PASS"
        ]
    );
    assert!(!cols[7].split(';').any(|kv| kv.starts_with("TRID=")));
    for token in [
        "VMUT_TRID=ADTKD_MUC1",
        "VMUT_STATUS=detected",
        "VMUT=X:59dupC",
        "VMUT_ID=dupC",
        "VMUT_TIER=catalog",
        "VMUT_HAP=2",
        "VMUT_IDX5=10",
        "VMUT_IDX3=28",
    ] {
        assert!(cols[7].contains(token), "missing {token} in {}", cols[7]);
    }
    assert_eq!(cols[8..], ["GT:GQ:DP:AD", "0|1:99:27:13,14"]);
}

#[test]
fn vcf_emits_sibling_vntrmut_without_trid_collision_and_skips_not_evaluated() -> TestResult {
    let muc1 = make_detected_muc1_call();
    let htt = make_base_tr_call("HTT", 3_074_877);
    let contigs = vec![("chr1".to_owned(), 250_000_000)];
    let mut vcf_buf = Vec::new();
    let mut tsv_buf = Vec::new();
    write_vcf(&mut vcf_buf, "PATIENT1", &contigs, &[muc1, htt.clone()])?;
    let vcf_s = String::from_utf8(vcf_buf)?;

    for meta in [
        "##ALT=<ID=VNTRMUT,",
        "##FILTER=<ID=NovelReview,",
        "##INFO=<ID=VMUT_TRID,",
    ] {
        assert!(vcf_s.contains(meta));
    }
    let rows = non_header_lines(&vcf_s);
    assert_eq!(rows.len(), 3);
    assert!(rows[0].starts_with("chr1\t3074877\tHTT\t"));
    assert!(rows[1].contains("\tPASS\tTRID=ADTKD_MUC1;") && rows[1].contains(";FS_VAR=dupC\t"));
    assert_detected_vntrmut_row(rows[2]);

    write_tsv_report(&mut tsv_buf, "PATIENT1", &contigs, &[htt])?;
    let tsv_s = String::from_utf8(tsv_buf)?;
    assert!(
        tsv_s
            .lines()
            .next()
            .unwrap_or("")
            .ends_with("\tvmut_status\tvmut\tstr_band\tstr_zyg\tstr_flags")
    );
    Ok(())
}

#[test]
fn json_and_tsv_carry_clinical_band_zygosity_flags_and_spread() -> TestResult {
    let mut call = make_base_tr_call("SCA1_ATXN1", 1_000);
    call.pack_gene = Some("ATXN1".to_owned());
    call.str_band = vec![Some("normal".to_owned()), None];
    call.str_zyg = Some("inconclusive".to_owned());
    call.str_flags = vec!["CLASS_UNRESOLVED".to_owned()];
    call.low_support = true;
    call.alleles[1].spread = Some(UnitSpread {
        min: 36,
        q1: 37,
        q3: 39,
        max: 41,
        support: 9,
    });
    let calls = [call, make_base_tr_call("PLAIN", 9_000)];
    let contigs = [("chr1".to_owned(), 250_000_000)];

    let mut json_buf = Vec::new();
    write_json_report_with_contigs(&mut json_buf, "S", &contigs, &calls)?;
    let json: serde_json::Value = serde_json::from_slice(&json_buf)?;
    let pack = &json["loci"][0];
    assert_eq!(pack["pack_gene"], "ATXN1");
    assert_eq!(pack["str_band"], serde_json::json!(["normal", null]));
    assert_eq!(pack["str_zyg"], "inconclusive");
    assert_eq!(pack["str_flags"], serde_json::json!(["CLASS_UNRESOLVED"]));
    assert_eq!(pack["low_support"], true);
    assert_eq!(pack["alleles"][0]["spread"], serde_json::Value::Null);
    assert_eq!(pack["alleles"][1]["spread"]["support"], 9);
    let plain = &json["loci"][1];
    assert_eq!(plain["str_band"], serde_json::json!([]));
    assert_eq!(plain["str_zyg"], serde_json::Value::Null);

    let mut tsv_buf = Vec::new();
    write_tsv_report(&mut tsv_buf, "S", &contigs, &calls)?;
    let tsv = String::from_utf8(tsv_buf)?;
    let rows: Vec<&str> = tsv.lines().collect();
    assert!(
        rows[1].ends_with("\tnormal,.\tinconclusive\tCLASS_UNRESOLVED"),
        "{}",
        rows[1]
    );
    assert!(rows[2].ends_with("\t.\t.\t."), "{}", rows[2]);
    Ok(())
}

#[test]
fn vntrmut_gt_has_one_slot_per_ploidy() -> TestResult {
    let contigs = [("chr1".to_owned(), 250_000_000)];
    let gt_of = |call: &LocusCall| -> Result<String, Box<dyn std::error::Error>> {
        let mut buf = Vec::new();
        write_vcf(&mut buf, "S", &contigs, std::slice::from_ref(call))?;
        let vcf = String::from_utf8(buf)?;
        let row = non_header_lines(&vcf)
            .into_iter()
            .find(|r| r.contains(":VNTRMUT\t"))
            .ok_or("no VNTRMUT row")?
            .to_owned();
        let sample = row.rsplit('\t').next().unwrap_or("");
        Ok(sample.split(':').next().unwrap_or("").to_owned())
    };
    let mut call = make_detected_muc1_call();
    call.repeat_mut.calls[0].haplotype = None;
    for (ploidy, copy_state, want) in [
        (1, 1, "1"),
        (2, 1, "0/1"),
        (2, 2, "1/1"),
        (3, 1, "0/0/1"),
        (3, 2, "0/1/1"),
        (3, 3, "1/1/1"),
    ] {
        call.ploidy = ploidy;
        call.alleles = vec![make_called_allele(20, 1_200); ploidy];
        call.repeat_mut.calls[0].copy_state = copy_state;
        assert_eq!(gt_of(&call)?, want, "ploidy {ploidy} copy {copy_state}");
    }
    call.repeat_mut.calls[0].haplotype = Some(2);
    call.ploidy = 2;
    call.alleles.truncate(2);
    call.repeat_mut.calls[0].copy_state = 1;
    assert_eq!(gt_of(&call)?, "0|1");

    call.ploidy = 3;
    call.alleles = vec![make_called_allele(20, 1_200); 3];
    call.repeat_mut.status = RepeatMutStatus::NotDetected;
    assert_eq!(gt_of(&call)?, "0/0/0");
    call.repeat_mut.status = RepeatMutStatus::Inconclusive;
    assert_eq!(gt_of(&call)?, "././.");
    Ok(())
}

fn make_novel_call() -> LocusCall {
    let mut novel = make_base_tr_call("MUC1_NOVEL", 10_000);
    novel.repeat_mut = RepeatMutReport {
        status: RepeatMutStatus::Detected,
        filters: vec![VntrMutFilter::NovelReview],
        hap_depth: 15.0,
        wt_depth: 18,
        spanning_reads: 0,
        minor_hap_reads: None,
        calls: vec![VntrMutationCall {
            canonical_name: "X:25_26insT".to_owned(),
            catalog_id: None,
            tier: VntrMutTier::Novel,
            unit_symbol: "X".to_owned(),
            pos_1based: 25,
            net_len: 1,
            copy_state: 1,
            haplotype: None,
            unit_idx5: None,
            unit_idx3: None,
            mut_count: 12,
            wt_count: 18,
            fwd_count: 6,
            rev_count: 6,
            hap_depth: 15.0,
            eps_slip: 1e-4,
            ln_bayes_factor: 24.0,
            phred_qual: 104,
            is_pathogenic: true,
        }],
    };
    novel
}

fn make_novel_and_qc_fixture_calls() -> Vec<LocusCall> {
    let mut neg = make_base_tr_call("MUC1_NEG", 20_000);
    neg.repeat_mut = RepeatMutReport {
        status: RepeatMutStatus::NotDetected,
        filters: Vec::new(),
        hap_depth: 20.0,
        wt_depth: 40,
        spanning_reads: 40,
        minor_hap_reads: Some(19),
        calls: Vec::new(),
    };
    let mut inc = make_base_tr_call("MUC1_INC", 30_000);
    inc.repeat_mut = RepeatMutReport {
        status: RepeatMutStatus::Inconclusive,
        filters: vec![VntrMutFilter::LowDepth, VntrMutFilter::AlleleDropout],
        hap_depth: 3.0,
        wt_depth: 6,
        spanning_reads: 6,
        minor_hap_reads: Some(1),
        calls: Vec::new(),
    };
    let mut ridge = make_base_tr_call("RFC1_RIDGE", 40_000);
    ridge.biallelic_ridge = true;
    ridge.sum_repcn_ci = Some((1573, 1410, 1740));
    ridge.both_alleles_ge = Some(400);
    ridge.capture_lower_bound = true;
    ridge.gq = 5;
    let mut empty = make_base_tr_call("EMPTY_LOC", 50_000);
    empty.gq = 0;
    empty.read_counts = EvidenceCounts::default();
    empty.alleles.clear();
    vec![make_novel_call(), neg, inc, ridge, empty]
}

#[test]
fn vcf_encodes_novel_review_not_detected_inconclusive_and_ridge_tags() -> TestResult {
    let contigs = vec![("chr1".to_owned(), 100_000)];
    let calls = make_novel_and_qc_fixture_calls();
    let mut vcf_buf = Vec::new();
    let mut json_buf = Vec::new();
    write_vcf(&mut vcf_buf, "S2", &contigs, &calls)?;
    write_json_report_with_contigs(&mut json_buf, "S2", &contigs, &calls)?;
    let vcf_s = String::from_utf8(vcf_buf)?;
    let rows = non_header_lines(&vcf_s);
    assert_eq!(rows.len(), 8);

    assert!(rows[1].contains("\tMUC1_NOVEL:VNTRMUT\tG\t<VNTRMUT>\t104\tNovelReview\t"));
    assert!(
        rows[1].contains("VMUT_TIER=novel") && rows[1].ends_with("\tGT:GQ:DP:AD\t0/1:99:30:18,12")
    );
    assert!(
        rows[3].contains("\tMUC1_NEG:VNTRMUT\tG\t.\t.\tPASS\t")
            && rows[3].ends_with("\t0/0:60:40:40")
    );
    assert!(rows[5].contains("\tLowDepth;AlleleDropout\t") && rows[5].ends_with("\t./.:0:6:6"));
    assert!(rows[6].contains("\tSumRidge;LowGQ\t"));
    assert!(rows[6].contains(";BIALLELIC_RIDGE;SUMCN=1573;SUMCI=1410-1740;BOTH_GE=400;CAPTURE_LB"));
    assert!(rows[7].contains("\tNoReads\t"));

    let json_v: serde_json::Value = serde_json::from_slice(&json_buf)?;
    assert_eq!(json_v["loci"][0]["repeat_mut"]["status"], "detected");
    assert_eq!(json_v["loci"][3]["both_alleles_ge"], 400);
    assert_eq!(json_v["loci"][3]["capture_lower_bound"], true);
    Ok(())
}

#[test]
fn wide_allele_ci_sets_wide_ci_filter() -> TestResult {
    // L6: calls with an allele 95% CI >= 6 units are ~80 % wrong on ONT (iter-003).
    let mut call = make_base_tr_call("HTT", 3_074_877);
    call.gq = 50;
    call.alleles[0].ci_hi = call.alleles[0].ci_lo + 6;
    let mut buf = Vec::new();
    write_vcf(&mut buf, "S1", &[("chr1".to_owned(), 250_000_000)], &[call])?;
    let vcf = String::from_utf8(buf)?;
    assert!(vcf.contains("##FILTER=<ID=WideCI,"));
    assert_eq!(non_header_lines(&vcf)[0].split('\t').nth(6), Some("WideCI"));
    Ok(())
}

#[test]
fn lower_bound_allele_keeps_its_hpd_repci_and_sets_lower_bound_filter() -> TestResult {
    // WS-3T: C9orf72 13/50 under GC dropout was 13/33 PASS with REPCI 31-34. ws-39 (user
    // decision 2026-11-21): REPCI stays the HPD that set the band; FILTER=LowerBound marks it.
    let mut call = make_base_tr_call("C9", 27_573_528);
    call.alleles = vec![make_called_allele(13, 78), make_called_allele(33, 198)];
    call.alleles[1].ci_lo = 31;
    call.alleles[1].ci_hi = 34;
    call.lower_bound_bp = Some(197);
    call.gq = 5;
    let (mut buf, mut json) = (Vec::new(), Vec::new());
    let contigs = [("chr1".to_owned(), 250_000_000)];
    write_vcf(&mut buf, "S1", &contigs, std::slice::from_ref(&call))?;
    write_json_report_with_contigs(&mut json, "S1", &contigs, &[call])?;
    let vcf = String::from_utf8(buf)?;
    assert!(vcf.contains("##FILTER=<ID=LowerBound,"));
    let row = non_header_lines(&vcf)[0].to_owned();
    assert_eq!(row.split('\t').nth(6), Some("LowGQ;LowerBound"));
    assert!(
        row.ends_with(":13/33:13-13/31-34:5:1.000,1.000:.:.:.:.:.:."),
        "{row}"
    );
    let json_v: serde_json::Value = serde_json::from_slice(&json)?;
    assert_eq!(json_v["loci"][0]["lower_bound_bp"], 197);
    assert_eq!(json_v["loci"][0]["alleles"][1]["ci_hi"], 34);
    assert_eq!(json_v["loci"][0]["alleles"][0]["ci_hi"], 13);
    Ok(())
}

#[test]
fn open_hpd_upper_end_prints_a_dot() -> TestResult {
    // An unsized allele's deciding interval has no upper end (`CalledAllele::OPEN_CI_HI`): `lo-.`.
    let mut call = make_base_tr_call("DM2", 1_000);
    call.alleles = vec![make_called_allele(18, 72), make_called_allele(54, 216)];
    (call.alleles[1].ci_lo, call.alleles[1].ci_hi) = (37, CalledAllele::OPEN_CI_HI);
    call.lower_bound_bp = Some(150);
    let (mut buf, mut json) = (Vec::new(), Vec::new());
    let contigs = [("chr1".to_owned(), 250_000_000)];
    write_vcf(&mut buf, "S1", &contigs, std::slice::from_ref(&call))?;
    write_json_report_with_contigs(&mut json, "S1", &contigs, &[call])?;
    let vcf = String::from_utf8(buf)?;
    assert!(vcf.contains("an upper end '.' is open and its lower end is taken from the reads"));
    assert!(non_header_lines(&vcf)[0].contains(":18/54:18-18/37-.:"));
    let json_v: serde_json::Value = serde_json::from_slice(&json)?;
    assert!(json_v["loci"][0]["alleles"][1]["ci_hi"].is_null());
    Ok(())
}

#[test]
fn calibrated_gq_at_the_short_floor_is_not_low_gq() -> TestResult {
    // GQ is phred-calibrated (iter-004: ONT GQ 10-20 is 5.4 % wrong), so LowGQ starts below 10.
    let mut call = make_base_tr_call("HTT", 3_074_877);
    call.gq = 15;
    let mut buf = Vec::new();
    write_vcf(&mut buf, "S1", &[("chr1".to_owned(), 250_000_000)], &[call])?;
    let vcf = String::from_utf8(buf)?;
    assert!(vcf.contains("##FILTER=<ID=LowGQ,Description=\"GQ below the read type's floor (##tralala_low_gq_below; not on band-certain long-read calls, pass_gq.long_band_pass)\">"));
    assert_eq!(non_header_lines(&vcf)[0].split('\t').nth(6), Some("PASS"));
    Ok(())
}

#[test]
fn json_report_carries_the_sex_object_only_when_given() -> TestResult {
    let mut plain = Vec::new();
    write_json_report_with_contigs(&mut plain, "S", &[], &[])?;
    let plain = String::from_utf8(plain)?;
    assert!(!plain.contains("\"sex\"") && !plain.contains("\"provenance\""));

    let sex = SexReport {
        value: Karyotype::Xy.label(),
        source: "auto",
        method: Some("index_counts"),
        x_auto_ratio: Some(0.5),
        y_auto_ratio: Some(0.25),
    };
    let mut buf = Vec::new();
    let prov = serde_json::json!({"run_start": "2026-11-20T16:05:12Z"});
    write_json_report_with_sinks(&mut buf, ("S", None, Some(&sex), Some(&prov)), &[], &[])?;
    let v: serde_json::Value = serde_json::from_slice(&buf)?;
    assert_eq!(v["provenance"], prov);
    let want = serde_json::json!({
        "value": "XY", "source": "auto", "method": "index_counts",
        "x_auto_ratio": 0.5, "y_auto_ratio": 0.25
    });
    assert_eq!(v["sex"], want);
    Ok(())
}

/// An empty `motif_counts` is a split the reads could not resolve: `MC` writes `.` for it.
#[test]
fn unknown_motif_counts_write_a_missing_mc_component() -> TestResult {
    let mut call = make_base_tr_call("SCA37_DAB1", 1_000);
    call.motifs_ref = vec![b"AAAAT".to_vec(), b"GAAAT".to_vec()];
    call.alleles[0].motif_counts = vec![18, 0];
    call.alleles[1].motif_counts = Vec::new();
    let mut buf = Vec::new();
    write_vcf(
        &mut buf,
        "S",
        &[("chr1".to_owned(), 250_000_000)],
        &[call.clone()],
    )?;
    let both_unknown = {
        call.alleles[0].motif_counts = Vec::new();
        let mut b = Vec::new();
        write_vcf(&mut b, "S", &[("chr1".to_owned(), 250_000_000)], &[call])?;
        String::from_utf8(b)?
    };
    let mc = |vcf: &str| -> Option<String> {
        let row = vcf.lines().find(|l| !l.starts_with('#'))?;
        let cols: Vec<&str> = row.split('\t').collect();
        let i = cols.get(8)?.split(':').position(|k| k == "MC")?;
        cols.get(9)?.split(':').nth(i).map(str::to_owned)
    };
    assert_eq!(mc(&String::from_utf8(buf)?).as_deref(), Some("18_0,."));
    assert_eq!(mc(&both_unknown).as_deref(), Some(".,."));
    Ok(())
}

/// WS-4D: the `LowGQ` floor follows each call's `read_tech` (`pass_gq.low_gq_below_short` 15,
/// `low_gq_below_long` 10; `Auto` counts as short).
#[test]
fn low_gq_floor_follows_call_read_tech() -> TestResult {
    let pg = PassGqParams::DEFAULT;
    let floors = [
        TechMode::ShortRead,
        TechMode::Auto,
        TechMode::HiFi,
        TechMode::Ont,
        TechMode::Clr,
    ]
    .map(|t| pg.for_tech(t));
    assert_eq!(floors, [15, 15, 10, 10, 10]);
    let contigs = [("chr1".to_owned(), 250_000_000)];
    let filter = |tech: TechMode| -> Result<String, Box<dyn std::error::Error>> {
        let mut call = make_base_tr_call("HTT", 3_074_877);
        (call.gq, call.read_tech) = (12, tech);
        let mut buf = Vec::new();
        write_vcf_filtered(&mut buf, ("S1", &[]), &contigs, &[call], pg)?;
        let s = String::from_utf8(buf)?;
        Ok(non_header_lines(&s)[0]
            .split('\t')
            .nth(6)
            .unwrap_or("")
            .to_owned())
    };
    assert_eq!(filter(TechMode::ShortRead)?, "LowGQ");
    assert_eq!(filter(TechMode::HiFi)?, "PASS");
    Ok(())
}

/// ws-12c: `pass_gq.long_band_pass` lets a long-read call whose clinical bands are certain
/// (an allele past `normal`, every allele's CI inside one band, no low-support allele) skip
/// `LowGQ` and `WideCI`: its exact length is uncertain, its band is not (sim ONT C9 7/400 at
/// REPCI 397-404 was `GQ` 1). On by default; an `uncertain` band or `LowSupport` still fails.
#[test]
fn long_band_pass_skips_lowgq_and_wideci_when_bands_are_certain() -> TestResult {
    assert!(
        PassGqParams::default().long_band_pass,
        "on by default (user decision, ws-12c)"
    );
    let contigs = [("chr1".to_owned(), 250_000_000)];
    let filter = |band_pass: bool,
                  bands: [&str; 2],
                  low: bool|
     -> Result<String, Box<dyn std::error::Error>> {
        let mut call = make_base_tr_call("C9", 3_074_877);
        (call.gq, call.read_tech, call.low_support) = (1, TechMode::Ont, low);
        if let Some(a) = call.alleles.last_mut() {
            (a.ci_lo, a.ci_hi) = (a.repcn, a.repcn + 600);
        }
        call.str_band = bands.iter().map(|b| Some((*b).to_owned())).collect();
        let pg = PassGqParams {
            long_band_pass: band_pass,
            ..PassGqParams::DEFAULT
        };
        let mut buf = Vec::new();
        write_vcf_filtered(&mut buf, ("S1", &[]), &contigs, &[call], pg)?;
        let s = String::from_utf8(buf)?;
        Ok(non_header_lines(&s)[0]
            .split('\t')
            .nth(6)
            .unwrap_or("")
            .to_owned())
    };
    assert_eq!(
        filter(false, ["normal", "pathogenic"], false)?,
        "LowGQ;WideCI"
    );
    assert_eq!(filter(true, ["normal", "pathogenic"], false)?, "PASS");
    assert_eq!(
        filter(true, ["normal", "uncertain"], false)?,
        "LowGQ;WideCI"
    );
    assert_eq!(filter(true, ["normal", "normal"], false)?, "LowGQ;WideCI");
    assert_eq!(
        filter(true, ["normal", "pathogenic"], true)?,
        "LowGQ;LowSupport;WideCI"
    );
    Ok(())
}

/// ws-12c/13: a somatic allele or an `inconclusive` status (an unresolved class's worst band)
/// never band-passes.
#[test]
fn band_pass_skips_somatic_and_inconclusive_calls() {
    let mut call = make_base_tr_call("C9", 3_074_877);
    (call.gq, call.read_tech) = (1, TechMode::Ont);
    call.str_band = vec![Some("normal".to_owned()), Some("pathogenic".to_owned())];
    if let Some(a) = call.alleles.last_mut() {
        a.somatic_sd = Some(40.0);
    }
    let pg = PassGqParams {
        long_band_pass: true,
        ..PassGqParams::DEFAULT
    };
    assert!(
        !pg.band_confident(&call),
        "a somatic allele never band-passes"
    );
    if let Some(a) = call.alleles.last_mut() {
        a.somatic_sd = None;
    }
    call.str_zyg = Some("inconclusive".to_owned());
    assert!(
        !pg.band_confident(&call),
        "an inconclusive call never band-passes"
    );
}
