//! The `JSON` report's `schema` and per-locus `filter`: the `FILTER` of the locus's `VCF` record.

use tralala_core::genotype::pass_gq::PassGqParams;
use tralala_core::genotype::{
    CalledAllele, EvidenceCounts, LocusCall, TechMode, reference_mismatch,
};
use tralala_core::repeat_mut::{RepeatMutReport, RepeatMutStatus};
use tralala_core::vcf::{CALL_JSON_SCHEMA, write_json_report_filtered, write_vcf_filtered};

type TestResult = Result<(), Box<dyn std::error::Error>>;

fn allele(repcn: u32) -> CalledAllele {
    CalledAllele {
        repcn,
        ci_lo: repcn,
        ci_hi: repcn,
        allele_bp: repcn * 3,
        motif_counts: vec![repcn],
        branch_id: "default".to_owned(),
        alt_seq: None,
        class_resolved: true,
        purity: Some(1.0),
        somatic_sd: None,
        cpg_meth: None,
        spread: None,
        km_sized: false,
    }
}

/// A clean heterozygous `(CAG)n` call whose record is `PASS`.
fn call(id: &str, pos_1based: u64) -> LocusCall {
    LocusCall {
        locus_id: id.to_owned(),
        read_tech: TechMode::ShortRead,
        chrom: "chr1".to_owned(),
        pos_1based,
        end_1based: pos_1based + 60,
        ref_bases: b"TCAGCAG".to_vec(),
        has_pad_base: true,
        motifs_ref: vec![b"CAG".to_vec()],
        struc: "(CAG)n".to_owned(),
        ploidy: 2,
        alleles: vec![allele(20), allele(22)],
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

/// One call per way a record gets its `FILTER`.
fn calls() -> Vec<LocusCall> {
    let with = |id: &str, pos, edit: fn(&mut LocusCall)| {
        let mut c = call(id, pos);
        edit(&mut c);
        c
    };
    vec![
        call("CLEAN", 1_000),
        with("LOW_GQ", 2_000, |c| c.gq = 3),
        with("TWO_REASONS", 3_000, |c| {
            c.low_support = true;
            c.biallelic_ridge = true;
        }),
        with("POOLED", 4_000, |c| {
            c.str_flags = vec!["POOL_ONLY".to_owned()];
        }),
        with("NO_READS", 5_000, |c| {
            c.alleles.clear();
            c.read_counts = EvidenceCounts::default();
        }),
        with("THIN", 6_000, |c| {
            c.alleles.clear();
            c.str_flags = vec!["THIN_EVIDENCE".to_owned()];
        }),
        with("PLOIDY_0", 7_000, |c| {
            c.alleles.clear();
            c.ploidy = 0;
        }),
    ]
}

/// `(id, FILTER)` of every repeat record of a `VCF`.
fn vcf_filters(vcf: &str) -> Vec<(String, String)> {
    vcf.lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (f[2].to_owned(), f[6].to_owned())
        })
        .collect()
}

#[test]
fn json_filter_is_the_vcf_filter_of_every_locus() -> TestResult {
    let contigs = [("chr1".to_owned(), 248_956_422)];
    // The clean call fails a stricter cut: the JSON must follow the parameters of the run.
    let strict = PassGqParams {
        low_gq_below_short: 200,
        ..PassGqParams::DEFAULT
    };
    for (pass_gq, clean) in [(PassGqParams::DEFAULT, "PASS"), (strict, "LowGQ")] {
        let (mut vcf, mut json) = (Vec::new(), Vec::new());
        write_vcf_filtered(&mut vcf, ("S", &[]), &contigs, &calls(), pass_gq)?;
        let head = ("S", None, None, None::<&()>);
        write_json_report_filtered(&mut json, head, &contigs, &calls(), pass_gq)?;
        let doc: serde_json::Value = serde_json::from_slice(&json)?;
        assert_eq!(doc["schema"], CALL_JSON_SCHEMA);
        let in_json: Vec<(String, String)> = (doc["loci"].as_array().ok_or("no loci")?.iter())
            .map(|l| {
                let text = |k: &str| l[k].as_str().unwrap_or("(absent)").to_owned();
                (text("locus_id"), text("filter"))
            })
            .collect();
        assert_eq!(in_json, vcf_filters(&String::from_utf8(vcf)?));
        assert_eq!(in_json[0], ("CLEAN".to_owned(), clean.to_owned()));
        assert!(in_json[1..6].iter().all(|f| f.1 != "PASS"), "{in_json:?}");
        assert!(in_json[2].1.contains(';'), "{in_json:?}");
    }
    Ok(())
}

/// At a locus the reference does not hold, no record of the call says more than that, with or
/// without alleles.
#[test]
fn a_call_at_a_locus_the_reference_does_not_hold_has_no_status() -> TestResult {
    let mut odd = call("ODD", 1_000);
    odd.str_zyg = Some("affected".to_owned());
    odd.repeat_mut.status = RepeatMutStatus::NotDetected;
    let mut absent = call("ABSENT", 2_000);
    absent.ploidy = 0;
    absent.alleles.clear();
    let mut calls = [odd, absent];
    calls.iter_mut().for_each(reference_mismatch::mark);
    let once = calls.clone();
    calls.iter_mut().for_each(reference_mismatch::mark);
    assert_eq!(calls, once);

    let mut vcf = Vec::new();
    write_vcf_filtered(&mut vcf, ("S", &[]), &[], &calls, PassGqParams::default())?;
    let vcf = String::from_utf8(vcf)?;
    let rows: Vec<&str> = vcf.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(rows.len(), 3, "{rows:?}");
    for row in &rows {
        assert_eq!(row.split('\t').nth(6), Some("ReferenceMismatch"), "{row}");
    }
    assert!(rows[0].contains("STR_ZYG=inconclusive"), "{}", rows[0]);
    assert!(rows[1].contains("VMUT_STATUS=inconclusive"), "{}", rows[1]);
    let declared = vcf.matches("##FILTER=<ID=ReferenceMismatch,").count();
    assert_eq!(declared, 1);
    Ok(())
}
