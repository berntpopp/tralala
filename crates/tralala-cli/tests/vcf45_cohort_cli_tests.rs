//! Cohort interoperability tests for `VCFv4.5` (`bcftools merge -m id` in both sample orders).

use std::collections::BTreeMap;
use std::path::PathBuf;

use tralala_core::genotype::pass_gq::PassGqParams;
use tralala_core::genotype::{CalledAllele, EvidenceCounts, LocusCall, TechMode};
use tralala_core::repeat_mut::{
    RepeatMutReport, RepeatMutStatus, VntrMutFilter, VntrMutTier, VntrMutationCall,
};
use tralala_core::vcf::write_vcf_v45_filtered;
use tralala_io::test_support::{bcftools, bcftools_ready, bcftools_stdout};

type TestResult = Result<(), Box<dyn std::error::Error>>;

fn temp_dir(tag: &str) -> Result<PathBuf, std::io::Error> {
    let dir = std::env::temp_dir().join(format!("tralala_vcf45_{tag}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir)?;
    Ok(dir)
}

fn cohort_allele(
    repcn: u32,
    bp: u32,
    mc: Vec<u32>,
    branch: &str,
    seq: Option<Vec<u8>>,
) -> CalledAllele {
    CalledAllele {
        repcn,
        ci_lo: repcn.saturating_sub(1),
        ci_hi: repcn + 1,
        allele_bp: bp,
        motif_counts: mc,
        branch_id: branch.to_owned(),
        alt_seq: seq,
        class_resolved: true,
        purity: Some(0.99),
        somatic_sd: None,
        cpg_meth: None,
        spread: None,
        km_sized: false,
    }
}

fn cohort_locus(
    id: &str,
    pos: u64,
    motifs: &[&[u8]],
    ref_b: Vec<u8>,
    alleles: Vec<CalledAllele>,
) -> LocusCall {
    let end = pos + ref_b.len().saturating_sub(1) as u64;
    LocusCall {
        locus_id: id.to_owned(),
        read_tech: TechMode::ShortRead,
        chrom: "chr4".to_owned(),
        pos_1based: pos,
        end_1based: end,
        ref_bases: ref_b,
        has_pad_base: true,
        motifs_ref: motifs.iter().map(|m| m.to_vec()).collect(),
        struc: "<TR>".to_owned(),
        ploidy: alleles.len(),
        alleles,
        gq: 60,
        biallelic_ridge: false,
        sum_repcn_ci: None,
        both_alleles_ge: None,
        capture_lower_bound: false,
        lower_bound_bp: None,
        frameshift: None,
        repeat_mut: RepeatMutReport::default(),
        read_counts: EvidenceCounts {
            enclosing: 30,
            ..EvidenceCounts::default()
        },
        pack_gene: Some("PK".to_owned()),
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

fn build_rfc1_call(idx: usize) -> LocusCall {
    let rfc_ref = [vec![b'G'], b"AAAAG".repeat(11)].concat();
    let (rfc_als, gq, ridge, zyg, flags) = match idx {
        0 => (
            vec![cohort_allele(11, 55, vec![11, 0], "default", None); 2],
            60,
            false,
            "unaffected",
            vec![],
        ),
        1 => (
            vec![
                cohort_allele(15, 75, vec![15, 0], "default", None),
                cohort_allele(500, 2500, vec![0, 500], "novel:AAGGG", None),
            ],
            8,
            true,
            "carrier",
            vec!["LOWER_BOUND_SIZE".to_owned()],
        ),
        _ => (
            vec![cohort_allele(500, 2500, vec![0, 500], "novel:AAGGG", None); 2],
            60,
            false,
            "affected",
            vec![],
        ),
    };
    let mut rfc = cohort_locus("CANVAS_RFC1", 1000, &[b"AAAAG", b"AAGGG"], rfc_ref, rfc_als);
    rfc.gq = gq;
    rfc.biallelic_ridge = ridge;
    rfc.str_zyg = Some(zyg.to_owned());
    rfc.str_flags = flags;
    rfc
}

fn build_muc1_call(idx: usize) -> LocusCall {
    let m60 = b"GCCCGCTCCACCTCCAGCCACGGCCCCGGACACCCGGCCCGGCTCCACCTCCAGCCACGG";
    let mut muc = cohort_locus(
        "ADTKD_MUC1",
        9000,
        &[m60],
        [vec![b'C'], m60.repeat(20)].concat(),
        vec![cohort_allele(20, 1200, vec![20], "default", None); 2],
    );
    muc.repeat_mut = match idx {
        0 => RepeatMutReport {
            status: RepeatMutStatus::Detected,
            calls: vec![VntrMutationCall {
                canonical_name: "X:59dupC".to_owned(),
                catalog_id: Some("dupC".to_owned()),
                tier: VntrMutTier::Catalog,
                unit_symbol: "X".to_owned(),
                pos_1based: 59,
                net_len: 1,
                copy_state: 1,
                haplotype: Some(2),
                unit_idx5: Some(15),
                unit_idx3: Some(11),
                mut_count: 20,
                wt_count: 20,
                fwd_count: 10,
                rev_count: 10,
                hap_depth: 20.0,
                eps_slip: 0.002,
                ln_bayes_factor: 50.0,
                phred_qual: 60,
                is_pathogenic: true,
            }],
            filters: Vec::new(),
            spanning_reads: 40,
            minor_hap_reads: Some(20),
            wt_depth: 20,
            hap_depth: 20.0,
        },
        1 => RepeatMutReport {
            status: RepeatMutStatus::NotDetected,
            wt_depth: 40,
            hap_depth: 20.0,
            ..RepeatMutReport::default()
        },
        _ => RepeatMutReport {
            status: RepeatMutStatus::Inconclusive,
            filters: vec![VntrMutFilter::LowDepth],
            wt_depth: 4,
            hap_depth: 2.0,
            ..RepeatMutReport::default()
        },
    };
    muc
}

fn build_cohort_sample(idx: usize) -> Vec<LocusCall> {
    let m32 = b"ACGTACGTACGTACGTACGTACGTACGTACGT";
    let m33 = b"ACGTACGTACGTACGTACGTACGTACGTACGTA";
    let cel_ref = [vec![b'A'], m33.repeat(4)].concat();
    let cel_als = if idx == 1 {
        let seq = [m32.repeat(2), m33.repeat(3)].concat();
        vec![
            cohort_allele(4, 132, vec![0, 4], "default", None),
            cohort_allele(5, 163, vec![2, 3], "default", Some(seq)),
        ]
    } else {
        vec![cohort_allele(4, 132, vec![0, 4], "default", None); 2]
    };
    let cel = cohort_locus("MODY8_CEL", 5000, &[m32, m33], cel_ref, cel_als);
    vec![build_rfc1_call(idx), cel, build_muc1_call(idx)]
}

fn parse_sample_cols<'a>(
    hdr: &'a str,
    row: &'a str,
) -> BTreeMap<&'a str, BTreeMap<&'a str, &'a str>> {
    let hcols: Vec<&str> = hdr.split('\t').collect();
    let rcols: Vec<&str> = row.split('\t').collect();
    let keys: Vec<&str> = rcols[8].split(':').collect();
    hcols[9..]
        .iter()
        .zip(&rcols[9..])
        .map(|(&s, &v)| {
            let vals: Vec<&str> = v.split(':').collect();
            assert_eq!(keys.len(), vals.len(), "FORMAT mismatch for {s}: {row}");
            (s, keys.iter().copied().zip(vals).collect())
        })
        .collect()
}

fn assert_merged_rfc1(hdr: &str, row: &str) {
    let rfc = parse_sample_cols(hdr, row);
    assert_eq!(
        (
            rfc["S1"]["AL"],
            rfc["S1"]["REPCN"],
            rfc["S1"]["CLASS"],
            rfc["S1"]["STR_ZYG"],
            rfc["S1"]["FT"]
        ),
        ("55,55", "11/11", "default,default", "unaffected", "PASS")
    );
    assert_eq!(
        (
            rfc["S2"]["AL"],
            rfc["S2"]["REPCN"],
            rfc["S2"]["CLASS"],
            rfc["S2"]["STR_ZYG"],
            rfc["S2"]["BIALLELIC_RIDGE"],
            rfc["S2"]["STR_FLAGS"],
        ),
        (
            "75,2500",
            "15/500",
            "default,novel_AAGGG",
            "carrier",
            "1",
            "LOWER_BOUND_SIZE",
        )
    );
    assert!(rfc["S2"]["FT"].contains("LowGQ") && rfc["S2"]["FT"].contains("SumRidge"));
    assert_eq!(
        (
            rfc["S3"]["AL"],
            rfc["S3"]["REPCN"],
            rfc["S3"]["CLASS"],
            rfc["S3"]["STR_ZYG"],
            rfc["S3"]["FT"]
        ),
        (
            "2500,2500",
            "500/500",
            "novel_AAGGG,novel_AAGGG",
            "affected",
            "PASS"
        )
    );
}

fn assert_merged_cohort(merged: &str) -> TestResult {
    let hdr = merged
        .lines()
        .find(|l| l.starts_with("#CHROM\t"))
        .ok_or("missing #CHROM header")?;
    let mut rows = BTreeMap::new();
    for line in merged.lines().filter(|l| !l.starts_with('#')) {
        let id = line.split('\t').nth(2).ok_or("missing ID")?;
        rows.insert(id, line);
    }
    assert_eq!(
        rows.len(),
        4,
        "expected 4 distinct rows (TR + :VNTRMUT kept apart):\n{merged}"
    );
    assert_merged_rfc1(hdr, rows["CANVAS_RFC1"]);
    assert!(
        rows["MODY8_CEL"].contains("RUB=32,32,33,33,33"),
        "missing RUB:\n{}",
        rows["MODY8_CEL"]
    );
    let vm = parse_sample_cols(hdr, rows["ADTKD_MUC1:VNTRMUT"]);
    assert_eq!(
        (
            vm["S1"]["VMUT_STATUS"],
            vm["S1"]["VMUT"],
            vm["S1"]["VMUT_ID"],
            vm["S1"]["FT"]
        ),
        ("detected", "X_59dupC", "dupC", "PASS")
    );
    assert_eq!(
        (vm["S2"]["VMUT_STATUS"], vm["S2"]["VMUT"], vm["S2"]["FT"]),
        ("not_detected", ".", "PASS")
    );
    assert_eq!(
        (vm["S3"]["VMUT_STATUS"], vm["S3"]["VMUT"], vm["S3"]["FT"]),
        ("inconclusive", ".", "LowDepth")
    );
    Ok(())
}

#[test]
fn bcftools_merge_m_id_preserves_three_sample_cohort_in_both_orders() -> TestResult {
    if !bcftools_ready("bcftools_merge_m_id_preserves_three_sample_cohort_in_both_orders")? {
        return Ok(());
    }
    let dir = temp_dir("bcftools_merge_v45")?;
    let contigs = vec![("chr4".to_owned(), 100_000)];
    let mut bcfs = Vec::new();
    for (idx, name) in ["S1", "S2", "S3"].into_iter().enumerate() {
        let mut buf = Vec::new();
        write_vcf_v45_filtered(
            &mut buf,
            (name, &[]),
            &contigs,
            &build_cohort_sample(idx),
            PassGqParams::DEFAULT,
        )?;
        let (vp, bp) = (
            dir.join(format!("{name}.vcf")),
            dir.join(format!("{name}.bcf")),
        );
        std::fs::write(&vp, &buf)?;
        bcftools(&[
            "view".as_ref(),
            "-Ob".as_ref(),
            "-o".as_ref(),
            bp.as_os_str(),
            vp.as_os_str(),
        ])?;
        bcftools(&["index".as_ref(), bp.as_os_str()])?;
        bcfs.push(bp);
    }
    for order in [[0, 1, 2], [2, 1, 0]] {
        let out = bcftools_stdout(&[
            "merge".as_ref(),
            "-m".as_ref(),
            "id".as_ref(),
            "-Ov".as_ref(),
            bcfs[order[0]].as_os_str(),
            bcfs[order[1]].as_os_str(),
            bcfs[order[2]].as_os_str(),
        ])?;
        assert_merged_cohort(&String::from_utf8(out)?)?;
    }
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}
