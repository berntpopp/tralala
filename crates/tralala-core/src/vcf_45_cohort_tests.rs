use std::collections::{BTreeMap, BTreeSet};
use std::error::Error;

use super::*;
use crate::automaton::FrameshiftCall;
use crate::genotype::pass_gq::PassGqParams;
use crate::genotype::{CalledAllele, EvidenceCounts, LocusCall, TechMode};
use crate::repeat_mut::{
    RepeatMutReport, RepeatMutStatus, VntrMutFilter, VntrMutTier, VntrMutationCall,
};
use crate::vcf::write_vcf_filtered;

type TestResult = Result<(), Box<dyn Error>>;
type InfoMap = BTreeMap<String, Option<String>>;

const MOVED_FORMAT_IDS: &[&str] = &[
    "FT",
    "CLASS",
    "STR_BAND",
    "STR_ZYG",
    "STR_FLAGS",
    "BIALLELIC_RIDGE",
    "SUMCN",
    "SUMCI",
    "BOTH_GE",
    "CAPTURE_LB",
    "MOSAIC_REPCN",
    "MOSAIC_FRAC",
    "HEMI_RATIO",
    "HEMI_P",
    "FS_VAR",
    "VMUT_STATUS",
    "VMUT",
    "VMUT_ID",
    "VMUT_TIER",
    "VMUT_UNIT",
    "VMUT_POS",
    "VMUT_FRAME",
    "VMUT_HAP",
    "VMUT_IDX5",
    "VMUT_IDX3",
];

fn make_allele(
    repcn: u32,
    bp: u32,
    mc: Vec<u32>,
    branch: &str,
    alt_seq: Option<Vec<u8>>,
) -> CalledAllele {
    CalledAllele {
        repcn,
        ci_lo: repcn.saturating_sub(1),
        ci_hi: repcn + 1,
        allele_bp: bp,
        motif_counts: mc,
        branch_id: branch.to_owned(),
        alt_seq,
        class_resolved: true,
        purity: Some(0.99),
        somatic_sd: None,
        cpg_meth: None,
        spread: None,
        km_sized: false,
    }
}

fn repeat_ref(pad: u8, motif: &[u8], copies: usize) -> Vec<u8> {
    let mut v = Vec::with_capacity(1 + motif.len() * copies);
    v.push(pad);
    for _ in 0..copies {
        v.extend_from_slice(motif);
    }
    v
}

fn base_call(
    (id, chrom, pos): (&str, &str, u64),
    motifs: &[&[u8]],
    ref_bases: Vec<u8>,
    alleles: Vec<CalledAllele>,
) -> LocusCall {
    let repeat_bp = ref_bases.len().saturating_sub(1) as u64;
    LocusCall {
        locus_id: id.to_owned(),
        read_tech: TechMode::HiFi,
        chrom: chrom.to_owned(),
        pos_1based: pos,
        end_1based: pos + repeat_bp,
        ref_bases,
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
        pack_gene: Some("TEST".to_owned()),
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

fn parse_info(info: &str) -> InfoMap {
    let mut map = BTreeMap::new();
    for item in info.split(';').filter(|s| !s.is_empty()) {
        let (k, v) = item
            .split_once('=')
            .map_or((item, None), |(k, v)| (k, Some(v.to_owned())));
        assert!(map.insert(k.to_owned(), v).is_none(), "dup INFO {k}");
    }
    map
}

fn parse_format(fmt_keys: &str, sample: &str) -> BTreeMap<String, String> {
    let keys: Vec<&str> = fmt_keys.split(':').collect();
    let vals: Vec<&str> = sample.split(':').collect();
    assert_eq!(keys.len(), vals.len(), "FORMAT: {fmt_keys} vs {sample}");
    keys.into_iter()
        .zip(vals)
        .map(|(k, v)| (k.to_owned(), v.to_owned()))
        .collect()
}

fn assert_fmt_kv(fmt: &BTreeMap<String, String>, expected: &[(&str, &str)]) {
    for &(k, v) in expected {
        assert_eq!(fmt.get(k).map(String::as_str), Some(v), "FORMAT/{k}");
    }
}

fn render_v45(calls: &[LocusCall], contigs: &[(&str, u64)]) -> Result<String, Box<dyn Error>> {
    let contigs: Vec<(String, u64)> = contigs.iter().map(|&(c, l)| (c.to_owned(), l)).collect();
    let mut buf = Vec::new();
    write_vcf_v45_filtered(
        &mut buf,
        ("S1", &[]),
        &contigs,
        calls,
        PassGqParams::DEFAULT,
    )?;
    Ok(String::from_utf8(buf)?)
}

fn sample_vmut_call() -> VntrMutationCall {
    VntrMutationCall {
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
    }
}

#[test]
fn v45_header_declares_per_sample_fields_in_format_and_no_flag_in_format() -> TestResult {
    let a = make_allele(20, 60, vec![20], "default", None);
    let c = base_call(
        ("L1", "chr4", 100),
        &[b"CAG"],
        repeat_ref(b'T', b"CAG", 20),
        vec![a.clone(), a],
    );
    let vcf = render_v45(&[c], &[("chr4", 10_000)])?;
    let lines: Vec<&str> = vcf.lines().collect();
    assert!(
        lines
            .iter()
            .any(|l| l.starts_with("##INFO=<ID=RUB,Number=.,Type=Integer,"))
    );
    let mut fmt_ids = BTreeSet::new();
    for l in lines.iter().filter(|l| l.starts_with("##FORMAT=<ID=")) {
        assert!(
            !l.contains("Type=Flag"),
            "FORMAT must never use Type=Flag: {l}"
        );
        let id = l
            .strip_prefix("##FORMAT=<ID=")
            .ok_or("missing prefix")?
            .split(',')
            .next()
            .ok_or("missing id")?;
        assert!(fmt_ids.insert(id), "duplicate ##FORMAT ID={id}");
    }
    for &id in MOVED_FORMAT_IDS {
        assert!(fmt_ids.contains(id), "missing ##FORMAT=<ID={id}>");
        let bad_info = format!("##INFO=<ID={id},");
        assert!(
            !lines.iter().any(|l| l.starts_with(&bad_info)),
            "per-sample {id} must not be declared in ##INFO in VCFv4.5"
        );
    }
    Ok(())
}

fn clinical_rfc1_call() -> LocusCall {
    let a1 = make_allele(15, 75, vec![15, 0], "default", None);
    let a2 = make_allele(500, 2500, vec![0, 500], "novel:AAGGG", None);
    let mut c = base_call(
        ("CANVAS_RFC1", "chr4", 1000),
        &[b"AAAAG", b"AAGGG"],
        repeat_ref(b'G', b"AAAAG", 11),
        vec![a1, a2],
    );
    c.read_tech = TechMode::ShortRead;
    c.gq = 8;
    c.biallelic_ridge = true;
    c.sum_repcn_ci = Some((515, 490, 540));
    c.both_alleles_ge = Some(200);
    c.capture_lower_bound = true;
    c.str_band = vec![Some("normal".to_owned()), Some("pathogenic".to_owned())];
    c.str_zyg = Some("carrier".to_owned());
    c.str_flags = vec!["LOWER_BOUND_SIZE".to_owned()];
    c.mosaic_repcn = vec![120];
    c.mosaic_frac = vec![0.125];
    c.hemi_test = Some((0.512, 1.2e-4));
    c.frameshift = Some(FrameshiftCall {
        variant_name: "dup:C".to_owned(),
        copy_state: 1,
        mut_count: 10,
        wt_count: 12,
        d_hat_per_hap: 11.0,
        eps_plus: 0.002,
        ln_bayes_factor: 40.0,
        phred_qual: 60,
        is_frameshift_pathogenic: true,
    });
    c
}

#[test]
fn v45_tr_row_emits_clinical_and_ridge_fields_in_format_and_escapes_novel_colon() -> TestResult {
    let vcf = render_v45(&[clinical_rfc1_call()], &[("chr4", 100_000)])?;
    let row = vcf
        .lines()
        .find(|l| !l.starts_with('#'))
        .ok_or("missing row")?;
    let cols: Vec<&str> = row.split('\t').collect();
    let info = parse_info(cols[7]);
    let fmt = parse_format(cols[8], cols[9]);
    for &k in &MOVED_FORMAT_IDS[1..15] {
        assert!(!info.contains_key(k), "INFO must omit {k}: {}", cols[7]);
    }
    assert_eq!(fmt["FT"], cols[6]);
    assert!(fmt["FT"].contains("LowGQ") && fmt["FT"].contains("SumRidge"));
    assert_fmt_kv(
        &fmt,
        &[
            ("CLASS", "default,novel_AAGGG"),
            ("STR_BAND", "normal,pathogenic"),
            ("STR_ZYG", "carrier"),
            ("STR_FLAGS", "LOWER_BOUND_SIZE"),
            ("BIALLELIC_RIDGE", "1"),
            ("SUMCN", "515"),
            ("SUMCI", "490-540"),
            ("BOTH_GE", "200"),
            ("CAPTURE_LB", "1"),
            ("MOSAIC_REPCN", "120"),
            ("MOSAIC_FRAC", "0.1250"),
            ("HEMI_RATIO", "0.512"),
            ("HEMI_P", "1.200e-4"),
            ("FS_VAR", "dup_C"),
        ],
    );
    Ok(())
}

fn vmut_test_calls() -> Vec<LocusCall> {
    let motif = b"GCCCGCTCCACCTCCAGCCACGGCCCCGGACACCCGGCCCGGCTCCACCTCCAGCCACGG";
    let mut det = base_call(
        ("MUC1_DET", "chr1", 1000),
        &[motif],
        repeat_ref(b'C', motif, 20),
        vec![make_allele(20, 1200, vec![20], "default", None)],
    );
    det.repeat_mut = RepeatMutReport {
        status: RepeatMutStatus::Detected,
        calls: vec![sample_vmut_call()],
        filters: Vec::new(),
        spanning_reads: 40,
        minor_hap_reads: Some(20),
        wt_depth: 20,
        hap_depth: 20.0,
    };
    let mut not_det = det.clone();
    (not_det.locus_id, not_det.pos_1based, not_det.end_1based) =
        ("MUC1_NOT_DET".to_owned(), 4000, 5200);
    not_det.repeat_mut = RepeatMutReport {
        status: RepeatMutStatus::NotDetected,
        filters: vec![VntrMutFilter::LowDepth],
        spanning_reads: 10,
        wt_depth: 10,
        hap_depth: 5.0,
        ..RepeatMutReport::default()
    };
    vec![det, not_det]
}

#[test]
fn v45_vntrmut_moves_per_sample_fields_to_format_and_escapes_colon() -> TestResult {
    let vcf = render_v45(&vmut_test_calls(), &[("chr1", 100_000)])?;
    let vmut_rows: Vec<&str> = vcf.lines().filter(|l| l.contains(":VNTRMUT\t")).collect();
    assert_eq!(vmut_rows.len(), 2);

    let dc: Vec<&str> = vmut_rows[0].split('\t').collect();
    assert_eq!(
        parse_info(dc[7]).keys().collect::<Vec<_>>(),
        vec!["END", "VMUT_TRID"]
    );
    assert_fmt_kv(
        &parse_format(dc[8], dc[9]),
        &[
            ("FT", "PASS"),
            ("VMUT_STATUS", "detected"),
            ("VMUT", "X_59dupC"),
            ("VMUT_ID", "dupC"),
            ("VMUT_TIER", "catalog"),
            ("VMUT_UNIT", "X"),
            ("VMUT_POS", "59"),
            ("VMUT_FRAME", "1"),
            ("VMUT_HAP", "2"),
            ("VMUT_IDX5", "15"),
            ("VMUT_IDX3", "11"),
        ],
    );
    let nc: Vec<&str> = vmut_rows[1].split('\t').collect();
    assert_eq!(
        parse_info(nc[7]).keys().collect::<Vec<_>>(),
        vec!["END", "VMUT_TRID"]
    );
    assert_fmt_kv(
        &parse_format(nc[8], nc[9]),
        &[
            ("FT", "LowDepth"),
            ("VMUT_STATUS", "not_detected"),
            ("VMUT", "."),
        ],
    );
    Ok(())
}

fn rub_test_calls() -> Result<Vec<LocusCall>, Box<dyn Error>> {
    let m32 = b"ACGTACGTACGTACGTACGTACGTACGTACGT";
    let m33 = b"ACGTACGTACGTACGTACGTACGTACGTACGTA";
    let seq_var = [m32.repeat(2), m33.repeat(3)].concat();
    let var_span = base_call(
        ("CEL_SPAN", "chr9", 1000),
        &[m32, m33],
        repeat_ref(b'A', m33, 4),
        vec![make_allele(
            5,
            u32::try_from(seq_var.len())?,
            vec![2, 3],
            "default",
            Some(seq_var),
        )],
    );
    let var_unspanned = base_call(
        ("CEL_NOSPAN", "chr9", 2000),
        &[m32, m33],
        repeat_ref(b'A', m33, 4),
        vec![make_allele(5, 163, vec![2, 3], "default", None)],
    );
    let fixed_span = base_call(
        ("CAG_SPAN", "chr9", 3000),
        &[b"CAG"],
        repeat_ref(b'T', b"CAG", 10),
        vec![make_allele(
            15,
            45,
            vec![15],
            "default",
            Some(b"CAG".repeat(15)),
        )],
    );
    let motif60 = b"GCCCGCTCCACCTCCAGCCACGGCCCCGGACACCCGGCCCGGCTCCACCTCCAGCCACGG";
    let mut fs_seq = motif60.repeat(4);
    fs_seq.push(b'C');
    let fs_span = base_call(
        ("MUC1_FS_SPAN", "chr9", 4000),
        &[motif60],
        repeat_ref(b'C', motif60, 3),
        vec![make_allele(4, 241, vec![4], "default", Some(fs_seq))],
    );
    Ok(vec![var_span, var_unspanned, fixed_span, fs_span])
}

#[test]
fn v45_rub_emitted_strictly_on_variable_unit_spanners_matching_sum_ruc() -> TestResult {
    let vcf = render_v45(&rub_test_calls()?, &[("chr9", 100_000)])?;
    let rows: Vec<&str> = vcf.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(rows.len(), 4);
    let info_at = |i: usize| -> Result<InfoMap, Box<dyn Error>> {
        Ok(parse_info(
            rows[i].split('\t').nth(7).ok_or("missing info")?,
        ))
    };
    assert_eq!(
        info_at(0)?.get("RUB").and_then(|v| v.as_deref()),
        Some("32,32,33,33,33")
    );
    assert!(
        !info_at(1)?.contains_key("RUB"),
        "non-spanner must omit RUB"
    );
    assert!(!info_at(2)?.contains_key("RUB"), "fixed-unit must omit RUB");
    let rub3: Vec<u32> = info_at(3)?["RUB"]
        .as_deref()
        .ok_or("missing RUB on frameshift spanner")?
        .split(',')
        .map(str::parse)
        .collect::<Result<_, _>>()?;
    assert_eq!((rub3.len(), rub3.iter().sum::<u32>()), (4, 241));
    Ok(())
}

#[test]
fn v42_output_preserves_info_fields_and_unmodified_colons() -> TestResult {
    let a1 = make_allele(15, 75, vec![15, 0], "default", None);
    let a2 = make_allele(500, 2500, vec![0, 500], "novel:AAGGG", None);
    let mut c = base_call(
        ("RFC1", "chr4", 1000),
        &[b"AAAAG", b"AAGGG"],
        repeat_ref(b'G', b"AAAAG", 11),
        vec![a1, a2],
    );
    c.biallelic_ridge = true;
    c.str_zyg = Some("carrier".to_owned());
    c.repeat_mut = RepeatMutReport {
        status: RepeatMutStatus::Detected,
        calls: vec![sample_vmut_call()],
        filters: Vec::new(),
        spanning_reads: 40,
        minor_hap_reads: Some(20),
        wt_depth: 20,
        hap_depth: 20.0,
    };
    let mut buf = Vec::new();
    write_vcf_filtered(
        &mut buf,
        ("S1", &[]),
        &[("chr4".to_owned(), 100_000)],
        &[c],
        PassGqParams::DEFAULT,
    )?;
    let vcf = String::from_utf8(buf)?;
    let rows: Vec<&str> = vcf.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(rows.len(), 2);
    assert!(rows[0].contains("CLASS=default,novel:AAGGG"));
    assert!(rows[0].contains(";BIALLELIC_RIDGE"));
    assert!(rows[0].contains(";STR_ZYG=carrier"));
    assert!(rows[1].contains(";VMUT=X:59dupC;"));
    Ok(())
}
