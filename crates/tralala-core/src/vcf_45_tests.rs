use std::collections::{BTreeMap, BTreeSet};
use std::error::Error;

use super::*;
use crate::genotype::pass_gq::PassGqParams;
use crate::genotype::{CalledAllele, EvidenceCounts, LocusCall, TechMode};
use crate::repeat_mut::{RepeatMutReport, RepeatMutStatus, VntrMutTier, VntrMutationCall};
use crate::vcf::{VcfFormat, write_vcf_filtered, write_vcf_filtered_with_format};

type TestResult = Result<(), Box<dyn Error>>;
type InfoMap = BTreeMap<String, Option<String>>;

fn al(repcn: u32, ci: (u32, u32), bp: u32, mc: Vec<u32>, branch: &str) -> CalledAllele {
    CalledAllele {
        repcn,
        ci_lo: ci.0,
        ci_hi: ci.1,
        allele_bp: bp,
        motif_counts: mc,
        branch_id: branch.to_owned(),
        alt_seq: None,
        class_resolved: true,
        purity: Some(0.99),
        somatic_sd: None,
        cpg_meth: None,
        spread: None,
        km_sized: false,
    }
}

fn def_al(repcn: u32, ci: (u32, u32), bp: u32) -> CalledAllele {
    al(repcn, ci, bp, vec![repcn], "default")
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
        struc: "(CAG)n".to_owned(),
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
    let (keys, vals): (Vec<_>, Vec<_>) =
        (fmt_keys.split(':').collect(), sample.split(':').collect());
    assert_eq!(keys.len(), vals.len(), "FORMAT: {fmt_keys} vs {sample}");
    (keys.into_iter().zip(vals))
        .map(|(k, v)| (k.to_owned(), v.to_owned()))
        .collect()
}

fn parse_list<T: std::str::FromStr>(info: &InfoMap, key: &str) -> Vec<T>
where
    T::Err: std::fmt::Debug,
{
    info[key]
        .as_deref()
        .unwrap()
        .split(',')
        .map(|v| v.parse::<T>().unwrap())
        .collect()
}

fn assert_info_kv(info: &InfoMap, expected: &[(&str, &str)]) {
    for &(k, v) in expected {
        assert_eq!(info.get(k).and_then(|o| o.as_deref()), Some(v), "INFO/{k}");
    }
}

fn assert_vcf45_header_invariants(vcf: &str) {
    let lines: Vec<&str> = vcf.lines().collect();
    assert_eq!(lines.first().copied(), Some("##fileformat=VCFv4.5"));
    assert!(lines.contains(
        &"##ALT=<ID=CNV:TR,Description=\"Tandem repeat determined based on DNA abundance\">"
    ));
    assert!(lines.iter().any(|l| l.starts_with("##ALT=<ID=VNTRMUT,")));
    for (id, spec) in [
        ("END", "Number=1,Type=Integer"),
        ("SVLEN", "Number=A,Type=Integer"),
        ("CN", "Number=A,Type=Float"),
        ("RN", "Number=A,Type=Integer"),
        ("RUS", "Number=.,Type=String"),
        ("RUL", "Number=.,Type=Integer"),
        ("RUC", "Number=.,Type=Float"),
        ("RB", "Number=.,Type=Integer"),
        ("CIRUC", "Number=.,Type=Float"),
        ("CIRB", "Number=.,Type=Integer"),
    ] {
        let p = format!("##INFO=<ID={id},{spec},");
        assert_eq!(lines.iter().filter(|l| l.starts_with(&p)).count(), 1, "{p}");
    }
    assert!(
        lines
            .iter()
            .any(|l| l.starts_with("##FORMAT=<ID=CN,Number=1,Type=Float,"))
    );
    let mut info_ids = BTreeSet::new();
    for l in lines.iter().filter(|l| l.starts_with("##INFO=<ID=")) {
        let id = l
            .strip_prefix("##INFO=<ID=")
            .unwrap()
            .split(',')
            .next()
            .unwrap();
        assert!(info_ids.insert(id), "duplicate ##INFO ID={id}");
    }
}

fn assert_ci_offsets(info: &InfoMap, sum_rn: usize, row: &str) {
    let ciruc: Vec<&str> = info["CIRUC"].as_deref().unwrap().split(',').collect();
    let cirb: Vec<&str> = info["CIRB"].as_deref().unwrap().split(',').collect();
    assert_eq!((ciruc.len(), cirb.len()), (2 * sum_rn, 2 * sum_rn), "{row}");
    for k in 0..sum_rn {
        let (ul, uh) = (ciruc[2 * k], ciruc[2 * k + 1]);
        let (bl, bh) = (cirb[2 * k], cirb[2 * k + 1]);
        assert!(ul == "." || ul.parse::<f64>().unwrap() <= 0.0, "{row}");
        assert!(uh == "." || uh.parse::<f64>().unwrap() >= 0.0, "{row}");
        assert!(bl == "." || bl.parse::<i64>().unwrap() <= 0, "{row}");
        assert!(bh == "." || bh.parse::<i64>().unwrap() >= 0, "{row}");
    }
}

fn assert_alt_tr_info(cols: &[&str], info: &InfoMap, svlen_exp: u64, is_vntr: bool, row: &str) {
    let alts: Vec<&str> = cols[4].split(',').collect();
    assert!(alts.iter().all(|&a| a == "<CNV:TR>"), "ALT={}", cols[4]);
    let n_alt = alts.len();
    assert_eq!(
        parse_list::<u64>(info, "SVLEN"),
        vec![svlen_exp; n_alt],
        "{row}"
    );
    let (cn, rn) = (
        parse_list::<f64>(info, "CN"),
        parse_list::<usize>(info, "RN"),
    );
    assert_eq!((cn.len(), rn.len()), (n_alt, n_alt));
    assert!(cn.iter().all(|&v| v >= 0.0) && rn.iter().all(|&n| n >= 1));
    let sum_rn: usize = rn.iter().sum();
    if is_vntr {
        assert!(!info.contains_key("RUS"), "VNTR must omit RUS: {row}");
        let rul = parse_list::<u32>(info, "RUL");
        assert!(rul.len() == sum_rn && rul.iter().all(|&l| l > 0));
    } else {
        assert!(!info.contains_key("RUL"), "STR must omit RUL: {row}");
        let rus: Vec<&str> = info["RUS"].as_deref().unwrap().split(',').collect();
        assert_eq!(rus.len(), sum_rn);
        for u in rus {
            assert_ne!(u, "");
            assert!(
                u.bytes().all(|b| b"ACGTURYSWKMBDHVN".contains(&b)),
                "RUS={u}"
            );
        }
    }
    assert_eq!(parse_list::<f64>(info, "RUC").len(), sum_rn);
    assert_eq!(parse_list::<u32>(info, "RB").len(), sum_rn);
    assert_ci_offsets(info, sum_rn, row);
}

fn assert_tr_row_invariants(row: &str, call: &LocusCall) {
    let cols: Vec<&str> = row.split('\t').collect();
    assert_eq!((cols.len(), cols[3].len()), (10, 1), "{row}");
    assert!(
        cols[3].bytes().all(|b| b"ACGTURYSWKMBDHVN".contains(&b)),
        "{row}"
    );
    let info = parse_info(cols[7]);
    let fmt = parse_format(cols[8], cols[9]);
    assert_eq!(cols[8].split(':').count(), 29);
    assert!(info.contains_key("END") && info.contains_key("TRID") && info.contains_key("MOTIFS"));
    let svlen_exp = ref_repeat_bp(call).max(1);
    if cols[4] == "." {
        for key in [
            "SVLEN", "CN", "RN", "RUS", "RUL", "RUC", "RB", "CIRUC", "CIRB",
        ] {
            assert!(!info.contains_key(key), "ALT=. must omit {key}: {row}");
        }
    } else {
        let is_vntr = call.motifs_ref.iter().any(|m| m.len() > 20);
        assert_alt_tr_info(&cols, &info, svlen_exp, is_vntr, row);
    }
    if call.ploidy == 0 || call.alleles.is_empty() || call.alleles.len() < call.ploidy {
        assert_eq!(fmt["CN"], ".", "{row}");
    } else {
        let sum_bp: u64 = call.alleles.iter().map(|a| u64::from(a.allele_bp)).sum();
        let expected_cn = u64_to_f64(sum_bp) / u64_to_f64(svlen_exp);
        let got_cn: f64 = fmt["CN"].parse().unwrap();
        assert!(
            (got_cn - expected_cn).abs() < 1e-3,
            "{got_cn} != {expected_cn}"
        );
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
    let vcf = String::from_utf8(buf)?;
    assert_vcf45_header_invariants(&vcf);
    Ok(vcf)
}

fn tr_rows(vcf: &str) -> Vec<&str> {
    vcf.lines()
        .filter(|l| !l.starts_with('#') && !l.contains(":VNTRMUT\t"))
        .collect()
}

fn row_gt_cn(row: &str) -> (String, String) {
    let cols: Vec<&str> = row.split('\t').collect();
    let fmt = parse_format(cols[8], cols[9]);
    (fmt["GT"].clone(), fmt["CN"].clone())
}

fn htt_ref_bases() -> Vec<u8> {
    let mut ref_b = vec![b'T'];
    for _ in 0..18 {
        ref_b.extend_from_slice(b"CAG");
    }
    ref_b.extend_from_slice(b"CAACAGCCGCCA");
    for _ in 0..10 {
        ref_b.extend_from_slice(b"CCG");
    }
    ref_b
}

fn muc1_detected_report() -> RepeatMutReport {
    RepeatMutReport {
        status: RepeatMutStatus::Detected,
        calls: vec![VntrMutationCall {
            canonical_name: "insC_8C".to_owned(),
            catalog_id: Some("MUC1_dupC".to_owned()),
            tier: VntrMutTier::Catalog,
            unit_symbol: "X".to_owned(),
            pos_1based: 53,
            net_len: 1,
            copy_state: 1,
            haplotype: Some(2),
            unit_idx5: Some(12),
            unit_idx3: Some(33),
            mut_count: 14,
            wt_count: 16,
            fwd_count: 7,
            rev_count: 7,
            hap_depth: 15.0,
            eps_slip: 0.002,
            ln_bayes_factor: 45.0,
            phred_qual: 60,
            is_pathogenic: true,
        }],
        filters: Vec::new(),
        spanning_reads: 30,
        minor_hap_reads: Some(15),
        wt_depth: 16,
        hap_depth: 15.0,
    }
}

#[test]
fn hom_ref_0_0_omits_alt_and_tr_info_tags_preserves_format_cn() -> TestResult {
    let a = def_al(20, (20, 20), 60);
    let mut c = base_call(
        ("HD_HTT", "chr4", 3_074_876),
        &[b"CAG"],
        repeat_ref(b'T', b"CAG", 20),
        vec![a.clone(), a],
    );
    c.str_band = vec![Some("normal".to_owned()), Some("normal".to_owned())];
    c.str_zyg = Some("unaffected".to_owned());
    let vcf = render_v45(std::slice::from_ref(&c), &[("chr4", 10_000_000)])?;
    let rows = tr_rows(&vcf);
    assert_tr_row_invariants(rows[0], &c);
    let cols: Vec<&str> = rows[0].split('\t').collect();
    assert_eq!((cols[3], cols[4]), ("T", "."));
    let fmt = parse_format(cols[8], cols[9]);
    assert_eq!(fmt["STR_ZYG"], "unaffected");
    assert_eq!(fmt["STR_BAND"], "normal,normal");
    assert_eq!(row_gt_cn(rows[0]), ("0/0".to_owned(), "2.0".to_owned()));
    Ok(())
}

#[test]
fn het_0_1_and_hom_alt_1_1_emit_single_cnv_tr() -> TestResult {
    let ref_b = repeat_ref(b'A', b"CAG", 20);
    let (r, exp) = (def_al(20, (20, 20), 60), def_al(40, (39, 41), 120));
    let c_het = base_call(
        ("L_HET", "chr4", 1000),
        &[b"CAG"],
        ref_b.clone(),
        vec![r, exp.clone()],
    );
    let c_hom = base_call(
        ("L_HOM", "chr4", 2000),
        &[b"CAG"],
        ref_b,
        vec![exp.clone(), exp],
    );
    let vcf = render_v45(&[c_het.clone(), c_hom.clone()], &[("chr4", 10_000)])?;
    let rows = tr_rows(&vcf);
    assert_tr_row_invariants(rows[0], &c_het);
    assert_tr_row_invariants(rows[1], &c_hom);
    let hcols: Vec<&str> = rows[0].split('\t').collect();
    assert_eq!(hcols[4], "<CNV:TR>");
    let want = [
        ("SVLEN", "60"),
        ("CN", "2.0"),
        ("RN", "1"),
        ("RUS", "CAG"),
        ("RUC", "40"),
        ("RB", "120"),
        ("CIRUC", "-1,1"),
        ("CIRB", "-3,3"),
    ];
    assert_info_kv(&parse_info(hcols[7]), &want);
    assert_eq!(row_gt_cn(rows[0]), ("0/1".to_owned(), "3.0".to_owned()));
    assert_eq!(rows[1].split('\t').nth(4), Some("<CNV:TR>"));
    assert_eq!(row_gt_cn(rows[1]), ("1/1".to_owned(), "4.0".to_owned()));
    Ok(())
}

#[test]
fn het_1_2_and_triploid_1_2_3_emit_distinct_cnv_tr_alleles() -> TestResult {
    let ref_b = repeat_ref(b'C', b"CTG", 20);
    let (a1, a2, a3) = (
        def_al(10, (10, 10), 30),
        def_al(30, (29, 31), 90),
        def_al(40, (38, 42), 120),
    );
    let c2 = base_call(
        ("L_12", "chr19", 500),
        &[b"CTG"],
        ref_b.clone(),
        vec![a1.clone(), a2.clone()],
    );
    let c3 = base_call(("L_123", "chrX", 800), &[b"CTG"], ref_b, vec![a1, a2, a3]);
    let vcf = render_v45(
        &[c2.clone(), c3.clone()],
        &[("chr19", 10_000), ("chrX", 10_000)],
    )?;
    let rows = tr_rows(&vcf);
    assert_tr_row_invariants(rows[0], &c2);
    assert_tr_row_invariants(rows[1], &c3);
    assert_eq!(rows[0].split('\t').nth(4), Some("<CNV:TR>,<CNV:TR>"));
    assert_eq!(row_gt_cn(rows[0]), ("1/2".to_owned(), "2.0".to_owned()));
    assert_eq!(
        rows[1].split('\t').nth(4),
        Some("<CNV:TR>,<CNV:TR>,<CNV:TR>")
    );
    assert_eq!(row_gt_cn(rows[1]), ("1/2/3".to_owned(), "4.0".to_owned()));
    let want = [
        ("CN", "0.5,1.5,2.0"),
        ("RN", "1,1,1"),
        ("CIRUC", "0,0,-1,1,-2,2"),
        ("CIRB", "0,0,-3,3,-6,6"),
    ];
    assert_info_kv(&parse_info(rows[1].split('\t').nth(7).unwrap()), &want);
    Ok(())
}

#[test]
fn haploid_chrx_and_no_call_and_unresolved_slot() -> TestResult {
    let ref_b = repeat_ref(b'G', b"CGG", 20);
    let c_ref = base_call(
        ("X_REF", "chrX", 100),
        &[b"CGG"],
        ref_b.clone(),
        vec![def_al(20, (20, 20), 60)],
    );
    let c_alt = base_call(
        ("X_ALT", "chrX", 200),
        &[b"CGG"],
        ref_b.clone(),
        vec![def_al(40, (38, 42), 120)],
    );
    let mut nr = base_call(("L_NR", "chrX", 300), &[b"CGG"], ref_b.clone(), Vec::new());
    (nr.ploidy, nr.read_counts) = (2, EvidenceCounts::default());
    let mut na = nr.clone();
    (na.locus_id, na.pos_1based, na.end_1based) = ("L_NA".to_owned(), 400, 460);
    na.str_flags = vec!["THIN_EVIDENCE".to_owned()];
    let mut unres = base_call(
        ("L_UNRES", "chrX", 500),
        &[b"CGG"],
        ref_b,
        vec![def_al(50, (48, 52), 150)],
    );
    unres.ploidy = 2;

    let calls = vec![c_ref, c_alt, nr, na, unres];
    let vcf = render_v45(&calls, &[("chrX", 10_000)])?;
    let rows = tr_rows(&vcf);
    for (row, call) in rows.iter().zip(&calls) {
        assert_tr_row_invariants(row, call);
    }
    assert_eq!(row_gt_cn(rows[0]), ("0".to_owned(), "1.0".to_owned()));
    assert_eq!(row_gt_cn(rows[1]), ("1".to_owned(), "2.0".to_owned()));
    assert_eq!(rows[2].split('\t').nth(6), Some("NoReads"));
    assert_eq!(row_gt_cn(rows[2]), ("./.".to_owned(), ".".to_owned()));
    assert_eq!(rows[3].split('\t').nth(6), Some("NotAssessable"));
    assert_eq!(row_gt_cn(rows[4]), ("./1".to_owned(), ".".to_owned()));
    Ok(())
}

#[test]
fn lower_bound_open_ci_emits_dot_for_upper_ciruc_and_cirb() -> TestResult {
    let r = def_al(20, (20, 20), 60);
    let open = def_al(200, (180, CalledAllele::OPEN_CI_HI), 600);
    let mut c = base_call(
        ("FMR1", "chrX", 1000),
        &[b"CGG"],
        repeat_ref(b'T', b"CGG", 20),
        vec![r, open],
    );
    c.lower_bound_bp = Some(400);
    let vcf = render_v45(std::slice::from_ref(&c), &[("chrX", 10_000)])?;
    let rows = tr_rows(&vcf);
    assert_tr_row_invariants(rows[0], &c);
    let cols: Vec<&str> = rows[0].split('\t').collect();
    assert!(cols[6].contains("LowerBound"));
    assert_info_kv(
        &parse_info(cols[7]),
        &[("CIRUC", "-20,."), ("CIRB", "-60,.")],
    );
    Ok(())
}

#[test]
fn multi_motif_hd_htt_and_summed_motifs_preserve_ciruc_invariant() -> TestResult {
    let ref_b = htt_ref_bases();
    let ref_len = u32::try_from(ref_b.len() - 1).unwrap();
    let r = al(18, (18, 18), ref_len, vec![18, 10], "default");
    let exp = al(42, (41, 43), ref_len + 72, vec![42, 10], "default");
    let mut htt = base_call(
        ("HD_HTT", "chr4", 3_074_876),
        &[b"CAG", b"CCG"],
        ref_b.clone(),
        vec![r, exp],
    );
    htt.struc = "(CAG)nCAACAGCCGCCA(CCG)n".to_owned();
    let s1 = al(52, (50, 54), ref_len + 72, vec![42, 10], "default");
    let mut summed = base_call(
        ("CAT_SUM", "chr4", 4_000_000),
        &[b"CAG", b"CCG"],
        ref_b,
        vec![s1.clone(), s1],
    );
    summed.pack_gene = None;

    let vcf = render_v45(&[htt.clone(), summed.clone()], &[("chr4", 10_000_000)])?;
    let rows = tr_rows(&vcf);
    assert_tr_row_invariants(rows[0], &htt);
    assert_tr_row_invariants(rows[1], &summed);
    let want_htt = [
        ("RN", "2"),
        ("RUS", "CAG,CCG"),
        ("RUC", "42,10"),
        ("RB", "126,30"),
        ("CIRUC", "-1,1,.,."),
        ("CIRB", "-3,3,.,."),
    ];
    assert_info_kv(&parse_info(rows[0].split('\t').nth(7).unwrap()), &want_htt);
    let info_sum = parse_info(rows[1].split('\t').nth(7).unwrap());
    assert!(info_sum.contains_key("SUMMED_MOTIFS"));
    assert_info_kv(
        &info_sum,
        &[("RN", "2"), ("CIRUC", ".,.,.,."), ("CIRB", ".,.,.,.")],
    );
    Ok(())
}

#[test]
fn motif_switch_canvas_rfc1_same_length_different_class_stays_het_1_2() -> TestResult {
    let a1 = al(500, (480, 520), 2500, vec![500, 0], "AAAAG_exp");
    let a2 = al(500, (485, 515), 2500, vec![0, 500], "AAGGG_exp");
    let c = base_call(
        ("CANVAS_RFC1", "chr4", 39_348_424),
        &[b"AAAAG", b"AAGGG"],
        repeat_ref(b'G', b"AAAAG", 11),
        vec![a1, a2],
    );
    let vcf = render_v45(std::slice::from_ref(&c), &[("chr4", 50_000_000)])?;
    let rows = tr_rows(&vcf);
    assert_tr_row_invariants(rows[0], &c);
    let cols: Vec<&str> = rows[0].split('\t').collect();
    assert_eq!(cols[4], "<CNV:TR>,<CNV:TR>");
    let want = [
        ("RN", "1,1"),
        ("RUS", "AAAAG,AAGGG"),
        ("RUC", "500,500"),
        ("RB", "2500,2500"),
        ("CIRUC", "-20,20,-15,15"),
        ("CIRB", "-100,100,-75,75"),
    ];
    assert_info_kv(&parse_info(cols[7]), &want);
    assert_eq!(row_gt_cn(rows[0]).0, "1/2");
    Ok(())
}

#[test]
fn coding_vntr_adtkd_muc1_emits_rul_without_rus_and_sibling_vntrmut() -> TestResult {
    let motif_60 = b"GCCCGCTCCACCTCCAGCCACGGCCCCGGACACCCGGCCCGGCTCCACCTCCAGCCACGG";
    let (r, exp) = (def_al(20, (20, 20), 1200), def_al(45, (44, 46), 2700));
    let mut c = base_call(
        ("ADTKD_MUC1", "chr1", 155_188_487),
        &[motif_60],
        repeat_ref(b'C', motif_60, 20),
        vec![r, exp],
    );
    c.repeat_mut = muc1_detected_report();
    let vcf = render_v45(std::slice::from_ref(&c), &[("chr1", 250_000_000)])?;
    let rows = tr_rows(&vcf);
    assert_tr_row_invariants(rows[0], &c);
    let info = parse_info(rows[0].split('\t').nth(7).unwrap());
    assert!(!info.contains_key("RUS"));
    let want = [
        ("RUL", "60"),
        ("RUC", "45"),
        ("RB", "2700"),
        ("CIRUC", "-1,1"),
        ("CIRB", "-60,60"),
    ];
    assert_info_kv(&info, &want);
    let vmut: Vec<&str> = vcf.lines().filter(|l| l.contains(":VNTRMUT\t")).collect();
    assert_eq!(vmut.len(), 1);
    let vc: Vec<&str> = vmut[0].split('\t').collect();
    assert_eq!(
        (vc[2], vc[3], vc[4]),
        ("ADTKD_MUC1:VNTRMUT", "C", "<VNTRMUT>")
    );
    Ok(())
}

#[test]
fn novel_zero_bp_ref_contig_start_and_streaming_match_filtered() -> TestResult {
    let ins = def_al(10, (9, 11), 30);
    let c_novel = base_call(
        ("NOVEL_TR", "chr2", 500),
        &[b"AAT"],
        vec![b'G'],
        vec![ins.clone(), ins],
    );
    let mut c_start = base_call(
        ("START_TR", "chr2", 1),
        &[b"CAG"],
        b"CAGCAGCAGCAGCAGCAGCAGCAGCAGCAG".to_vec(),
        vec![def_al(12, (12, 12), 36)],
    );
    (c_start.has_pad_base, c_start.end_1based, c_start.ploidy) = (false, 30, 1);
    let e = def_al(35, (34, 36), 105);
    let c1 = base_call(
        ("L1", "chr1", 100),
        &[b"CAG"],
        repeat_ref(b'T', b"CAG", 20),
        vec![e.clone()],
    );
    let c10 = base_call(
        ("L10", "chr10", 100),
        &[b"CAG"],
        repeat_ref(b'T', b"CAG", 20),
        vec![e],
    );
    let contigs = vec![
        ("chr1".to_owned(), 10_000),
        ("chr2".to_owned(), 10_000),
        ("chr10".to_owned(), 10_000),
    ];

    let mut batch = Vec::new();
    let unsorted = [c10.clone(), c_novel.clone(), c_start.clone(), c1.clone()];
    write_vcf_filtered_with_format(
        &mut batch,
        ("S1", &[]),
        (&contigs, &unsorted),
        PassGqParams::DEFAULT,
        VcfFormat::V45,
    )?;
    let mut streamed = Vec::new();
    write_vcf_v45_header(&mut streamed, ("S1", &[]), &contigs)?;
    for c in [&c1, &c_start, &c_novel, &c10] {
        write_vcf_v45_record(&mut streamed, c, PassGqParams::DEFAULT)?;
    }
    assert_eq!(batch, streamed);
    let text = String::from_utf8(batch)?;
    assert_vcf45_header_invariants(&text);
    let rows = tr_rows(&text);
    for (row, call) in rows.iter().zip([&c1, &c_start, &c_novel, &c10]) {
        assert_tr_row_invariants(row, call);
    }
    assert_eq!(rows[1].split('\t').nth(3), Some("C"));
    assert_info_kv(
        &parse_info(rows[2].split('\t').nth(7).unwrap()),
        &[("SVLEN", "1"), ("CN", "30.0")],
    );
    Ok(())
}

#[test]
fn vcf_v42_output_is_byte_identical_via_format_dispatch() -> TestResult {
    let c = base_call(
        ("HTT", "chr4", 100),
        &[b"CAG"],
        repeat_ref(b'T', b"CAG", 20),
        vec![def_al(20, (20, 20), 60), def_al(40, (39, 41), 120)],
    );
    let contigs = vec![("chr4".to_owned(), 10_000)];
    let (mut direct, mut dispatched) = (Vec::new(), Vec::new());
    write_vcf_filtered(
        &mut direct,
        ("S1", &[]),
        &contigs,
        std::slice::from_ref(&c),
        PassGqParams::DEFAULT,
    )?;
    write_vcf_filtered_with_format(
        &mut dispatched,
        ("S1", &[]),
        (&contigs, std::slice::from_ref(&c)),
        PassGqParams::DEFAULT,
        VcfFormat::V42,
    )?;
    assert_eq!(direct, dispatched);
    assert_eq!(VcfFormat::default(), VcfFormat::V42);
    Ok(())
}
