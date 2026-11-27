//! Wave 2 long-read, amplicon, and VCF/TSV/JSON TDD integration tests:
//! adaptive `20-bp` boundary flank probe + `AssayMode::Amplicon` `3%` dropout rescue,
//! `HiFi` `Myers` global-edit consensus selection, both-strand flank `SNV` phasing
//! guard, zero-FP haplotype-concordant `MUC1` frameshift calling, and `VCF`/`TSV`/`JSON`
//! sanitization, formatting deduplication, and reference-contig ordering.

use std::collections::BTreeMap;
use std::error::Error;
use std::fs;
use std::path::PathBuf;

use tralala_core::automaton::FrameshiftCall;
use tralala_core::catalog::{CompiledSegment, LocusSpec, load_pack_json, parse_trgt_catalog};
use tralala_core::genotype::{
    AssayMode, CalledAllele, GenotypeConfig, LocusRefContext, RawReadRecord, TechMode,
    genotype_locus,
};
use tralala_core::rng::RngStream;
use tralala_core::seq::revcomp_bytes;
use tralala_core::vcf::{write_json_report_with_contigs, write_tsv_report, write_vcf};

type TestResult = Result<(), Box<dyn Error>>;

fn packs_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../packs")
}

struct TestWindow {
    locus: LocusSpec,
    ref_ctx: LocusRefContext,
    left_flank: Vec<u8>,
    right_flank: Vec<u8>,
}

fn synth_flank(len: usize, seed: u64) -> Vec<u8> {
    let mut rng = RngStream::new(seed, "WAVE2_LONG_FLANK");
    let alphabet = *b"ACGT";
    let mut out = Vec::with_capacity(len);
    for _ in 0..len {
        let idx = usize::try_from(rng.below(4)).unwrap_or(0);
        out.push(alphabet[idx]);
    }
    out
}

fn build_window(
    mut locus: LocusSpec,
    ref_repeat: &[u8],
    flank_len: usize,
    seed: u64,
) -> Result<TestWindow, Box<dyn Error>> {
    let left_flank = synth_flank(flank_len, seed);
    let right_flank = synth_flank(flank_len, seed ^ 0xA5A5);
    locus.start0 = u64::try_from(flank_len)?;
    locus.end = u64::try_from(flank_len + ref_repeat.len())?;
    let mut raw = Vec::with_capacity(flank_len * 2 + ref_repeat.len());
    raw.extend_from_slice(&left_flank);
    raw.extend_from_slice(ref_repeat);
    raw.extend_from_slice(&right_flank);
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &raw)?;
    Ok(TestWindow {
        locus,
        ref_ctx,
        left_flank,
        right_flank,
    })
}

fn build_spanning_cigar(flank_bp: usize, repeat_len: usize, ref_rep_bp: usize) -> Vec<u32> {
    let mut cigar = vec![u32::try_from(flank_bp).unwrap_or(24) << 4];
    if repeat_len >= ref_rep_bp {
        if ref_rep_bp > 0 {
            cigar.push(u32::try_from(ref_rep_bp).unwrap_or(0) << 4);
        }
        let ins_bp = repeat_len - ref_rep_bp;
        if ins_bp > 0 {
            cigar.push((u32::try_from(ins_bp).unwrap_or(0) << 4) | 1);
        }
    } else {
        if repeat_len > 0 {
            cigar.push(u32::try_from(repeat_len).unwrap_or(0) << 4);
        }
        let del_bp = ref_rep_bp - repeat_len;
        cigar.push((u32::try_from(del_bp).unwrap_or(0) << 4) | 2);
    }
    cigar.push(u32::try_from(flank_bp).unwrap_or(24) << 4);
    cigar
}

fn make_spanning_read_with_flank(
    qname: &[u8],
    win: &TestWindow,
    repeat_seq: &[u8],
    flank_bp: usize,
    rev_strand: bool,
) -> RawReadRecord {
    let left_slice = &win.left_flank[win.left_flank.len() - flank_bp..];
    let right_slice = &win.right_flank[..flank_bp];
    let mut seq = Vec::with_capacity(flank_bp * 2 + repeat_seq.len());
    seq.extend_from_slice(left_slice);
    seq.extend_from_slice(repeat_seq);
    seq.extend_from_slice(right_slice);

    let ref_rep_bp = usize::try_from(win.locus.ref_len_bp()).unwrap_or(0);
    let cigar = build_spanning_cigar(flank_bp, repeat_seq.len(), ref_rep_bp);
    let fb_i64 = i64::try_from(flank_bp).unwrap_or(24);
    RawReadRecord {
        qname: qname.to_vec(),
        qual: vec![36; seq.len()],
        seq,
        ref_id: 0,
        pos0: i64::try_from(win.locus.start0).unwrap_or(2_000) - fb_i64,
        end0: i64::try_from(win.locus.end).unwrap_or(2_060) + fb_i64,
        mapq: 60,
        flag: if rev_strand { 0x10 } else { 0 },
        next_ref_id: -1,
        next_pos0: -1,
        rq: Some(0.999),
        cigar_ops: cigar,
        ..RawReadRecord::default()
    }
}

fn muc1_unit_map(muc1: &LocusSpec) -> BTreeMap<String, Vec<u8>> {
    let mut umap = BTreeMap::new();
    for seg in &muc1.branches[0].segments {
        if let CompiledSegment::Repeat { units, .. } = seg {
            for u in units {
                umap.insert(u.symbol.clone(), u.seq.clone());
            }
        }
    }
    umap
}

fn build_muc1_ref_allele(
    umap: &BTreeMap<String, Vec<u8>>,
    total_units: usize,
    var_at: Option<(usize, &tralala_core::catalog::IntraUnitVariant)>,
) -> Result<Vec<u8>, Box<dyn Error>> {
    let prefix = ["1", "2", "3", "4", "A", "B"];
    let suffix = ["6", "7", "8", "9"];
    let mid_len = total_units - prefix.len() - suffix.len();
    let cycle = ["X", "A", "X", "B", "X", "C", "X", "D"];
    let mut syms: Vec<&str> = Vec::with_capacity(total_units);
    syms.extend_from_slice(&prefix);
    for i in 0..mid_len {
        syms.push(cycle[i % cycle.len()]);
    }
    syms.extend_from_slice(&suffix);
    let mut pack_seq = Vec::with_capacity(total_units * 60 + 6);
    for (idx0, sym) in syms.iter().enumerate() {
        if let Some((t_idx, var)) = var_at
            && idx0 == t_idx
        {
            pack_seq.extend_from_slice(&var.apply_to_unit(&umap["X"])?);
        } else {
            pack_seq.extend_from_slice(&umap[*sym]);
        }
    }
    Ok(revcomp_bytes(&pack_seq))
}

#[test]
fn adaptive_20bp_flank_probe_and_amplicon_dropout_rescue() -> TestResult {
    let muc_path = packs_dir().join("ADTKD_MUC1").join("pack.json");
    let muc1 = load_pack_json(&fs::read_to_string(muc_path)?, "hg38")?;
    let umap = muc1_unit_map(&muc1);
    let short_seq = build_muc1_ref_allele(&umap, 18, None)?;
    let long_seq = build_muc1_ref_allele(&umap, 35, None)?;
    let win = build_window(muc1, &short_seq, 2_000, 404)?;

    let mut reads = Vec::new();
    for i in 0..45 {
        reads.push(make_spanning_read_with_flank(
            format!("amp_s_{i}").as_bytes(),
            &win,
            &short_seq,
            24,
            (i & 1) == 1,
        ));
    }
    for i in 0..3 {
        reads.push(make_spanning_read_with_flank(
            format!("amp_l_{i}").as_bytes(),
            &win,
            &long_seq,
            24,
            (i & 1) == 1,
        ));
    }
    let cfg = GenotypeConfig {
        tech: TechMode::HiFi,
        assay: AssayMode::Amplicon,
        ..GenotypeConfig::default()
    };
    let call = genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None);
    assert_eq!(call.read_counts.enclosing, 48);
    assert_eq!(call.alleles[0].repcn, 18);
    assert_eq!(call.alleles[1].repcn, 35);
    Ok(())
}

#[test]
fn long_read_hifi_consensus_and_snv_strand_guard() -> TestResult {
    let specs = parse_trgt_catalog("chr4\t3000\t3120\tID=HTT_HIFI;MOTIFS=CAG;STRUC=(CAG)n\n")?;
    let win = build_window(specs[0].clone(), &b"CAG".repeat(40), 2_500, 808)?;
    let cfg_hifi = GenotypeConfig {
        tech: TechMode::HiFi,
        ..GenotypeConfig::default()
    };
    assert_hifi_consensus_and_snv_strand_guard(&win, &cfg_hifi);
    Ok(())
}

fn assert_hifi_consensus_and_snv_strand_guard(win: &TestWindow, cfg_hifi: &GenotypeConfig) {
    let mut jitter_reads = Vec::new();
    for (idx, u) in [39_usize, 40, 40, 40, 41].into_iter().enumerate() {
        let mut rep = b"CAG".repeat(u);
        if idx == 1 {
            rep[15] = b'T';
        }
        jitter_reads.push(make_spanning_read_with_flank(
            format!("jit_{idx}").as_bytes(),
            win,
            &rep,
            900,
            (idx & 1) == 1,
        ));
    }
    let jit_call = genotype_locus(&win.locus, &win.ref_ctx, &jitter_reads, cfg_hifi, None);
    assert_eq!(jit_call.alleles[0].repcn, 40);
    assert_eq!(jit_call.alleles[1].repcn, 40);
    assert_eq!(
        jit_call.alleles[0].alt_seq.as_deref(),
        Some(b"CAG".repeat(40).as_slice())
    );

    let mut strand_bias_reads = Vec::new();
    let snv_idx = win.left_flank.len() - 350;
    let alt_base = if win.left_flank[snv_idx] == b'A' {
        b'G'
    } else {
        b'A'
    };
    for i in 0..20 {
        let mut r = make_spanning_read_with_flank(
            format!("sbr_{i}").as_bytes(),
            win,
            &b"CAG".repeat(36 + usize::from(i < 6)),
            900,
            i >= 10,
        );
        if i < 6 {
            r.seq[900 - 350] = alt_base;
        }
        strand_bias_reads.push(r);
    }
    let sb_call = genotype_locus(&win.locus, &win.ref_ctx, &strand_bias_reads, cfg_hifi, None);
    assert_eq!(sb_call.alleles[0].repcn, sb_call.alleles[1].repcn);
}

#[test]
fn muc1_long_read_zero_fp_and_dropout_frameshift() -> TestResult {
    let muc_path = packs_dir().join("ADTKD_MUC1").join("pack.json");
    let muc1 = load_pack_json(&fs::read_to_string(muc_path)?, "hg38")?;
    let umap = muc1_unit_map(&muc1);
    let dup_c = muc1
        .variants
        .iter()
        .find(|v| v.id == "dupC")
        .cloned()
        .ok_or("no dupC")?;
    let benign = muc1
        .variants
        .iter()
        .find(|v| v.id == "insCCC_benign")
        .cloned()
        .ok_or("no insCCC_benign")?;
    let wt18 = build_muc1_ref_allele(&umap, 18, None)?;
    let wt22 = build_muc1_ref_allele(&umap, 22, None)?;
    let win = build_window(muc1, &wt18, 2_500, 909)?;
    let cfg = GenotypeConfig {
        tech: TechMode::HiFi,
        assay: AssayMode::Amplicon,
        ..GenotypeConfig::default()
    };

    assert_muc1_noisy_wt_and_benign_negative(&win, &umap, (&wt18, &wt22), (&dup_c, &benign), &cfg)?;
    assert_muc1_dropout_dupc_positive(&win, &umap, &wt18, &dup_c, &cfg)
}

fn assert_muc1_noisy_wt_and_benign_negative(
    win: &TestWindow,
    umap: &BTreeMap<String, Vec<u8>>,
    wt_pair: (&[u8], &[u8]),
    vars: (
        &tralala_core::catalog::IntraUnitVariant,
        &tralala_core::catalog::IntraUnitVariant,
    ),
    cfg: &GenotypeConfig,
) -> TestResult {
    let (wt18, wt22) = wt_pair;
    let (dup_c, benign) = vars;
    let mut noisy_wt = Vec::new();
    for i in 0..8 {
        noisy_wt.push(make_spanning_read_with_flank(
            format!("wt1_{i}").as_bytes(),
            win,
            wt18,
            900,
            (i & 1) == 1,
        ));
        noisy_wt.push(make_spanning_read_with_flank(
            format!("wt2_{i}").as_bytes(),
            win,
            wt22,
            900,
            (i & 1) == 1,
        ));
    }
    let err8 = build_muc1_ref_allele(umap, 22, Some((8, dup_c)))?;
    let err14 = build_muc1_ref_allele(umap, 22, Some((14, dup_c)))?;
    noisy_wt.push(make_spanning_read_with_flank(
        b"err8", win, &err8, 900, false,
    ));
    noisy_wt.push(make_spanning_read_with_flank(
        b"err14", win, &err14, 900, true,
    ));
    assert!(
        genotype_locus(&win.locus, &win.ref_ctx, &noisy_wt, cfg, None)
            .frameshift
            .is_none()
    );

    let ben_seq = build_muc1_ref_allele(umap, 22, Some((10, benign)))?;
    let mut ben_reads = Vec::new();
    for i in 0..8 {
        ben_reads.push(make_spanning_read_with_flank(
            format!("bwt_{i}").as_bytes(),
            win,
            wt18,
            900,
            (i & 1) == 1,
        ));
        ben_reads.push(make_spanning_read_with_flank(
            format!("ben_{i}").as_bytes(),
            win,
            &ben_seq,
            900,
            (i & 1) == 1,
        ));
    }
    assert!(
        genotype_locus(&win.locus, &win.ref_ctx, &ben_reads, cfg, None)
            .frameshift
            .is_none()
    );
    Ok(())
}

fn assert_muc1_dropout_dupc_positive(
    win: &TestWindow,
    umap: &BTreeMap<String, Vec<u8>>,
    wt18: &[u8],
    dup_c: &tralala_core::catalog::IntraUnitVariant,
    cfg: &GenotypeConfig,
) -> TestResult {
    let mut_seq = build_muc1_ref_allele(umap, 28, Some((10, dup_c)))?;
    let mut drop_reads = Vec::new();
    for i in 0..26 {
        drop_reads.push(make_spanning_read_with_flank(
            format!("dwt_{i}").as_bytes(),
            win,
            wt18,
            900,
            (i & 1) == 1,
        ));
    }
    for i in 0..4 {
        drop_reads.push(make_spanning_read_with_flank(
            format!("dmu_{i}").as_bytes(),
            win,
            &mut_seq,
            900,
            (i & 1) == 1,
        ));
    }
    let drop_call = genotype_locus(&win.locus, &win.ref_ctx, &drop_reads, cfg, None);
    assert_eq!(
        drop_call
            .frameshift
            .as_ref()
            .map(|f| f.variant_name.as_str()),
        Some("dupC")
    );
    Ok(())
}

/// A `CAG` allele of `units` without sequence (symbolic `<STRn>`).
fn str_allele(units: u32) -> CalledAllele {
    CalledAllele {
        repcn: units,
        ci_lo: units,
        ci_hi: units,
        allele_bp: 3 * units,
        motif_counts: vec![units],
        branch_id: "default".to_owned(),
        alt_seq: None,
        class_resolved: true,
        purity: None,
        somatic_sd: None,
        cpg_meth: None,
        spread: None,
        km_sized: false,
    }
}

#[test]
fn vcf_id_fs_sanitization_tsv_dedup_and_json_contig_order() -> TestResult {
    let specs = parse_trgt_catalog(
        "chr2\t1000\t1030\tID=LOC_CHR2;MOTIFS=CAG;STRUC=(CAG)n\n\
         chr1\t1000\t1030\tID=LOC_CHR1;MOTIFS=CAG;STRUC=(CAG)n\n",
    )?;
    let w2 = build_window(specs[0].clone(), &b"CAG".repeat(10), 1_000, 1_010)?;
    let w1 = build_window(specs[1].clone(), &b"CAG".repeat(12), 1_000, 1_020)?;
    let c2 = genotype_locus(
        &w2.locus,
        &w2.ref_ctx,
        &[],
        &GenotypeConfig::default(),
        None,
    );
    let mut c1 = genotype_locus(
        &w1.locus,
        &w1.ref_ctx,
        &[],
        &GenotypeConfig::default(),
        None,
    );
    "BAD;ID\t1".clone_into(&mut c1.locus_id);
    // A read-less call has no alleles (#45); the sample column needs one to carry `FS`.
    c1.alleles = vec![str_allele(12); 2];
    c1.frameshift = Some(FrameshiftCall {
        variant_name: "dupC;bad:tok|x".to_owned(),
        copy_state: 1,
        mut_count: 8,
        wt_count: 10,
        d_hat_per_hap: 10.0,
        eps_plus: 1e-3,
        ln_bayes_factor: 18.5,
        phred_qual: 80,
        is_frameshift_pathogenic: true,
    });

    let contigs = vec![("chr1".to_owned(), 50_000), ("chr2".to_owned(), 50_000)];
    let calls = [c2, c1];
    let mut vcf_buf = Vec::new();
    let mut tsv_buf = Vec::new();
    let mut json_buf = Vec::new();
    write_vcf(&mut vcf_buf, "S1", &contigs, &calls)?;
    write_tsv_report(&mut tsv_buf, "S1", &contigs, &calls)?;
    write_json_report_with_contigs(&mut json_buf, "S1", &contigs, &calls)?;

    let vcf_s = String::from_utf8(vcf_buf)?;
    let tsv_s = String::from_utf8(tsv_buf)?;
    let json_v: serde_json::Value = serde_json::from_slice(&json_buf)?;

    assert!(vcf_s.contains("chr1\t1000\tBAD_ID_1\t"));
    assert!(vcf_s.contains(";FS_VAR=dupC_bad_tok_x\t"));
    assert!(vcf_s.contains(":dupC_bad_tok_x|8|10"));
    assert!(tsv_s.contains("S1\tBAD_ID_1\tchr1\t"));
    assert!(tsv_s.contains("\tdupC_bad_tok_x|8|10\t"));
    assert_eq!(json_v["loci"][0]["chrom"], "chr1");
    assert_eq!(json_v["loci"][1]["chrom"], "chr2");
    Ok(())
}

#[test]
fn straddling_6bp_amplicon_primer_rescues_spanning_vntr() -> TestResult {
    let muc_path = packs_dir().join("ADTKD_MUC1").join("pack.json");
    let pack = load_pack_json(&fs::read_to_string(muc_path)?, "hg38")?;
    let umap = muc1_unit_map(&pack);
    let ref_rep = build_muc1_ref_allele(&umap, 20, None)?;
    let win = build_window(pack, &ref_rep, 200, 0xADC1_9001)?;

    let hap25 = build_muc1_ref_allele(&umap, 25, None)?;
    let hap35 = build_muc1_ref_allele(&umap, 35, None)?;
    let mut reads = Vec::new();
    for (tag, hap, n_reads) in [(b"a25", &hap25, 24_usize), (b"a35", &hap35, 16_usize)] {
        for idx in 0..n_reads {
            let seq = [
                &win.left_flank[win.left_flank.len() - 23..],
                hap.as_slice(),
                &win.right_flank[..6], // Wenzel 2018 6-bp right flank!
            ]
            .concat();
            let pos0 = i64::try_from(win.locus.start0)? - 23;
            let end0 = i64::try_from(win.locus.end)? + 6;
            reads.push(RawReadRecord {
                qname: format!("{}_{idx}", String::from_utf8_lossy(tag)).into_bytes(),
                seq: seq.clone(),
                qual: vec![18; seq.len()],
                ref_id: 0,
                pos0,
                end0,
                mapq: 60,
                flag: 0,
                cigar_ops: build_spanning_cigar(23, hap.len(), ref_rep.len()),
                ..RawReadRecord::default()
            });
        }
    }
    let cfg = GenotypeConfig {
        tech: TechMode::Ont,
        assay: AssayMode::Amplicon,
        ..GenotypeConfig::default()
    };
    let call = genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None);
    assert_eq!(
        (call.alleles[0].repcn, call.alleles[1].repcn),
        (25, 35),
        "expected exact 25/35 spanning amplicon call, got {:?}",
        call.alleles
    );
    Ok(())
}
