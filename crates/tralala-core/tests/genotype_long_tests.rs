//! Integration tests for long-read multi-start EM phasing, somatic mosaicism,
//! right-censored rescue, and `ADTKD_MUC1` `dupC` frameshift calling into VCF `FORMAT/FS`.

use std::collections::BTreeMap;
use std::error::Error;
use std::fs;
use std::path::PathBuf;

use tralala_core::catalog::{
    CompiledSegment, Karyotype, LocusSpec, load_pack_json, parse_trgt_catalog,
};
use tralala_core::genotype::{
    AssayMode, GenotypeConfig, LocusRefContext, RawReadRecord, TechMode, genotype_locus,
};
use tralala_core::rng::RngStream;
use tralala_core::seq::revcomp_bytes;
use tralala_core::vcf::write_vcf;

type TestResult<T = ()> = Result<T, Box<dyn Error>>;

fn packs_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../packs")
}

fn make_flank(len: usize, seed: u64) -> Vec<u8> {
    let mut rng = RngStream::new(seed, "LONG_FLANK");
    let bases = *b"ACGT";
    let mut out = Vec::with_capacity(len);
    for _ in 0..len {
        let idx = usize::try_from(rng.below(4)).unwrap_or(0);
        out.push(bases[idx]);
    }
    out
}

struct SynthLongWindow {
    locus: LocusSpec,
    ref_ctx: LocusRefContext,
    left_flank: Vec<u8>,
    right_flank: Vec<u8>,
}

fn build_long_window(
    mut locus: LocusSpec,
    ref_repeat: &[u8],
    seed: u64,
) -> Result<SynthLongWindow, Box<dyn Error>> {
    let flank_len = 3_000_usize;
    let left_flank = make_flank(flank_len, seed);
    let right_flank = make_flank(flank_len, seed ^ 0x517C);
    locus.start0 = flank_len as u64;
    locus.end = (flank_len + ref_repeat.len()) as u64;

    let mut win = Vec::with_capacity(flank_len * 2 + ref_repeat.len());
    win.extend_from_slice(&left_flank);
    win.extend_from_slice(ref_repeat);
    win.extend_from_slice(&right_flank);
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &win)?;
    Ok(SynthLongWindow {
        locus,
        ref_ctx,
        left_flank,
        right_flank,
    })
}

fn make_spanning_long_read(
    qname: &[u8],
    win: &SynthLongWindow,
    repeat_seq: &[u8],
    snv_override: Option<(usize, u8)>,
    rq_and_q: (f32, u8),
) -> RawReadRecord {
    let left_len = 1_200_usize;
    let right_len = 1_200_usize;
    let mut left_slice = win.left_flank[win.left_flank.len() - left_len..].to_vec();
    if let Some((offset_from_locus, alt_base)) = snv_override
        && offset_from_locus <= left_len
    {
        left_slice[left_len - offset_from_locus] = alt_base;
    }
    let right_slice = &win.right_flank[..right_len];

    let mut seq = Vec::with_capacity(left_len + repeat_seq.len() + right_len);
    seq.extend_from_slice(&left_slice);
    seq.extend_from_slice(repeat_seq);
    seq.extend_from_slice(right_slice);

    let ref_rep_bp = usize::try_from(win.locus.ref_len_bp()).unwrap_or(0);
    let mut cigar = Vec::new();
    cigar.push(u32::try_from(left_len).unwrap_or(1_200) << 4);
    if repeat_seq.len() >= ref_rep_bp {
        if ref_rep_bp > 0 {
            cigar.push(u32::try_from(ref_rep_bp).unwrap_or(0) << 4);
        }
        let ins_bp = repeat_seq.len() - ref_rep_bp;
        if ins_bp > 0 {
            cigar.push((u32::try_from(ins_bp).unwrap_or(0) << 4) | 1);
        }
    } else {
        if !repeat_seq.is_empty() {
            cigar.push(u32::try_from(repeat_seq.len()).unwrap_or(0) << 4);
        }
        let del_bp = ref_rep_bp - repeat_seq.len();
        cigar.push((u32::try_from(del_bp).unwrap_or(0) << 4) | 2);
    }
    cigar.push(u32::try_from(right_len).unwrap_or(1_200) << 4);

    let pos0 = i64::try_from(win.locus.start0).unwrap_or(3_000) - 1_200;
    let end0 = i64::try_from(win.locus.end).unwrap_or(3_060) + 1_200;
    let (rq, q) = rq_and_q;
    RawReadRecord {
        qname: qname.to_vec(),
        seq: seq.clone(),
        qual: vec![q; seq.len()],
        ref_id: 0,
        pos0,
        end0,
        mapq: 60,
        flag: 0,
        next_ref_id: -1,
        next_pos0: -1,
        tlen: 0,
        rq: Some(rq),
        cigar_ops: cigar,
        ..RawReadRecord::default()
    }
}

#[test]
fn spanning_hifi_close_36_37_phased_by_snv_vs_37_37_hom_unsplit() -> TestResult {
    let specs = parse_trgt_catalog("chr4\t3000\t3108\tID=HTT_LR;MOTIFS=CAG;STRUC=(CAG)n\n")?;
    let win = build_long_window(specs[0].clone(), &b"CAG".repeat(36), 1_111)?;
    let ref_snv_base = win.left_flank[win.left_flank.len() - 400];
    let alt_snv_base = if ref_snv_base == b'A' { b'G' } else { b'A' };

    let mut het_reads = Vec::new();
    for i in 0..12 {
        het_reads.push(make_spanning_long_read(
            format!("h1_{i}").as_bytes(),
            &win,
            &b"CAG".repeat(36),
            None,
            (0.999, 35),
        ));
        het_reads.push(make_spanning_long_read(
            format!("h2_{i}").as_bytes(),
            &win,
            &b"CAG".repeat(37),
            Some((400, alt_snv_base)),
            (0.999, 35),
        ));
    }
    let cfg = GenotypeConfig {
        tech: TechMode::HiFi,
        ..GenotypeConfig::default()
    };
    let call_het = genotype_locus(&win.locus, &win.ref_ctx, &het_reads, &cfg, None);
    assert_eq!(call_het.alleles[0].repcn, 36);
    assert_eq!(call_het.alleles[1].repcn, 37);

    let mut hom_reads = Vec::new();
    for i in 0..20 {
        let units = if i % 5 == 0 { 36 } else { 37 };
        hom_reads.push(make_spanning_long_read(
            format!("hom_{i}").as_bytes(),
            &win,
            &b"CAG".repeat(units),
            None,
            (0.999, 35),
        ));
    }
    let call_hom = genotype_locus(&win.locus, &win.ref_ctx, &hom_reads, &cfg, None);
    assert_eq!(call_hom.alleles[0].repcn, 37);
    assert_eq!(call_hom.alleles[1].repcn, 37);
    Ok(())
}

#[test]
fn somatic_mosaicism_reports_germline_lower_median_and_positive_som_sd() -> TestResult {
    let specs = parse_trgt_catalog("chr19\t3000\t3057\tID=DM1_LR;MOTIFS=CTG;STRUC=(CTG)n\n")?;
    let win = build_long_window(specs[0].clone(), &b"CTG".repeat(19), 2_222)?;
    let mut reads = Vec::new();
    for i in 0..14 {
        reads.push(make_spanning_long_read(
            format!("norm_{i}").as_bytes(),
            &win,
            &b"CTG".repeat(19),
            None,
            (0.998, 34),
        ));
    }
    let mosaic_counts = [48_usize, 52, 55, 57, 59, 60, 60, 62, 65, 68, 71, 74];
    for (i, &u) in mosaic_counts.iter().enumerate() {
        reads.push(make_spanning_long_read(
            format!("mos_{i}").as_bytes(),
            &win,
            &b"CTG".repeat(u),
            None,
            (0.998, 34),
        ));
    }

    let cfg = GenotypeConfig {
        tech: TechMode::HiFi,
        ..GenotypeConfig::default()
    };
    let call = genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None);
    assert_eq!(call.alleles[0].repcn, 19);
    assert!((58..=62).contains(&call.alleles[1].repcn));
    let som_sd = call.alleles[1].somatic_sd.unwrap_or(0.0);
    assert!(som_sd > 4.0, "expected SOM_SD > 4.0, got {som_sd}");
    Ok(())
}

#[test]
fn right_censored_long_read_rescue_calls_expanded_allele() -> TestResult {
    let specs = parse_trgt_catalog("chr9\t3000\t3060\tID=C9_LR;MOTIFS=GGGGCC;STRUC=(GGGGCC)n\n")?;
    let win = build_long_window(specs[0].clone(), &b"GGGGCC".repeat(10), 3_333)?;
    let mut reads = Vec::new();
    for i in 0..12 {
        reads.push(make_spanning_long_read(
            format!("sp10_{i}").as_bytes(),
            &win,
            &b"GGGGCC".repeat(10),
            None,
            (0.995, 30),
        ));
    }

    for i in 0..8 {
        let left_len = 800_usize;
        let tail = b"GGGGCC".repeat(100);
        let mut seq = win.left_flank[win.left_flank.len() - left_len..].to_vec();
        seq.extend_from_slice(&tail);
        let pos0 = i64::try_from(win.locus.start0)? - 800;
        let end0 = i64::try_from(win.locus.start0)?;
        reads.push(RawReadRecord {
            qname: format!("cens_{i}").into_bytes(),
            qual: vec![28; seq.len()],
            seq,
            ref_id: 0,
            pos0,
            end0,
            mapq: 60,
            flag: 0,
            next_ref_id: -1,
            next_pos0: -1,
            tlen: 0,
            rq: Some(0.99),
            trail_soft_clip: 600,
            cigar_ops: vec![(800_u32 << 4), (600_u32 << 4) | 4],
            ..RawReadRecord::default()
        });
    }

    let cfg = GenotypeConfig {
        tech: TechMode::Ont,
        ..GenotypeConfig::default()
    };
    let call = genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None);
    assert_eq!(call.alleles[0].repcn, 10);
    assert!(
        call.alleles[1].repcn >= 100,
        "expected rescued expansion >= 100 units, got {}",
        call.alleles[1].repcn
    );
    assert!(call.read_counts.censored_long >= 8);
    Ok(())
}

fn censored_long_read(win: &SynthLongWindow, name: &str, tail: &[u8]) -> TestResult<RawReadRecord> {
    let left_len = 800_usize;
    let mut seq = win.left_flank[win.left_flank.len() - left_len..].to_vec();
    seq.extend_from_slice(tail);
    let clip = u32::try_from(tail.len())?;
    Ok(RawReadRecord {
        qname: name.as_bytes().to_vec(),
        qual: vec![28; seq.len()],
        seq,
        ref_id: 0,
        pos0: i64::try_from(win.locus.start0)? - 800,
        end0: i64::try_from(win.locus.start0)?,
        mapq: 60,
        flag: 0,
        next_ref_id: -1,
        next_pos0: -1,
        tlen: 0,
        rq: Some(0.99),
        trail_soft_clip: clip,
        cigar_ops: vec![(800_u32 << 4), (clip << 4) | 4],
        ..RawReadRecord::default()
    })
}

#[test]
fn haploid_censored_full_mutation_beats_single_short_spanning_read() -> TestResult {
    let specs = parse_trgt_catalog("chrX\t3000\t3090\tID=FMR1_LR;MOTIFS=CGG;STRUC=(CGG)n\n")?;
    let win = build_long_window(specs[0].clone(), &b"CGG".repeat(30), 4_242)?;
    let normal = b"CGG".repeat(30);
    let cfg = GenotypeConfig {
        tech: TechMode::Ont,
        sex: Karyotype::Xy,
        ..GenotypeConfig::default()
    };

    // Male full mutation: one short (mosaic or misanchored) spanning read, ten censored expansions.
    let mut reads = vec![make_spanning_long_read(
        b"sp30",
        &win,
        &normal,
        None,
        (0.995, 30),
    )];
    for i in 0..10 {
        reads.push(censored_long_read(
            &win,
            &format!("cens_{i}"),
            &b"CGG".repeat(300),
        )?);
    }
    let call = genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None);
    assert_eq!(call.alleles.len(), 1);
    assert!(call.alleles[0].repcn > 200, "got {}", call.alleles[0].repcn);

    // Negative control: one stray censored read must not override 20 normal spanning reads.
    let mut reads: Vec<RawReadRecord> = (0..20)
        .map(|i| {
            make_spanning_long_read(format!("n{i}").as_bytes(), &win, &normal, None, (0.995, 30))
        })
        .collect();
    reads.push(censored_long_read(&win, "stray", &b"CGG".repeat(300))?);
    let call = genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None);
    assert_eq!(call.alleles[0].repcn, 30);
    Ok(())
}

#[test]
fn censored_expansion_replaces_minor_stutter_cluster_of_a_het() -> TestResult {
    // Issue #20: 20 reads at 35, 6 stutter-like reads at 30 and 8 reads ending 100 units in.
    // No spanning allele explains the censored reads, so the minor cluster yields to them.
    let specs = parse_trgt_catalog("chr4\t3000\t3105\tID=FGF_LR;MOTIFS=CAG;STRUC=(CAG)n\n")?;
    let win = build_long_window(specs[0].clone(), &b"CAG".repeat(35), 7_272)?;
    let mut reads = deep_spanning_reads(&win, 20, 35);
    for i in 0..6 {
        let name = format!("st_{i}");
        let seq = b"CAG".repeat(30);
        reads.push(make_spanning_long_read(
            name.as_bytes(),
            &win,
            &seq,
            None,
            (0.999, 35),
        ));
    }
    for i in 0..8 {
        reads.push(censored_long_read(
            &win,
            &format!("c{i}"),
            &b"CAG".repeat(100),
        )?);
    }
    let cfg = GenotypeConfig {
        tech: TechMode::HiFi,
        ..GenotypeConfig::default()
    };
    let call = genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None);
    let got: Vec<u32> = call.alleles.iter().map(|a| a.repcn).collect();
    assert!(got[0] == 35 && got[1] >= 100, "got {got:?}");
    Ok(())
}

fn collect_muc1_unit_map(muc1: &LocusSpec) -> BTreeMap<String, Vec<u8>> {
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

#[test]
fn adtkd_muc1_dupc_frameshift_populates_vcf_fs_with_pipe_delimiter() -> TestResult {
    let p = packs_dir().join("ADTKD_MUC1").join("pack.json");
    let muc1 = load_pack_json(&fs::read_to_string(p)?, "hg38")?;
    let umap = collect_muc1_unit_map(&muc1);
    let dup_c = muc1
        .variants
        .iter()
        .find(|v| v.id == "dupC")
        .ok_or("missing dupC")?;

    let wt_ref = revcomp_bytes(&build_muc1_pack_seq(&umap, 18, None)?);
    let mut_ref = revcomp_bytes(&build_muc1_pack_seq(&umap, 22, Some((10, dup_c)))?);
    let win = build_long_window(muc1, &wt_ref, 4_444)?;
    let mut reads = Vec::new();
    for i in 0..8 {
        let mut r_wt = make_spanning_long_read(
            format!("wt_{i}").as_bytes(),
            &win,
            &wt_ref,
            None,
            (0.999, 36),
        );
        let mut r_mut = make_spanning_long_read(
            format!("mut_{i}").as_bytes(),
            &win,
            &mut_ref,
            None,
            (0.999, 36),
        );
        if (i & 1) == 1 {
            r_wt.flag |= 0x10;
            r_mut.flag |= 0x10;
        }
        reads.extend([r_wt, r_mut]);
    }

    let cfg = GenotypeConfig {
        tech: TechMode::HiFi,
        ..GenotypeConfig::default()
    };
    let call = genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None);
    assert_eq!(call.alleles[0].repcn, 18);
    assert_eq!(call.alleles[1].repcn, 22);
    let fs_call = call.frameshift.as_ref().ok_or("expected frameshift call")?;
    assert_eq!(fs_call.variant_name, "dupC");
    assert!(fs_call.mut_count > 0);

    let mut vcf_buf = Vec::new();
    write_vcf(
        &mut vcf_buf,
        "MUC1_PT",
        &[("chr1".to_owned(), 300_000_000)],
        &[call],
    )?;
    let vcf_str = String::from_utf8(vcf_buf)?;
    assert!(vcf_str.contains(";FS_VAR=dupC\t") && vcf_str.contains(":dupC|"));
    Ok(())
}

fn build_muc1_pack_seq(
    umap: &BTreeMap<String, Vec<u8>>,
    total_units: usize,
    dup_at: Option<(usize, &tralala_core::catalog::IntraUnitVariant)>,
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

    let mut out = Vec::with_capacity(total_units * 60 + 1);
    for (idx0, sym) in syms.iter().enumerate() {
        if let Some((target_idx, var)) = dup_at
            && idx0 == target_idx
        {
            out.extend_from_slice(&var.apply_to_unit(&umap["X"])?);
        } else {
            out.extend_from_slice(&umap[*sym]);
        }
    }
    Ok(out)
}

fn deep_spanning_reads(win: &SynthLongWindow, n: usize, units: usize) -> Vec<RawReadRecord> {
    (0..n)
        .map(|i| {
            make_spanning_long_read(
                format!("deep_{i:05}").as_bytes(),
                win,
                &b"CAG".repeat(units),
                None,
                (0.999, 35),
            )
        })
        .collect()
}

#[test]
fn max_long_reads_caps_deterministically_and_preserves_repcn() -> TestResult {
    let specs = parse_trgt_catalog("chr4\t3000\t3060\tID=HTT_DEEP;MOTIFS=CAG;STRUC=(CAG)n\n")?;
    let win = build_long_window(specs[0].clone(), &b"CAG".repeat(20), 4_444)?;
    let reads = deep_spanning_reads(&win, 1_200, 42);
    assert_eq!(GenotypeConfig::default().max_long_reads, None);
    let capped_cfg = GenotypeConfig {
        tech: TechMode::HiFi,
        assay: AssayMode::Wgs,
        ..GenotypeConfig::default()
    };
    let uncapped_cfg = GenotypeConfig {
        max_long_reads: Some(0),
        ..capped_cfg
    };
    let targeted_cfg = GenotypeConfig {
        assay: AssayMode::Cas9,
        ..capped_cfg
    };
    // Targeted assays default to a 10,000-read cap, WGS to 500 (design §4.6.5).
    let targeted = genotype_locus(&win.locus, &win.ref_ctx, &reads, &targeted_cfg, None);
    assert_eq!(targeted.read_counts.enclosing, 1_200);
    let capped = genotype_locus(&win.locus, &win.ref_ctx, &reads, &capped_cfg, None);
    let again = genotype_locus(&win.locus, &win.ref_ctx, &reads, &capped_cfg, None);
    let uncapped = genotype_locus(&win.locus, &win.ref_ctx, &reads, &uncapped_cfg, None);
    assert_eq!(capped, again);
    assert_eq!(capped.read_counts.enclosing, 500);
    assert_eq!(uncapped.read_counts.enclosing, 1_200);
    let repcn = |c: &tralala_core::genotype::LocusCall| -> Vec<u32> {
        c.alleles.iter().map(|a| a.repcn).collect()
    };
    assert_eq!(repcn(&capped), vec![42, 42]);
    assert_eq!(repcn(&capped), repcn(&uncapped));
    Ok(())
}

#[test]
fn single_outlier_long_read_does_not_become_an_allele() -> TestResult {
    // One stray read 38 units long must fold into the real allele, not be called (design §4.6.2).
    let specs = parse_trgt_catalog("chr4\t3000\t3090\tID=HTT_OUT;MOTIFS=CAG;STRUC=(CAG)n\n")?;
    let win = build_long_window(specs[0].clone(), &b"CAG".repeat(30), 5_555)?;
    let mut reads = deep_spanning_reads(&win, 20, 30);
    reads.push(make_spanning_long_read(
        b"outlier",
        &win,
        &b"CAG".repeat(68),
        None,
        (0.95, 20),
    ));
    let cfg = GenotypeConfig {
        tech: TechMode::Ont,
        ..GenotypeConfig::default()
    };
    let call = genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None);
    let got: Vec<u32> = call.alleles.iter().map(|a| a.repcn).collect();
    assert_eq!(got, vec![30, 30], "gq {}", call.gq);
    Ok(())
}

#[test]
fn impure_spanning_slices_are_not_counted_as_repeat_alleles() -> TestResult {
    // Spanning reads whose slice is not the repeat (chimeras, misplaced anchors) must not form or
    // shift an allele (design §4.6.2 purity gate).
    let specs = parse_trgt_catalog("chr4\t3000\t3090\tID=HTT_JUNK;MOTIFS=CAG;STRUC=(CAG)n\n")?;
    let win = build_long_window(specs[0].clone(), &b"CAG".repeat(30), 6_666)?;
    let mut reads = deep_spanning_reads(&win, 20, 30);
    for i in 0..4 {
        let junk = make_flank(210, 9_000 + i);
        let name = format!("junk_{i}");
        reads.push(make_spanning_long_read(
            name.as_bytes(),
            &win,
            &junk,
            None,
            (0.95, 20),
        ));
    }
    let cfg = GenotypeConfig {
        tech: TechMode::Ont,
        ..GenotypeConfig::default()
    };
    let call = genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None);
    let got: Vec<u32> = call.alleles.iter().map(|a| a.repcn).collect();
    assert_eq!(
        got,
        vec![30, 30],
        "gq {} counts {:?}",
        call.gq,
        call.read_counts
    );
    Ok(())
}

#[test]
fn small_mosaic_cluster_uses_the_somatic_lower_median() -> TestResult {
    // Five right-skewed mosaic reads: the somatic path (now >= 4 reads, design §4.6.3) reports
    // the lower median, not the skew-inflated mean.
    let specs = parse_trgt_catalog("chr19\t3000\t3057\tID=DM1_SM;MOTIFS=CTG;STRUC=(CTG)n\n")?;
    let win = build_long_window(specs[0].clone(), &b"CTG".repeat(19), 3_333)?;
    let mut reads = deep_spanning_reads(&win, 14, 19);
    for (i, &u) in [50_usize, 52, 55, 66, 80].iter().enumerate() {
        let name = format!("mos_{i}");
        let seq = b"CTG".repeat(u);
        reads.push(make_spanning_long_read(
            name.as_bytes(),
            &win,
            &seq,
            None,
            (0.998, 34),
        ));
    }
    let cfg = GenotypeConfig {
        tech: TechMode::HiFi,
        ..GenotypeConfig::default()
    };
    let call = genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None);
    let got: Vec<u32> = call.alleles.iter().map(|a| a.repcn).collect();
    assert_eq!(got, vec![19, 55]);
    assert!(call.alleles[1].somatic_sd.unwrap_or(0.0) > 4.0);
    let spread = call.alleles[1].spread.ok_or("no spread")?;
    assert_eq!(
        (spread.min, spread.q1, spread.q3, spread.max, spread.support),
        (50, 52, 66, 80, 5)
    );
    let mut vcf = Vec::new();
    write_vcf(&mut vcf, "S", &[("chr19".to_owned(), 10_000)], &[call])?;
    let vcf = String::from_utf8(vcf)?;
    let row = vcf.lines().find(|l| !l.starts_with('#')).ok_or("no row")?;
    assert!(row.contains(":FS:ALLR:ALIQR:SD\t"), "{row}");
    assert!(row.ends_with(":19-19,50-80:19-19,52-66:14,5"), "{row}");
    Ok(())
}

#[test]
fn error_free_hifi_het_one_unit_apart_is_not_collapsed() -> TestResult {
    // gate4-clean (iter-000): 11/14 failures were error-free HiFi hets one unit apart called
    // homozygous (e.g. DM1 13/14 -> 14/14). Balanced exact counts are a het, SNVs or not.
    let specs = parse_trgt_catalog("chr19\t3000\t3039\tID=DM1_H;MOTIFS=CTG;STRUC=(CTG)n\n")?;
    let win = build_long_window(specs[0].clone(), &b"CTG".repeat(13), 7_777)?;
    let mut reads = deep_spanning_reads(&win, 10, 13);
    let h2 = deep_spanning_reads(&win, 10, 14);
    reads.extend(h2.into_iter().map(|mut r| {
        r.qname.push(b'b');
        r
    }));
    let cfg = GenotypeConfig {
        tech: TechMode::HiFi,
        ..GenotypeConfig::default()
    };
    let call = genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None);
    let got: Vec<u32> = call.alleles.iter().map(|a| a.repcn).collect();
    assert_eq!(got, vec![13, 14], "gq {}", call.gq);
    Ok(())
}

#[test]
fn error_free_hifi_unbalanced_and_longer_one_unit_hets_are_called() -> TestResult {
    // gate4-clean at L5: DM1 13/14 with 17/12 spanning reads and EP400 29/30 with 18/18
    // were still homozygous: the HiFi read sd (0.45 base) made exact 1-unit clusters overlap.
    // Real HG002 Revio reads hit the exact unit count ~87-90% of the time (sd ~0.3).
    for (units, (n_lo, n_hi)) in [(13_usize, (17, 12)), (29, (18, 18))] {
        let specs = parse_trgt_catalog("chr19\t3000\t3039\tID=H1;MOTIFS=CTG;STRUC=(CTG)n\n")?;
        let win = build_long_window(specs[0].clone(), &b"CTG".repeat(13), 4_242)?;
        let mut reads = deep_spanning_reads(&win, n_lo, units);
        reads.extend(
            deep_spanning_reads(&win, n_hi, units + 1)
                .into_iter()
                .map(|mut r| {
                    r.qname.push(b'b');
                    r
                }),
        );
        let cfg = GenotypeConfig {
            tech: TechMode::HiFi,
            ..GenotypeConfig::default()
        };
        let call = genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None);
        let got: Vec<u32> = call.alleles.iter().map(|a| a.repcn).collect();
        let want = vec![u32::try_from(units)?, u32::try_from(units + 1)?];
        assert_eq!(got, want, "{units}: gq {}", call.gq);
    }
    Ok(())
}

/// Issue #16: deletion-prone flanks (ONT-like) set a negative flank-indel beta that was applied
/// to the repeat, so an exact 300-unit allele was called ~303. Real HG002 repeats are unbiased.
#[test]
fn flank_deletions_do_not_lengthen_a_long_allele() -> TestResult {
    let specs = parse_trgt_catalog("chr4\t3000\t3060\tID=FLANKDEL;MOTIFS=CAG;STRUC=(CAG)n\n")?;
    let win = build_long_window(specs[0].clone(), &b"CAG".repeat(20), 9_016)?;
    let rep = b"CAG".repeat(300);
    let mut reads = deep_spanning_reads(&win, 20, 300);
    for r in &mut reads {
        // 1,200 M of left flank as 4 x (288 M, 6 D) + 24 M: 24 bp deleted per read.
        let mut cig: Vec<u32> = (0..4).flat_map(|_| [288_u32 << 4, (6 << 4) | 2]).collect();
        cig.push(24 << 4);
        cig.extend_from_slice(&r.cigar_ops[1..]);
        r.cigar_ops = cig;
    }
    assert_eq!(reads[0].seq.len(), 2_400 + rep.len());
    let call = genotype_locus(
        &win.locus,
        &win.ref_ctx,
        &reads,
        &GenotypeConfig::default(),
        None,
    );
    let got: Vec<u32> = call.alleles.iter().map(|a| a.repcn).collect();
    assert_eq!(got, vec![300, 300], "called {got:?}");
    Ok(())
}
