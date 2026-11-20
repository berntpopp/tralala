//! Integration tests for short-read, amplicon/Cas9, global IRR deconvolution, and VCF emission.

use std::error::Error;
use std::fs;
use std::path::PathBuf;

use tralala_core::catalog::{Karyotype, LocusSpec, load_pack_json, parse_trgt_catalog};
use tralala_core::genotype::{
    AssayMode, GenotypeConfig, GlobalIrrPool, LocusHarvestInput, LocusRefContext, PcrMode,
    RawReadRecord, deconvolve_global_irr_pool, genotype_batch_with_irr_deconv, genotype_locus,
    genotype_locus_with_irr_alloc,
};
use tralala_core::rng::RngStream;
use tralala_core::seq::canonical_motif;
use tralala_core::vcf::{write_json_report, write_vcf};

type TestResult = Result<(), Box<dyn Error>>;

fn packs_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../packs")
}

fn make_non_repetitive_flank(len: usize, seed: u64) -> Vec<u8> {
    let mut rng = RngStream::new(seed, "SYNTH_FLANK");
    let alphabet = *b"ACGT";
    let mut out = Vec::with_capacity(len);
    for _ in 0..len {
        let idx = usize::try_from(rng.below(4)).unwrap_or(0);
        out.push(alphabet[idx]);
    }
    out
}

struct SynthShortWindow {
    locus: LocusSpec,
    ref_ctx: LocusRefContext,
    left_flank: Vec<u8>,
    right_flank: Vec<u8>,
}

fn build_synth_window(
    mut locus: LocusSpec,
    ref_repeat: &[u8],
    seed: u64,
) -> Result<SynthShortWindow, Box<dyn Error>> {
    let flank_len = 2_000_usize;
    let left_flank = make_non_repetitive_flank(flank_len, seed);
    let right_flank = make_non_repetitive_flank(flank_len, seed ^ 0x9E37);
    locus.start0 = flank_len as u64;
    locus.end = (flank_len + ref_repeat.len()) as u64;

    let mut window = Vec::with_capacity(flank_len * 2 + ref_repeat.len());
    window.extend_from_slice(&left_flank);
    window.extend_from_slice(ref_repeat);
    window.extend_from_slice(&right_flank);
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    Ok(SynthShortWindow {
        locus,
        ref_ctx,
        left_flank,
        right_flank,
    })
}

fn make_fr_pair(
    qname: &[u8],
    r1_seq_pos: (Vec<u8>, i64, i32),
    r2_seq_pos: (Vec<u8>, i64, i32),
    qual_val: u8,
) -> [RawReadRecord; 2] {
    let (s1, p1, tlen) = r1_seq_pos;
    let (s2, p2, _) = r2_seq_pos;
    let l1 = i64::try_from(s1.len()).unwrap_or(150);
    let l2 = i64::try_from(s2.len()).unwrap_or(150);
    let c1 = u32::try_from(s1.len()).unwrap_or(150) << 4;
    let c2 = u32::try_from(s2.len()).unwrap_or(150) << 4;
    [
        RawReadRecord {
            qname: qname.to_vec(),
            seq: s1.clone(),
            qual: vec![qual_val; s1.len()],
            ref_id: 0,
            pos0: p1,
            end0: p1 + l1,
            mapq: 60,
            flag: 0x1 | 0x2 | 0x20 | 0x40,
            next_ref_id: 0,
            next_pos0: p2,
            tlen,
            cigar_ops: vec![c1],
            ..RawReadRecord::default()
        },
        RawReadRecord {
            qname: qname.to_vec(),
            seq: s2.clone(),
            qual: vec![qual_val; s2.len()],
            ref_id: 0,
            pos0: p2,
            end0: p2 + l2,
            mapq: 60,
            flag: 0x1 | 0x2 | 0x10 | 0x80,
            next_ref_id: 0,
            next_pos0: p1,
            tlen: -tlen,
            cigar_ops: vec![c2],
            ..RawReadRecord::default()
        },
    ]
}

#[expect(
    clippy::integer_division,
    reason = "synthetic test read-spacing step calculation"
)]
fn add_flank_background_pairs(
    reads: &mut Vec<RawReadRecord>,
    win: &SynthShortWindow,
    pairs_per_1kb: usize,
    insert_bp: usize,
) {
    let read_len = 150_usize;
    let step = 1_000_usize / pairs_per_1kb.max(1);
    let mut pos = 50_usize;
    let mut idx = 0_usize;
    while pos + insert_bp <= 1_800 {
        let r1 = win.left_flank[pos..pos + read_len].to_vec();
        let r2_end = pos + insert_bp;
        let r2 = win.left_flank[r2_end - read_len..r2_end].to_vec();
        let p1 = i64::try_from(pos).unwrap_or(0);
        let p2 = i64::try_from(r2_end - read_len).unwrap_or(0);
        let ins_i = i32::try_from(insert_bp).unwrap_or(400);
        let qn = format!("bg_l_{idx}").into_bytes();
        reads.extend(make_fr_pair(&qn, (r1, p1, ins_i), (r2, p2, ins_i), 35));
        pos += step.max(8);
        idx += 1;
    }

    let r_base = usize::try_from(win.locus.end).unwrap_or(2_060);
    let mut r_off = 200_usize;
    while r_off + insert_bp <= 1_900 {
        let r1 = win.right_flank[r_off..r_off + read_len].to_vec();
        let r2_end = r_off + insert_bp;
        let r2 = win.right_flank[r2_end - read_len..r2_end].to_vec();
        let p1 = i64::try_from(r_base + r_off).unwrap_or(0);
        let p2 = i64::try_from(r_base + r2_end - read_len).unwrap_or(0);
        let ins_i = i32::try_from(insert_bp).unwrap_or(400);
        let qn = format!("bg_r_{idx}").into_bytes();
        reads.extend(make_fr_pair(&qn, (r1, p1, ins_i), (r2, p2, ins_i), 35));
        r_off += step.max(8);
        idx += 1;
    }
}

fn tile_haplotype_short_pairs(
    reads: &mut Vec<RawReadRecord>,
    win: &SynthShortWindow,
    allele_seq: &[u8],
    tag: &str,
    step_and_ins: (usize, usize),
) {
    let (step_bp, insert_bp) = step_and_ins;
    let read_len = 150_usize;
    let mut hap =
        Vec::with_capacity(win.left_flank.len() + allele_seq.len() + win.right_flank.len());
    hap.extend_from_slice(&win.left_flank);
    hap.extend_from_slice(allele_seq);
    hap.extend_from_slice(&win.right_flank);

    let repeat_start = win.left_flank.len();
    let repeat_end = repeat_start + allele_seq.len();
    let first = repeat_start.saturating_sub(insert_bp + 40);
    let last = (repeat_end + 40).min(hap.len().saturating_sub(insert_bp));
    let mut h_pos = first;
    let mut idx = 0_usize;

    while h_pos <= last {
        let r1 = hap[h_pos..h_pos + read_len].to_vec();
        let r2_start = h_pos + insert_bp - read_len;
        let r2 = hap[r2_start..r2_start + read_len].to_vec();
        if h_pos + insert_bp > repeat_start && h_pos < repeat_end {
            let p1 = map_hap_pos_to_ref(h_pos, repeat_start, repeat_end, win.locus.end);
            let p2 = map_hap_pos_to_ref(r2_start, repeat_start, repeat_end, win.locus.end);
            let r1_pure = h_pos >= repeat_start && h_pos + read_len <= repeat_end;
            let r2_pure = r2_start >= repeat_start && r2_start + read_len <= repeat_end;
            let obs_tlen = if r1_pure || r2_pure {
                0
            } else {
                i32::try_from((p2 + 150) - p1).unwrap_or(400)
            };
            let mut pair = make_fr_pair(
                format!("{tag}_{idx}").as_bytes(),
                (r1, p1, obs_tlen),
                (r2, p2, obs_tlen),
                35,
            );
            mark_pure_repeat_mate(&mut pair[0], r1_pure, r2_pure, p2);
            mark_pure_repeat_mate(&mut pair[1], r2_pure, r1_pure, p1);
            reads.extend(pair);
        }
        h_pos += step_bp.max(4);
        idx += 1;
    }
}

fn map_hap_pos_to_ref(h_pos: usize, rep_start: usize, rep_end: usize, ref_rep_end: u64) -> i64 {
    if h_pos < rep_start {
        i64::try_from(h_pos).unwrap_or(0)
    } else if h_pos >= rep_end {
        i64::try_from(ref_rep_end).unwrap_or(0) + i64::try_from(h_pos - rep_end).unwrap_or(0)
    } else {
        i64::try_from(rep_start).unwrap_or(0)
    }
}

fn mark_pure_repeat_mate(
    rec: &mut RawReadRecord,
    self_pure: bool,
    mate_pure: bool,
    mate_pos0: i64,
) {
    if self_pure && mate_pure {
        rec.ref_id = -1;
        rec.pos0 = -1;
        rec.end0 = -1;
        rec.next_ref_id = -1;
        rec.next_pos0 = -1;
        rec.mapq = 0;
        rec.flag |= 0x4 | 0x8;
        rec.flag &= !0x2;
        rec.cigar_ops.clear();
    } else if self_pure {
        rec.pos0 = mate_pos0;
        rec.end0 = mate_pos0 + 1;
        rec.mapq = 0;
        rec.flag |= 0x4;
        rec.flag &= !0x2;
        rec.cigar_ops.clear();
    } else if mate_pure {
        rec.flag |= 0x8;
        rec.flag &= !0x2;
        rec.next_pos0 = rec.pos0;
    }
}

#[test]
fn enclosing_120bp_cag40_in_150bp_reads_with_15bp_flanks() -> TestResult {
    let specs = parse_trgt_catalog("chr4\t2000\t2060\tID=CAG_TEST;MOTIFS=CAG;STRUC=(CAG)n\n")?;
    let win = build_synth_window(specs[0].clone(), &b"CAG".repeat(20), 101)?;
    let mut reads = Vec::new();
    add_flank_background_pairs(&mut reads, &win, 100, 420);

    // Pin exact 15bp left flank + 120bp (CAG)40 + 15bp right flank = 150bp reads!
    let mut r_150 = Vec::with_capacity(150);
    r_150.extend_from_slice(&win.left_flank[2_000 - 15..2_000]);
    r_150.extend_from_slice(&b"CAG".repeat(40));
    r_150.extend_from_slice(&win.right_flank[..15]);
    for i in 0..16 {
        let mate = win.right_flank[200 + i..350 + i].to_vec();
        let p_mate = 2_060 + 200 + i64::try_from(i)?;
        reads.extend(make_fr_pair(
            format!("enc40_{i}").as_bytes(),
            (r_150.clone(), 1_985, 380),
            (mate, p_mate, 380),
            37,
        ));
    }

    let call = genotype_locus(
        &win.locus,
        &win.ref_ctx,
        &reads,
        &GenotypeConfig::default(),
        None,
    );
    assert_eq!(call.alleles.len(), 2);
    assert_eq!(call.alleles[0].repcn, 40);
    assert_eq!(call.alleles[1].repcn, 40);
    assert!(call.read_counts.enclosing >= 16);
    assert!(call.gq >= 20);
    Ok(())
}

#[test]
fn compound_hd_htt_counts_only_cag_not_ccg() -> TestResult {
    let p = packs_dir().join("HD_HTT").join("pack.json");
    let locus = load_pack_json(&fs::read_to_string(p)?, "hg38")?;

    let mut a19 = b"CAG".repeat(19);
    a19.extend_from_slice(b"CAACAGCCGCCA");
    a19.extend_from_slice(&b"CCG".repeat(7));

    let mut a42 = b"CAG".repeat(42);
    a42.extend_from_slice(b"CAACAGCCGCCA");
    a42.extend_from_slice(&b"CCG".repeat(7));

    let win = build_synth_window(locus, &a19, 202)?;
    let mut reads = Vec::new();
    add_flank_background_pairs(&mut reads, &win, 100, 450);
    tile_haplotype_short_pairs(&mut reads, &win, &a19, "h1", (10, 450));
    tile_haplotype_short_pairs(&mut reads, &win, &a42, "h2", (10, 450));

    let call = genotype_locus(
        &win.locus,
        &win.ref_ctx,
        &reads,
        &GenotypeConfig::default(),
        None,
    );
    assert_eq!(call.alleles.len(), 2);
    assert_eq!(call.alleles[0].repcn, 19);
    assert!((40..=44).contains(&call.alleles[1].repcn));
    assert_ne!(call.alleles[0].repcn, 30);
    assert_ne!(call.alleles[1].repcn, 53);
    if win.locus.motifs_ref_oriented.len() == 2 && call.alleles[0].alt_seq.is_some() {
        assert_eq!(call.alleles[0].motif_counts, vec![19, 7]);
    }
    Ok(())
}

#[test]
fn spanning_pair_sizes_240bp_cag80_with_zero_enclosing() -> TestResult {
    let specs = parse_trgt_catalog("chr4\t2000\t2060\tID=SPAN_80;MOTIFS=CAG;STRUC=(CAG)n\n")?;
    let win = build_synth_window(specs[0].clone(), &b"CAG".repeat(20), 303)?;
    let mut reads = Vec::new();
    add_flank_background_pairs(&mut reads, &win, 100, 430);
    tile_haplotype_short_pairs(&mut reads, &win, &b"CAG".repeat(20), "h20", (10, 430));
    tile_haplotype_short_pairs(&mut reads, &win, &b"CAG".repeat(80), "h80", (10, 430));

    let call = genotype_locus(
        &win.locus,
        &win.ref_ctx,
        &reads,
        &GenotypeConfig::default(),
        None,
    );
    assert_eq!(call.alleles[0].repcn, 20);
    assert!(
        (70..=90).contains(&call.alleles[1].repcn),
        "expected ~80 units from spanning pairs, got {}",
        call.alleles[1].repcn
    );
    assert!(call.alleles[1].ci_lo <= 80 && 80 <= call.alleles[1].ci_hi);
    assert!(call.read_counts.spanning_pairs > 0);
    Ok(())
}

fn sample_diploid_cag(win: &SynthShortWindow, u1: usize, u2: usize) -> Vec<RawReadRecord> {
    let mut reads = Vec::new();
    add_flank_background_pairs(&mut reads, win, 100, 420);
    tile_haplotype_short_pairs(&mut reads, win, &b"CAG".repeat(u1), "h1", (20, 420));
    tile_haplotype_short_pairs(&mut reads, win, &b"CAG".repeat(u2), "h2", (20, 420));
    reads
}

#[test]
fn supra_fragment_het_and_sink_gating() -> TestResult {
    let specs = parse_trgt_catalog(
        "chr4\t2000\t2060\tID=HTT_EXP;MOTIFS=CAG;STRUC=(CAG)n\n\
         chr18\t2000\t2054\tID=TCF4_SINK;MOTIFS=CAG;STRUC=(CAG)n\n",
    )?;
    let win_exp = build_synth_window(specs[0].clone(), &b"CAG".repeat(20), 404)?;
    let win_sink = build_synth_window(specs[1].clone(), &b"CAG".repeat(18), 505)?;

    let mut reads_het = sample_diploid_cag(&win_exp, 20, 300);
    let unplaced_pairs = u32::try_from(reads_het.iter().filter(|r| r.ref_id < 0).count() >> 1)?;
    reads_het.retain(|r| r.ref_id >= 0);
    let mut global_pool = GlobalIrrPool::default();
    global_pool
        .counts_by_motif
        .insert(canonical_motif(b"CAG"), unplaced_pairs);
    let reads_sink = sample_diploid_cag(&win_sink, 18, 18);

    let batch_inputs = [
        LocusHarvestInput {
            locus: &win_exp.locus,
            ref_ctx: &win_exp.ref_ctx,
            reads: &reads_het,
        },
        LocusHarvestInput {
            locus: &win_sink.locus,
            ref_ctx: &win_sink.ref_ctx,
            reads: &reads_sink,
        },
    ];
    let calls =
        genotype_batch_with_irr_deconv(&batch_inputs, &GenotypeConfig::default(), &global_pool);
    assert_eq!(calls[0].alleles[0].repcn, 20);
    assert!(
        (220..=390).contains(&calls[0].alleles[1].repcn),
        "het got alleles={:?} counts={:?}",
        calls[0].alleles,
        calls[0].read_counts
    );
    assert!(!calls[0].biallelic_ridge);
    assert_eq!(calls[1].alleles[0].repcn, 18);
    assert_eq!(calls[1].alleles[1].repcn, 18);
    // The batch reuses pass-1 profiles and fragments (91dee75): it must equal recomputing.
    let cfg = GenotypeConfig::default();
    let allocs = deconvolve_global_irr_pool(&batch_inputs, &cfg, &global_pool);
    let eta = global_pool.capture_efficiency.clamp(0.05, 1.0);
    for (i, &inp) in batch_inputs.iter().enumerate() {
        assert_eq!(
            calls[i],
            genotype_locus_with_irr_alloc(inp, &cfg, &allocs[i], eta)
        );
    }
    Ok(())
}

#[test]
fn supra_fragment_hom_expanded_sets_biallelic_ridge() -> TestResult {
    let specs = parse_trgt_catalog("chr4\t2000\t2060\tID=HTT_HOM;MOTIFS=CAG;STRUC=(CAG)n\n")?;
    let win_exp = build_synth_window(specs[0].clone(), &b"CAG".repeat(20), 405)?;
    let reads_hom = sample_diploid_cag(&win_exp, 300, 300);
    let call_hom = genotype_locus(
        &win_exp.locus,
        &win_exp.ref_ctx,
        &reads_hom,
        &GenotypeConfig::default(),
        None,
    );
    assert!(call_hom.biallelic_ridge);
    assert!(call_hom.alleles[0].ci_lo <= 300 && 300 <= call_hom.alleles[0].ci_hi);
    assert!(call_hom.alleles[1].ci_lo <= 300 && 300 <= call_hom.alleles[1].ci_hi);
    Ok(())
}

#[test]
fn haploid_xy_chrx_and_zero_ploidy_xx_chry_and_vcf_format() -> TestResult {
    let specs = parse_trgt_catalog(
        "chrX\t2000\t2090\tID=FMR1_X;MOTIFS=CGG;STRUC=(CGG)n\n\
         chrY\t2000\t2060\tID=DYZ_Y;MOTIFS=AT;STRUC=(AT)n\n",
    )?;
    let win_x = build_synth_window(specs[0].clone(), &b"CGG".repeat(30), 606)?;
    let win_y = build_synth_window(specs[1].clone(), &b"AT".repeat(30), 707)?;

    let mut reads_x = Vec::new();
    add_flank_background_pairs(&mut reads_x, &win_x, 50, 420);
    tile_haplotype_short_pairs(&mut reads_x, &win_x, &b"CGG".repeat(35), "hx", (10, 420));
    let cfg_xy = GenotypeConfig {
        sex: Karyotype::Xy,
        ..GenotypeConfig::default()
    };
    let call_x = genotype_locus(&win_x.locus, &win_x.ref_ctx, &reads_x, &cfg_xy, None);
    assert_eq!(call_x.ploidy, 1);
    assert_eq!(call_x.alleles.len(), 1);
    assert_eq!(call_x.alleles[0].repcn, 35);

    let call_y = genotype_locus(
        &win_y.locus,
        &win_y.ref_ctx,
        &[],
        &GenotypeConfig::default(),
        None,
    );
    assert_eq!(call_y.ploidy, 0);
    assert_eq!(call_y.alleles.len(), 0);

    let mut vcf_buf = Vec::new();
    let contigs = vec![("chrX".to_owned(), 10_000), ("chrY".to_owned(), 10_000)];
    write_vcf(&mut vcf_buf, "SAMPLE1", &contigs, &[call_y, call_x])?;
    let vcf_str = String::from_utf8(vcf_buf)?;
    assert!(vcf_str.starts_with("##fileformat=VCFv4.2\n"));
    let data_lines: Vec<&str> = vcf_str.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(data_lines.len(), 2);
    assert!(data_lines[0].starts_with("chrX\t2000\tFMR1_X\t"));
    assert!(data_lines[1].starts_with("chrY\t2000\tDYZ_Y\t"));
    assert!(data_lines[1].ends_with("\t.:.:.:.:.:.:.:.:.:."));

    let mut json_buf = Vec::new();
    write_json_report(&mut json_buf, "SAMPLE1", &[])?;
    assert!(String::from_utf8(json_buf)?.contains("\"sample\": \"SAMPLE1\""));
    Ok(())
}

#[test]
fn canvas_rfc1_pack_branch_genotyping() -> TestResult {
    let p_rfc1 = packs_dir().join("CANVAS_RFC1").join("pack.json");
    let rfc1 = load_pack_json(&fs::read_to_string(p_rfc1)?, "hg38")?;
    let win = build_synth_window(rfc1, &b"AAAAG".repeat(11), 808)?;
    let mut reads = Vec::new();
    add_flank_background_pairs(&mut reads, &win, 100, 420);
    tile_haplotype_short_pairs(&mut reads, &win, &b"AAAAG".repeat(11), "b1", (10, 420));
    tile_haplotype_short_pairs(&mut reads, &win, &b"AAGGG".repeat(18), "b2", (10, 420));
    let call = genotype_locus(
        &win.locus,
        &win.ref_ctx,
        &reads,
        &GenotypeConfig::default(),
        None,
    );
    assert_eq!(call.alleles[0].repcn, 11);
    assert_eq!(call.alleles[0].branch_id, "default");
    assert_eq!(call.alleles[1].repcn, 18);
    // ws-15: motif-gated, 18 `AAGGG` units are `AAGGG_exp`, `uncertain` by its own bands (< 250).
    assert_eq!(call.alleles[1].branch_id, "AAGGG_exp");
    assert_eq!(call.str_band[1].as_deref(), Some("uncertain"));
    assert!(
        call.str_band
            .iter()
            .all(|b| b.as_deref() != Some("pathogenic"))
    );
    assert_ne!(call.str_zyg.as_deref(), Some("affected"));
    Ok(())
}

#[test]
fn amplicon_0x400_retention() -> TestResult {
    let specs = parse_trgt_catalog("chr4\t2000\t2060\tID=AMP_1;MOTIFS=CAG;STRUC=(CAG)n\n")?;
    let win = build_synth_window(specs[0].clone(), &b"CAG".repeat(20), 909)?;
    let mut amp_reads = Vec::new();
    for (tag, units) in [("a20", 20_usize), ("a30", 30_usize)] {
        let mut seq = win.left_flank[2_000 - 25..2_000].to_vec();
        seq.extend_from_slice(&b"CAG".repeat(units));
        seq.extend_from_slice(&win.right_flank[..25]);
        for i in 0..30 {
            let mate = win.right_flank[80..230].to_vec();
            let mut pair = make_fr_pair(
                format!("{tag}_{i}").as_bytes(),
                (seq.clone(), 1_975, 255),
                (mate, 2_140, 255),
                36,
            );
            pair[0].flag |= 0x400;
            pair[1].flag |= 0x400;
            amp_reads.extend(pair);
        }
    }
    let cfg = GenotypeConfig {
        assay: AssayMode::Amplicon,
        pcr: PcrMode::Pcr,
        ..GenotypeConfig::default()
    };
    let amp_call = genotype_locus(&win.locus, &win.ref_ctx, &amp_reads, &cfg, None);
    assert_eq!(amp_call.alleles[0].repcn, 20);
    assert_eq!(amp_call.alleles[1].repcn, 30);
    Ok(())
}

#[test]
fn sca17_tbp_mid_lost_and_mate_overlap() -> TestResult {
    let p_tbp = packs_dir().join("SCA17_TBP").join("pack.json");
    let tbp = load_pack_json(&fs::read_to_string(p_tbp)?, "hg38")?;
    let mut def_seq = Vec::new();
    def_seq.extend_from_slice(b"CAGCAGCAGCAACAACAA");
    def_seq.extend_from_slice(&b"CAG".repeat(8));
    def_seq.extend_from_slice(b"CAACAGCAA");
    def_seq.extend_from_slice(&b"CAG".repeat(19));
    def_seq.extend_from_slice(b"CAACAG");

    let mut mid_lost = Vec::new();
    mid_lost.extend_from_slice(b"CAGCAGCAGCAACAACAA");
    mid_lost.extend_from_slice(&b"CAG".repeat(17));
    mid_lost.extend_from_slice(b"CAACAG");

    let win = build_synth_window(tbp, &def_seq, 1_010)?;
    let mut reads = Vec::new();
    add_flank_background_pairs(&mut reads, &win, 100, 420);
    tile_haplotype_short_pairs(&mut reads, &win, &def_seq, "t1", (10, 230));
    tile_haplotype_short_pairs(&mut reads, &win, &mid_lost, "t2", (10, 230));
    let call = genotype_locus(
        &win.locus,
        &win.ref_ctx,
        &reads,
        &GenotypeConfig::default(),
        None,
    );
    assert_eq!(call.alleles[0].repcn, 25);
    assert_eq!(call.alleles[0].branch_id, "mid_lost");
    assert_eq!(call.alleles[1].repcn, 38);
    assert_eq!(call.alleles[1].branch_id, "default");
    Ok(())
}

#[test]
fn optical_duplicate_paired_irrs_are_counted() -> TestResult {
    let specs = parse_trgt_catalog("chr4\t2000\t2060\tID=OPT_1;MOTIFS=CAG;STRUC=(CAG)n\n")?;
    let win = build_synth_window(specs[0].clone(), &b"CAG".repeat(20), 1_212)?;
    let mut reads = Vec::new();
    add_flank_background_pairs(&mut reads, &win, 100, 420);
    tile_haplotype_short_pairs(&mut reads, &win, &b"CAG".repeat(20), "n20", (10, 420));
    tile_haplotype_short_pairs(&mut reads, &win, &b"CAG".repeat(260), "e260", (10, 420));

    let call_base = genotype_locus(
        &win.locus,
        &win.ref_ctx,
        &reads,
        &GenotypeConfig::default(),
        None,
    );
    let base_pirr = call_base.read_counts.paired_irr;

    for k in 0..25_i64 {
        let qn = format!("LH001:1:FC:1:1101:{}:{}", 10_000 + k * 10, 20_000 + k * 5).into_bytes();
        for flag in [0x1_u16 | 0x4 | 0x8 | 0x40, 0x1_u16 | 0x4 | 0x8 | 0x80] {
            reads.push(RawReadRecord {
                qname: qn.clone(),
                seq: b"CAG".repeat(50),
                qual: vec![35; 150],
                ref_id: -1,
                pos0: -1,
                end0: -1,
                flag,
                ..RawReadRecord::default()
            });
        }
    }
    let call_opt = genotype_locus(
        &win.locus,
        &win.ref_ctx,
        &reads,
        &GenotypeConfig::default(),
        None,
    );
    // Depth counts optical copies, so the IRR count must too (no 2500 px collapse).
    assert_eq!(call_opt.read_counts.paired_irr, base_pirr + 25);
    Ok(())
}

/// Issue #25: bwa parks an expansion's pure `IRR` pairs on another locus's reference tract
/// (`HTT` → `TCF4`, `MAPQ` 0). The pairs carry no locus information, so they must follow the
/// anchored `IRR`s: the expansion keeps its size and the sink stays at reference.
#[test]
fn pure_irr_pairs_parked_at_a_sink_locus_follow_the_anchored_irrs() -> TestResult {
    let specs = parse_trgt_catalog(
        "chr4\t2000\t2060\tID=HTT_EXP;MOTIFS=CAG;STRUC=(CAG)n\n\
         chr18\t2000\t2054\tID=TCF4_SINK;MOTIFS=CAG;STRUC=(CAG)n\n",
    )?;
    let win_exp = build_synth_window(specs[0].clone(), &b"CAG".repeat(20), 404)?;
    let win_sink = build_synth_window(specs[1].clone(), &b"CAG".repeat(18), 505)?;
    let mut reads_het = sample_diploid_cag(&win_exp, 20, 300);
    let mut reads_sink = sample_diploid_cag(&win_sink, 18, 18);
    let sink_p0 = i64::try_from(win_sink.locus.start0)?;
    for mut r in reads_het.extract_if(.., |r| r.ref_id < 0) {
        (r.ref_id, r.next_ref_id, r.pos0, r.next_pos0) = (0, 0, sink_p0, sink_p0);
        r.end0 = sink_p0 + i64::try_from(r.seq.len())?;
        r.flag &= !(0x4 | 0x8);
        r.qname.splice(0..0, *b"htt_");
        reads_sink.push(r);
    }
    let inputs = [
        LocusHarvestInput {
            locus: &win_exp.locus,
            ref_ctx: &win_exp.ref_ctx,
            reads: &reads_het,
        },
        LocusHarvestInput {
            locus: &win_sink.locus,
            ref_ctx: &win_sink.ref_ctx,
            reads: &reads_sink,
        },
    ];
    let calls = genotype_batch_with_irr_deconv(
        &inputs,
        &GenotypeConfig::default(),
        &GlobalIrrPool::default(),
    );
    assert!(
        (220..=390).contains(&calls[0].alleles[1].repcn),
        "expansion alleles={:?} counts={:?}",
        calls[0].alleles,
        calls[0].read_counts
    );
    let sink: Vec<u32> = calls[1].alleles.iter().map(|a| a.repcn).collect();
    assert_eq!(sink, vec![18, 18], "sink counts {:?}", calls[1].read_counts);
    assert_eq!(calls[1].read_counts.paired_irr, 0);
    Ok(())
}

/// markdup flags whole pure in-repeat pairs as duplicates (bwa parks them at one degenerate
/// spot), so `0x400` must not drop them; flank-anchored duplicates are still dropped.
#[test]
fn duplicate_flagged_in_repeat_pairs_are_counted() -> TestResult {
    let specs = parse_trgt_catalog("chr4\t2000\t2060\tID=HTT_DUP;MOTIFS=CAG;STRUC=(CAG)n\n")?;
    let win = build_synth_window(specs[0].clone(), &b"CAG".repeat(20), 404)?;
    let reads = sample_diploid_cag(&win, 20, 300);
    let cfg = GenotypeConfig::default();
    let base = genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None);
    // A quarter of templates marked: flank evidence and `rho` drop it, in-repeat rates use `dup_scale`.
    let mut q_marked = reads.clone();
    let quarter = |r: &&mut RawReadRecord| r.qname.last().is_some_and(|b| b % 4 == 0);
    q_marked
        .iter_mut()
        .filter(quarter)
        .for_each(|r| r.flag |= 0x400);
    let q = genotype_locus(&win.locus, &win.ref_ctx, &q_marked, &cfg, None);
    let diff = |i: usize| q.alleles[i].repcn.abs_diff(base.alleles[i].repcn);
    assert!(diff(0) == 0 && diff(1) <= 1, "{:?}", q.alleles);
    let mut marked = reads;
    for r in &mut marked {
        r.flag |= 0x400;
    }
    let dup = genotype_locus(&win.locus, &win.ref_ctx, &marked, &cfg, None);
    let (b, d) = (&base.read_counts, &dup.read_counts);
    assert!(b.paired_irr > 0 && b.anchored_irr > 0, "baseline {b:?}");
    // In-repeat duplicates count; flank-anchored ones (enclosing, spanning) are dropped.
    let kept = (d.paired_irr, d.anchored_irr, d.enclosing, d.spanning_pairs);
    assert_eq!(kept, (b.paired_irr, b.anchored_irr, 0, 0));
    Ok(())
}
