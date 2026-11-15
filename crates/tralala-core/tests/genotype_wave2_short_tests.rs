//! Wave 2 short-read TDD integration tests: multi-unit/degenerate `UnitKmers` IRR
//! sizing (`RCPS_EIF4A3`, `SPD1_HOXD13`, `ADTKD_MUC1`), short-read opposite-flank
//! `5..9-bp` rescue, unanchored partial-flank trimming, disjoint `Regime 2` rate,
//! supra-fragment sum-ridge `HPD` intervals, and parallel `deconvolve_global_irr_pool`.

use std::collections::BTreeMap;
use std::error::Error;
use std::fs;
use std::path::{Path, PathBuf};

use tralala_core::catalog::{CompiledSegment, LocusSpec, load_pack_json, parse_trgt_catalog};
use tralala_core::genotype::{
    GenotypeConfig, GlobalIrrPool, LocusHarvestInput, LocusRefContext, RawReadRecord,
    deconvolve_global_irr_pool, genotype_locus,
};
use tralala_core::rng::RngStream;
use tralala_core::seq::{canonical_motif, revcomp_bytes};

type TestResult = Result<(), Box<dyn Error>>;

fn packs_dir() -> Result<PathBuf, Box<dyn Error>> {
    std::env::var_os("TRALALA_PACKS_DIR")
        .map(PathBuf::from)
        .ok_or_else(|| "TRALALA_PACKS_DIR is not set (needed by #[ignore] pack tests)".into())
}

struct TestWindow {
    locus: LocusSpec,
    ref_ctx: LocusRefContext,
    left_flank: Vec<u8>,
    right_flank: Vec<u8>,
}

fn synth_flank(len: usize, seed: u64) -> Vec<u8> {
    let mut rng = RngStream::new(seed, "WAVE2_SHORT_FLANK");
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

fn fr_pair(qname: &[u8], r1: (Vec<u8>, i64, i32), r2: (Vec<u8>, i64)) -> [RawReadRecord; 2] {
    let (s1, p1, tlen) = r1;
    let (s2, p2) = r2;
    let l1 = i64::try_from(s1.len()).unwrap_or(150);
    let l2 = i64::try_from(s2.len()).unwrap_or(150);
    let c1 = u32::try_from(s1.len()).unwrap_or(150) << 4;
    let c2 = u32::try_from(s2.len()).unwrap_or(150) << 4;
    [
        RawReadRecord {
            qname: qname.to_vec(),
            seq: s1.clone(),
            qual: vec![37; s1.len()],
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
            qual: vec![37; s2.len()],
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

fn map_hap_pos_to_ref(h_pos: usize, rep_start: usize, rep_end: usize, ref_rep_end: u64) -> i64 {
    if h_pos < rep_start {
        i64::try_from(h_pos).unwrap_or(0)
    } else if h_pos >= rep_end {
        i64::try_from(ref_rep_end).unwrap_or(0) + i64::try_from(h_pos - rep_end).unwrap_or(0)
    } else {
        i64::try_from(rep_start).unwrap_or(0)
    }
}

fn sample_short_haplotype_pairs(
    reads: &mut Vec<RawReadRecord>,
    win: &TestWindow,
    allele_seq: &[u8],
    hap_tag: &str,
    params: (usize, usize, usize),
) {
    let (read_len, insert_bp, step) = params;
    let mut hap =
        Vec::with_capacity(win.left_flank.len() + allele_seq.len() + win.right_flank.len());
    hap.extend_from_slice(&win.left_flank);
    hap.extend_from_slice(allele_seq);
    hap.extend_from_slice(&win.right_flank);

    let rep_start = win.left_flank.len();
    let rep_end = rep_start + allele_seq.len();
    let r_len_i = i64::try_from(read_len).unwrap_or(150);
    let mut pos = 50_usize;
    let mut idx = 0_usize;
    while pos + insert_bp <= hap.len() - 50 {
        let r1 = hap[pos..pos + read_len].to_vec();
        let r2_beg = pos + insert_bp - read_len;
        let r2 = hap[r2_beg..r2_beg + read_len].to_vec();
        let p1 = map_hap_pos_to_ref(pos, rep_start, rep_end, win.locus.end);
        let p2 = map_hap_pos_to_ref(r2_beg, rep_start, rep_end, win.locus.end);
        let r1_pure = pos >= rep_start && pos + read_len <= rep_end;
        let r2_pure = r2_beg >= rep_start && r2_beg + read_len <= rep_end;
        let obs_tlen = if r1_pure || r2_pure {
            0
        } else {
            i32::try_from((p2 + r_len_i) - p1).unwrap_or(400)
        };
        let mut pair = fr_pair(
            format!("{hap_tag}_{idx}").as_bytes(),
            (r1, p1, obs_tlen),
            (r2, p2),
        );
        mark_pure_repeat_mate(&mut pair[0], r1_pure, r2_pure, p2);
        mark_pure_repeat_mate(&mut pair[1], r2_pure, r1_pure, p1);
        reads.extend(pair);
        pos += step.max(4);
        idx += 1;
    }
}

fn muc1_ref_allele_wt(muc1: &LocusSpec, total_units: usize) -> Vec<u8> {
    let mut umap = BTreeMap::new();
    for seg in &muc1.branches[0].segments {
        if let CompiledSegment::Repeat { units, .. } = seg {
            for u in units {
                umap.insert(u.symbol.clone(), u.seq.clone());
            }
        }
    }
    let prefix = ["1", "2", "3", "4", "A", "B"];
    let suffix = ["6", "7", "8", "9"];
    let mid_len = total_units - prefix.len() - suffix.len();
    let cycle = ["X", "A", "X", "B", "X", "C", "X", "D"];
    let mut pack_seq = Vec::with_capacity(total_units * 60);
    for sym in prefix {
        pack_seq.extend_from_slice(&umap[sym]);
    }
    for i in 0..mid_len {
        pack_seq.extend_from_slice(&umap[cycle[i % cycle.len()]]);
    }
    for sym in suffix {
        pack_seq.extend_from_slice(&umap[sym]);
    }
    revcomp_bytes(&pack_seq)
}

#[test]
#[ignore = "needs TRALALA_PACKS_DIR"]
fn multi_unit_eif4a3_hoxd13_and_muc1_subharmonic_irr_genotyping() -> TestResult {
    let dir = packs_dir()?;
    let eif_path = dir.join("RCPS_EIF4A3").join("pack.json");
    let hox_path = dir.join("SPD1_HOXD13").join("pack.json");
    let muc_path = dir.join("ADTKD_MUC1").join("pack.json");
    assert_eif4a3_mixed_unit_irr(&eif_path)?;
    assert_hoxd13_degenerate_irr(&hox_path)?;
    assert_muc1_short_subharmonic_irr(&muc_path)
}

fn assert_eif4a3_mixed_unit_irr(eif_path: &Path) -> TestResult {
    let eif = load_pack_json(&fs::read_to_string(eif_path)?, "hg38")?;
    let eif_a1: Vec<u8> = [
        &b"CCTCGCTGCCGCTGCCGA"[..],
        &b"CCTCGCTGTGCCGCTGCCGA"[..],
        &b"CCTCGCTGCCGCTGCCGA"[..],
        &b"CCTCGCTGTGCCGCTGCCGA".repeat(4),
    ]
    .concat();
    let mut eif_a2 = b"CCTCGCTGCCGCTGCCGACCTCGCTGTGCCGCTGCCGA".to_vec();
    eif_a2.extend_from_slice(&b"CCTCGCTGCGCCGCTGCCGA".repeat(32));
    eif_a2.extend_from_slice(b"CCTCGCTGTGCCGCTGCCGA");
    let eif_win = build_window(eif, &eif_a1, 2_000, 101)?;
    let mut eif_reads = Vec::new();
    sample_short_haplotype_pairs(&mut eif_reads, &eif_win, &eif_a1, "eif1", (150, 400, 18));
    sample_short_haplotype_pairs(&mut eif_reads, &eif_win, &eif_a2, "eif2", (150, 400, 18));
    let call = genotype_locus(
        &eif_win.locus,
        &eif_win.ref_ctx,
        &eif_reads,
        &GenotypeConfig::default(),
        None,
    );
    assert!(call.read_counts.anchored_irr > 0 && call.read_counts.paired_irr > 0);
    assert_eq!(call.alleles[0].repcn, 7);
    assert!((28..=42).contains(&call.alleles[1].repcn));
    Ok(())
}

fn assert_hoxd13_degenerate_irr(hox_path: &Path) -> TestResult {
    let hox = load_pack_json(&fs::read_to_string(hox_path)?, "hg38")?;
    let hox_a1 = [
        &b"GCG".repeat(4)[..],
        b"GCA",
        &b"GCG".repeat(2)[..],
        b"GCT",
        &b"GCG".repeat(5)[..],
        b"GCAGCC",
    ]
    .concat();
    let hox_a2 = [&b"GCGGCAGCGGCTGCGGCG".repeat(29)[..], b"GCGGCGGCAGCC"].concat();
    let hox_win = build_window(hox, &hox_a1, 2_000, 202)?;
    let mut hox_reads = Vec::new();
    sample_short_haplotype_pairs(&mut hox_reads, &hox_win, &hox_a1, "hox1", (150, 400, 18));
    sample_short_haplotype_pairs(&mut hox_reads, &hox_win, &hox_a2, "hox2", (150, 400, 18));
    let call = genotype_locus(
        &hox_win.locus,
        &hox_win.ref_ctx,
        &hox_reads,
        &GenotypeConfig::default(),
        None,
    );
    assert!(call.read_counts.anchored_irr > 0 && call.read_counts.paired_irr > 0);
    assert_eq!(call.alleles[0].repcn, 15);
    assert!((150..=210).contains(&call.alleles[1].repcn));
    Ok(())
}

fn assert_muc1_short_subharmonic_irr(muc_path: &Path) -> TestResult {
    let muc1 = load_pack_json(&fs::read_to_string(muc_path)?, "hg38")?;
    let a1 = muc1_ref_allele_wt(&muc1, 18);
    let a2 = muc1_ref_allele_wt(&muc1, 42);
    let sub20 = a2[300..320].repeat(8)[..150].to_vec();
    let win = build_window(muc1, &a1, 2_000, 303)?;
    let mut reads = Vec::new();
    sample_short_haplotype_pairs(&mut reads, &win, &a1, "muc1", (150, 420, 18));
    sample_short_haplotype_pairs(&mut reads, &win, &a2, "muc2", (150, 420, 18));
    for i in 0..6 {
        let mut p = fr_pair(
            format!("sub20_{i}").as_bytes(),
            (sub20.clone(), -1, 0),
            (sub20.clone(), -1),
        );
        mark_pure_repeat_mate(&mut p[0], true, true, -1);
        mark_pure_repeat_mate(&mut p[1], true, true, -1);
        reads.extend(p);
    }
    let call = genotype_locus(
        &win.locus,
        &win.ref_ctx,
        &reads,
        &GenotypeConfig::default(),
        None,
    );
    assert!(call.read_counts.anchored_irr > 0 && call.read_counts.paired_irr >= 10);
    assert!(call.biallelic_ridge);
    assert!(call.alleles[0].repcn + call.alleles[1].repcn >= 50);
    assert!(call.alleles[1].ci_hi >= 42);
    Ok(())
}

#[test]
fn short_opposite_flank_rescue_and_partial_flank_leakage_guard() -> TestResult {
    let specs = parse_trgt_catalog("chr3\t2000\t2030\tID=SCA7_LIKE;MOTIFS=CAG;STRUC=(CAG)n\n")?;
    let mut win = build_window(specs[0].clone(), &b"CAG".repeat(10), 2_000, 505)?;
    win.right_flank[..9].copy_from_slice(b"GCCGCCGCC");
    let raw = [
        win.left_flank.as_slice(),
        &b"CAG".repeat(10),
        &win.right_flank,
    ]
    .concat();
    win.ref_ctx = LocusRefContext::from_window(&win.locus, 0, &raw)?;

    let mut reads = Vec::new();
    sample_short_haplotype_pairs(&mut reads, &win, &b"CAG".repeat(10), "s1", (150, 400, 22));
    let enc_37 = [
        &win.left_flank[win.left_flank.len() - 32..],
        &b"CAG".repeat(37),
        &win.right_flank[..7],
    ]
    .concat();
    let mate_r2 = win.right_flank[180..330].to_vec();
    for i in 0..8 {
        reads.extend(fr_pair(
            format!("resc_{i}").as_bytes(),
            (enc_37.clone(), 1_968, 362),
            (mate_r2.clone(), 2_210),
        ));
    }
    let call = genotype_locus(
        &win.locus,
        &win.ref_ctx,
        &reads,
        &GenotypeConfig::default(),
        None,
    );
    assert_eq!(call.alleles[0].repcn, 10);
    assert_eq!(call.alleles[1].repcn, 37);

    assert_partial_flank_trim_prevents_inflation()
}

fn assert_partial_flank_trim_prevents_inflation() -> TestResult {
    let specs = parse_trgt_catalog("chr4\t2000\t2045\tID=HTT_TRIM;MOTIFS=CAG;STRUC=(CAG)n\n")?;
    let mut win = build_window(specs[0].clone(), &b"CAG".repeat(15), 2_000, 606)?;
    let lf_len = win.left_flank.len();
    win.left_flank[lf_len - 6..].copy_from_slice(b"CAGCAG");
    let raw = [
        win.left_flank.as_slice(),
        &b"CAG".repeat(15),
        &win.right_flank,
    ]
    .concat();
    win.ref_ctx = LocusRefContext::from_window(&win.locus, 0, &raw)?;

    let mut reads = Vec::new();
    sample_short_haplotype_pairs(&mut reads, &win, &b"CAG".repeat(15), "hom", (150, 400, 22));
    let part_seq = [
        &win.left_flank[lf_len - 6..],
        &b"CAG".repeat(15),
        &win.right_flank[..99],
    ]
    .concat();
    let mate = win.right_flank[190..340].to_vec();
    for i in 0..8 {
        reads.extend(fr_pair(
            format!("leak_{i}").as_bytes(),
            (part_seq.clone(), 1_994, 391),
            (mate.clone(), 2_235),
        ));
    }
    let call = genotype_locus(
        &win.locus,
        &win.ref_ctx,
        &reads,
        &GenotypeConfig::default(),
        None,
    );
    assert_eq!(call.alleles[0].repcn, 15);
    assert_eq!(call.alleles[1].repcn, 15);
    Ok(())
}

#[test]
fn regime2_disjoint_rate_sum_ridge_cis_and_parallel_irr_deconv() -> TestResult {
    let specs = parse_trgt_catalog("chr9\t2000\t2060\tID=REG2;MOTIFS=CAG;STRUC=(CAG)n\n")?;
    let win = build_window(specs[0].clone(), &b"CAG".repeat(20), 2_000, 707)?;
    let mut reg2_reads = Vec::new();
    sample_short_haplotype_pairs(
        &mut reg2_reads,
        &win,
        &b"CAG".repeat(20),
        "r2a",
        (150, 380, 16),
    );
    sample_short_haplotype_pairs(
        &mut reg2_reads,
        &win,
        &b"CAG".repeat(70),
        "r2b",
        (150, 380, 16),
    );
    let reg2_call = genotype_locus(
        &win.locus,
        &win.ref_ctx,
        &reg2_reads,
        &GenotypeConfig::default(),
        None,
    );
    assert_eq!(reg2_call.alleles[0].repcn, 20);
    assert!((62..=78).contains(&reg2_call.alleles[1].repcn));

    assert_supra_fragment_ridge_cis(&win);
    assert_parallel_deconv_determinism(&win);
    Ok(())
}

fn assert_supra_fragment_ridge_cis(win: &TestWindow) {
    let mut ridge_reads = Vec::new();
    sample_short_haplotype_pairs(
        &mut ridge_reads,
        win,
        &b"CAG".repeat(180),
        "rda",
        (150, 400, 18),
    );
    sample_short_haplotype_pairs(
        &mut ridge_reads,
        win,
        &b"CAG".repeat(320),
        "rdb",
        (150, 400, 18),
    );
    let ridge_call = genotype_locus(
        &win.locus,
        &win.ref_ctx,
        &ridge_reads,
        &GenotypeConfig::default(),
        None,
    );
    assert!(ridge_call.biallelic_ridge);
    assert!(ridge_call.alleles[0].ci_lo <= 180 && 180 <= ridge_call.alleles[0].ci_hi);
    assert!(ridge_call.alleles[1].ci_lo <= 320 && 320 <= ridge_call.alleles[1].ci_hi);
    assert!(ridge_call.alleles[1].ci_hi > ridge_call.alleles[1].repcn + 40);
}

fn assert_parallel_deconv_determinism(win: &TestWindow) {
    let mut big_reads = Vec::new();
    sample_short_haplotype_pairs(
        &mut big_reads,
        win,
        &b"CAG".repeat(20),
        "bga",
        (150, 400, 18),
    );
    sample_short_haplotype_pairs(
        &mut big_reads,
        win,
        &b"CAG".repeat(240),
        "bgb",
        (150, 400, 18),
    );
    let mut small_reads = Vec::new();
    sample_short_haplotype_pairs(
        &mut small_reads,
        win,
        &b"CAG".repeat(20),
        "sma",
        (150, 400, 18),
    );
    sample_short_haplotype_pairs(
        &mut small_reads,
        win,
        &b"CAG".repeat(20),
        "smb",
        (150, 400, 18),
    );

    let mut l2 = win.locus.clone();
    "REG2_SMALL".clone_into(&mut l2.id);
    let inputs = [
        LocusHarvestInput {
            locus: &win.locus,
            ref_ctx: &win.ref_ctx,
            reads: &big_reads,
        },
        LocusHarvestInput {
            locus: &l2,
            ref_ctx: &win.ref_ctx,
            reads: &small_reads,
        },
    ];
    let mut pool = GlobalIrrPool::default();
    pool.counts_by_motif.insert(canonical_motif(b"CAG"), 60);
    let cfg = GenotypeConfig::default();
    let alloc1 = deconvolve_global_irr_pool(&inputs, &cfg, &pool);
    let alloc2 = deconvolve_global_irr_pool(&inputs, &cfg, &pool);
    assert_eq!(alloc1, alloc2);
    let key = canonical_motif(b"CAG");
    let big_alloc = alloc1[0].get(&key).copied().unwrap_or(0);
    let small_alloc = alloc1[1].get(&key).copied().unwrap_or(0);
    assert!(big_alloc > 10 * small_alloc.max(1));
}

#[test]
fn repeat_homologous_flank_suffix_does_not_false_anchor_interior_irr() -> TestResult {
    let unit = b"CCTCGCTGCCGCTGCCGA";
    let loci = parse_trgt_catalog(
        "chr1\t2000\t2180\tID=EIF;MOTIFS=CCTCGCTGCCGCTGCCGA;STRUC=(CCTCGCTGCCGCTGCCGA)n\n",
    )?;
    let mut left_flank = synth_flank(1_988, 0xE1F4_A301);
    left_flank.extend_from_slice(&unit[6..]); // 12-bp repeat suffix on left_flank!
    let right_flank = synth_flank(2_000, 0xE1F4_A302);
    let ref_rep = unit.repeat(10);
    let mut locus = loci[0].clone();
    locus.start0 = 2_000;
    locus.end = u64::try_from(2_000 + ref_rep.len())?;
    let raw = [
        left_flank.as_slice(),
        ref_rep.as_slice(),
        right_flank.as_slice(),
    ]
    .concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &raw)?;
    let win = TestWindow {
        locus,
        ref_ctx,
        left_flank,
        right_flank,
    };

    let mut reads = Vec::new();
    sample_short_haplotype_pairs(&mut reads, &win, &unit.repeat(10), "h0", (150, 420, 20));
    sample_short_haplotype_pairs(&mut reads, &win, &unit.repeat(19), "h1", (150, 420, 20));
    let interior_seq = [&unit[6..], &unit.repeat(8)[..138]].concat();
    let bogus = fr_pair(
        b"homol_irr",
        (interior_seq.clone(), 2_000 - 12, 300),
        (revcomp_bytes(&interior_seq), 2_020),
    );
    reads.extend(bogus);

    let call = genotype_locus(
        &win.locus,
        &win.ref_ctx,
        &reads,
        &GenotypeConfig::default(),
        None,
    );
    let (a0, a1) = (call.alleles[0].repcn, call.alleles[1].repcn);
    assert!(a0.abs_diff(10) <= 1, "expected short ~10, got {a0}/{a1}");
    assert!(a1.abs_diff(19) <= 3, "expected long ~19, got {a0}/{a1}");
    Ok(())
}
