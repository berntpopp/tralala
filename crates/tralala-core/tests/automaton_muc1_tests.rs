//! Integration tests for VNTR unit-Viterbi (`MUC1`, `PRNP`, `EIF4A3`) and `FrameshiftIndex`.

use std::collections::BTreeMap;
use std::error::Error;
use std::fs;
use std::path::Path;

use tralala_core::automaton::{
    ConsensusRead, DecompScratch, FrameshiftConfig, FrameshiftFragment, FrameshiftIndex,
    build_motif_guided_consensus, decompose_slice, decompose_slice_pruned,
    unit_viterbi::myers64_global_dist,
};
use tralala_core::catalog::{CompiledSegment, LocusSpec, load_pack_json};
use tralala_core::seq::revcomp_bytes;
use tralala_core::simd::build_peq64;

type TestResult = Result<(), Box<dyn Error>>;

const PACKS_DIR: &str = "/home/bernt-popp/development/tralala-sim/packs";

fn load_vntr_pack(name: &str) -> Result<Option<LocusSpec>, Box<dyn Error>> {
    let p = Path::new(PACKS_DIR).join(name).join("pack.json");
    if !p.exists() {
        return Ok(None);
    }
    let json = fs::read_to_string(p)?;
    Ok(Some(load_pack_json(&json, "hg38")?))
}

fn unit_map_pack_space(locus: &LocusSpec) -> BTreeMap<String, Vec<u8>> {
    let mut map = BTreeMap::new();
    for seg in &locus.branches[0].segments {
        if let CompiledSegment::Repeat { units, .. } = seg {
            for u in units {
                map.insert(u.symbol.clone(), u.seq.clone());
            }
        }
    }
    map
}

/// Builds a canonical Wenzel-motif MUC1 haplotype of `total_units` (`>= 10`) on the `+` ref strand.
fn build_muc1_haplotype_ref_plus(
    muc1: &LocusSpec,
    umap: &BTreeMap<String, Vec<u8>>,
    total_units: usize,
    dup_c_at_1based: Option<usize>,
) -> Result<Vec<u8>, Box<dyn Error>> {
    let prefix = ["1", "2", "3", "4", "A", "B"];
    let suffix = ["6", "7", "8", "9"];
    let mid_len = total_units - prefix.len() - suffix.len();
    let cycle = ["X", "A", "X", "B", "X", "C", "X", "D"];

    let mut symbols: Vec<&str> = Vec::with_capacity(total_units);
    symbols.extend_from_slice(&prefix);
    for i in 0..mid_len {
        symbols.push(cycle[i % cycle.len()]);
    }
    symbols.extend_from_slice(&suffix);

    let dup_c = muc1
        .variants
        .iter()
        .find(|v| v.id == "dupC")
        .ok_or("missing dupC")?;

    let mut pack_seq = Vec::with_capacity(total_units * 60 + 1);
    for (idx0, sym) in symbols.iter().enumerate() {
        if dup_c_at_1based == Some(idx0 + 1) {
            let mut_u = dup_c.apply_to_unit(&umap["X"])?;
            pack_seq.extend_from_slice(&mut_u);
        } else {
            pack_seq.extend_from_slice(&umap[*sym]);
        }
    }
    Ok(revcomp_bytes(&pack_seq))
}

struct ReadArena {
    ids: Vec<Vec<u8>>,
    seqs: Vec<Vec<u8>>,
    quals: Vec<Vec<u8>>,
    is_rev: Vec<bool>,
}

impl ReadArena {
    fn new() -> Self {
        Self {
            ids: Vec::new(),
            seqs: Vec::new(),
            quals: Vec::new(),
            is_rev: Vec::new(),
        }
    }

    fn tile_haplotype(&mut self, hap_ref_plus: &[u8], tag: &str, step_bp: usize, q: u8) {
        self.tile_with_strand_mode(hap_ref_plus, tag, (step_bp, q), None);
    }

    fn tile_with_strand_mode(
        &mut self,
        hap_ref_plus: &[u8],
        tag: &str,
        step_and_q: (usize, u8),
        forced_rev: Option<bool>,
    ) {
        let (step_bp, q) = step_and_q;
        let read_len = 150_usize;
        if hap_ref_plus.len() < read_len {
            return;
        }
        let mut idx = 0_usize;
        let mut pos = 0_usize;
        while pos + read_len <= hap_ref_plus.len() {
            let is_r = forced_rev.unwrap_or((idx & 1) == 1);
            let slice = &hap_ref_plus[pos..pos + read_len];
            let seq = if is_r {
                revcomp_bytes(slice)
            } else {
                slice.to_vec()
            };
            self.ids.push(format!("{tag}_{idx}").into_bytes());
            self.seqs.push(seq);
            self.quals.push(vec![q; read_len]);
            self.is_rev.push(is_r);
            idx += 1;
            pos += step_bp;
        }
    }

    fn as_fragments(&self) -> Vec<FrameshiftFragment<'_>> {
        (0..self.ids.len())
            .map(|i| FrameshiftFragment {
                fragment_id: &self.ids[i],
                seq: &self.seqs[i],
                quals: &self.quals[i],
                is_reverse: self.is_rev[i],
            })
            .collect()
    }
}

#[test]
fn myers64_global_distance_matches_exact_edits() -> TestResult {
    let pat = b"ACGTACGTACGTACGTACGT";
    let peq = build_peq64(pat)?;
    assert_eq!(myers64_global_dist(&peq, pat.len(), pat), 0);

    let mut ins1 = pat.to_vec();
    ins1.insert(10, b'C');
    assert_eq!(myers64_global_dist(&peq, pat.len(), &ins1), 1);

    let mut del2 = pat.to_vec();
    del2.drain(4..6);
    assert_eq!(myers64_global_dist(&peq, pat.len(), &del2), 2);
    Ok(())
}

#[test]
fn prnp_24bp_and_eif4a3_mixed_vntr_decomposition() -> TestResult {
    let mut scratch = DecompScratch::new();
    if let Some(prnp) = load_vntr_pack("CJD_PRNP")? {
        // R1 (fixed, uncounted) + R2*2 + R3 (body=3) + R4 (fixed, counted=1) => repcn == 4!
        let mut hg38_ref = b"CCTCAGGGCGGTGGTGGCTGGGGGCAG".to_vec();
        hg38_ref.extend_from_slice(&b"CCTCATGGTGGTGGCTGGGGGCAG".repeat(2));
        hg38_ref.extend_from_slice(b"CCCCATGGTGGTGGCTGGGGACAG");
        hg38_ref.extend_from_slice(b"CCTCATGGTGGTGGCTGGGGTCAA");
        let res = decompose_slice(&prnp, &hg38_ref, None, false, &mut scratch);
        assert_eq!(res.repcn, 4);
        assert_eq!(res.segment_counts, vec![0, 3, 1]);
        assert!((res.purity - 1.0).abs() < 1e-9);
    }

    if let Some(eif4a3) = load_vntr_pack("RCPS_EIF4A3")? {
        // B A | B (A)3 | A => 7 total mixed 18/20-nt units on hg38!
        let u_a = b"CCTCGCTGTGCCGCTGCCGA";
        let u_b = b"CCTCGCTGCCGCTGCCGA";
        let mut allele = Vec::new();
        allele.extend_from_slice(u_b);
        allele.extend_from_slice(u_a);
        allele.extend_from_slice(u_b);
        allele.extend_from_slice(&u_a.repeat(3));
        allele.extend_from_slice(u_a);
        let res = decompose_slice(&eif4a3, &allele, None, false, &mut scratch);
        assert_eq!(res.branch_id, "default");
        assert_eq!(res.repcn, 7);
        assert!((res.purity - 1.0).abs() < 1e-9);
    }
    Ok(())
}

#[test]
fn muc1_60bp_unit_viterbi_and_long_read_dupc_decomposition() -> TestResult {
    let Some(muc1) = load_vntr_pack("ADTKD_MUC1")? else {
        return Ok(());
    };
    let umap = unit_map_pack_space(&muc1);
    let mut scratch = DecompScratch::new();

    let wt_40 = build_muc1_haplotype_ref_plus(&muc1, &umap, 40, None)?;
    assert_eq!(wt_40.len(), 2_400);
    let res_wt = decompose_slice(&muc1, &wt_40, None, false, &mut scratch);
    assert_eq!(res_wt.repcn, 40);
    assert!((res_wt.purity - 1.0).abs() < 1e-9);
    assert_eq!(res_wt.detected_variants.len(), 0);

    let mut_40 = build_muc1_haplotype_ref_plus(&muc1, &umap, 40, Some(19))?;
    assert_eq!(mut_40.len(), 2_401);
    let res_mut = decompose_slice(&muc1, &mut_40, None, false, &mut scratch);
    assert_eq!(res_mut.repcn, 40);
    assert!((res_mut.purity - 1.0).abs() < 1e-9);
    assert_eq!(res_mut.detected_variants.len(), 1);
    assert_eq!(res_mut.detected_variants[0].variant_id, "dupC");
    assert_eq!(res_mut.detected_variants[0].unit_index_1based, 19);
    assert!(res_mut.detected_variants[0].is_pathogenic);

    let q = vec![35_u8; mut_40.len()];
    let mut noisy = mut_40.clone();
    noisy[500] ^= b'A' ^ b'C';
    let mut q_noisy = q.clone();
    q_noisy[500] = 7;
    let reads = [
        ConsensusRead {
            seq_ref_plus: &mut_40,
            quals_ref_plus: Some(&q),
        },
        ConsensusRead {
            seq_ref_plus: &mut_40,
            quals_ref_plus: Some(&q),
        },
        ConsensusRead {
            seq_ref_plus: &noisy,
            quals_ref_plus: Some(&q_noisy),
        },
    ];
    let cons = build_motif_guided_consensus(&muc1, 0, 40, &reads, &mut scratch)?;
    assert_eq!(cons.seq_ref_plus, mut_40);
    Ok(())
}

#[test]
fn muc1_frameshift_heterozygous_40_40_and_40_90() -> TestResult {
    let Some(muc1) = load_vntr_pack("ADTKD_MUC1")? else {
        return Ok(());
    };
    let umap = unit_map_pack_space(&muc1);
    let fs_index = FrameshiftIndex::compile(&muc1).ok_or("compile MUC1 FrameshiftIndex")?;
    let cfg = FrameshiftConfig::default();

    let wt_40 = build_muc1_haplotype_ref_plus(&muc1, &umap, 40, None)?;
    let wt_90 = build_muc1_haplotype_ref_plus(&muc1, &umap, 90, None)?;
    let mut_40 = build_muc1_haplotype_ref_plus(&muc1, &umap, 40, Some(19))?;

    let mut arena_40_40 = ReadArena::new();
    arena_40_40.tile_haplotype(&mut_40, "h1", 5, 35);
    arena_40_40.tile_haplotype(&wt_40, "h2", 5, 35);
    let call_40 = fs_index
        .call_frameshift(&arena_40_40.as_fragments(), 2, &cfg)
        .ok_or("missed dupC on 40/40")?;
    assert_eq!(call_40.variant_name, "dupC");
    assert_eq!(call_40.copy_state, 1);
    assert!(call_40.is_frameshift_pathogenic);
    let vcf_fs = call_40.format_vcf_fs();
    assert!(vcf_fs.starts_with("dupC|"));
    assert!(!vcf_fs.contains(':'));

    let mut arena_40_90 = ReadArena::new();
    arena_40_90.tile_haplotype(&mut_40, "h1", 5, 35);
    arena_40_90.tile_haplotype(&wt_90, "h2", 5, 35);
    let call_90 = fs_index
        .call_frameshift(&arena_40_90.as_fragments(), 2, &cfg)
        .ok_or("missed dupC on 40/90")?;
    assert_eq!(call_90.variant_name, "dupC");
    assert_eq!(call_90.copy_state, 1);
    Ok(())
}

#[test]
fn muc1_frameshift_homozygous_m2_and_strand_bias_filter() -> TestResult {
    let Some(muc1) = load_vntr_pack("ADTKD_MUC1")? else {
        return Ok(());
    };
    let umap = unit_map_pack_space(&muc1);
    let fs_index = FrameshiftIndex::compile(&muc1).ok_or("compile MUC1 FrameshiftIndex")?;
    let cfg = FrameshiftConfig::default();
    let mut_40 = build_muc1_haplotype_ref_plus(&muc1, &umap, 40, Some(19))?;
    let wt_40 = build_muc1_haplotype_ref_plus(&muc1, &umap, 40, None)?;

    // Homozygous m = 2 (`mut_40 / mut_40`) -> copy_state == 2
    let mut arena_hom = ReadArena::new();
    arena_hom.tile_haplotype(&mut_40, "m1", 5, 35);
    arena_hom.tile_haplotype(&mut_40, "m2", 5, 35);
    let call_hom = fs_index
        .call_frameshift(&arena_hom.as_fragments(), 2, &cfg)
        .ok_or("missed homozygous dupC")?;
    assert_eq!(call_hom.variant_name, "dupC");
    assert_eq!(call_hom.copy_state, 2);

    // Strand-biased mutant support (all forward strand, 0 reverse) -> rejected!
    let mut arena_sb = ReadArena::new();
    arena_sb.tile_with_strand_mode(&mut_40, "sb_mut", (5, 35), Some(false));
    arena_sb.tile_haplotype(&wt_40, "wt", 5, 35);
    assert!(
        fs_index
            .call_frameshift(&arena_sb.as_fragments(), 2, &cfg)
            .is_none()
    );
    Ok(())
}

#[test]
fn muc1_frameshift_rejects_pcr_stutter_and_lowq_mates() -> TestResult {
    let Some(muc1) = load_vntr_pack("ADTKD_MUC1")? else {
        return Ok(());
    };
    let umap = unit_map_pack_space(&muc1);
    let fs_index = FrameshiftIndex::compile(&muc1).ok_or("compile MUC1 FrameshiftIndex")?;
    let cfg = FrameshiftConfig::default();

    let wt_40 = build_muc1_haplotype_ref_plus(&muc1, &umap, 40, None)?;
    let wt_90 = build_muc1_haplotype_ref_plus(&muc1, &umap, 90, None)?;
    let mut_40 = build_muc1_haplotype_ref_plus(&muc1, &umap, 40, Some(19))?;

    let mut arena_slip = ReadArena::new();
    arena_slip.tile_haplotype(&wt_40, "wt1", 5, 35);
    arena_slip.tile_haplotype(&wt_90, "wt2", 5, 35);
    inject_pcr_homopolymer_stutter(&umap, &mut arena_slip);
    assert!(
        fs_index
            .call_frameshift(&arena_slip.as_fragments(), 2, &cfg)
            .is_none()
    );

    // Overlapping mate quality rule (`Opus C4`): q1=15 + q2=15 MUST use max(15,15)=15 < 25!
    let mut arena_lowq = ReadArena::new();
    arena_lowq.tile_haplotype(&wt_40, "wt1", 5, 35);
    arena_lowq.tile_haplotype(&wt_40, "wt2", 5, 35);
    let mut_window = &mut_40[19 * 60..19 * 60 + 150];
    for idx in 0..30 {
        let fid = format!("lowq_pair_{idx}").into_bytes();
        arena_lowq.ids.push(fid.clone());
        arena_lowq.seqs.push(mut_window.to_vec());
        arena_lowq.quals.push(vec![15_u8; 150]);
        arena_lowq.is_rev.push(false);

        arena_lowq.ids.push(fid);
        arena_lowq.seqs.push(revcomp_bytes(mut_window));
        arena_lowq.quals.push(vec![15_u8; 150]);
        arena_lowq.is_rev.push(true);
    }
    assert!(
        fs_index
            .call_frameshift(&arena_lowq.as_fragments(), 2, &cfg)
            .is_none()
    );
    Ok(())
}

fn inject_pcr_homopolymer_stutter(umap: &BTreeMap<String, Vec<u8>>, arena: &mut ReadArena) {
    let mut x_plus = umap["X"].clone();
    x_plus.insert(59, b'C');
    x_plus.extend_from_slice(&umap["A"]);
    let slip_plus_ref = revcomp_bytes(&x_plus);

    let mut x_minus = umap["X"].clone();
    x_minus.remove(58);
    x_minus.extend_from_slice(&umap["A"]);
    let slip_minus_ref = revcomp_bytes(&x_minus);

    for i in 0..22 {
        arena.ids.push(format!("slip_plus_{i}").into_bytes());
        let is_r = (i & 1) == 1;
        let s = if is_r {
            revcomp_bytes(&slip_plus_ref)
        } else {
            slip_plus_ref.clone()
        };
        arena.seqs.push(s);
        arena.quals.push(vec![35_u8; slip_plus_ref.len()]);
        arena.is_rev.push(is_r);
    }
    for i in 0..30 {
        arena.ids.push(format!("slip_minus_{i}").into_bytes());
        arena.seqs.push(slip_minus_ref.clone());
        arena.quals.push(vec![35_u8; slip_minus_ref.len()]);
        arena.is_rev.push((i & 1) == 1);
    }
}

#[test]
fn vntr_partial_mid_unit_exit_empty_consensus_and_reverse_pruning() -> TestResult {
    let mut scratch = DecompScratch::new();
    if let Some(muc1) = load_vntr_pack("ADTKD_MUC1")? {
        let umap = unit_map_pack_space(&muc1);
        // 2 full 60-bp units + 25-bp prefix of 3rd unit in pack space -> orient back to ref+
        let mut pack_partial = umap["1"].clone();
        pack_partial.extend_from_slice(&umap["2"]);
        pack_partial.extend_from_slice(&umap["3"][..25]);
        let ref_partial = revcomp_bytes(&pack_partial);
        let res = decompose_slice(&muc1, &ref_partial, None, true, &mut scratch);
        assert_eq!(res.repcn, 2);
        assert!(res.purity > 0.95);

        // Reverse-complement pruning on MUC1
        let rc_bad = revcomp_bytes(&ref_partial);
        assert!(
            decompose_slice_pruned(
                &muc1,
                &rc_bad,
                None,
                (true, res.ln_likelihood),
                &mut scratch
            )
            .is_none()
        );

        // Empty-read MUC1 consensus must pick highest start_ln unit ("1"), NEVER "bJ"!
        let empty_cons = build_motif_guided_consensus(&muc1, 0, 5, &[], &mut scratch)?;
        let unit1_ref = revcomp_bytes(&umap["1"]);
        assert_eq!(empty_cons.seq_ref_plus, unit1_ref.repeat(5));

        // Cached OnceLock FrameshiftIndex returns identical reference across calls
        let idx_a = muc1.frameshift_index().ok_or("missing cached MUC1 index")?;
        let idx_b = muc1.frameshift_index().ok_or("missing cached MUC1 index")?;
        assert!(std::ptr::eq(idx_a, idx_b));
    }

    if let Some(eif4a3) = load_vntr_pack("RCPS_EIF4A3")? {
        let umap = unit_map_pack_space(&eif4a3);
        let mut pack_part = umap["B"].clone();
        pack_part.extend_from_slice(&umap["A"]);
        pack_part.extend_from_slice(&umap["B"]);
        pack_part.extend_from_slice(&umap["A"][..9]);
        let ref_part = revcomp_bytes(&pack_part);
        let res = decompose_slice(&eif4a3, &ref_part, None, true, &mut scratch);
        assert_eq!(res.repcn, 3);
    }
    Ok(())
}

#[test]
fn muc1_frameshift_excludes_benign_inframe_variant() -> TestResult {
    let Some(muc1) = load_vntr_pack("ADTKD_MUC1")? else {
        return Ok(());
    };
    let umap = unit_map_pack_space(&muc1);
    let fs_index = muc1.frameshift_index().ok_or("missing cached MUC1 index")?;
    let cfg = FrameshiftConfig::default();
    let wt_40 = build_muc1_haplotype_ref_plus(&muc1, &umap, 40, None)?;

    let benign_var = muc1
        .variants
        .iter()
        .find(|v| v.id == "insCCC_benign")
        .ok_or("missing insCCC_benign")?;
    let mut pack_benign = Vec::new();
    for sym in ["1", "2", "3", "4", "A", "B", "X", "A", "6", "7", "8", "9"] {
        if sym == "X" {
            pack_benign.extend_from_slice(&benign_var.apply_to_unit(&umap["X"])?);
        } else {
            pack_benign.extend_from_slice(&umap[sym]);
        }
    }
    let ref_benign = revcomp_bytes(&pack_benign);
    let mut arena_ben = ReadArena::new();
    arena_ben.tile_haplotype(&ref_benign, "ben", 5, 35);
    arena_ben.tile_haplotype(&wt_40, "wt", 5, 35);
    assert_eq!(
        fs_index.call_all_frameshifts(&arena_ben.as_fragments(), 2, &cfg),
        Vec::new()
    );
    Ok(())
}

#[test]
fn muc1_frameshift_filters_truseq_and_nextera_adapter_readthrough() -> TestResult {
    let Some(muc1) = load_vntr_pack("ADTKD_MUC1")? else {
        return Ok(());
    };
    let umap = unit_map_pack_space(&muc1);
    let fs_index = muc1.frameshift_index().ok_or("missing cached MUC1 index")?;
    let cfg = FrameshiftConfig::default();
    let wt_40 = build_muc1_haplotype_ref_plus(&muc1, &umap, 40, None)?;

    let dup_c = muc1
        .variants
        .iter()
        .find(|v| v.id == "dupC")
        .ok_or("missing dupC")?;
    let mut dupc_dimer_pack = dup_c.apply_to_unit(&umap["X"])?;
    dupc_dimer_pack.extend_from_slice(&umap["A"]);
    let dupc_ref = revcomp_bytes(&dupc_dimer_pack);

    let mut arena_adp = ReadArena::new();
    arena_adp.tile_haplotype(&wt_40, "wt1", 5, 35);
    arena_adp.tile_haplotype(&wt_40, "wt2", 5, 35);
    for i in 0..30 {
        let is_r = (i & 1) == 1;
        let mut read = wt_40[..70].to_vec();
        let adapter: &[u8] = if (i & 2) == 0 {
            b"AGATCGGAAGAGC"
        } else {
            b"CTGTCTCTTATACACATCT"
        };
        read.extend_from_slice(adapter);
        read.extend_from_slice(&dupc_ref[..65]);
        let oriented = if is_r { revcomp_bytes(&read) } else { read };
        let rlen = oriented.len();
        arena_adp.ids.push(format!("adp_{i}").into_bytes());
        arena_adp.seqs.push(oriented);
        arena_adp.quals.push(vec![35_u8; rlen]);
        arena_adp.is_rev.push(is_r);
    }
    assert_eq!(
        fs_index.call_frameshift(&arena_adp.as_fragments(), 2, &cfg),
        None
    );
    Ok(())
}
