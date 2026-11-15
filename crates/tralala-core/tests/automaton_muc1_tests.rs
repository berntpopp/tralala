//! Integration tests for VNTR unit-Viterbi (`MUC1`, `PRNP`, `EIF4A3`).

use std::collections::BTreeMap;
use std::error::Error;
use std::fs;
use std::path::PathBuf;

use tralala_core::automaton::{
    ConsensusRead, DecompScratch, build_motif_guided_consensus, decompose_slice,
    unit_viterbi::myers64_global_dist,
};
use tralala_core::catalog::{CompiledSegment, LocusSpec, load_pack_json};
use tralala_core::seq::revcomp_bytes;
use tralala_core::simd::build_peq64;

type TestResult = Result<(), Box<dyn Error>>;

fn packs_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../packs")
}

fn load_vntr_pack(name: &str) -> Result<LocusSpec, Box<dyn Error>> {
    let json = fs::read_to_string(packs_dir().join(name).join("pack.json"))?;
    Ok(load_pack_json(&json, "hg38")?)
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
    let prnp = load_vntr_pack("CJD_PRNP")?;
    // R1 (fixed, uncounted) + R2*2 + R3 (body=3) + R4 (fixed, counted=1) => repcn == 4!
    let mut hg38_ref = b"CCTCAGGGCGGTGGTGGCTGGGGGCAG".to_vec();
    hg38_ref.extend_from_slice(&b"CCTCATGGTGGTGGCTGGGGGCAG".repeat(2));
    hg38_ref.extend_from_slice(b"CCCCATGGTGGTGGCTGGGGACAG");
    hg38_ref.extend_from_slice(b"CCTCATGGTGGTGGCTGGGGTCAA");
    let res = decompose_slice(&prnp, &hg38_ref, None, false, &mut scratch);
    assert_eq!(res.repcn, 4);
    assert_eq!(res.segment_counts, vec![0, 3, 1]);
    assert!((res.purity - 1.0).abs() < 1e-9);

    let eif4a3 = load_vntr_pack("RCPS_EIF4A3")?;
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
    Ok(())
}

#[test]
fn muc1_60bp_unit_viterbi_and_long_read_dupc_decomposition() -> TestResult {
    let muc1 = load_vntr_pack("ADTKD_MUC1")?;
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
fn vntr_partial_mid_unit_exit_empty_consensus_and_reverse_pruning() -> TestResult {
    let mut scratch = DecompScratch::new();
    let muc1 = load_vntr_pack("ADTKD_MUC1")?;
    let umap = unit_map_pack_space(&muc1);
    // 2 full 60-bp units + 25-bp prefix of 3rd unit in pack space -> orient back to ref+
    let mut pack_partial = umap["1"].clone();
    pack_partial.extend_from_slice(&umap["2"]);
    pack_partial.extend_from_slice(&umap["3"][..25]);
    let ref_partial = revcomp_bytes(&pack_partial);
    let res = decompose_slice(&muc1, &ref_partial, None, true, &mut scratch);
    assert_eq!(res.repcn, 2);
    assert!(res.purity > 0.95);

    // Empty-read MUC1 consensus must pick highest start_ln unit ("1"), NEVER "bJ"!
    let empty_cons = build_motif_guided_consensus(&muc1, 0, 5, &[], &mut scratch)?;
    let unit1_ref = revcomp_bytes(&umap["1"]);
    assert_eq!(empty_cons.seq_ref_plus, unit1_ref.repeat(5));

    // Cached OnceLock ShortRepeatMutIndex returns identical reference across calls
    let idx_a = muc1.repeat_mut_index().ok_or("missing cached MUC1 index")?;
    let idx_b = muc1.repeat_mut_index().ok_or("missing cached MUC1 index")?;
    assert!(std::ptr::eq(idx_a, idx_b));

    let eif4a3 = load_vntr_pack("RCPS_EIF4A3")?;
    let umap = unit_map_pack_space(&eif4a3);
    let mut pack_part = umap["B"].clone();
    pack_part.extend_from_slice(&umap["A"]);
    pack_part.extend_from_slice(&umap["B"]);
    pack_part.extend_from_slice(&umap["A"][..9]);
    let ref_part = revcomp_bytes(&pack_part);
    let res = decompose_slice(&eif4a3, &ref_part, None, true, &mut scratch);
    assert_eq!(res.repcn, 3);
    Ok(())
}
