//! Integration tests for STR/complex-locus decomposition, motif discovery, and consensus.

use std::error::Error;
use std::fs;
use std::path::PathBuf;

use tralala_core::automaton::{
    ConsensusRead, DecompScratch, assemble_pack_segments_to_ref_plus, build_motif_guided_consensus,
    decompose_slice, decompose_slice_for_branch, decompose_slice_with_branches,
    orient_slice_to_pack,
};
use tralala_core::catalog::{
    LocusSpec, load_pack_json, load_pack_json_with_ref, parse_trgt_catalog,
};
use tralala_core::rng::RngStream;
use tralala_core::seq::revcomp_bytes;

type TestResult = Result<(), Box<dyn Error>>;

fn packs_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../packs")
}

fn load_real_pack(name: &str, build: &str) -> Result<LocusSpec, Box<dyn Error>> {
    // REGION_ARX left the default packs in #33; a byte-identical copy of the sim's packs-region/.
    let region =
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/packs-region");
    let dir = if name == "REGION_ARX" {
        region
    } else {
        packs_dir()
    };
    let s = fs::read_to_string(dir.join(name).join("pack.json"))?;
    Ok(load_pack_json(&s, build)?)
}

#[test]
fn hd_htt_repcn_and_loss_of_interruption() -> TestResult {
    let htt = load_real_pack("HD_HTT", "hg38")?;
    let mut scratch = DecompScratch::new();

    // Canonical allele: (CAG)19 + CAACAGCCGCCA + (CCG)7 -> repcn MUST be 19 (NOT 30!)
    let mut canonical = b"CAG".repeat(19);
    canonical.extend_from_slice(b"CAACAGCCGCCA");
    canonical.extend_from_slice(&b"CCG".repeat(7));
    let res = decompose_slice(&htt, &canonical, None, false, &mut scratch);
    assert_eq!(res.branch_id, "default");
    assert_eq!(res.repcn, 19);
    assert_eq!(res.segment_counts, vec![19, 0, 7]);
    assert!((res.purity - 1.0).abs() < 1e-9);

    // Pathogenic loss of interruption: (CAG)19 + CAGCAGCCGCCA + (CCG)7
    let mut loi = b"CAG".repeat(19);
    loi.extend_from_slice(b"CAGCAGCCGCCA");
    loi.extend_from_slice(&b"CCG".repeat(7));
    let res_loi = decompose_slice(&htt, &loi, None, false, &mut scratch);
    assert_eq!(res_loi.branch_id, "loss_of_interruption");
    assert_eq!(res_loi.repcn, 19);
    assert!((res_loi.purity - 1.0).abs() < 1e-9);

    // Partial flank-truncated read ending mid-unit
    let mut partial = b"CAG".repeat(14);
    partial.extend_from_slice(b"CA");
    let res_part = decompose_slice(&htt, &partial, None, true, &mut scratch);
    assert_eq!(res_part.repcn, 14);
    assert!(res_part.purity > 0.95);
    Ok(())
}

#[test]
fn sca17_tbp_counted_fixed_spacers_vs_mid_lost() -> TestResult {
    let tbp = load_real_pack("SCA17_TBP", "hg38")?;
    let mut scratch = DecompScratch::new();

    // Canonical hg38 allele: 3 + 3 + 8 + 3 + 19 + 2 = 38
    let mut canonical = Vec::new();
    canonical.extend_from_slice(b"CAGCAGCAG");
    canonical.extend_from_slice(b"CAACAACAA");
    canonical.extend_from_slice(&b"CAG".repeat(8));
    canonical.extend_from_slice(b"CAACAGCAA");
    canonical.extend_from_slice(&b"CAG".repeat(19));
    canonical.extend_from_slice(b"CAACAG");
    let res = decompose_slice(&tbp, &canonical, None, false, &mut scratch);
    assert_eq!(res.branch_id, "default");
    assert_eq!(res.repcn, 38);
    assert!((res.purity - 1.0).abs() < 1e-9);

    // Mid-spacer lost allele with flanking polyQ blocks: 3 + 3 + 17 + 0 + 2 = 25
    let mut mid_lost_full = Vec::new();
    mid_lost_full.extend_from_slice(b"CAGCAGCAG");
    mid_lost_full.extend_from_slice(b"CAACAACAA");
    mid_lost_full.extend_from_slice(&b"CAG".repeat(17));
    mid_lost_full.extend_from_slice(b"CAACAG");
    let res_ml = decompose_slice(&tbp, &mid_lost_full, None, false, &mut scratch);
    assert_eq!(res_ml.branch_id, "mid_lost");
    assert_eq!(res_ml.repcn, 25);

    // Pure (CAG)17 tract -> selects mid_lost on pack AND spacer_lost on TRGT!
    let pure_cag17 = b"CAG".repeat(17);
    let res_pure = decompose_slice(&tbp, &pure_cag17, None, false, &mut scratch);
    assert_eq!(res_pure.branch_id, "mid_lost");
    assert_eq!(res_pure.repcn, 17);

    let trgt = parse_trgt_catalog(
        "chr6\t170561907\t170562021\tID=TBP;MOTIFS=CAG;STRUC=(CAG)nCAACAGCAA(CAG)n\n",
    )?;
    let res_trgt = decompose_slice(&trgt[0], &pure_cag17, None, false, &mut scratch);
    assert_eq!(res_trgt.branch_id, "spacer_lost");
    assert_eq!(res_trgt.repcn, 17);
    Ok(())
}

#[test]
fn canvas_rfc1_classes_and_dynamic_motif_discovery() -> TestResult {
    let rfc1 = load_real_pack("CANVAS_RFC1", "hg38")?;
    let mut scratch = DecompScratch::new();

    let benign = b"AAAAG".repeat(11);
    let r_ben = decompose_slice(&rfc1, &benign, None, false, &mut scratch);
    assert_eq!(r_ben.branch_id, "default");
    assert_eq!(r_ben.repcn, 11);

    let patho = b"AAGGG".repeat(50);
    let r_pat = decompose_slice(&rfc1, &patho, None, false, &mut scratch);
    assert_eq!(r_pat.branch_id, "AAGGG_exp");
    assert_eq!(r_pat.repcn, 50);

    let mut maori = b"AAAGG".repeat(12);
    maori.extend_from_slice(&b"AAGGG".repeat(30));
    maori.extend_from_slice(&b"AAAGG".repeat(5));
    let r_maori = decompose_slice(&rfc1, &maori, None, false, &mut scratch);
    assert_eq!(r_maori.branch_id, "maori_complex");
    assert_eq!(r_maori.repcn, 47);
    assert_eq!(r_maori.segment_counts, vec![12, 30, 5]);

    // Unlisted novel hexamer motif (ACAGAT)24 -> dynamic motif switch triggers (`Opus M4`)!
    let unlisted = b"ACAGAT".repeat(24);
    let r_nov = decompose_slice(&rfc1, &unlisted, None, false, &mut scratch);
    assert_eq!(r_nov.branch_idx, usize::MAX);
    assert!(r_nov.branch_id.starts_with("novel:"));
    assert_eq!(r_nov.repcn, 24);
    assert!((r_nov.purity - 1.0).abs() < 1e-9);
    Ok(())
}

#[test]
fn canvas_rfc1_random_noise_rejects_motif_switch() -> TestResult {
    let rfc1 = load_real_pack("CANVAS_RFC1", "hg38")?;
    let mut scratch = DecompScratch::new();
    let mut rng = RngStream::new(42, "RFC1_NOISE");
    let bases = *b"ACGT";
    let mut noise = Vec::with_capacity(120);
    for _ in 0..120 {
        let idx = usize::try_from(rng.below(4))?;
        noise.push(bases[idx]);
    }
    let r_noise = decompose_slice(&rfc1, &noise, None, false, &mut scratch);
    assert_ne!(r_noise.branch_idx, usize::MAX);
    Ok(())
}

#[test]
fn array_duplicate_choice_and_refgap_minus_strand() -> TestResult {
    let custom_pack = r#"{
      "schema": "tralala-locus-pack/1",
      "id": "SYNTH_MINUS",
      "chrom_class": "autosome",
      "unit_orientation": "gene",
      "identity": { "strand": "-" },
      "builds": { "hg38": { "chrom": "chr1", "start0": 1000, "end": 1050 } },
      "units": { "U1": "ATG", "U2": "GCA" },
      "segments": [
        { "id": "arr", "kind": "array", "units": ["U1", "U2", "U1"] },
        { "id": "gap", "kind": "reference", "builds": { "hg38": { "start0": 10, "end": 16 } } },
        { "id": "cho", "kind": "choice", "options": [
          { "sequence": "TTAA", "weight": 0.8 },
          { "sequence": "CCGG", "weight": 0.2 }
        ]}
      ],
      "allele_classes": [
        {
          "id": "dup_mid",
          "weight": 0.2,
          "duplicate": { "segment": "arr", "start": 2, "end": 3, "copies": 1 }
        }
      ]
    }"#;
    let mut fake_chr = vec![b'A'; 32];
    fake_chr[10..16].copy_from_slice(b"GCTAGC");
    let spec = load_pack_json_with_ref(custom_pack, "hg38", Some(&fake_chr))?;
    assert!(spec.orientation_flip);

    let segs_pack = vec![
        (b"ATGGCAATGGCAATG".to_vec(), false),
        (b"GCTAGC".to_vec(), true),
        (b"CCGG".to_vec(), false),
    ];
    let allele_ref_plus = assemble_pack_segments_to_ref_plus(&segs_pack, true);
    let mut obuf = Vec::new();
    let oriented = orient_slice_to_pack(&allele_ref_plus, true, &mut obuf);
    let mut expected_pack = b"ATGGCAATGGCAATG".to_vec();
    expected_pack.extend_from_slice(&revcomp_bytes(b"GCTAGC"));
    expected_pack.extend_from_slice(b"CCGG");
    assert_eq!(oriented, expected_pack.as_slice());

    let mut scratch = DecompScratch::new();
    let res = decompose_slice(&spec, &allele_ref_plus, None, false, &mut scratch);
    assert_eq!(res.branch_id, "dup_mid");
    assert_eq!(res.repcn, 5);
    assert!((res.purity - 1.0).abs() < 1e-9);
    Ok(())
}

#[test]
fn motif_guided_consensus_and_scratch_reuse_500_reads() -> TestResult {
    let htt = load_real_pack("HD_HTT", "hg38")?;
    let mut scratch = DecompScratch::new();
    let mut true_seq = b"CAG".repeat(20);
    true_seq.extend_from_slice(b"CAACAGCCGCCA");
    true_seq.extend_from_slice(&b"CCG".repeat(7));

    // Reuse single `DecompScratch` across 500 reads without issue
    for i in 0..500_u32 {
        let copies = 15 + (i % 10);
        let mut read = b"CAG".repeat(copies as usize);
        read.extend_from_slice(b"CAACAGCCGCCA");
        read.extend_from_slice(&b"CCG".repeat(7));
        let r = decompose_slice_for_branch(&htt, 0, &read, None, &mut scratch)
            .ok_or("missing branch 0 result")?;
        assert_eq!(r.repcn, copies);
    }

    let mut r_err = true_seq.clone();
    r_err[4] = b'T';
    let mut q_err = vec![35_u8; r_err.len()];
    q_err[4] = 8;

    let mut r_stutter = b"CAG".repeat(21);
    r_stutter.extend_from_slice(b"CAACAGCCGCCA");
    r_stutter.extend_from_slice(&b"CCG".repeat(7));
    let q_stutter = vec![35_u8; r_stutter.len()];
    let q_clean = vec![35_u8; true_seq.len()];

    let cluster = [
        ConsensusRead {
            seq_ref_plus: &true_seq,
            quals_ref_plus: Some(&q_clean),
        },
        ConsensusRead {
            seq_ref_plus: &r_err,
            quals_ref_plus: Some(&q_err),
        },
        ConsensusRead {
            seq_ref_plus: &r_stutter,
            quals_ref_plus: Some(&q_stutter),
        },
    ];
    let cons = build_motif_guided_consensus(&htt, 0, 20, &cluster, &mut scratch)?;
    assert_eq!(cons.seq_ref_plus, true_seq);
    assert_eq!(cons.target_units, 20);
    Ok(())
}

#[test]
fn partial_read_mid_locus_entry_and_unresolved_refgap_guard() -> TestResult {
    let htt = load_real_pack("HD_HTT", "hg38")?;
    let mut scratch = DecompScratch::new();

    // Right-anchored partial read starting in (CCG)10 tail must NOT hallucinate CAG/spacer deletions
    let ccg_tail = b"CCG".repeat(10);
    let r_tail = decompose_slice(&htt, &ccg_tail, None, true, &mut scratch);
    assert_eq!(r_tail.repcn, 0);
    assert_eq!(r_tail.segment_counts, vec![0, 0, 10]);
    assert!((r_tail.purity - 1.0).abs() < 1e-9);

    // Partial read starting mid-unit ("AG" + (CAG)8) must count 8 full units, NOT 9
    let mut mid_entry = b"AG".to_vec();
    mid_entry.extend_from_slice(&b"CAG".repeat(8));
    let r_mid = decompose_slice(&htt, &mid_entry, None, true, &mut scratch);
    assert_eq!(r_mid.repcn, 8);

    // Unresolved ReferenceGap (REGION_ARX loaded without FASTA) must not silently bypass 84-bp gap
    let arx_unresolved = load_real_pack("REGION_ARX", "hg38")?;
    let gcn_slice = b"GCAGCAGCAGCAGCAGCAGCAGCAGCAGCA";
    assert!(
        decompose_slice_for_branch(&arx_unresolved, 0, gcn_slice, None, &mut scratch).is_none()
    );
    Ok(())
}

#[test]
fn consensus_array_emission_mean_qual_length_and_medoid_interruption_alignment() -> TestResult {
    let mut scratch = DecompScratch::new();

    // 1. Array segment consensus emits exact [U1, U2, U1] template with or without reads
    let array_pack = r#"{
      "schema": "tralala-locus-pack/1",
      "id": "SYNTH_ARR",
      "chrom_class": "autosome",
      "unit_orientation": "reference",
      "identity": { "strand": "+" },
      "builds": { "hg38": { "chrom": "chr1", "start0": 100, "end": 109 } },
      "units": { "U1": "ATG", "U2": "GCA" },
      "segments": [{ "id": "arr", "kind": "array", "units": ["U1", "U2", "U1"] }]
    }"#;
    let spec_arr = load_pack_json(array_pack, "hg38")?;
    let empty_cons = build_motif_guided_consensus(&spec_arr, 0, 3, &[], &mut scratch)?;
    assert_eq!(empty_cons.seq_ref_plus, b"ATGGCAATG");
    let read_cons = build_motif_guided_consensus(
        &spec_arr,
        0,
        3,
        &[ConsensusRead {
            seq_ref_plus: b"ATGGCAATG",
            quals_ref_plus: None,
        }],
        &mut scratch,
    )?;
    assert_eq!(read_cons.seq_ref_plus, b"ATGGCAATG");

    // 2. Medoid unit-chain alignment preserves mid-array AGG interruption across +/-1 stutter
    let fmr1_like =
        parse_trgt_catalog("chrX\t1000\t1060\tID=FMR1;MOTIFS=CGG,AGG;STRUC=(CGG|AGG)n\n")?;
    let mut true_fmr1 = b"CGG".repeat(9);
    true_fmr1.extend_from_slice(b"AGG");
    true_fmr1.extend_from_slice(&b"CGG".repeat(10));

    let mut plus1_fmr1 = b"CGG".repeat(10);
    plus1_fmr1.extend_from_slice(b"AGG");
    plus1_fmr1.extend_from_slice(&b"CGG".repeat(10));

    let mut minus1_fmr1 = b"CGG".repeat(8);
    minus1_fmr1.extend_from_slice(b"AGG");
    minus1_fmr1.extend_from_slice(&b"CGG".repeat(10));

    let fmr1_reads = [
        ConsensusRead {
            seq_ref_plus: &true_fmr1,
            quals_ref_plus: None,
        },
        ConsensusRead {
            seq_ref_plus: &plus1_fmr1,
            quals_ref_plus: None,
        },
        ConsensusRead {
            seq_ref_plus: &minus1_fmr1,
            quals_ref_plus: None,
        },
    ];
    let fmr1_cons = build_motif_guided_consensus(&fmr1_like[0], 0, 20, &fmr1_reads, &mut scratch)?;
    assert_eq!(fmr1_cons.seq_ref_plus, true_fmr1);
    Ok(())
}

#[test]
fn decompose_slice_with_branches_reports_per_branch_counts() -> TestResult {
    let htt = load_real_pack("HD_HTT", "hg38")?;
    let mut scratch = DecompScratch::new();
    let mut seq = b"CAG".repeat(18);
    seq.extend_from_slice(b"CAACAGCCGCCA");
    seq.extend_from_slice(&b"CCG".repeat(7));

    let (win, branches) = decompose_slice_with_branches(&htt, &seq, None, false, &mut scratch);
    assert_eq!(win.repcn, 18);
    assert_eq!(branches.len(), htt.branches.len());
    assert_eq!(branches[0].map(|(c, _)| c), Some(18));

    Ok(())
}

#[test]
fn partial_prefix_seed_does_not_inherit_stale_literal_trace() -> TestResult {
    let prnp = load_real_pack("CJD_PRNP", "hg38")?;
    let units = prnp.branches[0]
        .segments
        .iter()
        .find_map(|seg| match seg {
            tralala_core::catalog::CompiledSegment::Repeat { units, .. } => Some(units.clone()),
            _ => None,
        })
        .ok_or("PRNP pack has no repeat segment")?;
    let perfect: Vec<u8> = (0..12)
        .flat_map(|i| units[i % units.len()].seq.clone())
        .collect();
    let mut scratch = DecompScratch::new();
    // A perfect read starting 1-3 bp into the first unit must still decompose at purity 1.
    for cut in 1..=3 {
        let res = decompose_slice(&prnp, &perfect[cut..], None, true, &mut scratch);
        assert!(
            (res.purity - 1.0).abs() < 1e-9,
            "cut {cut}: purity {}",
            res.purity
        );
    }
    Ok(())
}

/// `MC` tallies each decoded unit's motif: an `AGG` inside the `CGG` run of a catalogue
/// `(CGG)n(AGG)n` decodes as a mismatched `CGG` unit, but it is one of the allele's `AGG`s.
#[test]
fn interior_agg_counts_as_agg_in_motif_counts() -> TestResult {
    let specs =
        parse_trgt_catalog("chrX\t1000\t1060\tID=FMR1L;MOTIFS=CGG,AGG;STRUC=(CGG)n(AGG)n\n")?;
    let mut scratch = DecompScratch::new();
    let seq = [
        b"CGG".repeat(9),
        b"AGG".to_vec(),
        b"CGG".repeat(9),
        b"AGG".to_vec(),
        b"CGG".repeat(20),
    ]
    .concat();
    let dec = decompose_slice(&specs[0], &seq, None, false, &mut scratch);
    assert_eq!(dec.repcn, 40);
    assert_eq!(dec.motif_counts, vec![38, 2]);
    Ok(())
}
