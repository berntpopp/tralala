//! Integration and boundary tests for `tralala_core::seq`.

use tralala_core::seq::{
    BitSeq, PackedRead256, base_to_2bit, canonical_motif, complement_base, expand_iupac_motifs,
    for_each_canonical_kmer, iupac_mask, normalize_base, primitive_motif, revcomp_bytes,
};

fn approx_eq(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

#[test]
fn normalize_and_revcomp_bytes_handle_case_u_and_ambiguous() {
    assert_eq!(base_to_2bit(b'a'), Some(0));
    assert_eq!(base_to_2bit(b'u'), Some(3));
    assert_eq!(base_to_2bit(b'H'), None);
    assert_eq!(normalize_base(b'a'), b'A');
    assert_eq!(normalize_base(b'c'), b'C');
    assert_eq!(normalize_base(b'G'), b'G');
    assert_eq!(normalize_base(b'u'), b'T');
    assert_eq!(normalize_base(b'x'), b'N');
    assert_eq!(complement_base(b'a'), b'T');
    assert_eq!(complement_base(b'N'), b'N');
    assert_eq!(revcomp_bytes(b"aCgTuN"), b"NAACGT");
}

#[test]
fn iupac_masks_and_motif_expansion_cover_all_ambiguity_codes() {
    for &(ch, expected) in &[
        (b'A', 0b0001),
        (b'c', 0b0010),
        (b'G', 0b0100),
        (b'u', 0b1000),
        (b'R', 0b0101),
        (b'Y', 0b1010),
        (b'S', 0b0110),
        (b'W', 0b1001),
        (b'K', 0b1100),
        (b'M', 0b0011),
        (b'B', 0b1110),
        (b'D', 0b1101),
        (b'H', 0b1011),
        (b'V', 0b0111),
        (b'n', 0b1111),
        (b'*', 0),
    ] {
        assert_eq!(iupac_mask(ch), expected);
    }

    let gcn = expand_iupac_motifs(b"gcn", 16).unwrap();
    assert_eq!(
        gcn,
        vec![
            b"GCA".to_vec(),
            b"GCC".to_vec(),
            b"GCG".to_vec(),
            b"GCT".to_vec()
        ]
    );

    let aarrg = expand_iupac_motifs(b"AARRG", 16).unwrap();
    assert_eq!(
        aarrg,
        vec![
            b"AAAAG".to_vec(),
            b"AAAGG".to_vec(),
            b"AAGAG".to_vec(),
            b"AAGGG".to_vec()
        ]
    );

    assert!(expand_iupac_motifs(b"NNNN", 100).is_err());
    assert!(expand_iupac_motifs(b"A", 0).is_err());
    assert!(expand_iupac_motifs(b"", 16).is_err());
    assert!(expand_iupac_motifs(b"AC$G", 16).is_err());
}

fn expected_scalar_purity(seq: &[u8], p: usize) -> f64 {
    let mut v_pairs = 0_u32;
    let mut v_matches = 0_u32;
    for i in 0..(seq.len() - p) {
        let b1 = normalize_base(seq[i]);
        let b2 = normalize_base(seq[i + p]);
        if b1 != b'N' && b2 != b'N' {
            v_pairs += 1;
            v_matches += u32::from(b1 == b2);
        }
    }
    f64::from(v_matches) / f64::from(v_pairs)
}

#[test]
fn period_purity_pure_repeat_and_boundary_guards() {
    let empty_bs = BitSeq::from_bases(b"");
    let empty_pr = PackedRead256::from_bases(b"").unwrap();
    assert!(empty_bs.is_empty());
    assert!(empty_pr.is_empty());
    assert_eq!(empty_bs.len(), 0);
    assert_eq!(empty_pr.len(), 0);
    assert!(PackedRead256::from_bases(&[b'A'; 257]).is_err());

    let pure_cag = b"CAG".repeat(50);
    let bs = BitSeq::from_bases(&pure_cag);
    let pr = PackedRead256::from_bases(&pure_cag).unwrap();
    assert_eq!(bs.len(), 150);
    assert_eq!(pr.len(), 150);
    assert!(approx_eq(bs.period_purity(3), 1.0, 1e-15));
    assert!(approx_eq(pr.period_purity(3), 1.0, 1e-15));
    assert!(bs.period_purity(2) < 0.4);
    assert!(approx_eq(bs.period_purity(0), 0.0, 1e-15));
    assert!(approx_eq(bs.period_purity(150), 0.0, 1e-15));
}

#[test]
fn period_purity_matches_exact_scalar_across_multiword_reads_and_ns() {
    let mut mixed = b"AAGGG".repeat(31);
    mixed[63] = b'N';
    mixed[64] = b'T';
    mixed[128] = b'c';

    let bs_mix = BitSeq::from_bases(&mixed);
    let pr_mix = PackedRead256::from_bases(&mixed).unwrap();

    for period in [1_usize, 3, 5, 10, 20, 64, 70] {
        let exp_valid = expected_scalar_purity(&mixed, period);
        assert!(approx_eq(bs_mix.period_purity(period), exp_valid, 1e-14));
        assert!(approx_eq(pr_mix.period_purity(period), exp_valid, 1e-14));
    }
}

#[test]
fn primitive_and_canonical_motif_unify_rotations_strands_and_tandem_multiples() {
    assert_eq!(primitive_motif(b"CGGCGG"), b"CGG");
    assert_eq!(primitive_motif(b"AAAAAA"), b"A");
    assert_eq!(primitive_motif(b"AAGGG"), b"AAGGG");
    assert_eq!(primitive_motif(b""), b"");
    assert_eq!(canonical_motif(b""), b"");

    for eq_cag in [
        &b"CAG"[..],
        &b"AGC"[..],
        &b"GCA"[..],
        &b"CTG"[..],
        &b"TGC"[..],
        &b"GCT"[..],
        &b"cagcag"[..],
        &b"CTGCTGCTG"[..],
    ] {
        assert_eq!(canonical_motif(eq_cag), b"AGC");
    }
    assert_eq!(canonical_motif(b"TTAGGG"), b"AACCCT");
    assert_eq!(canonical_motif(b"CCCTAA"), b"AACCCT");
}

#[test]
fn canonical_kmer_scanner_skips_n_windows_and_matches_strand_symmetry() {
    let mut empty_hits = 0;
    for_each_canonical_kmer(b"ACGT", 0, |_, _, _| empty_hits += 1);
    for_each_canonical_kmer(b"ACGT", 33, |_, _, _| empty_hits += 1);
    for_each_canonical_kmer(b"ACG", 4, |_, _, _| empty_hits += 1);
    assert_eq!(empty_hits, 0);

    let seq = b"ACGTNACGT";
    let mut fwd_hits = Vec::new();
    for_each_canonical_kmer(seq, 4, |pos, kmer, is_rev| {
        fwd_hits.push((pos, kmer, is_rev));
    });
    assert_eq!(fwd_hits.len(), 2);
    assert_eq!(fwd_hits[0].0, 0);
    assert_eq!(fwd_hits[1].0, 5);
    assert_eq!(fwd_hits[0].1, fwd_hits[1].1);

    let long_seq = b"CAGCAACAGCCGCCACCGCCGCCGCCGCCGCCGGAAGGTTCC";
    let rc_seq = revcomp_bytes(long_seq);
    for k in [1_usize, 5, 21, 31, 32] {
        let mut fwd_kmers = Vec::new();
        for_each_canonical_kmer(long_seq, k, |_, kmer, _| fwd_kmers.push(kmer));
        let mut rc_kmers = Vec::new();
        for_each_canonical_kmer(&rc_seq, k, |_, kmer, _| rc_kmers.push(kmer));
        rc_kmers.reverse();
        assert_eq!(fwd_kmers, rc_kmers, "strand canonical mismatch for k={k}");
    }
}
