//! Integration and boundary tests for `tralala_core::seq`.

use tralala_core::seq::{
    BitSeq, DEFAULT_MIN_QUAL, PackedRead256, canonical_motif, expand_iupac_motifs,
    for_each_canonical_kmer, iupac_mask, normalize_base, primitive_motif, revcomp_bytes,
};

fn approx_eq(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

#[test]
fn normalize_and_revcomp_bytes_handle_case_u_and_ambiguous() {
    assert_eq!(normalize_base(b'a'), b'A');
    assert_eq!(normalize_base(b'c'), b'C');
    assert_eq!(normalize_base(b'G'), b'G');
    assert_eq!(normalize_base(b'u'), b'T');
    assert_eq!(normalize_base(b'x'), b'N');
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

fn build_synthetic_read(len: usize) -> (Vec<u8>, Vec<u8>) {
    let alphabet = b"aAcCgGtTuUnNrX";
    let qual_cycle: [u8; 8] = [5, 16, 19, 20, 25, 30, 35, 40];
    let mut bases = Vec::with_capacity(len);
    let mut quals = Vec::with_capacity(len);
    for i in 0..len {
        bases.push(alphabet[(i * 7 + 3) % alphabet.len()]);
        quals.push(qual_cycle[i & 7]);
    }
    (bases, quals)
}

fn assert_masks_reversed_without_complement(
    bases: &[u8],
    quals: &[u8],
    bs_rc: &BitSeq,
    pr_rc: &PackedRead256,
) {
    let len = bases.len();
    for j in 0..len {
        let orig_idx = len - 1 - j;
        let exp_valid = normalize_base(bases[orig_idx]) != b'N';
        let exp_hq = exp_valid && quals[orig_idx] >= DEFAULT_MIN_QUAL;
        assert_eq!(bs_rc.is_valid(j), exp_valid);
        assert_eq!(bs_rc.is_hq(j), exp_hq);
        assert_eq!(pr_rc.is_valid(j), exp_valid);
        assert_eq!(pr_rc.is_hq(j), exp_hq);
    }
}

fn verify_revcomp_at_len(len: usize) -> Result<(), tralala_core::error::CoreError> {
    let (bases, quals) = build_synthetic_read(len);
    let bs = BitSeq::from_bases_and_quals(&bases, &quals, DEFAULT_MIN_QUAL)?;
    let pr = PackedRead256::from_bases_and_quals(&bases, &quals, DEFAULT_MIN_QUAL)?;
    let expected_fwd: Vec<u8> = bases.iter().copied().map(normalize_base).collect();
    let expected_rc = revcomp_bytes(&bases);

    assert_eq!(bs.len(), len);
    assert_eq!(bs.is_empty(), len == 0);
    assert_eq!(pr.len(), len);
    assert_eq!(pr.is_empty(), len == 0);
    assert_eq!(bs.to_bytes(), expected_fwd);
    assert_eq!(pr.to_bytes(), expected_fwd);
    assert_eq!(bs.get_base(len), None);
    assert!(!bs.is_valid(len));

    let bs_rc = bs.revcomp();
    let pr_rc = pr.revcomp();
    assert_eq!(bs_rc.to_bytes(), expected_rc, "BitSeq mismatch len={len}");
    assert_eq!(
        pr_rc.to_bytes(),
        expected_rc,
        "PackedRead256 mismatch len={len}"
    );
    assert_masks_reversed_without_complement(&bases, &quals, &bs_rc, &pr_rc);
    assert_eq!(bs_rc.revcomp(), bs);
    assert_eq!(pr_rc.revcomp(), pr);
    Ok(())
}

#[test]
fn bitseq_and_packed256_revcomp_pin_all_boundary_lengths_masks_and_quals() {
    for &len in &[0_usize, 1, 13, 63, 64, 65, 151, 256] {
        verify_revcomp_at_len(len).unwrap();
    }
    assert!(PackedRead256::from_bases(&[b'A'; 257]).is_err());
    assert!(BitSeq::from_bases_and_quals(b"ACG", &[30, 30], 20).is_err());
    assert!(PackedRead256::from_bases_and_quals(b"ACG", &[30], 20).is_err());
}

fn expected_scalar_purity(seq: &[u8], quals: &[u8], min_q: u8, p: usize) -> (f64, f64) {
    let mut v_pairs = 0_u32;
    let mut v_matches = 0_u32;
    let mut hq_pairs = 0_u32;
    let mut hq_matches = 0_u32;
    for i in 0..(seq.len() - p) {
        let b1 = normalize_base(seq[i]);
        let b2 = normalize_base(seq[i + p]);
        if b1 != b'N' && b2 != b'N' {
            v_pairs += 1;
            let eq = u32::from(b1 == b2);
            v_matches += eq;
            if quals[i] >= min_q && quals[i + p] >= min_q {
                hq_pairs += 1;
                hq_matches += eq;
            }
        }
    }
    (
        f64::from(v_matches) / f64::from(v_pairs),
        f64::from(hq_matches) / f64::from(hq_pairs),
    )
}

#[test]
fn period_purity_pure_repeat_and_boundary_guards() {
    let pure_cag = b"CAG".repeat(50);
    let bs = BitSeq::from_bases(&pure_cag);
    let pr = PackedRead256::from_bases(&pure_cag).unwrap();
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
    let mut quals = vec![30_u8; mixed.len()];
    quals[64] = 5;

    let bs_mix = BitSeq::from_bases_and_quals(&mixed, &quals, 20).unwrap();
    let pr_mix = PackedRead256::from_bases_and_quals(&mixed, &quals, 20).unwrap();
    assert_eq!(bs_mix.lo_words().len(), 3);
    assert_eq!(bs_mix.hi_words().len(), 3);
    assert_eq!(bs_mix.valid_words().len(), 3);
    assert_eq!(bs_mix.hq_words().len(), 3);
    assert_eq!(pr_mix.lo_words().len(), 4);
    assert_eq!(pr_mix.hi_words().len(), 4);
    assert_eq!(pr_mix.valid_words().len(), 4);
    assert_eq!(pr_mix.hq_words().len(), 4);

    for period in [1_usize, 3, 5, 10, 20, 64, 70] {
        let (exp_valid, exp_hq) = expected_scalar_purity(&mixed, &quals, 20, period);
        assert!(approx_eq(bs_mix.period_purity(period), exp_valid, 1e-14));
        assert!(approx_eq(pr_mix.period_purity(period), exp_valid, 1e-14));
        assert!(approx_eq(bs_mix.hq_period_purity(period), exp_hq, 1e-14));
        assert!(approx_eq(pr_mix.hq_period_purity(period), exp_hq, 1e-14));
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
