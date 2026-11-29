//! Parity and anchor-localization tests for `tralala_core::simd`.

use tralala_core::rng::RngStream;
use tralala_core::seq::{base_to_2bit, iupac_mask};
use tralala_core::simd::{
    build_peq64, locate_flank_anchors, locate_flank_anchors_phased, myers64_end_costs,
    myers64_end_costs_with_peq,
};

fn matches_iupac(pat_byte: u8, text_byte: u8) -> bool {
    let Some(code) = base_to_2bit(text_byte) else {
        return false;
    };
    (iupac_mask(pat_byte) & (1_u8 << code)) != 0
}

fn naive_semi_global_end_costs(pattern: &[u8], text: &[u8]) -> Vec<u8> {
    let m = pattern.len();
    let mut prev: Vec<u32> = (0..=m)
        .map(|i| u32::try_from(i).unwrap_or(u32::MAX))
        .collect();
    let mut curr = vec![0_u32; m + 1];
    let mut out = Vec::with_capacity(text.len());
    for &tb in text {
        curr[0] = 0;
        for i in 1..=m {
            let sub_cost = u32::from(!matches_iupac(pattern[i - 1], tb));
            curr[i] = (prev[i - 1] + sub_cost)
                .min(curr[i - 1] + 1)
                .min(prev[i] + 1);
        }
        std::mem::swap(&mut prev, &mut curr);
        out.push(u8::try_from(prev[m]).unwrap_or(u8::MAX));
    }
    out
}

fn naive_global_edit_distance(pattern: &[u8], slice: &[u8]) -> u32 {
    let m = pattern.len();
    let mut prev: Vec<u32> = (0..=m)
        .map(|i| u32::try_from(i).unwrap_or(u32::MAX))
        .collect();
    let mut curr = vec![0_u32; m + 1];
    for (j, &tb) in slice.iter().enumerate() {
        curr[0] = u32::try_from(j + 1).unwrap_or(u32::MAX);
        for i in 1..=m {
            let sub_cost = u32::from(!matches_iupac(pattern[i - 1], tb));
            curr[i] = (prev[i - 1] + sub_cost)
                .min(curr[i - 1] + 1)
                .min(prev[i] + 1);
        }
        std::mem::swap(&mut prev, &mut curr);
    }
    prev[m]
}

fn random_dna(rng: &mut RngStream, len: usize, alphabet: &[u8]) -> Vec<u8> {
    let bound = alphabet.len() as u64;
    (0..len)
        .map(|_| {
            let idx = usize::try_from(rng.below(bound)).unwrap_or(0);
            alphabet[idx]
        })
        .collect()
}

#[test]
fn myers64_end_costs_matches_wagner_fischer_across_all_lengths_and_iupac() {
    let mut rng = RngStream::new(101, "myers64");
    let pat_alpha = b"ACGTNRYSWKMBDHVacgtn";
    let txt_alpha = b"ACGTNacgtn";

    for &pat_len in &[1_usize, 2, 7, 15, 31, 32, 33, 60, 63, 64] {
        for _ in 0..8 {
            let pat = random_dna(&mut rng, pat_len, pat_alpha);
            let txt = random_dna(&mut rng, 180, txt_alpha);
            let expected = naive_semi_global_end_costs(&pat, &txt);
            let mut actual = vec![0_u8; txt.len()];
            myers64_end_costs(&pat, &txt, &mut actual).unwrap();
            assert_eq!(actual, expected, "mismatch for pat_len={pat_len}");

            let peq = build_peq64(&pat).unwrap();
            let mut from_peq = vec![0_u8; txt.len()];
            myers64_end_costs_with_peq(&peq, u8::try_from(pat_len).unwrap(), &txt, &mut from_peq)
                .unwrap();
            assert_eq!(from_peq, expected);
        }
    }

    let mut tiny_buf = [0_u8; 2];
    assert!(myers64_end_costs(b"", b"ACGT", &mut tiny_buf).is_err());
    assert!(myers64_end_costs(&[b'A'; 65], b"ACGT", &mut [0_u8; 4]).is_err());
    assert!(myers64_end_costs(b"ACGT", b"ACGT", &mut tiny_buf).is_err());
    assert!(myers64_end_costs(b"AC$T", b"ACGT", &mut [0_u8; 4]).is_err());
    assert!(myers64_end_costs_with_peq(&[0; 4], 0, b"AC", &mut [0_u8; 2]).is_err());
}

#[test]
fn locate_flank_anchors_production_64bp_probes_boundary_deletion_and_swapped_flanks() {
    let left_probe = b"GCTAGCTAGCTCAGTCATCAGTACGATCGATGCTAGCTAGCTCAGTCATCAGTACGATCGATGC";
    let right_probe = b"CAGGTTCCAAGGTTCCAAGGTTCCAAGGTTCCACGTACGTACGTACGTACGTACGTACGTACGT";
    assert_eq!(left_probe.len(), 64);
    assert_eq!(right_probe.len(), 64);

    // 1-bp deletion in last 3 bases of left flank (drop index 62 'G') + substitution in right flank
    let mut left_mut = left_probe.to_vec();
    left_mut.remove(62);
    let mut right_mut = right_probe.to_vec();
    right_mut[17] = b'T';
    let repeat = b"CAGCAGCAGCAGCAGCAGCAGCAG";

    let mut read = b"TTTTAA".to_vec();
    read.extend_from_slice(&left_mut);
    read.extend_from_slice(repeat);
    read.extend_from_slice(&right_mut);
    read.extend_from_slice(b"GGGCCC");

    let anchors = locate_flank_anchors(&read, left_probe, right_probe, 0.11);
    assert_eq!(anchors.repeat_slice(&read), Some(&repeat[..]));
    let left_hit = anchors.left.unwrap();
    let right_hit = anchors.right.unwrap();
    assert_eq!(left_hit.cost, 1);
    assert_eq!(right_hit.cost, 1);
    assert_eq!(
        naive_global_edit_distance(left_probe, &read[left_hit.range()]),
        left_hit.cost
    );
    assert_eq!(
        naive_global_edit_distance(right_probe, &read[right_hit.range()]),
        right_hit.cost
    );

    // Swapped flanks: both match individually on the read, but in wrong order -> both None
    let mut swapped = right_probe.to_vec();
    swapped.extend_from_slice(repeat);
    swapped.extend_from_slice(left_probe);
    let swapped_anchors = locate_flank_anchors(&swapped, left_probe, right_probe, 0.11);
    assert_eq!(swapped_anchors.left, None);
    assert_eq!(swapped_anchors.right, None);
    assert_eq!(swapped_anchors.repeat_range(), None);
}

#[test]
fn locate_flank_anchors_isolates_repeat_slice_single_flank_and_probe_bounds() {
    let left_probe = b"GCTAGCTAGCTCAGTCATCAG";
    let right_probe = b"CAGGTTCCAAGGTTCCAAGGT";

    for units in [0_usize, 1, 5, 19] {
        let repeat = b"CAG".repeat(units);
        let mut read = b"TTTT".to_vec();
        read.extend_from_slice(left_probe);
        read.extend_from_slice(&repeat);
        read.extend_from_slice(right_probe);
        read.extend_from_slice(b"GGGG");

        let anchors = locate_flank_anchors(&read, left_probe, right_probe, 0.15);
        assert_eq!(anchors.repeat_slice(&read), Some(repeat.as_slice()));
    }

    let mut left_only = left_probe.to_vec();
    left_only.extend_from_slice(&b"CAG".repeat(30));
    let lo = locate_flank_anchors(&left_only, left_probe, right_probe, 0.10);
    assert_eq!(lo.left_end, Some(left_probe.len()));
    assert_eq!(lo.right_start, None);

    let mut right_only = b"CAG".repeat(30);
    let exp_start = right_only.len();
    right_only.extend_from_slice(right_probe);
    let ro = locate_flank_anchors(&right_only, left_probe, right_probe, 0.10);
    assert_eq!(ro.left_end, None);
    assert_eq!(ro.right_start, Some(exp_start));

    // Probes > 64 bp are rejected cleanly
    let over64 = [b'A'; 65];
    assert_eq!(
        locate_flank_anchors(&left_only, &over64, &over64, 0.15).repeat_range(),
        None
    );
    assert_eq!(
        locate_flank_anchors(b"", left_probe, right_probe, 0.1).repeat_range(),
        None
    );
    assert_eq!(
        locate_flank_anchors(&left_only, left_probe, right_probe, -0.1).repeat_range(),
        None
    );
}

/// #105: a flank SNV that turns the first flank base into the next motif base ties a
/// substitution with a junction indel; the gapless placement must win on both sides.
#[test]
fn locate_flank_anchors_flank_edge_snv_keeps_the_tract_length() {
    let lp = b"GCTTAGCATGCCAGTTGACAGTCAGGTTAAAAA";
    let rp = b"TTTTTTTTGCAGTCATGGACTTAGCCATGAGTC";
    let tract = b"ATATATATATATATAT";
    // T>A at +1: the read's right flank starts with the motif base `A`.
    let mut right_alt = rp.to_vec();
    right_alt[0] = b'A';
    let read = [&lp[..], tract, &right_alt].concat();
    let a = locate_flank_anchors_phased(&read, (lp, rp), 0.1, Some((tract.len(), 2)));
    assert_eq!(a.left_end, Some(lp.len()));
    assert_eq!(a.right_start, Some(lp.len() + tract.len()));
    // C>A at -1 before a `TA` tract: the left flank now ends in the motif base `A`.
    let tract_t = b"TATATATATATATATA";
    let lp_ref = [&lp[..lp.len() - 1], b"C"].concat();
    let read2 = [&lp[..], tract_t, &rp[..]].concat();
    let b = locate_flank_anchors_phased(&read2, (&lp_ref, rp), 0.1, Some((tract_t.len(), 2)));
    assert_eq!(b.left_end, Some(lp_ref.len()));
    assert_eq!(b.right_start, Some(lp_ref.len() + tract_t.len()));
    // A flank deletion beside a `CAG` tract keeps the tract in phase, not a partial unit.
    let cag = b"CAGCAGCAGCAGCAGCAGCAGCAG";
    let lp_c = b"GCTTAGCATGCCAGTTGACAGTCAGGTTGATGC";
    let read3 = [&lp_c[..lp_c.len() - 2], b"C", cag, &rp[..]].concat();
    let c = locate_flank_anchors_phased(&read3, (lp_c, rp), 0.1, Some((cag.len(), 3)));
    assert_eq!(c.repeat_slice(&read3), Some(&cag[..]));
}

/// A 2 bp flank deletion inside a periodic flank stretch (`chr20:23073559` `AGT>A`, 12 bp before
/// `(GT)15`) also fits as two substitutions a unit into the tract: both haplotypes of the
/// `CGT>C` junction het keep their length (30 and 28, not 28 and 26).
#[test]
fn locate_flank_anchors_periodic_flank_deletion_keeps_the_tract_length() {
    let lp = b"CTCAGGATGCACAATCTTTCTGATCAGAGGGCTTTTGAGTAGTTCTACCCCAGTGTGTGTGTGC";
    let rp = b"TTGGGGGGTACATACACAAGCCCAAGTAAGTTTGTTTGAACATATTATTAAAAATACCCATATT";
    let pre = b"GGATCTGCCCTCAGAGCAGGCAAGGCAGGT";
    let t30 = b"GTGTGTGTGTGTGTGTGTGTGTGTGTGTGT";
    let lp_del = [&lp[..52], &lp[54..]].concat();
    for (left, tract) in [
        (&lp[..], &t30[..]),
        (&lp_del, &t30[..]),
        (&lp_del, &t30[2..]),
    ] {
        let read = [&pre[..], left, tract, &rp[..]].concat();
        let a = locate_flank_anchors_phased(&read, (lp, rp), 0.1, Some((t30.len(), 2)));
        assert_eq!(a.repeat_slice(&read), Some(tract));
    }
}
