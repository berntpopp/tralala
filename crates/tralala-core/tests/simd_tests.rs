//! Comprehensive TDD parity and boundary tests for `tralala_core::simd`.

use tralala_core::rng::RngStream;
use tralala_core::seq::{base_to_2bit, iupac_mask};
use tralala_core::simd::{
    SimdBackend, active_simd_backend, batch_myers64_min_cost, batch_myers64_min_cost_with_backend,
    build_peq64, locate_flank_anchors, myers_semi_global, myers64_end_costs,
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
fn myers_semi_global_supports_short_and_multiword_long_probes_up_to_256bp() {
    let mut rng = RngStream::new(202, "multiword");
    let pat_alpha = b"ACGTRYSWN";
    let txt_alpha = b"ACGTNacgt";

    for &pat_len in &[1_usize, 19, 64, 65, 96, 128, 129, 192, 256] {
        let pat = random_dna(&mut rng, pat_len, pat_alpha);
        let mut txt = random_dna(&mut rng, 90, txt_alpha);
        let mut mutated = pat.clone();
        for b in &mut mutated {
            if matches!(*b, b'N' | b'R' | b'Y' | b'S' | b'W') {
                *b = b'A';
            }
        }
        if pat_len >= 10 {
            mutated.remove(pat_len >> 2);
            mutated.insert(pat_len >> 1, b'T');
        }
        txt.extend_from_slice(&mutated);
        let tail = random_dna(&mut rng, 75, txt_alpha);
        txt.extend_from_slice(&tail);

        let end_costs = naive_semi_global_end_costs(&pat, &txt);
        let expected_min = u32::from(*end_costs.iter().min().unwrap());

        let hit = myers_semi_global(&pat, &txt).unwrap();
        assert_eq!(hit.cost, expected_min, "cost mismatch pat_len={pat_len}");
        assert_eq!(u32::from(end_costs[hit.end_pos]), hit.cost);
        let global_check = naive_global_edit_distance(&pat, &txt[hit.range()]);
        assert_eq!(
            global_check, hit.cost,
            "start_pos global edit distance mismatch for pat_len={pat_len}"
        );
    }

    assert_eq!(myers_semi_global(b"", b"ACGT"), None);
    assert_eq!(myers_semi_global(b"ACGT", b""), None);
    assert_eq!(myers_semi_global(&[b'A'; 257], b"ACGT"), None);
}

fn verify_backend_parity_case(rng: &mut RngStream, num_pats: usize, pat_len: u8) {
    let mut peqs = Vec::with_capacity(num_pats);
    let mut raw_pats = Vec::with_capacity(num_pats);
    for _ in 0..num_pats {
        let p = random_dna(rng, usize::from(pat_len), b"ACGTRYN");
        peqs.push(build_peq64(&p).unwrap_or([0; 4]));
        raw_pats.push(p);
    }
    let text = random_dna(rng, 320, b"ACGTNacgt");
    let mut expected = vec![u8::MAX; text.len()];
    for p in &raw_pats {
        for (dst, &c) in expected
            .iter_mut()
            .zip(&naive_semi_global_end_costs(p, &text))
        {
            *dst = (*dst).min(c);
        }
    }

    let mut out_dispatch = vec![0_u8; text.len()];
    batch_myers64_min_cost(&peqs, pat_len, &text, &mut out_dispatch);
    assert_eq!(out_dispatch, expected);

    for backend in [
        SimdBackend::Scalar,
        SimdBackend::Avx2,
        SimdBackend::Avx512,
        SimdBackend::Neon,
    ] {
        let mut out = vec![0_u8; text.len()];
        batch_myers64_min_cost_with_backend(backend, &peqs, pat_len, &text, &mut out);
        assert_eq!(
            out, expected,
            "mismatch on {backend:?} n={num_pats} m={pat_len}"
        );
    }
}

#[test]
fn batch_myers64_avx512_avx2_and_scalar_achieve_exact_byte_parity() {
    let mut rng = RngStream::new(303, "muc1-vntr");
    #[cfg(target_arch = "x86_64")]
    if std::arch::is_x86_feature_detected!("avx512f") {
        assert_eq!(active_simd_backend(), SimdBackend::Avx512);
    }

    for &(num_pats, pat_len) in &[(1_usize, 15_u8), (4, 32), (7, 64), (8, 60), (36, 60)] {
        verify_backend_parity_case(&mut rng, num_pats, pat_len);
    }

    // Empty / invalid parameter guards fill with u8::MAX without panicking
    let mut guard_buf = [0_u8; 4];
    batch_myers64_min_cost(&[], 10, b"ACGT", &mut guard_buf);
    assert_eq!(guard_buf, [u8::MAX; 4]);
}

#[test]
fn locate_flank_anchors_isolates_repeat_slice_across_boundary_indels_and_microhomology() {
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

    let mut noisy_read = b"gctagctagctcagtcacag".to_vec();
    let body = b"AAGGGAAGGG".to_vec();
    noisy_read.extend_from_slice(&body);
    noisy_read.extend_from_slice(b"caggtttccaaggttccaaggt");
    let noisy = locate_flank_anchors(&noisy_read, left_probe, right_probe, 0.15);
    assert_eq!(
        noisy
            .repeat_slice(&noisy_read)
            .map(<[u8]>::to_ascii_uppercase),
        Some(body)
    );
}

#[test]
fn locate_flank_anchors_handles_single_flank_long_probes_and_invalid_inputs() {
    let left_long = b"GCTAGCTAGCTCAGTCATCAG".repeat(4); // 84 bp (> 64 bp!)
    let right_long = b"CAGGTTCCAAGGTTCCAAGGT".repeat(4); // 84 bp (> 64 bp!)
    let repeat = b"CTGCTGCTGCTG";

    let mut long_read = left_long.clone();
    long_read.extend_from_slice(repeat);
    long_read.extend_from_slice(&right_long);
    let both = locate_flank_anchors(&long_read, &left_long, &right_long, 0.10);
    assert_eq!(both.repeat_slice(&long_read), Some(&repeat[..]));

    // Left-only read
    let mut left_only = left_long.clone();
    left_only.extend_from_slice(&b"CAG".repeat(30));
    let lo = locate_flank_anchors(&left_only, &left_long, &right_long, 0.10);
    assert_eq!(lo.left_end, Some(left_long.len()));
    assert_eq!(lo.right_start, None);

    // Right-only read
    let mut right_only = b"CAG".repeat(30);
    let exp_start = right_only.len();
    right_only.extend_from_slice(&right_long);
    let ro = locate_flank_anchors(&right_only, &left_long, &right_long, 0.10);
    assert_eq!(ro.left_end, None);
    assert_eq!(ro.right_start, Some(exp_start));

    assert_eq!(
        locate_flank_anchors(b"", &left_long, &right_long, 0.1).repeat_range(),
        None
    );
    assert_eq!(
        locate_flank_anchors(&long_read, &left_long, &right_long, -0.1).repeat_range(),
        None
    );
}
