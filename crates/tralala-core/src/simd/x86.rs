//! `x86_64` AVX2 (`4 x u64`) and AVX-512 (`8 x u64`) Myers batch kernels.
#![allow(
    unsafe_code,
    reason = "SIMD vector intrinsics guarded by runtime is_x86_feature_detected checks"
)]

#[cfg(target_arch = "x86_64")]
use std::arch::x86_64::{
    __m256i, __m512i, _mm_cvtsi64_si128, _mm256_add_epi64, _mm256_and_si256, _mm256_extract_epi64,
    _mm256_or_si256, _mm256_set1_epi64x, _mm256_setr_epi64x, _mm256_setzero_si256,
    _mm256_slli_epi64, _mm256_srl_epi64, _mm256_sub_epi64, _mm256_xor_si256, _mm512_add_epi64,
    _mm512_and_si512, _mm512_or_si512, _mm512_reduce_min_epu64, _mm512_set_epi64,
    _mm512_set1_epi64, _mm512_setzero_si512, _mm512_slli_epi64, _mm512_srl_epi64, _mm512_sub_epi64,
    _mm512_xor_si512,
};

#[cfg(target_arch = "x86_64")]
use crate::seq::base_to_2bit;

#[cfg(target_arch = "x86_64")]
#[inline]
const fn u64_as_i64(x: u64) -> i64 {
    i64::from_ne_bytes(x.to_ne_bytes())
}

#[cfg(target_arch = "x86_64")]
#[inline]
const fn i64_as_u64(x: i64) -> u64 {
    u64::from_ne_bytes(x.to_ne_bytes())
}

#[cfg(target_arch = "x86_64")]
#[inline]
fn base_bucket(tb: u8) -> usize {
    base_to_2bit(tb).map_or(4, usize::from)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
fn build_avx2_chunk(chunk: &[[u64; 4]], pat_len: u8) -> ([__m256i; 5], __m256i, __m256i) {
    let mut table = [[u64::MAX; 4]; 5];
    let mut pv_lanes = [0_u64; 4];
    let mut score_lanes = [u64::from(u8::MAX); 4];

    for (lane, peq) in chunk.iter().enumerate() {
        for b in 0..4 {
            table[b][lane] = peq[b];
        }
        table[4][lane] = 0;
        pv_lanes[lane] = u64::MAX;
        score_lanes[lane] = u64::from(pat_len);
    }

    let peq_vec = std::array::from_fn(|b| {
        _mm256_setr_epi64x(
            u64_as_i64(table[b][0]),
            u64_as_i64(table[b][1]),
            u64_as_i64(table[b][2]),
            u64_as_i64(table[b][3]),
        )
    });
    let pv = _mm256_setr_epi64x(
        u64_as_i64(pv_lanes[0]),
        u64_as_i64(pv_lanes[1]),
        u64_as_i64(pv_lanes[2]),
        u64_as_i64(pv_lanes[3]),
    );
    let scores = _mm256_setr_epi64x(
        u64_as_i64(score_lanes[0]),
        u64_as_i64(score_lanes[1]),
        u64_as_i64(score_lanes[2]),
        u64_as_i64(score_lanes[3]),
    );
    (peq_vec, pv, scores)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
fn run_avx2(patterns_peq: &[[u64; 4]], pat_len: u8, text: &[u8], out_min_costs: &mut [u8]) {
    let all_ones = _mm256_set1_epi64x(-1);
    let one = _mm256_set1_epi64x(1);
    let shift = _mm_cvtsi64_si128(i64::from(pat_len - 1));

    for chunk in patterns_peq.chunks(4) {
        let (peq_vec, mut pv, mut scores) = build_avx2_chunk(chunk, pat_len);
        let mut mv = _mm256_setzero_si256();

        for (dst, &tb) in out_min_costs.iter_mut().zip(text) {
            let eq = peq_vec[base_bucket(tb)];
            let xv = _mm256_or_si256(eq, mv);
            let sum = _mm256_add_epi64(_mm256_and_si256(eq, pv), pv);
            let xh = _mm256_or_si256(_mm256_xor_si256(sum, pv), eq);
            let not_xh_pv = _mm256_xor_si256(_mm256_or_si256(xh, pv), all_ones);
            let ph_raw = _mm256_or_si256(mv, not_xh_pv);
            let mh_raw = _mm256_and_si256(pv, xh);

            let inc = _mm256_and_si256(_mm256_srl_epi64(ph_raw, shift), one);
            let dec = _mm256_and_si256(_mm256_srl_epi64(mh_raw, shift), one);
            scores = _mm256_sub_epi64(_mm256_add_epi64(scores, inc), dec);

            let ph = _mm256_slli_epi64::<1>(ph_raw);
            let mh = _mm256_slli_epi64::<1>(mh_raw);
            let not_xv_ph = _mm256_xor_si256(_mm256_or_si256(xv, ph), all_ones);
            pv = _mm256_or_si256(mh, not_xv_ph);
            mv = _mm256_and_si256(ph, xv);

            let s0 = i64_as_u64(_mm256_extract_epi64::<0>(scores));
            let s1 = i64_as_u64(_mm256_extract_epi64::<1>(scores));
            let s2 = i64_as_u64(_mm256_extract_epi64::<2>(scores));
            let s3 = i64_as_u64(_mm256_extract_epi64::<3>(scores));
            let lane_min = s0.min(s1).min(s2.min(s3));
            #[expect(
                clippy::cast_possible_truncation,
                reason = "active lane scores are bounded by pat_len <= 64"
            )]
            let min_u8 = lane_min as u8;
            if min_u8 < *dst {
                *dst = min_u8;
            }
        }
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx512f")]
fn setr_epi64x8(lanes: &[u64; 8]) -> __m512i {
    _mm512_set_epi64(
        u64_as_i64(lanes[7]),
        u64_as_i64(lanes[6]),
        u64_as_i64(lanes[5]),
        u64_as_i64(lanes[4]),
        u64_as_i64(lanes[3]),
        u64_as_i64(lanes[2]),
        u64_as_i64(lanes[1]),
        u64_as_i64(lanes[0]),
    )
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx512f")]
fn build_avx512_chunk(chunk: &[[u64; 4]], pat_len: u8) -> ([__m512i; 5], __m512i, __m512i) {
    let mut table = [[u64::MAX; 8]; 5];
    let mut pv_lanes = [0_u64; 8];
    let mut score_lanes = [u64::from(u8::MAX); 8];

    for (lane, peq) in chunk.iter().enumerate() {
        for b in 0..4 {
            table[b][lane] = peq[b];
        }
        table[4][lane] = 0;
        pv_lanes[lane] = u64::MAX;
        score_lanes[lane] = u64::from(pat_len);
    }

    let peq_vec = std::array::from_fn(|b| setr_epi64x8(&table[b]));
    (peq_vec, setr_epi64x8(&pv_lanes), setr_epi64x8(&score_lanes))
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx512f")]
fn run_avx512(patterns_peq: &[[u64; 4]], pat_len: u8, text: &[u8], out_min_costs: &mut [u8]) {
    let all_ones = _mm512_set1_epi64(-1);
    let one = _mm512_set1_epi64(1);
    let shift = _mm_cvtsi64_si128(i64::from(pat_len - 1));

    for chunk in patterns_peq.chunks(8) {
        let (peq_vec, mut pv, mut scores) = build_avx512_chunk(chunk, pat_len);
        let mut mv = _mm512_setzero_si512();

        for (dst, &tb) in out_min_costs.iter_mut().zip(text) {
            let eq = peq_vec[base_bucket(tb)];
            let xv = _mm512_or_si512(eq, mv);
            let sum = _mm512_add_epi64(_mm512_and_si512(eq, pv), pv);
            let xh = _mm512_or_si512(_mm512_xor_si512(sum, pv), eq);
            let not_xh_pv = _mm512_xor_si512(_mm512_or_si512(xh, pv), all_ones);
            let ph_raw = _mm512_or_si512(mv, not_xh_pv);
            let mh_raw = _mm512_and_si512(pv, xh);

            let inc = _mm512_and_si512(_mm512_srl_epi64(ph_raw, shift), one);
            let dec = _mm512_and_si512(_mm512_srl_epi64(mh_raw, shift), one);
            scores = _mm512_sub_epi64(_mm512_add_epi64(scores, inc), dec);

            let ph = _mm512_slli_epi64::<1>(ph_raw);
            let mh = _mm512_slli_epi64::<1>(mh_raw);
            let not_xv_ph = _mm512_xor_si512(_mm512_or_si512(xv, ph), all_ones);
            pv = _mm512_or_si512(mh, not_xv_ph);
            mv = _mm512_and_si512(ph, xv);

            let lane_min = _mm512_reduce_min_epu64(scores);
            #[expect(
                clippy::cast_possible_truncation,
                reason = "active lane scores are bounded by pat_len <= 64"
            )]
            let min_u8 = lane_min as u8;
            if min_u8 < *dst {
                *dst = min_u8;
            }
        }
    }
}

/// AVX2 (`4 x u64` lanes) batch Myers entry point (falls back to scalar if AVX2 unavailable).
#[cfg(target_arch = "x86_64")]
pub fn batch_myers64_min_cost_avx2_entry(
    patterns_peq: &[[u64; 4]],
    pat_len: u8,
    text: &[u8],
    out_min_costs: &mut [u8],
) {
    let n = text.len().min(out_min_costs.len());
    out_min_costs[..n].fill(u8::MAX);
    if patterns_peq.is_empty() || pat_len == 0 || pat_len > 64 || n == 0 {
        return;
    }
    if std::arch::is_x86_feature_detected!("avx2") {
        // SAFETY: `is_x86_feature_detected!("avx2")` verified AVX2 support on the current CPU.
        unsafe {
            run_avx2(patterns_peq, pat_len, &text[..n], &mut out_min_costs[..n]);
        }
    } else {
        super::scalar::batch_myers64_min_cost_scalar(
            patterns_peq,
            pat_len,
            &text[..n],
            &mut out_min_costs[..n],
        );
    }
}

/// AVX-512 (`8 x u64` lanes) batch Myers entry point (falls back if `avx512f` unavailable).
#[cfg(target_arch = "x86_64")]
pub fn batch_myers64_min_cost_avx512_entry(
    patterns_peq: &[[u64; 4]],
    pat_len: u8,
    text: &[u8],
    out_min_costs: &mut [u8],
) {
    let n = text.len().min(out_min_costs.len());
    out_min_costs[..n].fill(u8::MAX);
    if patterns_peq.is_empty() || pat_len == 0 || pat_len > 64 || n == 0 {
        return;
    }
    if std::arch::is_x86_feature_detected!("avx512f") {
        // SAFETY: `is_x86_feature_detected!("avx512f")` verified AVX-512F support on this CPU.
        unsafe {
            run_avx512(patterns_peq, pat_len, &text[..n], &mut out_min_costs[..n]);
        }
    } else {
        batch_myers64_min_cost_avx2_entry(
            patterns_peq,
            pat_len,
            &text[..n],
            &mut out_min_costs[..n],
        );
    }
}
