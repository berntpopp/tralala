//! `aarch64` NEON (`2 x u64` lanes) Myers bit-parallel batch kernel.
#![allow(
    unsafe_code,
    reason = "NEON vector intrinsics guarded by target_arch = aarch64 and target_feature = neon"
)]

#[cfg(target_arch = "aarch64")]
use std::arch::aarch64::{
    uint64x2_t, vaddq_u64, vandq_u64, vdupq_n_s64, vdupq_n_u64, veorq_u64, vgetq_lane_u64,
    vld1q_u64, vorrq_u64, vshlq_n_u64, vshlq_u64, vsubq_u64,
};

#[cfg(target_arch = "aarch64")]
use crate::seq::base_to_2bit;

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
fn load_pair(pair: &[u64; 2]) -> uint64x2_t {
    // SAFETY: `pair` is a valid aligned stack `[u64; 2]` array of 2 `u64` elements.
    unsafe { vld1q_u64(pair.as_ptr()) }
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
fn build_neon_chunk(chunk: &[[u64; 4]], pat_len: u8) -> ([uint64x2_t; 5], uint64x2_t, uint64x2_t) {
    let mut table = [[u64::MAX; 2]; 5];
    let mut pv_lanes = [0_u64; 2];
    let mut score_lanes = [u64::from(u8::MAX); 2];

    for (lane, peq) in chunk.iter().enumerate() {
        for b in 0..4 {
            table[b][lane] = peq[b];
        }
        table[4][lane] = 0;
        pv_lanes[lane] = u64::MAX;
        score_lanes[lane] = u64::from(pat_len);
    }

    let peq_vec = std::array::from_fn(|b| load_pair(&table[b]));
    (peq_vec, load_pair(&pv_lanes), load_pair(&score_lanes))
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
fn run_neon(patterns_peq: &[[u64; 4]], pat_len: u8, text: &[u8], out_min_costs: &mut [u8]) {
    let all_ones = vdupq_n_u64(u64::MAX);
    let one = vdupq_n_u64(1);
    let neg_shift = vdupq_n_s64(-i64::from(pat_len - 1));

    for chunk in patterns_peq.chunks(2) {
        let (peq_vec, mut pv, mut scores) = build_neon_chunk(chunk, pat_len);
        let mut mv = vdupq_n_u64(0);

        for (dst, &tb) in out_min_costs.iter_mut().zip(text) {
            let bucket = base_to_2bit(tb).map_or(4, usize::from);
            let eq = peq_vec[bucket];
            let xv = vorrq_u64(eq, mv);
            let sum = vaddq_u64(vandq_u64(eq, pv), pv);
            let xh = vorrq_u64(veorq_u64(sum, pv), eq);
            let not_xh_pv = veorq_u64(vorrq_u64(xh, pv), all_ones);
            let ph_raw = vorrq_u64(mv, not_xh_pv);
            let mh_raw = vandq_u64(pv, xh);

            let inc = vandq_u64(vshlq_u64(ph_raw, neg_shift), one);
            let dec = vandq_u64(vshlq_u64(mh_raw, neg_shift), one);
            scores = vsubq_u64(vaddq_u64(scores, inc), dec);

            let ph = vshlq_n_u64::<1>(ph_raw);
            let mh = vshlq_n_u64::<1>(mh_raw);
            let not_xv_ph = veorq_u64(vorrq_u64(xv, ph), all_ones);
            pv = vorrq_u64(mh, not_xv_ph);
            mv = vandq_u64(ph, xv);

            let lane_min = vgetq_lane_u64::<0>(scores).min(vgetq_lane_u64::<1>(scores));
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

/// NEON (`2 x u64` lanes) batch Myers entry point.
#[cfg(target_arch = "aarch64")]
pub fn batch_myers64_min_cost_neon_entry(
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
    if std::arch::is_aarch64_feature_detected!("neon") {
        // SAFETY: `is_aarch64_feature_detected!("neon")` verified NEON availability on this CPU.
        unsafe {
            run_neon(patterns_peq, pat_len, &text[..n], &mut out_min_costs[..n]);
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
