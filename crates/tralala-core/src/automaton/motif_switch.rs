//! Dynamic motif-switch scanner (`Opus M4`) when catalog branches have purity `< 0.70`.

use crate::automaton::{DecompositionResult, qual_emission_ln};
use crate::num::usize_to_f64;
use crate::seq::{base_to_2bit, canonical_motif, normalize_base};

/// Minimum repeat-slice length in bp required before attempting de-novo motif discovery.
const MIN_MOTIF_SWITCH_LEN: usize = 15;

/// Minimum purity (`>= 0.85`) required to accept an unlisted dynamic motif.
const MIN_DYNAMIC_PURITY: f64 = 0.85;

/// Indel transition log-penalty during cyclic motif scoring.
const LN_INDEL: f64 = -5.5;

fn is_primitive_period(motif: &[u8]) -> bool {
    let k = motif.len();
    for p in 1..k {
        if k.is_multiple_of(p) && motif.chunks_exact(p).all(|c| c == &motif[..p]) {
            return false;
        }
    }
    true
}

fn find_dominant_kmer(slice: &[u8], k: usize) -> Option<Vec<u8>> {
    if slice.len() < 3 * k {
        return None;
    }
    // Encode k-mer (k <= 6 => 12 bits <= 4096 buckets) on the stack with zero heap churn!
    let num_buckets = 1_usize << (2 * k);
    let mut counts = vec![0_u16; num_buckets];
    let mask = num_buckets - 1;
    let mut rolling = 0_usize;
    let mut valid = 0_usize;
    let mut best_code = 0_usize;
    let mut best_count = 0_u16;

    for &b in slice {
        let Some(bits) = base_to_2bit(b) else {
            valid = 0;
            continue;
        };
        rolling = ((rolling << 2) | usize::from(bits)) & mask;
        valid += 1;
        if valid >= k {
            let c = counts[rolling].saturating_add(1);
            counts[rolling] = c;
            if c > best_count {
                best_count = c;
                best_code = rolling;
            }
        }
    }
    if best_count < 2 {
        return None;
    }
    let mut motif = vec![b'A'; k];
    for i in (0..k).rev() {
        let two_bit = (best_code >> (2 * (k - 1 - i))) & 0b11;
        motif[i] = match two_bit {
            0 => b'A',
            1 => b'C',
            2 => b'G',
            _ => b'T',
        };
    }
    if !is_primitive_period(&motif) {
        return None;
    }
    Some(motif)
}

/// Scores cyclic wraparound alignment of `slice` against `(motif)+`, returning `(ln_score, edits, units)`.
fn score_cyclic_motif(slice: &[u8], quals: Option<&[u8]>, motif: &[u8]) -> (f64, u32, u32) {
    let k = motif.len();
    let mut prev_score = vec![f64::NEG_INFINITY; k];
    let mut prev_edits = vec![u32::MAX; k];
    let mut prev_units = vec![0_u32; k];
    let mut cur_score = vec![f64::NEG_INFINITY; k];
    let mut cur_edits = vec![u32::MAX; k];
    let mut cur_units = vec![0_u32; k];

    // Allow starting at phase 0 (or any phase with tiny -0.2 tie-break).
    for p in 0..k {
        prev_score[p] = if p == 0 { 0.0 } else { -0.2 };
        prev_edits[p] = 0;
    }

    for (idx, &raw_b) in slice.iter().enumerate() {
        let b = normalize_base(raw_b);
        let q = quals.and_then(|qs| qs.get(idx).copied()).unwrap_or(30);
        let (ln_m, ln_mm) = qual_emission_ln(q);

        for p in 0..k {
            let prev_p = if p == 0 { k - 1 } else { p - 1 };
            let is_match = b == motif[p];
            let step_sc = prev_score[prev_p] + if is_match { ln_m } else { ln_mm };
            let step_ed = prev_edits[prev_p].saturating_add(u32::from(!is_match));
            let step_un = prev_units[prev_p] + u32::from(p + 1 == k);

            let ins_sc = prev_score[p] + LN_INDEL;
            let ins_ed = prev_edits[p].saturating_add(1);
            let ins_un = prev_units[p];

            if step_sc >= ins_sc {
                cur_score[p] = step_sc;
                cur_edits[p] = step_ed;
                cur_units[p] = step_un;
            } else {
                cur_score[p] = ins_sc;
                cur_edits[p] = ins_ed;
                cur_units[p] = ins_un;
            }
        }
        // Single pass for template base deletion (`p - 1 -> p` without consuming read base).
        for _ in 0..2 {
            for p in 0..k {
                let prev_p = if p == 0 { k - 1 } else { p - 1 };
                let del_sc = cur_score[prev_p] + LN_INDEL;
                if del_sc > cur_score[p] {
                    cur_score[p] = del_sc;
                    cur_edits[p] = cur_edits[prev_p].saturating_add(1);
                    cur_units[p] = cur_units[prev_p] + u32::from(p + 1 == k);
                }
            }
        }
        std::mem::swap(&mut prev_score, &mut cur_score);
        std::mem::swap(&mut prev_edits, &mut cur_edits);
        std::mem::swap(&mut prev_units, &mut cur_units);
    }

    let mut best_p = k - 1;
    for p in 0..k {
        if prev_score[p] > prev_score[best_p] {
            best_p = p;
        }
    }
    (prev_score[best_p], prev_edits[best_p], prev_units[best_p])
}

/// Scans pentamers, hexamers, triplets, tetramers, and dimers for an unlisted motif expansion.
pub(crate) fn try_dynamic_motif_switch(
    slice_ref_plus: &[u8],
    quals_ref_plus: Option<&[u8]>,
    motif_slots: usize,
    best_catalog: &DecompositionResult,
) -> Option<DecompositionResult> {
    if slice_ref_plus.len() < MIN_MOTIF_SWITCH_LEN {
        return None;
    }
    let n_f64 = usize_to_f64(slice_ref_plus.len());
    let mut best_dyn: Option<DecompositionResult> = None;

    for &k in &[5_usize, 6, 3, 4, 2] {
        let Some(motif) = find_dominant_kmer(slice_ref_plus, k) else {
            continue;
        };
        let (ln_score, edits, units) = score_cyclic_motif(slice_ref_plus, quals_ref_plus, &motif);
        let purity = (1.0 - f64::from(edits) / n_f64).clamp(0.0, 1.0);
        if purity < MIN_DYNAMIC_PURITY {
            continue;
        }
        // BIC model-selection complexity penalty (`Opus M4`): k free DNA bases + k/2 * ln(|S|).
        let k_f64 = usize_to_f64(k);
        let bic_penalty = k_f64.mul_add(4.0_f64.ln(), 0.5 * k_f64 * n_f64.ln());
        let penalized_ln_score = ln_score - bic_penalty;
        if penalized_ln_score <= best_catalog.ln_likelihood {
            continue;
        }
        let canon = canonical_motif(&motif);
        let branch_id = format!("novel:{}", String::from_utf8_lossy(&canon));
        let candidate = DecompositionResult {
            branch_idx: usize::MAX,
            branch_id,
            repcn: units,
            allele_bp: u32::try_from(slice_ref_plus.len()).unwrap_or(u32::MAX),
            segment_counts: vec![units],
            motif_counts: vec![0; motif_slots],
            unit_chain: Vec::new(),
            purity,
            ln_likelihood: penalized_ln_score,
            detected_variants: Vec::new(),
        };
        if best_dyn
            .as_ref()
            .is_none_or(|prev| candidate.ln_likelihood > prev.ln_likelihood)
        {
            best_dyn = Some(candidate);
        }
    }
    best_dyn
}
