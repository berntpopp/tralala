//! Whether a flank piece fits the locus repeat (cyclic motif or unit-triple windows).

use crate::catalog::LocusSpec;
use crate::genotype::params::ShortModelParams;
use crate::seq::{canonical_motif, normalize_base, revcomp_bytes};

#[expect(clippy::integer_division, reason = "1 mismatch per 12 bp tolerance")]
fn rescue_max_mism(k: usize, min_short_anchor_bp: usize) -> usize {
    if k >= min_short_anchor_bp {
        k / 12
    } else {
        // 8-9 bp pieces get one mismatch: SCA37's flank `AAATAAAT` is 1 off `(AAAAT)n`.
        usize::from(k >= 8)
    }
}

pub(super) fn has_window_within_mism(hay: &[u8], needle: &[u8], max_mism: usize) -> bool {
    hay.len() >= needle.len()
        && hay.windows(needle.len()).any(|w| {
            // Stop counting once over budget; only `<= max_mism` matters.
            w.iter()
                .zip(needle)
                .filter(|&(&x, &y)| normalize_base(x) != normalize_base(y))
                .take(max_mism + 1)
                .count()
                <= max_mism
        })
}

#[expect(
    clippy::integer_division,
    reason = "integer repeat tiling factor for cyclic motif substring check"
)]
pub(super) fn is_locus_repeat_substring(
    slice: &[u8],
    (locus, p): (&LocusSpec, &ShortModelParams),
) -> bool {
    if locus.canonical_motifs.contains(&canonical_motif(slice)) {
        return true;
    }
    let norm: Vec<u8> = slice.iter().copied().map(normalize_base).collect();
    let tol = rescue_max_mism(norm.len(), p.min_short_anchor_bp);
    for cm in &locus.canonical_motifs {
        if !cm.is_empty() {
            let reps = norm.len() / cm.len() + 3;
            // Periodic hay: windows starting at >= `cm.len()` repeat earlier ones.
            let lim = cm.len() + norm.len() - 1;
            if has_window_within_mism(&cm.repeat(reps)[..lim], &norm, tol)
                || has_window_within_mism(&revcomp_bytes(cm).repeat(reps)[..lim], &norm, tol)
            {
                return true;
            }
        }
    }
    let units = &locus.motifs_ref_oriented;
    units.len() > 1 && units.len() <= 16 && unit_triples_contain(units, &norm, tol)
}

/// Whether `norm` lies within `tol` mismatches of a window of any 3-unit concatenation (either
/// strand). Only windows starting in the first unit are scanned: a later start lies in the
/// prefix of a rotated triple, which the loop also visits.
fn unit_triples_contain(units: &[Vec<u8>], norm: &[u8], tol: usize) -> bool {
    let rcs: Vec<Vec<u8>> = units.iter().map(|u| revcomp_bytes(u)).collect();
    let (mut cat, mut rcat) = (Vec::new(), Vec::new());
    for (i1, u1) in units.iter().enumerate() {
        for (i2, u2) in units.iter().enumerate() {
            for (i3, u3) in units.iter().enumerate() {
                cat.clear();
                cat.extend_from_slice(u1);
                cat.extend_from_slice(u2);
                cat.extend_from_slice(u3);
                rcat.clear();
                rcat.extend_from_slice(&rcs[i3]);
                rcat.extend_from_slice(&rcs[i2]);
                rcat.extend_from_slice(&rcs[i1]);
                let lf = (u1.len() + norm.len()).saturating_sub(1).min(cat.len());
                let lr = (u3.len() + norm.len()).saturating_sub(1).min(rcat.len());
                if has_window_within_mism(&cat[..lf], norm, tol)
                    || has_window_within_mism(&rcat[..lr], norm, tol)
                {
                    return true;
                }
            }
        }
    }
    false
}
