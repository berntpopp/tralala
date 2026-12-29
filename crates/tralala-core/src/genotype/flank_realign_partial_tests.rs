//! Partial-unit `flank_realign` tests (`#100`, `past_ref` rounding).

use std::sync::OnceLock;

use super::realign_hit;
use crate::catalog::{LocusSpec, parse_trgt_catalog};
use crate::genotype::fragment_anchor::{FLANK_PROBE_BP, ReadAnchorHit};
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::LocusRefContext;
use crate::rng::RngStream;

fn rand_dna(n: usize, label: &str) -> Vec<u8> {
    let mut rng = RngStream::new(0x100, &format!("tralala-caller/1\0{label}"));
    (0..n)
        .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
        .collect()
}

fn partial_locus(
    left: &[u8],
    tract: &[u8],
    right: &[u8],
    unit: &str,
) -> Result<(LocusSpec, LocusRefContext, Vec<u8>), String> {
    let start0 = left.len();
    let end = start0 + tract.len();
    let reference = [left, tract, right].concat();
    let bed = format!("chr1\t{start0}\t{end}\tID=PARTIAL;MOTIFS={unit};STRUC=({unit})n\n");
    let locus = parse_trgt_catalog(&bed)
        .map_err(|e| e.to_string())?
        .remove(0);
    let ctx = LocusRefContext::from_window(&locus, 0, &reference).map_err(|e| e.to_string())?;
    Ok((locus, ctx, reference))
}

/// On a partial-unit locus where `nearest_units(ref_len_bp, u) * u > ref_len_bp` (e.g. `43 bp`
/// of `GATA` -> `11` units, `11 * 4 = 44 > 43`), a contracted full-anchor read (`cur = 10`,
/// `best = 11`) must NOT be blocked by `past_ref`.
#[test]
fn past_ref_allows_restoring_contracted_read_to_rounded_ref_units() -> Result<(), String> {
    let left = rand_dna(200, "past_ref_L");
    let right = rand_dna(200, "past_ref_R");
    let tract = [b"GATA".repeat(10).as_slice(), b"GAT"].concat(); // 43 bp -> nearest_units(43, 4) = 11
    let (locus, ctx, reference) = partial_locus(&left, &tract, &right, "GATA")?;
    let p = ShortModelParams::default();

    // Full-anchor read (`left_anchor_bp = 64, right_anchor_bp = 64`, `!short_anchor`) whose right
    // anchor slid inward by 1 unit (4 bp), leaving a contracted 39 bp tract (`cur = 10`).
    let read_start = 200 - FLANK_PROBE_BP;
    let read_end = 200 + tract.len() + FLANK_PROBE_BP;
    let seq = reference[read_start..read_end].to_vec();
    let mut hit = ReadAnchorHit {
        qual_plus: vec![37; seq.len()],
        seq_plus: seq,
        left_end: Some(FLANK_PROBE_BP),
        right_start: Some(FLANK_PROBE_BP + tract.len() - 4),
        left_anchor_bp: FLANK_PROBE_BP,
        right_anchor_bp: FLANK_PROBE_BP,
        reverse: false,
        ambiguous_end: false,
    };
    let guard = [OnceLock::new(), OnceLock::new()];
    realign_hit(&mut hit, (&locus, &p), &ctx, FLANK_PROBE_BP, &guard);

    assert_eq!(
        hit.right_start,
        Some(FLANK_PROBE_BP + tract.len()),
        "contracted full-anchor read must be restored to rounded ref_units (11), not blocked by 44 > 43"
    );
    Ok(())
}

/// On the same `43 bp` (`ref_units = 11`) partial-unit locus, a full-anchor read (`!short_anchor`)
/// whose best count is `12` (`> ref_units`) must still be blocked by `past_ref`.
#[test]
fn past_ref_still_blocks_full_anchor_expansion_beyond_rounded_ref_units() -> Result<(), String> {
    let left = rand_dna(200, "past_ref_blk_L");
    let right = rand_dna(200, "past_ref_blk_R");
    let ref_tract = [b"GATA".repeat(10).as_slice(), b"GAT"].concat(); // 43 bp -> 11 units
    let (locus, ctx, _) = partial_locus(&left, &ref_tract, &right, "GATA")?;
    let p = ShortModelParams::default();

    // Expanded 12-unit read (`47 bp` tract) whose anchors were mis-placed at `39 bp` (`cur = 10`).
    let exp_tract = [b"GATA".repeat(11).as_slice(), b"GAT"].concat();
    let seq = [
        &left[left.len() - FLANK_PROBE_BP..],
        exp_tract.as_slice(),
        &right[..FLANK_PROBE_BP],
    ]
    .concat();
    let mut hit = ReadAnchorHit {
        qual_plus: vec![37; seq.len()],
        seq_plus: seq,
        left_end: Some(FLANK_PROBE_BP),
        right_start: Some(FLANK_PROBE_BP + 39),
        left_anchor_bp: FLANK_PROBE_BP,
        right_anchor_bp: FLANK_PROBE_BP,
        reverse: false,
        ambiguous_end: false,
    };
    let guard = [OnceLock::new(), OnceLock::new()];
    realign_hit(&mut hit, (&locus, &p), &ctx, FLANK_PROBE_BP, &guard);

    assert_eq!(
        hit.right_start,
        Some(FLANK_PROBE_BP + 39),
        "full-anchor read must not expand past rounded ref_units (12 > 11)"
    );
    Ok(())
}

/// A2 (`#100`): on a half-unit locus `(AT)10 A` (`21 bp`, `u = 2`, `rem = 1`), the partial-unit
/// template `L · (AT)^n · A · R` gives an exact 0-indel fit at `n = 10` instead of a 1-indel tie
/// between `n = 10` and `n = 11`, restoring a contracted short-anchor read (`19 bp`) to `21 bp`.
#[test]
fn partial_unit_template_restores_contracted_half_unit_read() -> Result<(), String> {
    let left = rand_dna(200, "part_half_L");
    let right = rand_dna(200, "part_half_R");
    let tract = [b"AT".repeat(10).as_slice(), b"A"].concat(); // 21 bp -> nearest_units(21, 2) = 10
    let (locus, ctx, reference) = partial_locus(&left, &tract, &right, "AT")?;
    let p = ShortModelParams::default();

    // Short-anchor read (`right_anchor_bp = 20`) whose right anchor slid inward by 2 bp (`19 bp`).
    let read_start = 200 - 64;
    let read_end = 200 + tract.len() + 20;
    let seq = reference[read_start..read_end].to_vec();
    let mut hit = ReadAnchorHit {
        qual_plus: vec![37; seq.len()],
        seq_plus: seq,
        left_end: Some(64),
        right_start: Some(64 + tract.len() - 2),
        left_anchor_bp: 64,
        right_anchor_bp: 20,
        reverse: false,
        ambiguous_end: false,
    };
    let guard = [OnceLock::new(), OnceLock::new()];
    realign_hit(&mut hit, (&locus, &p), &ctx, FLANK_PROBE_BP, &guard);

    assert_eq!(
        hit.right_start,
        Some(64 + tract.len()),
        "half-unit contracted read must be restored to 21 bp (10 units)"
    );
    Ok(())
}

/// A2 (`#100`): on a half-unit locus `(AT)10 A` (`21 bp`, `u = 2, rem = 1, ref_u = 10`), `L · U^n · R`
/// ties `n = 10` (1 ins `-5.5`) and `n = 11` (1 del `-5.5`), so `llr = 0.0 < min_llr` and a
/// short-anchor read mis-anchored 1 unit outward (`cur = 11`, `23 bp`) is never pulled back to
/// `10` units. With the partial-unit template `L · (AT)^n · A · R`, `n = 10` scores `0.0` vs
/// `n = 11` at `-11.0` (`llr = +11.0`), restoring `rs` to `64 + 21`.
#[test]
fn partial_unit_template_pulls_half_unit_overanchored_read_back_to_ref() -> Result<(), String> {
    let left = rand_dna(200, "part_pull_L");
    let right = rand_dna(200, "part_pull_R");
    let tract = [b"AT".repeat(10).as_slice(), b"A"].concat(); // 21 bp -> nearest_units(21, 2) = 10
    let (locus, ctx, reference) = partial_locus(&left, &tract, &right, "AT")?;
    let p = ShortModelParams::default();

    // Short-anchor read mis-anchored 2 bp outward (`rs = 64 + 23`, `cur = 11`, `(rs - le) % 2 == 1`).
    let seq = reference[200 - 64..200 + tract.len() + 20].to_vec();
    let mut hit = ReadAnchorHit {
        qual_plus: vec![37; seq.len()],
        seq_plus: seq,
        left_end: Some(64),
        right_start: Some(64 + tract.len() + 2),
        left_anchor_bp: 64,
        right_anchor_bp: 18,
        reverse: false,
        ambiguous_end: false,
    };
    let guard = [OnceLock::new(), OnceLock::new()];
    realign_hit(&mut hit, (&locus, &p), &ctx, FLANK_PROBE_BP, &guard);

    assert_eq!(
        hit.right_start,
        Some(64 + tract.len()),
        "half-unit template must break the n=10/n=11 tie and pull cur=11 back to 21 bp (10 units)"
    );
    Ok(())
}

/// A2 safety gate (`68/71 bp` polymorphic partial-end deletion): on a `71 bp` `(GATA)17 GAT`
/// locus (`ref_len % 4 == 3`), a read from a polymorphic `68 bp` (`(GATA)17`, `(rs - le) % 4 == 0`)
/// allele MUST NOT enter the partial-unit template or snap to `71 bp` (`18` units).
#[test]
fn polymorphic_68_71_partial_end_deletion_never_snaps() -> Result<(), String> {
    let left = rand_dna(200, "poly68_L");
    let right = rand_dna(200, "poly68_R");
    let ref_tract = [b"GATA".repeat(17).as_slice(), b"GAT"].concat(); // 71 bp, rem = 3
    let (locus, ctx, _) = partial_locus(&left, &ref_tract, &right, "GATA")?;
    let p = ShortModelParams::default();

    // Read of the polymorphic 68 bp allele (partial `GAT` end deleted) with a short right anchor.
    let del_tract = b"GATA".repeat(17); // 68 bp, rem = 0 != 3
    let seq = [&left[left.len() - 60..], del_tract.as_slice(), &right[..20]].concat();
    let mut hit = ReadAnchorHit {
        qual_plus: vec![37; seq.len()],
        seq_plus: seq,
        left_end: Some(60),
        right_start: Some(60 + del_tract.len()),
        left_anchor_bp: 60,
        right_anchor_bp: 20,
        reverse: false,
        ambiguous_end: false,
    };
    let guard = [OnceLock::new(), OnceLock::new()];
    realign_hit(&mut hit, (&locus, &p), &ctx, FLANK_PROBE_BP, &guard);

    assert_eq!(
        (hit.left_end, hit.right_start),
        (Some(60), Some(60 + del_tract.len())),
        "polymorphic 68 bp deletion allele must not snap to 71 bp partial-unit reference"
    );
    Ok(())
}
