use super::super::locate_read_anchors;
use super::super::tests::{FMR1_LEFT, FMR1_RIGHT};
use crate::catalog::parse_trgt_catalog;
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::{LocusRefContext, RawReadRecord};
use crate::rng::RngStream;

/// A 150 bp read: `150 - k` CGG bases and a `k` bp FMR1 flank piece (left or right of a 60 bp
/// tract at 200..260) with `n_err` random substitutions; returns it and the substituted offsets.
fn snv_read(
    rng: &mut RngStream,
    left: bool,
    k: usize,
) -> Result<(RawReadRecord, Vec<usize>), String> {
    let mut piece = if left {
        FMR1_LEFT[FMR1_LEFT.len() - k..].to_vec()
    } else {
        FMR1_RIGHT[..k].to_vec()
    };
    let n_err = if k >= 12 { 2 } else { 1 };
    let mut at = Vec::new();
    while at.len() < n_err {
        let i = usize::try_from(rng.below(k as u64)).map_err(|e| e.to_string())?;
        if !at.contains(&i) {
            let alts: Vec<u8> = b"ACGT".iter().copied().filter(|&b| b != piece[i]).collect();
            piece[i] = alts[usize::try_from(rng.below(3)).map_err(|e| e.to_string())?];
            at.push(i);
        }
    }
    let rep = b"CGG".repeat(60);
    let k_i = i64::try_from(k).map_err(|e| e.to_string())?;
    let (seq, pos0) = if left {
        ([&piece[..], &rep[..150 - k]].concat(), 200 - k_i)
    } else {
        (
            [&rep[rep.len() - (150 - k)..], &piece[..]].concat(),
            260 + k_i - 150,
        )
    };
    let rec = RawReadRecord {
        seq,
        qual: vec![37; 150],
        pos0,
        end0: pos0 + 150,
        mapq: 60,
        cigar_ops: vec![150 << 4],
        ..RawReadRecord::default()
    };
    Ok((rec, at))
}

/// One read per (side, k, draw) from [`snv_read`]: a flank SNV, plus a second error past the
/// `k / 12` Hamming cap when `k >= 12` (WS-3Q: sim RUNX2 `+0` SNV in an 11 bp piece, FXS t2t
/// SNV + error in 16 bp). The base-quality flank-vs-repeat score still places the junction
/// (1 bp slack when an error sits on the junction base); with the score off (default) most stay unanchored.
#[test]
fn snv_in_a_short_terminal_flank_piece_still_anchors() -> Result<(), String> {
    let mut specs =
        parse_trgt_catalog("chrX\t200\t260\tID=FMR1;MOTIFS=CGG,AGG;STRUC=(CGG)n(AGG)n\n")
            .map_err(|e| e.to_string())?;
    let locus = specs.remove(0);
    let window = [FMR1_LEFT, &b"CGG".repeat(20), FMR1_RIGHT].concat();
    let ctx = LocusRefContext::from_window(&locus, 0, &window).map_err(|e| e.to_string())?;
    let mut rng = RngStream::new(0x3A, "tralala-caller/1\0ws3q");
    let off = ShortModelParams::default();
    let mut on = ShortModelParams::default();
    on.terminal_anchor.min_llr = Some(6.9);
    let (mut bad, mut off_anchored, mut n) = (Vec::new(), 0_usize, 0_usize);
    for (left, k) in [false, true]
        .into_iter()
        .flat_map(|l| (10..=20).map(move |k| (l, k)))
    {
        for _ in 0..6 {
            let (rec, at) = snv_read(&mut rng, left, k)?;
            let want = if left {
                (Some(k), None)
            } else {
                (None, Some(150 - k))
            };
            let edge = usize::from(at.contains(&if left { k - 1 } else { 0 }));
            let near = |a: Option<usize>, b: Option<usize>| match (a, b) {
                (Some(x), Some(y)) => x.abs_diff(y) <= edge,
                (x, y) => x == y,
            };
            let got = locate_read_anchors(&rec, &locus, &ctx, &on);
            if !(near(got.left_end, want.0) && near(got.right_start, want.1)) {
                bad.push((left, k, at, got.left_end, got.right_start));
            }
            let got_off = locate_read_anchors(&rec, &locus, &ctx, &off);
            off_anchored +=
                usize::from(got_off.left_end.is_some() || got_off.right_start.is_some());
            n += 1;
        }
    }
    if !bad.is_empty() {
        return Err(format!(
            "misplaced (left, k, errors at, left_end, right_start): {bad:?}"
        ));
    }
    if off_anchored * 2 > n {
        return Err(format!(
            "with the score off {off_anchored}/{n} anchor: test too easy"
        ));
    }
    Ok(())
}
