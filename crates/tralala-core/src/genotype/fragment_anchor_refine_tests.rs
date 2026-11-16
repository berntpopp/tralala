use super::super::locate_read_anchors;
use crate::automaton::{DecompScratch, decompose_slice};
use crate::catalog::parse_trgt_catalog;
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::{LocusRefContext, RawReadRecord};
use crate::rng::RngStream;

/// Repeat units counted between the anchors of every error-free 150 bp read over `units` of
/// `unit` after `left_tail` (each read placed `off` bp from its true position: a mate rescued
/// off-target, whose coordinates cannot place a periodic flank), with an enclosing slice. `snp`:
/// `(bp before the junction, base)` of a sample variant in the left flank, absent from the reference.
fn enclosed_counts(
    left_tail: &[u8],
    (unit, units): (&[u8], usize),
    (off, snp): (i64, Option<(usize, u8)>),
    p: &ShortModelParams,
) -> Vec<(usize, u32)> {
    let mut rng = RngStream::new(0x31, "WS3L_JUNCTION");
    let mut rand = |n: usize| -> Vec<u8> {
        (0..n)
            .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
            .collect()
    };
    let left = [rand(200 - left_tail.len()), left_tail.to_vec()].concat();
    let right = [b"T".to_vec(), rand(199)].concat();
    let bed =
        "chr9\t200\t230\tID=J;MOTIFS=X;STRUC=(X)n\n".replace('X', &String::from_utf8_lossy(unit));
    let Ok(mut specs) = parse_trgt_catalog(&bed) else {
        return Vec::new();
    };
    let locus = specs.remove(0);
    let window = [&left[..], &unit.repeat(10), &right[..]].concat();
    let Ok(ctx) = LocusRefContext::from_window(&locus, 0, &window) else {
        return Vec::new();
    };
    let mut hap_left = left.clone();
    if let Some((bp, base)) = snp {
        let at = hap_left.len() - bp;
        hap_left[at] = base;
    }
    let hap = [&hap_left[..], &unit.repeat(units), &right[..]].concat();
    let mut scratch = DecompScratch::default();
    let mut out = Vec::new();
    for h in 0..=hap.len() - 150 {
        let pos0 = i64::try_from(h).unwrap_or(0) + off;
        let rec = RawReadRecord {
            seq: hap[h..h + 150].to_vec(),
            qual: vec![37; 150],
            pos0,
            end0: pos0 + 150,
            mapq: 60,
            cigar_ops: vec![150 << 4],
            ..RawReadRecord::default()
        };
        let hit = locate_read_anchors(&rec, &locus, &ctx, p);
        if let (Some(le), Some(rs)) = (hit.left_end, hit.right_start)
            && le <= rs
        {
            let cn = decompose_slice(&locus, &hit.seq_plus[le..rs], None, false, &mut scratch);
            out.push((h, cn.repcn));
        }
    }
    out
}

/// TCF4 `(GAG)n` before `(CAG)n`: a read holding < 20 bp of that flank must not reach a 20 bp
/// probe by reading the first `CAG`s as `GAG` with mismatches (39 units counted 37-38).
#[test]
fn near_motif_flank_anchor_does_not_swallow_units() {
    let near = b"GAGGAGGAGGAGGAGAAGGAGGAGGAGGAGGAGGAG";
    let got = enclosed_counts(near, (b"CAG", 39), (0, None), &ShortModelParams::default());
    let bad: Vec<_> = got.iter().filter(|g| g.1 != 39).collect();
    assert!(
        !got.is_empty() && bad.is_empty(),
        "(offset, repcn) off 39: {bad:?}"
    );
}

/// FRDA poly-A before `(GAA)n`, read rescued off-target: 34 units, never 33.
#[test]
fn poly_a_flank_anchor_off_target_does_not_swallow_units() {
    let near = [b"TAC".as_slice(), &[b'A'; 18]].concat();
    let got = enclosed_counts(
        &near,
        (b"GAA", 34),
        (50_000_000, None),
        &ShortModelParams::default(),
    );
    let bad: Vec<_> = got.iter().filter(|g| g.1 != 34).collect();
    assert!(bad.is_empty(), "(offset, repcn) off 34: {bad:?}");
}

/// A sample SNP 3-6 bp before the junction in a 27 bp poly-A (`(GAA)20`): at the true junction
/// the moved `CAA`/`GAA..` bases fit the unit with one error as well as the flank does, so the
/// refinement may only move a read's count onto the truth (review probe: reads counted 20
/// moved to 21-22).
#[test]
fn flank_snp_next_to_poly_a_does_not_move_the_junction() {
    let near = [b"TAC".as_slice(), &[b'A'; 27]].concat();
    let on = ShortModelParams::default();
    let off = ShortModelParams {
        junction_refine_max_units: 0,
        ..on
    };
    for snp in [(3, b'C'), (6, b'G'), (4, b'T'), (5, b'C')] {
        let at = (50_000_000, Some(snp));
        let base = enclosed_counts(&near, (b"GAA", 20), at, &off);
        let got = enclosed_counts(&near, (b"GAA", 20), at, &on);
        let moved: Vec<_> = got
            .iter()
            .zip(&base)
            .filter(|(g, b)| g != b && g.1 != 20)
            .collect();
        let exact = base.iter().filter(|b| b.1 == 20).count();
        assert!(
            exact > 20 && moved.is_empty(),
            "snp {snp:?}: (new, old) {moved:?}"
        );
    }
}
