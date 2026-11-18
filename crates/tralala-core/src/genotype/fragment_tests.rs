//! `fragment.rs` unit tests.

use super::{
    ClassifyEnv, left_side_anchor, reconcile_and_classify_short_capped, right_side_anchor,
};
use crate::automaton::DecompScratch;
use crate::catalog::parse_trgt_catalog;
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::edge_chance::EdgeChance;
use crate::genotype::fragment_anchor::FlankRepeatMemo;
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::GenotypeConfig;
use crate::genotype::types::{LocusRefContext, RawReadRecord};
use crate::rng::RngStream;

/// A mate beside the locus window but on another `ref_id` is no positional side anchor.
#[test]
fn positional_side_anchor_requires_the_locus_contig() -> Result<(), String> {
    let locus = parse_trgt_catalog("chr1\t600\t660\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n")
        .map_err(|e| e.to_string())?
        .remove(0);
    let hap = [b"ACGT".repeat(150), b"CAG".repeat(20), b"TTGA".repeat(150)].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &hap).map_err(|e| e.to_string())?;
    let p = ShortModelParams::default();
    let env = |contig| ClassifyEnv {
        locus: &locus,
        ref_ctx: &ref_ctx,
        max_ins: 1_000,
        p,
        memo: FlankRepeatMemo::default(),
        edge: EdgeChance::new(&locus, &ref_ctx, &p),
        contig,
        sat: super::super::satellite::SatelliteGate::new((&locus, &ref_ctx), None, 1_000, &p),
        unique: super::super::unique_anchor::UniqueFlank::new(&locus, 20, 0.85),
    };
    let hit = env(None).anchor(&RawReadRecord::default());
    let mate = |ref_id, pos0, flag| RawReadRecord {
        ref_id,
        pos0,
        end0: pos0 + 150,
        flag,
        ..RawReadRecord::default()
    };
    let (fwd, rev) = (mate(1, 400, 0x41), mate(1, 700, 0x91));
    assert!(left_side_anchor(&fwd, &hit, &env(Some(0))).is_none());
    assert!(right_side_anchor(&rev, &hit, &env(Some(0))).is_none());
    // Same contig, or contig unknown (FASTQ-baited): the positional fallback still anchors.
    assert!(left_side_anchor(&fwd, &hit, &env(Some(1))).is_some());
    assert!(right_side_anchor(&rev, &hit, &env(None)).is_some());
    Ok(())
}

fn rec(q: &str, seq: &[u8], (pos0, flag, mapq, ref_id): (i64, u16, u8, i32)) -> RawReadRecord {
    RawReadRecord {
        qname: q.as_bytes().to_vec(),
        seq: seq.to_vec(),
        qual: vec![35; seq.len()],
        ref_id,
        pos0,
        end0: pos0 + i64::try_from(seq.len()).unwrap_or(0),
        mapq,
        flag,
        cigar_ops: vec![u32::try_from(seq.len()).unwrap_or(0) << 4],
        ..RawReadRecord::default()
    }
}

/// Ultra-deep: far-flank background pairs (no evidence, skipped anyway) must not count toward
/// `max_short_templates`, or striding drops anchored `IRR`s (FRAXE/C9 300x kept ~52 %).
#[test]
fn distant_background_does_not_thin_anchored_irrs() -> Result<(), String> {
    let locus = parse_trgt_catalog("chr1\t3000\t3060\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n")
        .map_err(|e| e.to_string())?
        .remove(0);
    let mut rng = RngStream::new(0x7E, "WS7R_THIN");
    let mut rand = |n: usize| -> Vec<u8> {
        (0..n)
            .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
            .collect()
    };
    let (lf, rf) = (rand(3000), rand(3000));
    let window = [&lf[..], &b"CAG".repeat(20), &rf[..]].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window).map_err(|e| e.to_string())?;
    let mut prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &GenotypeConfig::default());
    prof.short_model.max_short_templates = 50;
    let mut reads = Vec::new();
    for h in (0..2_000_usize).step_by(10) {
        let (q, p) = (format!("bg{h:05}"), i64::try_from(h).unwrap_or(0));
        reads.push(rec(&q, &window[h..h + 150], (p, 0x63, 60, 0)));
        reads.push(rec(&q, &window[h + 250..h + 400], (p + 250, 0x93, 60, 0)));
    }
    let pure = b"CAG".repeat(50);
    for i in 0..10_usize {
        let (q, h) = (format!("irr{i:02}"), 2_700 + i * 10);
        let p = i64::try_from(h).unwrap_or(0);
        reads.push(rec(&q, &window[h..h + 150], (p, 0x61, 60, 0)));
        reads.push(rec(&q, &pure, (9_000, 0x91, 3, 1)));
    }
    // Enclosing reads fix the locus contig, which the background test needs.
    for i in 0..5_usize {
        let (q, h) = (format!("enc{i}"), 2_930 + i);
        let p = i64::try_from(h).unwrap_or(0);
        reads.push(rec(&q, &window[h..h + 150], (p, 0x63, 60, 0)));
        reads.push(rec(&q, &window[h + 300..h + 450], (p + 300, 0x93, 60, 0)));
    }
    let mut scratch = DecompScratch::default();
    let (f, ratio) =
        reconcile_and_classify_short_capped(&reads, &locus, &ref_ctx, &prof, &mut scratch);
    assert_eq!(f.anchored_irrs.len(), 10);
    assert!((ratio - 1.0).abs() < 1e-12, "thin ratio {ratio}");
    Ok(())
}
