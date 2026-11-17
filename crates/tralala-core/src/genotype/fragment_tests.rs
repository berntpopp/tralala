//! `fragment.rs` unit tests.

use super::{ClassifyEnv, left_side_anchor, right_side_anchor};
use crate::catalog::parse_trgt_catalog;
use crate::genotype::edge_chance::EdgeChance;
use crate::genotype::fragment_anchor::FlankRepeatMemo;
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::{LocusRefContext, RawReadRecord};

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
