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

/// HG002/CHM `chr3:164482171` (`AGAT`)14 whose right flank (`AGGAGAGAGATATATAAG` + `AGAT`n) is
/// repeat-like: a read ending in the tract had its right flank placed at the left junction, a
/// 0-unit enclosing read (four of nine; called 0,56 for truth 52,56). It only bounds from below.
#[test]
fn repeat_like_far_flank_piece_makes_no_contraction() -> Result<(), String> {
    let locus = parse_trgt_catalog("chr1\t3000\t3056\tID=T;MOTIFS=AGAT;STRUC=(AGAT)n\n")
        .map_err(|e| e.to_string())?
        .remove(0);
    let mut rng = RngStream::new(0x7F, "WS7P_CONTRACT");
    let mut rand = |n: usize| -> Vec<u8> {
        (0..n)
            .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
            .collect()
    };
    let (lf, tail) = (rand(3000), rand(3000));
    let rf = [&b"AGGAGAGAGATATATAAG"[..], &b"AGAT".repeat(13), &tail[..]].concat();
    let window = [&lf[..], &b"AGAT".repeat(14), &rf[..]].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window).map_err(|e| e.to_string())?;
    let prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &GenotypeConfig::default());
    let mut reads = Vec::new();
    for i in 0..6_usize {
        let (q, h) = (format!("t{i}"), 2_910 - i * 3);
        let p = i64::try_from(h).unwrap_or(0);
        reads.push(rec(&q, &window[h..h + 151], (p, 0x63, 60, 0)));
        reads.push(rec(&q, &window[h + 300..h + 451], (p + 300, 0x93, 60, 0)));
    }
    for i in 0..4_usize {
        let (q, h) = (format!("e{i}"), 2_960 + i * 2);
        let p = i64::try_from(h).unwrap_or(0);
        reads.push(rec(&q, &window[h..h + 151], (p, 0x63, 60, 0)));
        reads.push(rec(&q, &window[h + 300..h + 451], (p + 300, 0x93, 60, 0)));
    }
    let mut scratch = DecompScratch::default();
    let (f, _) = reconcile_and_classify_short_capped(&reads, &locus, &ref_ctx, &prof, &mut scratch);
    let units: Vec<u32> = f.enclosing.iter().map(|e| e.best_decomp.repcn).collect();
    assert!(units.iter().all(|&u| u >= 13), "{units:?}");
    assert!(units.len() >= 2, "true enclosing reads kept: {units:?}");
    Ok(())
}

/// syn `L362` (`TA`)14 with a `TA`-like right flank (`AATATATATATATAAAT`...): reads of a real
/// (`TA`)6 allele place that flank a unit off, so the junction bases mismatch it in phase. They
/// stay enclosing at 6; only an anchor unlike the flank in every phase slid (ws-7p review).
#[test]
fn phase_shifted_repeat_like_flank_keeps_a_real_contraction() -> Result<(), String> {
    let locus = parse_trgt_catalog("chr1\t3000\t3028\tID=T;MOTIFS=TA;STRUC=(TA)n\n")
        .map_err(|e| e.to_string())?
        .remove(0);
    let mut rng = RngStream::new(0x80, "WS7P_PHASE");
    let mut rand = |n: usize| -> Vec<u8> {
        (0..n)
            .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
            .collect()
    };
    let (lf, tail) = (rand(3000), rand(3000));
    let rf = [&b"AATATATATATATAAATATATATATATAAATATATATAT"[..], &tail[..]].concat();
    let window = [&lf[..], &b"TA".repeat(14), &rf[..]].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window).map_err(|e| e.to_string())?;
    let prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &GenotypeConfig::default());
    let hap = [&lf[..], &b"TA".repeat(6), &rf[..]].concat();
    let mut reads = Vec::new();
    for i in 0..8_usize {
        let (q, h) = (format!("s{i}"), 2_900 + i * 7);
        let p = i64::try_from(h).unwrap_or(0);
        reads.push(rec(&q, &hap[h..h + 151], (p, 0x63, 60, 0)));
        reads.push(rec(&q, &hap[h + 300..h + 451], (p + 284, 0x93, 60, 0)));
    }
    let mut scratch = DecompScratch::default();
    let (f, _) = reconcile_and_classify_short_capped(&reads, &locus, &ref_ctx, &prof, &mut scratch);
    let units: Vec<u32> = f.enclosing.iter().map(|e| e.best_decomp.repcn).collect();
    assert!(units.iter().filter(|&&u| u == 6).count() >= 6, "{units:?}");
    Ok(())
}

/// `FMR1` multi2 ml2 (truth 19/43, called 21/43 GQ 35): reads of the 19-unit allele
/// `(CGG)3 AGG (CGG)10 AGG (CGG)4` fit `two_AGG` best, a class that holds no fewer than 21
/// units. That class must not set the bar the other branches' read fit is measured against.
#[test]
fn a_class_below_its_count_floor_sets_no_fit_bar() -> Result<(), String> {
    // The sim's `FMR1` pack: in the repo's, topology dedup merges `two_AGG` into a fixed class.
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/fmr1_two_agg_pack.json"
    );
    let json = std::fs::read_to_string(path).map_err(|e| e.to_string())?;
    let locus = crate::catalog::load_pack_json(&json, "hg38").map_err(|e| e.to_string())?;
    let read = [
        b"CGG".repeat(3),
        b"AGG".to_vec(),
        b"CGG".repeat(10),
        b"AGG".to_vec(),
        b"CGG".repeat(4),
    ]
    .concat();
    let mut scratch = DecompScratch::new();
    let (best, decomps) =
        crate::automaton::decompose_slice_with_branches(&locus, &read, None, false, &mut scratch);
    let floor = |b: usize| locus.branches[b].count_floor();
    let is_two = |b: &crate::catalog::types::ClassBranch| {
        b.id == "two_AGG" || b.merged_ids.iter().any(|m| m == "two_AGG")
    };
    let ids: Vec<&str> = locus.branches.iter().map(|b| b.id.as_str()).collect();
    let two = locus
        .branches
        .iter()
        .position(is_two)
        .ok_or(format!("{ids:?}"))?;
    let (c2, ln2) = decomps[two].ok_or("no two_AGG fit")?;
    assert!(
        c2 < floor(two),
        "two_AGG holds {c2} >= {} {:?}",
        floor(two),
        locus.branches[two]
    );
    let feasible = decomps
        .iter()
        .enumerate()
        .filter_map(|(b, d)| d.filter(|&(c, _)| b == 0 || c >= floor(b)).map(|d| d.1))
        .fold(f64::NEG_INFINITY, f64::max);
    let norm = super::super::short_rates::feasible_fit_norm(&locus, &best, &decomps);
    assert!(
        ln2 > feasible,
        "two_AGG {ln2} is not the better fit ({feasible})"
    );
    assert!(
        (norm - feasible).abs() < 1e-9,
        "norm {norm}, feasible {feasible}"
    );
    Ok(())
}
