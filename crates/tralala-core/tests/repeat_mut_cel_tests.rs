//! CEL (MODY8) VNTR frameshift calls on noisy ONT long reads (#71).

use std::error::Error;
use std::fs;
use std::path::Path;

use tralala_core::catalog::{LocusSpec, load_pack_json};
use tralala_core::genotype::{AssayMode, GenotypeConfig, PcrMode, TechMode, genotype_locus};
use tralala_core::repeat_mut::{RepeatMutStatus, VntrMutFilter, VntrMutTier};
use tralala_core::rng::RngStream;

use crate::repeat_mut_common;
use repeat_mut_common::*;

type TestResult = Result<(), Box<dyn Error>>;
type CelCall = (RepeatMutStatus, Vec<VntrMutFilter>, Option<String>);

const CEL_ORDER: &str = "v0 v1 R R R R R R R v2 v3 v2 R v4 R v5 v6";

fn load_cel() -> Result<LocusSpec, Box<dyn Error>> {
    let p = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/MODY8_CEL.sim-76c3ec7.pack.json");
    Ok(load_pack_json(&fs::read_to_string(p)?, "hg38")?)
}

fn ont_cfg() -> GenotypeConfig {
    GenotypeConfig {
        tech: TechMode::Ont,
        assay: AssayMode::Wgs,
        pcr: PcrMode::PcrFree,
        ..GenotypeConfig::default()
    }
}

/// CEL DEL4 deletes a C of the (C)8 that spans units 3|4 (`...CCCCCC|CC...`). Long reads may
/// align the slip to unit 3's tail; it must still match the catalogue's unit-4 edit (#71).
#[test]
fn ont_cel_del1_del4_del5_are_detected_as_the_catalogued_edit() -> TestResult {
    let cel = load_cel()?;
    let umap = muc1_unit_map(&cel);
    let order = CEL_ORDER;
    let build = |del_unit: Option<usize>| {
        let mut out = Vec::new();
        for (i, s) in order.split(' ').enumerate() {
            let u = &umap[s];
            out.extend_from_slice(if del_unit == Some(i + 1) { &u[1..] } else { u });
        }
        out
    };
    let wt = build(None);
    let fx = make_locus_window(cel, &wt, 1_200, 0x000C_E14D)?;
    let ont_cfg = ont_cfg();
    // DEL1 (v0 head), DEL4 and DEL5 (R head after an R tail: one (C)8 across the boundary).
    for del_unit in [1, 4, 5] {
        let del = build(Some(del_unit));
        let mut reads = Vec::new();
        add_noisy_ont_spanning_reads(&mut reads, &fx.lf, &wt, &fx.rf, ("cwt", 25, 0x500));
        add_noisy_ont_spanning_reads(&mut reads, &fx.lf, &del, &fx.rf, ("cdel", 25, 0x600));
        let rm = genotype_locus(&fx.spec, &fx.ref_ctx, &reads, &ont_cfg, None).repeat_mut;
        assert_eq!(
            rm.status,
            RepeatMutStatus::Detected,
            "DEL{del_unit}: {:?}",
            rm.calls
        );
        let call = rm.calls.first();
        let cat = call.and_then(|c| c.catalog_id.as_deref());
        assert_eq!(cat, Some("del1_proximal"), "DEL{del_unit}: {call:?}");
    }
    Ok(())
}

/// One CEL molecule: `del_unit` (1-based) loses its head base; every other unit whose head
/// continues the previous unit's C tail slips one C with probability `slip` (ONT, #261).
fn cel_molecule(
    umap: &std::collections::BTreeMap<String, Vec<u8>>,
    del_unit: Option<usize>,
    slip: (u64, &mut RngStream),
) -> Vec<u8> {
    let (per_mille, rng) = slip;
    let mut out: Vec<u8> = Vec::new();
    for (i, s) in CEL_ORDER.split(' ').enumerate() {
        let u = &umap[s];
        let c_run = out.last() == Some(&b'C') && u.first() == Some(&b'C');
        let slipped = c_run && rng.next_u64() % 1000 < per_mille;
        let drop = del_unit == Some(i + 1) || slipped;
        out.extend_from_slice(if drop { &u[1..] } else { u });
    }
    out
}

/// `n_wt` wild-type plus `n_mut` DEL5 ONT reads, all with per-boundary C slips.
fn call_cel_with_slips(n_wt: usize, n_mut: usize, slip: u64) -> Result<CelCall, Box<dyn Error>> {
    call_cel_seeded(n_wt, n_mut, slip, slip)
}

fn call_cel_seeded(
    n_wt: usize,
    n_mut: usize,
    slip: u64,
    seed0: u64,
) -> Result<CelCall, Box<dyn Error>> {
    let cel = load_cel()?;
    let umap = muc1_unit_map(&cel);
    let mut rng = RngStream::new(seed0, "cel-slip");
    let wt = cel_molecule(&umap, None, (0, &mut rng));
    let fx = make_locus_window(cel, &wt, 1_200, 0x000C_E15A)?;
    let mut reads = Vec::new();
    for i in 0..n_wt + n_mut {
        let mol = cel_molecule(&umap, (i >= n_wt).then_some(5), (slip, &mut rng));
        let seed = 0x700 + seed0 * 1000 + u64::try_from(i)?;
        add_noisy_ont_spanning_reads(
            &mut reads,
            &fx.lf,
            &mol,
            &fx.rf,
            (&format!("s{i}"), 1, seed),
        );
    }
    let rm = genotype_locus(&fx.spec, &fx.ref_ctx, &reads, &ont_cfg(), None).repeat_mut;
    let cat = rm.calls.first().and_then(|c| c.catalog_id.clone());
    Ok((rm.status, rm.filters, cat))
}

/// The slip null is measured in the sample at boundaries the catalogue does not allow: low
/// ONT slip noise keeps a DEL5 het callable and a wild type clean.
#[test]
fn ont_cel_low_slip_noise_calls_het_and_keeps_wild_type_clean() -> TestResult {
    let (st, _, cat) = call_cel_with_slips(30, 30, 80)?;
    assert_eq!(
        (st, cat.as_deref()),
        (RepeatMutStatus::Detected, Some("del1_proximal"))
    );
    let (st, f, _) = call_cel_with_slips(60, 0, 80)?;
    assert_eq!(st, RepeatMutStatus::NotDetected, "{f:?}");
    Ok(())
}

/// Harsh ONT slips (20 % per boundary) over 10 seeds: a DEL5 het's reads add to the slips the
/// other haplotype shows, so hets stay callable (>= 9/10) and wild types never call (0/10).
#[test]
fn ont_cel_het_is_called_over_slip_noise_and_wild_type_is_not() -> TestResult {
    let (mut het, mut wt) = (0, 0);
    for seed in 0..10_u64 {
        let (st, _, _) = call_cel_seeded(30, 30, 200, 100 + seed)?;
        het += usize::from(st == RepeatMutStatus::Detected);
        let (st, _, _) = call_cel_seeded(60, 0, 200, 200 + seed)?;
        wt += usize::from(st == RepeatMutStatus::Detected);
    }
    assert!(het >= 9 && wt == 0, "het {het}/10, wild-type calls {wt}/10");
    Ok(())
}

/// At slip noise where a het cannot clear the threshold, a clean result is Inconclusive
/// (`HpNoise`), never a confident `NotDetected`, and slips never become a call.
#[test]
fn ont_cel_high_slip_noise_is_inconclusive_not_negative() -> TestResult {
    let (st, f, cat) = call_cel_with_slips(30, 0, 300)?;
    assert_eq!(st, RepeatMutStatus::Inconclusive, "{cat:?}");
    assert_eq!(f, vec![VntrMutFilter::HpNoise]);
    Ok(())
}

/// Short reads: DEL1 deletes v0's head base, so its only mutant k-mers span the 5' flank
/// junction (#79); DEL4 and DEL5 stay detected.
#[test]
fn short_cel_del1_at_the_flank_junction_and_del4_del5_are_detected() -> TestResult {
    let cel = load_cel()?;
    let umap = muc1_unit_map(&cel);
    let mut rng = RngStream::new(0, "cel-sr");
    let wt = cel_molecule(&umap, None, (0, &mut rng));
    let fx = make_locus_window(cel, &wt, 1_200, 0x000C_E15B)?;
    let full_wt = [fx.lf.as_slice(), &wt, fx.rf.as_slice()].concat();
    let mut wt_reads = Vec::new();
    tile_short_reads(&mut wt_reads, &full_wt, "wt", 6);
    let cfg = GenotypeConfig::default();
    let rm = genotype_locus(&fx.spec, &fx.ref_ctx, &wt_reads, &cfg, None).repeat_mut;
    assert_eq!(rm.status, RepeatMutStatus::NotDetected, "{:?}", rm.calls);
    for del_unit in [1, 4, 5] {
        let del = cel_molecule(&umap, Some(del_unit), (0, &mut rng));
        let full_del = [fx.lf.as_slice(), &del, fx.rf.as_slice()].concat();
        let mut reads = Vec::new();
        tile_short_reads(&mut reads, &full_wt, "wt", 12);
        tile_short_reads(&mut reads, &full_del, "del", 12);
        let rm = genotype_locus(&fx.spec, &fx.ref_ctx, &reads, &cfg, None).repeat_mut;
        let cat = rm.calls.first().and_then(|c| c.catalog_id.as_deref());
        assert_eq!(
            (rm.status, cat),
            (RepeatMutStatus::Detected, Some("del1_proximal")),
            "DEL{del_unit}: {:?}",
            rm.filters
        );
    }
    Ok(())
}

/// Short-read het/hom follows the reads covering the edited unit (#85): a DEL1/DEL4/DEL5 het at
/// ~15x per haplotype (half the informative reads) is one copy; on both haplotypes it is two.
#[test]
fn short_cel_het_del_is_one_copy_and_hom_del_two() -> TestResult {
    let cel = load_cel()?;
    let umap = muc1_unit_map(&cel);
    let mut rng = RngStream::new(0, "cel-sr-gt");
    let wt = cel_molecule(&umap, None, (0, &mut rng));
    let fx = make_locus_window(cel, &wt, 1_200, 0x000C_E15C)?;
    let full_wt = [fx.lf.as_slice(), &wt, fx.rf.as_slice()].concat();
    let cfg = GenotypeConfig::default();
    for del_unit in [1, 4, 5] {
        let del = cel_molecule(&umap, Some(del_unit), (0, &mut rng));
        let full_del = [fx.lf.as_slice(), &del, fx.rf.as_slice()].concat();
        for (other, want) in [(&full_wt, 1_u8), (&full_del, 2)] {
            let mut reads = Vec::new();
            tile_short_reads(&mut reads, other, "h1", 20);
            tile_short_reads(&mut reads, &full_del, "h2", 20);
            let rm = genotype_locus(&fx.spec, &fx.ref_ctx, &reads, &cfg, None).repeat_mut;
            let cs = rm
                .calls
                .first()
                .map(|c| (c.copy_state, c.mut_count, c.wt_count));
            assert_eq!(rm.status, RepeatMutStatus::Detected, "DEL{del_unit}");
            assert_eq!(cs.map(|c| c.0), Some(want), "DEL{del_unit}: {cs:?}");
        }
    }
    Ok(())
}

/// CEL with one base deleted at 0-based `off` of 1-based unit `unit` (sim `nov_del1_23`: a C of
/// R's `CC` at 22-23, unit 4, 3'-normalized `R:23del`).
fn cel_with_del_at(cel: &LocusSpec, unit: usize, off: usize) -> Vec<u8> {
    let umap = muc1_unit_map(cel);
    let mut out = Vec::new();
    for (i, s) in CEL_ORDER.split(' ').enumerate() {
        let mut u = umap[s].clone();
        if i + 1 == unit {
            u.remove(off);
        }
        out.extend_from_slice(&u);
    }
    out
}

/// A -1 at offset 23 of a proximal R is not the catalogued DEL1 (base 1): long reads call it in
/// the novel tier at its own position, never as `del1_proximal` (#87).
#[test]
fn ont_cel_novel_del_in_a_proximal_unit_is_not_the_catalogue_del1() -> TestResult {
    let cel = load_cel()?;
    let wt = cel_with_del_at(&cel, 0, 0);
    let nov = cel_with_del_at(&cel, 4, 22);
    let fx = make_locus_window(cel, &wt, 1_200, 0x000C_E14D)?;
    let mut reads = Vec::new();
    add_noisy_ont_spanning_reads(&mut reads, &fx.lf, &wt, &fx.rf, ("cwt", 25, 0x500));
    add_noisy_ont_spanning_reads(&mut reads, &fx.lf, &nov, &fx.rf, ("cnov", 25, 0x600));
    let rm = genotype_locus(&fx.spec, &fx.ref_ctx, &reads, &ont_cfg(), None).repeat_mut;
    assert_eq!(rm.status, RepeatMutStatus::Detected, "{:?}", rm.calls);
    let c = rm.calls.first().ok_or("no call")?;
    assert_eq!(c.catalog_id, None, "{c:?}");
    assert_eq!(c.tier, VntrMutTier::Novel, "{c:?}");
    assert_eq!((c.unit_symbol.as_str(), c.pos_1based), ("R", 23), "{c:?}");
    assert_eq!(c.unit_idx5, Some(4), "{c:?}");
    Ok(())
}

/// Short reads: the same non-catalogue -1, and one in v0 (unit 1, no tandem neighbour), is
/// detected or inconclusive, never a confident `not_detected` PASS (#87).
#[test]
fn short_cel_novel_del_in_a_proximal_unit_is_never_a_confident_negative() -> TestResult {
    for (unit, off, want) in [(4, 22, "R:23del"), (1, 13, "v0:14del")] {
        let cel = load_cel()?;
        let wt = cel_with_del_at(&cel, 0, 0);
        let nov = cel_with_del_at(&cel, unit, off);
        let fx = make_locus_window(cel, &wt, 1_200, 0x000C_E15B)?;
        let full_wt = [fx.lf.as_slice(), &wt, fx.rf.as_slice()].concat();
        let full_nov = [fx.lf.as_slice(), &nov, fx.rf.as_slice()].concat();
        let cfg = GenotypeConfig::default();
        for (other, tag) in [(&full_wt, "het"), (&full_nov, "hom")] {
            let mut reads = Vec::new();
            tile_short_reads(&mut reads, other, "h1", 12);
            tile_short_reads(&mut reads, &full_nov, "h2", 12);
            let rm = genotype_locus(&fx.spec, &fx.ref_ctx, &reads, &cfg, None).repeat_mut;
            let c = rm
                .calls
                .first()
                .map(|c| (c.catalog_id.as_deref(), &c.canonical_name));
            assert_ne!(rm.status, RepeatMutStatus::NotDetected, "{want} {tag}");
            assert!(
                c.is_none_or(|c| c == (None, &want.to_owned())),
                "{want} {tag}: {c:?}"
            );
        }
    }
    Ok(())
}

/// Regression (#8a): single-strand short-read `DEL1` (flank-junction `HeadEdit`) must trigger
/// `StrandBias` QC instead of setting both strand bits on one forward read.
#[test]
fn short_cel_del1_single_strand_triggers_strand_bias() -> TestResult {
    let cel = load_cel()?;
    let umap = muc1_unit_map(&cel);
    let mut rng = RngStream::new(0, "cel-sb");
    let wt = cel_molecule(&umap, None, (0, &mut rng));
    let del1 = cel_molecule(&umap, Some(1), (0, &mut rng));
    let fx = make_locus_window(cel, &wt, 1_200, 0x000C_E160)?;
    let full_wt = [fx.lf.as_slice(), &wt, fx.rf.as_slice()].concat();
    let full_del1 = [fx.lf.as_slice(), &del1, fx.rf.as_slice()].concat();
    let mut reads = Vec::new();
    tile_pairs(&mut reads, &full_wt, ("wf", 5), (420, false));
    tile_pairs(&mut reads, &full_wt, ("wr", 5), (420, true));
    // All DEL1 fragments on F1R2 only: true strand bias.
    tile_pairs(&mut reads, &full_del1, ("mf", 5), (150, false));
    let rm = genotype_locus(
        &fx.spec,
        &fx.ref_ctx,
        &reads,
        &GenotypeConfig::default(),
        None,
    )
    .repeat_mut;
    assert_eq!(rm.status, RepeatMutStatus::Inconclusive, "{:?}", rm.calls);
    assert_eq!(rm.filters, vec![VntrMutFilter::StrandBias], "{rm:?}");
    Ok(())
}

/// Regression (#8a): on a `-`-strand (`orientation_flip == true`) pack, short-read `HeadEdit`
/// must join unit 1 to the reverse complement of the reference 3' flank (`flanks.1`).
#[test]
fn short_flipped_head_edit_uses_revcomp_right_flank() -> TestResult {
    let cel_json = fs::read_to_string(
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/MODY8_CEL.sim-76c3ec7.pack.json"),
    )?;
    let mut v: serde_json::Value = serde_json::from_str(&cel_json)?;
    v["unit_orientation"] = serde_json::json!("gene");
    v["identity"]["strand"] = serde_json::json!("-");
    let cel = load_pack_json(&v.to_string(), "hg38")?;
    assert!(cel.orientation_flip);
    let umap = muc1_unit_map(&cel);
    let mut rng = RngStream::new(0, "cel-flip");
    let wt_pack = cel_molecule(&umap, None, (0, &mut rng));
    let del1_pack = cel_molecule(&umap, Some(1), (0, &mut rng));
    let wt_plus = tralala_core::seq::revcomp_bytes(&wt_pack);
    let del1_plus = tralala_core::seq::revcomp_bytes(&del1_pack);
    let fx = make_locus_window(cel, &wt_plus, 1_200, 0x000C_E161)?;
    let full_wt = [fx.lf.as_slice(), &wt_plus, fx.rf.as_slice()].concat();
    let full_del1 = [fx.lf.as_slice(), &del1_plus, fx.rf.as_slice()].concat();
    let mut reads = Vec::new();
    tile_short_reads(&mut reads, &full_wt, "wt", 12);
    tile_short_reads(&mut reads, &full_del1, "del", 12);
    let rm = genotype_locus(
        &fx.spec,
        &fx.ref_ctx,
        &reads,
        &GenotypeConfig::default(),
        None,
    )
    .repeat_mut;
    assert_eq!(rm.status, RepeatMutStatus::Detected, "{rm:?}");
    assert_eq!(
        rm.calls.first().and_then(|c| c.catalog_id.as_deref()),
        Some("del1_proximal")
    );
    Ok(())
}

/// Regression (#8b): ONT `MODY8_CEL` `DEL1` on non-homopolymer `v0` must remain detected even
/// under 30% `(C)8` homopolymer slip noise at units `[4, 5]`.
#[test]
fn ont_cel_del1_is_detected_despite_high_c8_slip_noise() -> TestResult {
    let cel = load_cel()?;
    let umap = muc1_unit_map(&cel);
    let mut rng = RngStream::new(42, "cel-del1-c8");
    let wt = cel_molecule(&umap, None, (0, &mut rng));
    let fx = make_locus_window(cel, &wt, 1_200, 0x000C_E162)?;
    let mut reads = Vec::new();
    for i in 0..60 {
        let mol = cel_molecule(&umap, (i >= 30).then_some(1), (300, &mut rng));
        add_noisy_ont_spanning_reads(
            &mut reads,
            &fx.lf,
            &mol,
            &fx.rf,
            (&format!("d{i}"), 1, 0x900 + u64::try_from(i)?),
        );
    }
    let rm = genotype_locus(&fx.spec, &fx.ref_ctx, &reads, &ont_cfg(), None).repeat_mut;
    assert_eq!(rm.status, RepeatMutStatus::Detected, "{rm:?}");
    let c = rm.calls.first().ok_or("no call")?;
    assert_eq!(c.catalog_id.as_deref(), Some("del1_proximal"));
    assert_eq!(c.unit_symbol, "v0");
    assert_eq!(c.unit_idx5, Some(1));
    Ok(())
}
