//! The evidence behind `POOL_ONLY` and `EXPANSION_EVIDENCE` in the opt-in read evidence
//! (ws-22d): pooled pure pairs as a locus-level `pool_evidence`, capture tract molecules past
//! the normal band as `irr` reads.

use std::collections::BTreeMap;

use serde_json::Value;
use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::clinical::{Band, ClinicalSpec};
use tralala_core::genotype::read_evidence::EvidenceKind;
use tralala_core::genotype::{
    AssayMode, GenotypeConfig, LocusCall, LocusHarvestInput, RawReadRecord, TechMode,
    genotype_locus_with_irr_alloc,
};
use tralala_core::seq::canonical_motif;
use tralala_core::vcf::write_json_report;

#[path = "short_common.rs"]
mod short_common;
use short_common::{add_flank_background_pairs, build_synth_window, tile_haplotype_short_pairs};

type TestResult<T = ()> = Result<T, Box<dyn std::error::Error>>;

fn capture(on: bool) -> GenotypeConfig {
    let mut cfg = GenotypeConfig {
        tech: TechMode::ShortRead,
        assay: AssayMode::Capture,
        ..GenotypeConfig::default()
    };
    cfg.short_model.read_evidence.enabled = on;
    cfg
}

fn json_locus(call: &LocusCall) -> TestResult<Value> {
    let mut out = Vec::new();
    write_json_report(&mut out, "S", std::slice::from_ref(call))?;
    let v: Value = serde_json::from_slice(&out)?;
    Ok(v["loci"][0].clone())
}

/// A C9-like `GGGGCC` 5/5 capture locus that took 8 pooled pure pairs.
fn c9_pooled(on: bool) -> TestResult<LocusCall> {
    let bed = "chr9\t2000\t2030\tID=C9;MOTIFS=GGGGCC;STRUC=(GGGGCC)n\n";
    let win = build_synth_window(
        parse_trgt_catalog(bed)?.remove(0),
        &b"GGGGCC".repeat(5),
        909,
    )?;
    let mut reads = Vec::new();
    add_flank_background_pairs(&mut reads, &win, 100, 420);
    tile_haplotype_short_pairs(&mut reads, &win, &b"GGGGCC".repeat(5), "n", (20, 420));
    let inp = LocusHarvestInput {
        locus: &win.locus,
        ref_ctx: &win.ref_ctx,
        reads: &reads,
    };
    let pooled = BTreeMap::from([(canonical_motif(b"GGGGCC"), 8)]);
    Ok(genotype_locus_with_irr_alloc(
        inp,
        &capture(on),
        &pooled,
        1.0,
    ))
}

#[test]
fn pooled_pairs_are_locus_level_pool_evidence() -> TestResult {
    let off = c9_pooled(false)?;
    assert!(off.pool_evidence.is_none());
    assert!(json_locus(&off)?.get("pool_evidence").is_none());
    let on = c9_pooled(true)?;
    assert_eq!(
        LocusCall {
            read_evidence: None,
            pool_evidence: None,
            hemi_test: None,
            ..on.clone()
        },
        off
    );
    assert!(
        on.str_flags.iter().any(|f| f == "POOL_ONLY"),
        "{:?}",
        on.str_flags
    );
    let pe = json_locus(&on)?["pool_evidence"].clone();
    assert_eq!(pe["pairs"], 8, "{pe}");
    assert_eq!(pe["motif"], "CCCCGG", "{pe}");
    // Each pure mate (150 bp) lies within the tract: 25 units at least, past the 5-unit normal.
    assert_eq!(pe["min_units"], 25, "{pe}");
    Ok(())
}

fn gcn(units: usize) -> Vec<u8> {
    b"GCAGCCGCGGCT"
        .iter()
        .copied()
        .cycle()
        .take(units * 3)
        .collect()
}

/// A mapped read of a pure 30-unit `GCN` tract with no flank, single-end.
fn tract_read(name: &str, pos0: i64) -> RawReadRecord {
    let seq = gcn(30);
    RawReadRecord {
        qname: name.as_bytes().to_vec(),
        qual: vec![37; seq.len()],
        pos0,
        end0: pos0 + 90,
        mapq: 60,
        cigar_ops: vec![90 << 4],
        seq,
        ..RawReadRecord::default()
    }
}

/// Capture `GCN` 20/20 (normal band to 20) with two unanchored 30-unit tract molecules: they
/// are `EXPANSION_EVIDENCE` molecules and show as `irr` reads of 30 units.
#[test]
fn capture_tract_molecules_are_irr_evidence() -> TestResult {
    let bed = "chr1\t2000\t2060\tID=A;MOTIFS=GCN;STRUC=(GCN)n\n";
    let mut locus = parse_trgt_catalog(bed)?.remove(0);
    locus.clinical = Some(ClinicalSpec {
        bands: vec![Band {
            label: "normal".to_owned(),
            min: 1,
            max: Some(20),
        }],
        ..ClinicalSpec::default()
    });
    let win = build_synth_window(locus, &gcn(20), 515)?;
    let mut reads = Vec::new();
    add_flank_background_pairs(&mut reads, &win, 100, 420);
    tile_haplotype_short_pairs(&mut reads, &win, &gcn(20), "n", (20, 420));
    reads.push(tract_read("t1", 2_000));
    reads.push(tract_read("t2", 2_003));
    let inp = LocusHarvestInput {
        locus: &win.locus,
        ref_ctx: &win.ref_ctx,
        reads: &reads,
    };
    let call = genotype_locus_with_irr_alloc(inp, &capture(true), &BTreeMap::new(), 1.0);
    let ev = call.read_evidence.as_deref().ok_or("no read_evidence")?;
    let tract: Vec<_> = ev.iter().filter(|e| e.units >= 22).collect();
    assert_eq!(tract.len(), 2, "{ev:?}");
    for e in tract {
        assert_eq!(
            (e.kind, e.units, e.flank_l, e.flank_r),
            (EvidenceKind::Irr, 30, 0, 0)
        );
        assert_eq!(e.segs, vec![(0, 90)]);
        assert_eq!(e.allele, None);
    }
    Ok(())
}
