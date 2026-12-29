//! Opt-in per-read evidence in the `JSON` report (`read_evidence`, ws-22a).

use serde_json::Value;
use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::genotype::read_evidence::EvidenceKind;
use tralala_core::genotype::{
    AssayMode, GenotypeConfig, LocusCall, RawReadRecord, TechMode, genotype_locus,
};
use tralala_core::vcf::write_json_report;

#[path = "long_common.rs"]
mod long_common;
use long_common::*;

#[path = "short_common.rs"]
mod short_common;
use short_common::{build_synth_window, sample_diploid_cag};

fn cfg(tech: TechMode, on: bool, cap: usize) -> GenotypeConfig {
    let mut cfg = GenotypeConfig {
        tech,
        ..GenotypeConfig::default()
    };
    cfg.short_model.read_evidence.enabled = on;
    cfg.short_model.read_evidence.max_per_kind = cap;
    cfg
}

/// The locus object of `call` in the `JSON` report.
fn json_locus(call: &LocusCall) -> TestResult<Value> {
    let mut out = Vec::new();
    write_json_report(&mut out, "S", std::slice::from_ref(call))?;
    let v: Value = serde_json::from_slice(&out)?;
    Ok(v["loci"][0].clone())
}

/// `(kind, allele, units, flank_l, flank_r, strand, seg bp sum, segs)` of each evidence read.
type Row = (
    String,
    Option<u64>,
    u64,
    u64,
    u64,
    String,
    u64,
    Vec<(i64, u64)>,
);

fn rows(locus: &Value) -> TestResult<Vec<Row>> {
    let arr = locus["read_evidence"]
        .as_array()
        .ok_or("no read_evidence")?;
    let row = |e: &Value| -> Option<Row> {
        let segs: Vec<(i64, u64)> = (e["segs"].as_array()?.iter())
            .map(|s| Some((s[0].as_i64()?, s[1].as_u64()?)))
            .collect::<Option<_>>()?;
        Some((
            e["kind"].as_str()?.to_owned(),
            e["allele"].as_u64(),
            e["units"].as_u64()?,
            e["flank_l"].as_u64()?,
            e["flank_r"].as_u64()?,
            e["strand"].as_str()?.to_owned(),
            segs.iter().map(|s| s.1).sum(),
            segs,
        ))
    };
    arr.iter()
        .map(|e| row(e).ok_or_else(|| "bad row".into()))
        .collect()
}

/// C9-like `GGGGCC` 10 / expansion: 12 spanning reads at 10, one spanning at 60 and 8 censored
/// reads 100 units into the repeat.
fn c9_het() -> TestResult<(SynthLongWindow, Vec<RawReadRecord>)> {
    let specs = parse_trgt_catalog("chr9\t3000\t3060\tID=C9_LR;MOTIFS=GGGGCC;STRUC=(GGGGCC)n\n")?;
    let win = build_long_window(specs[0].clone(), &b"GGGGCC".repeat(10), 3_333)?;
    let span = |i: usize, u: usize| {
        let name = format!("sp{u}_{i}");
        make_spanning_long_read(
            name.as_bytes(),
            &win,
            &b"GGGGCC".repeat(u),
            None,
            (0.995, 30),
        )
    };
    let mut reads: Vec<RawReadRecord> = (0..12).map(|i| span(i, 10)).collect();
    reads.push(span(0, 60));
    for i in 0..8 {
        reads.push(censored_long_read(
            &win,
            &format!("cens_{i}"),
            &b"GGGGCC".repeat(100),
        )?);
    }
    Ok((win, reads))
}

#[test]
fn default_json_has_no_read_evidence() -> TestResult {
    let (win, reads) = c9_het()?;
    let call = genotype_locus(
        &win.locus,
        &win.ref_ctx,
        &reads,
        &cfg(TechMode::Ont, false, 64),
        None,
    );
    assert!(call.read_evidence.is_none());
    assert!(json_locus(&call)?.get("read_evidence").is_none());
    Ok(())
}

#[test]
fn long_het_assigns_spanning_to_both_alleles_and_censored_as_in_repeat() -> TestResult {
    let (win, reads) = c9_het()?;
    let off = genotype_locus(
        &win.locus,
        &win.ref_ctx,
        &reads,
        &cfg(TechMode::Ont, false, 64),
        None,
    );
    let call = genotype_locus(
        &win.locus,
        &win.ref_ctx,
        &reads,
        &cfg(TechMode::Ont, true, 64),
        None,
    );
    // The opt-in changes nothing but the evidence.
    assert_eq!(
        LocusCall {
            read_evidence: None,
            pool_evidence: None,
            hemi_test: None,
            ..call.clone()
        },
        off
    );
    let rows = rows(&json_locus(&call)?)?;
    let span: Vec<&Row> = rows.iter().filter(|r| r.0 == "spanning").collect();
    let cens: Vec<&Row> = rows.iter().filter(|r| r.0 == "in_repeat").collect();
    assert_eq!((span.len(), cens.len()), (13, 8), "{rows:?}");
    assert!(span.iter().any(|r| r.1 == Some(0) && r.2 == 10), "{rows:?}");
    assert!(span.iter().any(|r| r.1 == Some(1) && r.2 == 60), "{rows:?}");
    assert!(
        cens.iter().all(|r| r.1 == Some(1) && r.2 >= 100),
        "{rows:?}"
    );
    // Flanks are capped at 60 bp; censored reads only have the left one.
    assert!(
        span.iter()
            .all(|r| (r.3, r.4, r.5.as_str()) == (60, 60, "+")),
        "{rows:?}"
    );
    assert!(cens.iter().all(|r| (r.3, r.4) == (60, 0)), "{rows:?}");
    // Pure tracts: one motif-0 segment of units x 6 bp.
    for r in span.iter().chain(&cens) {
        assert_eq!(r.7, vec![(0, r.2 * 6)], "{r:?}");
    }
    Ok(())
}

fn short_het(on: bool, cap: usize) -> TestResult<LocusCall> {
    short_het_assay(on, cap, AssayMode::Auto)
}

fn short_het_assay(on: bool, cap: usize, assay: AssayMode) -> TestResult<LocusCall> {
    let specs = parse_trgt_catalog("chr4\t2000\t2060\tID=HTT_EXP;MOTIFS=CAG;STRUC=(CAG)n\n")?;
    let win = build_synth_window(specs[0].clone(), &b"CAG".repeat(20), 404)?;
    let reads = sample_diploid_cag(&win, 20, 300);
    let cfg = GenotypeConfig {
        assay,
        ..cfg(TechMode::ShortRead, on, cap)
    };
    Ok(genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None))
}

#[test]
fn short_het_yields_spanning_flanking_and_irr() -> TestResult {
    let call = short_het(true, 1_000)?;
    assert_eq!(
        LocusCall {
            read_evidence: None,
            pool_evidence: None,
            hemi_test: None,
            ..call.clone()
        },
        short_het(false, 1_000)?
    );
    let rows = rows(&json_locus(&call)?)?;
    for kind in ["spanning", "flanking", "irr"] {
        assert!(rows.iter().any(|r| r.0 == kind), "no {kind}: {rows:?}");
    }
    assert!(
        rows.iter().all(|r| r.1.is_none()),
        "short reads get no allele"
    );
    let enclosing = rows.iter().filter(|r| r.0 == "spanning").count();
    assert_eq!(
        u64::from(call.read_counts.enclosing),
        u64::try_from(enclosing)?
    );
    // Spanning reads: the tract is units x 3 bp; partial reads: a tract at least units long.
    for r in &rows {
        match r.0.as_str() {
            "spanning" => assert_eq!(r.6, r.2 * 3, "{r:?}"),
            "flanking" => assert!(r.6 >= r.2 * 3 && (r.3 == 0) != (r.4 == 0), "{r:?}"),
            _ => assert_eq!((r.3, r.4), (0, 0), "{r:?}"),
        }
    }
    Ok(())
}

#[test]
fn cap_and_order_are_deterministic() -> TestResult {
    let call = short_het(true, 3)?;
    let rows = rows(&json_locus(&call)?)?;
    for kind in ["spanning", "flanking", "irr"] {
        let n = rows.iter().filter(|r| r.0 == kind).count();
        assert!((1..=3).contains(&n), "{kind}: {n}");
    }
    let key = |r: &Row| (r.1, rank(&r.0), r.2);
    assert!(
        rows.windows(2).all(|w| key(&w[0]) <= key(&w[1])),
        "{rows:?}"
    );
    assert_eq!(call, short_het(true, 3)?);
    Ok(())
}

fn rank(kind: &str) -> usize {
    ["spanning", "in_repeat", "flanking", "irr"]
        .iter()
        .position(|k| *k == kind)
        .unwrap_or(9)
}

#[test]
fn amplicon_calls_collect_evidence() -> TestResult {
    let call = short_het_assay(true, 1_000, AssayMode::Amplicon)?;
    let ev = call.read_evidence.as_deref().ok_or("no read_evidence")?;
    assert!(
        ev.iter().any(|e| e.kind == EvidenceKind::Spanning),
        "{ev:?}"
    );
    Ok(())
}

/// SNV-phased HiFi 36/37: spanning reads follow the phase clusters (`resp_h0`).
#[test]
fn phased_long_het_assigns_reads_by_phase() -> TestResult {
    let specs = parse_trgt_catalog("chr4\t3000\t3108\tID=HTT_LR;MOTIFS=CAG;STRUC=(CAG)n\n")?;
    let win = build_long_window(specs[0].clone(), &b"CAG".repeat(36), 1_111)?;
    let alt = if win.left_flank[win.left_flank.len() - 400] == b'A' {
        b'G'
    } else {
        b'A'
    };
    let mut reads = Vec::new();
    for i in 0..12 {
        let r = |n: &str, u: usize, snv| {
            make_spanning_long_read(n.as_bytes(), &win, &b"CAG".repeat(u), snv, (0.999, 35))
        };
        reads.push(r(&format!("h1_{i}"), 36, None));
        reads.push(r(&format!("h2_{i}"), 37, Some((400, alt))));
    }
    let call = genotype_locus(
        &win.locus,
        &win.ref_ctx,
        &reads,
        &cfg(TechMode::HiFi, true, 64),
        None,
    );
    let rows = rows(&json_locus(&call)?)?;
    assert_eq!(rows.len(), 24, "{rows:?}");
    assert!(
        rows.iter().all(|r| r.1 == Some(u64::from(r.2 == 37))),
        "{rows:?}"
    );
    Ok(())
}

/// Two haplotypes of one length that differ in sequence have equal read spreads: each read still
/// goes to its own haplotype's allele, not all to the first.
#[test]
fn same_length_het_assigns_reads_to_both_alleles() -> TestResult {
    let locus = parse_trgt_catalog("chr1\t3000\t3060\tID=T;MOTIFS=CTTT;STRUC=(CTTT)n\n")?.remove(0);
    let h1 = b"CTTT".repeat(15);
    let mut h2 = h1.clone();
    for i in [13, 21, 29, 37] {
        h2[i] = b'C';
    }
    let win = build_long_window(locus, &h1, 7)?;
    let alt = if win.left_flank[win.left_flank.len() - 400] == b'A' {
        b'G'
    } else {
        b'A'
    };
    let reads: Vec<RawReadRecord> = (0..16_u8)
        .map(|i| {
            let hap = i % 2;
            let rep = if hap == 0 { &h1 } else { &h2 };
            let name = format!("r{i}");
            let snv = (hap == 1).then_some((400, alt));
            let mut r = make_spanning_long_read(name.as_bytes(), &win, rep, snv, (0.999, 35));
            r.hp = Some(hap + 1);
            r
        })
        .collect();
    let cfg = cfg(TechMode::HiFi, true, 100);
    let call = genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None);
    assert_eq!(call.alleles[0].repcn, call.alleles[1].repcn);
    assert_ne!(call.alleles[0].alt_seq, call.alleles[1].alt_seq);
    let of = |a| {
        (call.read_evidence.iter().flatten())
            .filter(|e| e.allele == Some(a))
            .count()
    };
    assert_eq!((of(0), of(1)), (8, 8));
    Ok(())
}
