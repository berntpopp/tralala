//! Even-length motifs on ONT-like reads whose `G`/`C` runs carry more insertions than
//! deletions (sim `lrp2`): the #92 half-unit tie credit must not turn those real insertions
//! into units (`C9orf72` 833 -> 871, `EPM1` 417 -> 436), nor move a 6-mer `RFC1` call.

use std::error::Error;
use std::fs;
use std::path::PathBuf;

use tralala_core::catalog::{LocusSpec, load_pack_json};
use tralala_core::genotype::{GenotypeConfig, TechMode, genotype_locus};
use tralala_core::rng::RngStream;

#[path = "long_common.rs"]
mod long_common;
use long_common::*;

fn pack(name: &str) -> Result<LocusSpec, Box<dyn Error>> {
    let p = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../packs");
    Ok(load_pack_json(
        &fs::read_to_string(p.join(name).join("pack.json"))?,
        "hg38",
    )?)
}

/// ONT-like copy of `truth`: 1 % substitution, 0.5 % deletion, and 1.3 % insertion of a
/// second copy at each `G` / `C`.
fn gc_ins_noisy(truth: &[u8], rng: &mut RngStream) -> Vec<u8> {
    const ACGT: &[u8; 4] = b"ACGT";
    let mut out = Vec::with_capacity(truth.len() + (truth.len() >> 5));
    for &b in truth {
        let roll = rng.below(1000);
        if roll < 10 {
            out.push(ACGT[(ACGT.iter().position(|&x| x == b).unwrap_or(0) + 1) % 4]);
        } else if roll < 15 {
        } else if roll < 28 && matches!(b, b'G' | b'C') {
            out.extend_from_slice(&[b, b]);
        } else {
            out.push(b);
        }
    }
    out
}

/// `seq` with `n` 3 bp homopolymer extensions at random `G` / `C` bases (ONT `GC`-run indels).
fn with_triplets(mut seq: Vec<u8>, n: usize, rng: &mut RngStream) -> Vec<u8> {
    for _ in 0..n {
        let len = u64::try_from(seq.len()).unwrap_or(1);
        let at = usize::try_from(rng.below(len)).unwrap_or(0);
        let b = seq[at];
        if matches!(b, b'G' | b'C') {
            seq.splice(at..at, [b; 3]);
        }
    }
    seq
}

/// Longest allele's `REPCN` from 8 reference and 8 `units`-unit ONT-like reads of `motif`.
fn ont_call(name: &str, motif: &[u8], (ref_units, units): (usize, u32)) -> TestResult<u32> {
    ont_call_triplets(name, motif, (ref_units, units), 0)
}

/// [`ont_call`] with `triplets` [`with_triplets`] insertions in each expanded read.
fn ont_call_triplets(
    name: &str,
    motif: &[u8],
    (ref_units, units): (usize, u32),
    triplets: usize,
) -> TestResult<u32> {
    let reference = motif.repeat(ref_units);
    let win = build_long_window(pack(name)?, &reference, 92)?;
    let alt = motif.repeat(usize::try_from(units)?);
    let mut rng = RngStream::new(92, "tralala-caller/1\0");
    let reads: Vec<_> = (0..16)
        .map(|i| {
            let seq = gc_ins_noisy(if i % 2 == 0 { &reference } else { &alt }, &mut rng);
            let seq = with_triplets(seq, if i % 2 == 0 { 0 } else { triplets }, &mut rng);
            make_spanning_long_read(format!("r{i}").as_bytes(), &win, &seq, None, (0.99, 20))
        })
        .collect();
    let cfg = GenotypeConfig {
        tech: TechMode::Ont,
        ..GenotypeConfig::default()
    };
    let call = genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None);
    Ok(call.alleles.iter().map(|a| a.repcn).max().unwrap_or(0))
}

#[test]
fn c9orf72_gc_insertions_add_no_units() -> TestResult {
    for units in [92, 830] {
        let got = ont_call("FTDALS1_C9orf72", b"GGCCCC", (3, units))?;
        assert_eq!(got, units, "v0.6.6 calls these reads exactly");
    }
    Ok(())
}

#[test]
fn epm1_gc_insertions_add_no_units() -> TestResult {
    for units in [45, 417] {
        let got = ont_call("EPM1_CSTB", b"CGCGGGGCGGGG", (3, units))?;
        assert_eq!(got, units, "v0.6.6 calls these reads exactly");
    }
    Ok(())
}

#[test]
fn rfc1_aaaggg_call_is_unchanged() -> TestResult {
    let got = ont_call("CANVAS_RFC1", b"AAAGGG", (2, 400))?;
    assert_eq!(got, 400, "RFC1 AAAGGG 400 (v0.6.6: 400)");
    Ok(())
}

/// Sim `lrp2` C9orf72 `very_long` 833 -> 836: a 3 bp `GC`-run insertion in a `GGCCCC` unit is
/// a real insertion, not a half-unit tie; only dinucleotides take the tie credit.
#[test]
fn c9orf72_three_bp_gc_insertions_add_no_units() -> TestResult {
    let got = ont_call_triplets("FTDALS1_C9orf72", b"GGCCCC", (3, 830), 3)?;
    assert_eq!(got, 830);
    Ok(())
}
