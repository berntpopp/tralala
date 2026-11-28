//! FAME pentamer-run long-read decomposition on the vendored packs: a pure decoy run of an off-pack unit
//! keeps its unit count (#81), and a class-motif block embedded in the default run is counted as
//! that motif (#75).

use std::error::Error;
use std::fs;
use std::path::PathBuf;

use tralala_core::automaton::{
    ConsensusRead, DecompScratch, LongConsensusParams, build_motif_guided_consensus,
    decompose_slice, decompose_slice_for_branch,
};
use tralala_core::catalog::{LocusSpec, load_pack_json};
use tralala_core::rng::RngStream;

type TestResult = Result<(), Box<dyn Error>>;

fn pack(name: &str) -> Result<LocusSpec, Box<dyn Error>> {
    let p = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../packs");
    Ok(load_pack_json(
        &fs::read_to_string(p.join(name).join("pack.json"))?,
        "hg38",
    )?)
}

fn run(parts: &[(&str, usize)]) -> Vec<u8> {
    parts
        .iter()
        .flat_map(|(u, n)| u.as_bytes().repeat(*n))
        .collect()
}

/// `(repcn, motif_counts)` of `seq` (ref-plus) on `name`.
fn decomp(name: &str, seq: &[u8]) -> Result<(u32, Vec<u32>), Box<dyn Error>> {
    let locus = pack(name)?;
    let d = decompose_slice(
        &locus,
        seq,
        None,
        false,
        &mut DecompScratch::for_long_reads(LongConsensusParams::DEFAULT),
    );
    Ok((d.repcn, d.motif_counts))
}

/// Sim `FAME7`/`FAME4` decoy: 100 `TTTTA` + 40 `TTTTT` decoded as 150 units, each `TTTT` of the
/// poly-T dropping its `A` (a cheap deletion) instead of 40 one-mismatch units.
#[test]
fn fame7_poly_t_decoy_keeps_its_unit_count() -> TestResult {
    let (repcn, mc) = decomp("FAME7_RAPGEF2", &run(&[("TTTTA", 100), ("TTTTT", 40)]))?;
    assert_eq!(repcn, 140, "mc {mc:?}");
    Ok(())
}

/// Sim `FAME2` decoy on the minus-strand-oriented pack: 100 `AAAAT` + 40 `AAAAA`.
#[test]
fn fame2_poly_a_decoy_keeps_its_unit_count() -> TestResult {
    let (repcn, mc) = decomp("FAME2_STARD7", &run(&[("AAAAT", 100), ("AAAAA", 40)]))?;
    assert_eq!(repcn, 140, "mc {mc:?}");
    Ok(())
}

/// Sim `FAME7` ins12: 12 `TTTCA` inside a `TTTTA` run without the `TATTA` structure.
#[test]
fn fame7_embedded_tttca_block_is_counted() -> TestResult {
    let seq = run(&[("TTTTA", 200), ("TTTCA", 12), ("TTTTA", 100)]);
    let (repcn, mc) = decomp("FAME7_RAPGEF2", &seq)?;
    assert_eq!((repcn, mc), (312, vec![300, 0, 12]));
    Ok(())
}

/// Reads with ONT-like 1 bp homopolymer indels (`RngStream`): their unit counts jitter, so each
/// read's 12 `TTTCA` sit at shifted unit ordinals. The consensus must still keep them (sim
/// `FAME7` ins12 consensus lost all 12: `MC 311_1_0`).
#[test]
fn fame7_consensus_keeps_embedded_tttca() -> TestResult {
    let locus = pack("FAME7_RAPGEF2")?;
    let truth = run(&[("TTTTA", 200), ("TTTCA", 12), ("TTTTA", 100)]);
    let mut rng = RngStream::new(7, "tralala-caller/1\0");
    let reads: Vec<Vec<u8>> = (0..16).map(|_| noisy(&truth, &mut rng)).collect();
    let cons_reads: Vec<ConsensusRead<'_>> = reads
        .iter()
        .map(|r| ConsensusRead {
            seq_ref_plus: r,
            quals_ref_plus: None,
        })
        .collect();
    let mut sc = DecompScratch::for_long_reads(LongConsensusParams::DEFAULT);
    // The cluster builds on the pathogenic class (one-unit segments), as the sim call did.
    let b = (locus.branches.iter().position(|b| b.id == "pathogenic")).ok_or("no branch")?;
    let cons = build_motif_guided_consensus(&locus, b, 312, &cons_reads, &mut sc)?;
    let d = decompose_slice_for_branch(&locus, 0, &cons.seq_ref_plus, None, &mut sc);
    let mc = d.ok_or("no decode")?.motif_counts;
    assert!(mc[2] >= 11, "consensus MC {mc:?}");
    Ok(())
}

/// Sim `FAME3` fame4ontpanel s1 (#90): 9 of 16 reads carry a stutter `TTTAT`, so the segment
/// medians (401 + 5) exceed the 405-unit size. The surplus must come off the `TTTAT` body, not the
/// 5 `TTCAT` the pathogenic class needs (min 5): `MC 401_4` lost the class.
#[test]
fn fame3_surplus_unit_spares_the_ttcat_block() -> TestResult {
    let locus = pack("FAME3_MARCHF6")?;
    let mut rng = RngStream::new(90, "tralala-caller/1\0");
    let reads: Vec<Vec<u8>> = (0..16)
        .map(|i| {
            noisy(
                &run(&[("TTTAT", 400 + usize::from(i < 9)), ("TTCAT", 5)]),
                &mut rng,
            )
        })
        .collect();
    let cons_reads: Vec<ConsensusRead<'_>> = reads
        .iter()
        .map(|r| ConsensusRead {
            seq_ref_plus: r,
            quals_ref_plus: None,
        })
        .collect();
    let mut sc = DecompScratch::for_long_reads(LongConsensusParams::DEFAULT);
    let b = (locus.branches.iter()).position(|b| b.id == "pathogenic_small_insertion");
    let b = b.ok_or("no branch")?;
    let cons = build_motif_guided_consensus(&locus, b, 405, &cons_reads, &mut sc)?;
    let d = decompose_slice_for_branch(&locus, b, &cons.seq_ref_plus, None, &mut sc);
    assert_eq!(d.ok_or("no decode")?.motif_counts, vec![400, 5]);
    Ok(())
}

/// Drops or doubles a `T` about once per 100 `T`s.
fn noisy(seq: &[u8], rng: &mut RngStream) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len() + 16);
    for &b in seq {
        match (b, rng.below(100)) {
            (b'T', 0) => {}
            (b'T', 1) => out.extend_from_slice(b"TT"),
            _ => out.push(b),
        }
    }
    out
}
