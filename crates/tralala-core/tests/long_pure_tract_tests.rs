//! Pure long tracts under ONT-like noise keep their unit count and spill no units into other
//! motif slots on the long-read path (#81 revision: the FAME decoy fix cost DM1/SCA10/RFC1
//! 1000-1500-unit alleles 1-2 units, moved to interruption / other-class `MC` slots).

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

/// ONT-like read of `truth`: per base 1 % substitution, 0.5 % deletion, 0.5 % insertion.
fn noisy(truth: &[u8], rng: &mut RngStream) -> Vec<u8> {
    const ACGT: &[u8; 4] = b"ACGT";
    let mut out = Vec::with_capacity(truth.len() + 32);
    for &b in truth {
        match rng.below(200) {
            0 | 1 => {
                let at = ACGT.iter().position(|&x| x == b).unwrap_or(0);
                let shift = 1 + usize::try_from(rng.below(3)).unwrap_or(0);
                out.push(ACGT[(at + shift) % 4]);
            }
            2 => {}
            3 => out.extend_from_slice(&[b, ACGT[usize::try_from(rng.below(4)).unwrap_or(0)]]),
            _ => out.push(b),
        }
    }
    out
}

fn reads(truth: &[u8], n: usize, seed: u64) -> Vec<Vec<u8>> {
    let mut rng = RngStream::new(seed, "tralala-caller/1\0");
    (0..n).map(|_| noisy(truth, &mut rng)).collect()
}

/// Consensus `(repcn, MC)` of Q20 `reads` on branch `branch_id`, with `target` slots.
fn consensus_call(
    locus: &LocusSpec,
    branch_id: &str,
    target: u32,
    reads: &[Vec<u8>],
) -> Result<(u32, Vec<u32>), Box<dyn Error>> {
    consensus_call_q(locus, (branch_id, target), reads, &[20])
}

/// [`consensus_call`] with read `i` at Phred `q[i % q.len()]`.
fn consensus_call_q(
    locus: &LocusSpec,
    (branch_id, target): (&str, u32),
    reads: &[Vec<u8>],
    q: &[u8],
) -> Result<(u32, Vec<u32>), Box<dyn Error>> {
    let quals: Vec<Vec<u8>> = (reads.iter().enumerate())
        .map(|(i, r)| vec![q[i % q.len()]; r.len()])
        .collect();
    let cons_reads: Vec<ConsensusRead<'_>> = reads
        .iter()
        .zip(&quals)
        .map(|(r, q)| ConsensusRead {
            seq_ref_plus: r,
            quals_ref_plus: Some(q),
        })
        .collect();
    let b = (locus.branches.iter().position(|b| b.id == branch_id)).ok_or("no branch")?;
    let mut sc = DecompScratch::for_long_reads(LongConsensusParams::DEFAULT);
    let cons = build_motif_guided_consensus(locus, b, target, &cons_reads, &mut sc)?;
    let q = Some(cons.quals_ref_plus.as_slice());
    let d = decompose_slice_for_branch(locus, b, &cons.seq_ref_plus, q, &mut sc);
    let d = d.ok_or("no decode")?;
    Ok((d.repcn, d.motif_counts))
}

/// Per-read unit counts of Q20 `reads` with the long-read and the flat (short-read) pricing.
fn read_counts(locus: &LocusSpec, reads: &[Vec<u8>]) -> (Vec<u32>, Vec<u32>) {
    let (mut long, mut flat) = (
        DecompScratch::for_long_reads(LongConsensusParams::DEFAULT),
        DecompScratch::new(),
    );
    reads
        .iter()
        .map(|r| {
            let q = vec![20; r.len()];
            let a = decompose_slice(locus, r, Some(&q), false, &mut long).repcn;
            (
                a,
                decompose_slice(locus, r, Some(&q), false, &mut flat).repcn,
            )
        })
        .unzip()
}

/// DM1 `(CAG)1000` on the default class: the long-read consensus keeps 1000 `CAG`, no `CTG`.
#[test]
fn dm1_pure_cag_1000_consensus_is_exact_without_spill() -> TestResult {
    let locus = pack("DM1_DMPK")?;
    let truth = b"CAG".repeat(1000);
    let (repcn, mc) = consensus_call(&locus, "default", 1000, &reads(&truth, 16, 3))?;
    assert_eq!((repcn, mc[0]), (1000, 1000), "MC {mc:?}");
    assert!(mc[1..].iter().all(|&c| c == 0), "MC spill {mc:?}");
    Ok(())
}

/// RFC1 `(AAGGG)1000`: no unit spills into the `AAAAG` / `AAAGG` / `ACAGG` class slots.
#[test]
fn rfc1_pure_aaggg_1000_consensus_is_exact_without_spill() -> TestResult {
    let locus = pack("CANVAS_RFC1")?;
    let truth = b"AAGGG".repeat(1000);
    let (repcn, mc) = consensus_call(&locus, "AAGGG_exp", 1000, &reads(&truth, 16, 5))?;
    let at = locus.motifs_ref_oriented.iter().position(|m| m == b"AAGGG");
    let at = at.ok_or("no AAGGG")?;
    assert_eq!((repcn, mc[at]), (1000, 1000), "MC {mc:?}");
    assert_eq!(mc.iter().sum::<u32>(), 1000, "MC spill {mc:?}");
    Ok(())
}

/// SCA10 `(ATTCT)1000` and DM1 `(CAG)1500`: the long-read deletion price leaves every noisy
/// read's unit count as the flat price decodes it (the pure-tract loss was a per-read shift).
#[test]
fn pure_tract_read_counts_match_flat_pricing() -> TestResult {
    for (name, unit, n) in [("SCA10_ATXN10", "ATTCT", 1000), ("DM1_DMPK", "CAG", 1500)] {
        let locus = pack(name)?;
        let truth = unit.as_bytes().repeat(n);
        let (long, flat) = read_counts(&locus, &reads(&truth, 24, 11));
        assert_eq!(long, flat, "{name}");
    }
    Ok(())
}

/// Sim `FAME1` copy 2 shape: `TAAAA` runs split by lone `TAA`, `n` units in all.
fn fame1_tract(n: usize) -> Vec<Vec<u8>> {
    (0..n)
        .map(|i| {
            if i % 20 == 19 {
                b"TAA".to_vec()
            } else {
                b"TAAAA".to_vec()
            }
        })
        .collect()
}

/// `units` joined, with each `(ordinal, unit)` of `swap` put in place.
fn with_units(units: &[Vec<u8>], swap: &[(usize, &[u8])]) -> Vec<u8> {
    let mut u = units.to_vec();
    for &(at, s) in swap {
        u[at] = s.to_vec();
    }
    u.concat()
}

/// Sim `FAME1` fameont s11: each of 7 reads carries its own lone `TAAAA` -> `TGAAA` errors.
/// The medoid read's two led the guide, the other reads gapped around them, and the
/// consensus kept both (`MC 2_665_33` for truth `0_667_33`, #88).
#[test]
fn fame1_long_tract_lone_tgaaa_errors_do_not_spill() -> TestResult {
    let locus = pack("FAME1_SAMD12")?;
    let tract = fame1_tract(700);
    let reads: Vec<Vec<u8>> = (0..7_usize)
        .map(|r| with_units(&tract, &[(41 + 97 * r, b"TGAAA"), (330 + 53 * r, b"TGAAA")]))
        .collect();
    let (repcn, mc) = consensus_call(&locus, "default", 700, &reads)?;
    let at = locus.motifs_ref_oriented.iter().position(|m| m == b"TGAAA");
    assert_eq!((repcn, mc[at.ok_or("no TGAAA")?]), (700, 0), "MC {mc:?}");
    Ok(())
}

/// Guard: a real 12-unit `TGAAA` block in every read of that tract, at jittered ordinals
/// (a read drops or gains a unit before it), stays a block in the consensus.
#[test]
fn fame1_long_tract_real_tgaaa_block_is_kept() -> TestResult {
    let locus = pack("FAME1_SAMD12")?;
    let block: Vec<(usize, &[u8])> = (300..312).map(|i| (i, b"TGAAA".as_slice())).collect();
    let truth = fame1_tract(700);
    let reads: Vec<Vec<u8>> = (0..7_usize)
        .map(|r| {
            let mut t = truth.clone();
            match r % 3 {
                0 => drop(t.remove(100)),
                1 => t.insert(100, b"TAAAA".to_vec()),
                _ => {}
            }
            with_units(&t, &block)
        })
        .collect();
    let (_, mc) = consensus_call(&locus, "default", 700, &reads)?;
    let at = locus.motifs_ref_oriented.iter().position(|m| m == b"TGAAA");
    assert!(mc[at.ok_or("no TGAAA")?] >= 11, "MC {mc:?}");
    Ok(())
}

/// Sim `CANVAS_RFC1` mfoldc s1: a two-read cluster splits 1:1 on each noisy unit, and one
/// read's error won (`AAGGG` -> `AAAGG`, the `AAAGG_exp` motif, #88): the higher-quality
/// read's, or the only same-length read's beside the other read's `AACGGG`.
#[test]
fn rfc1_two_read_cluster_ties_keep_the_pure_unit() -> TestResult {
    let locus = pack("CANVAS_RFC1")?;
    let truth = b"AAGGG".repeat(1000);
    let mut rs = vec![truth.clone(), truth];
    rs[0][5 * 400 + 2] = b'A';
    rs[1][5 * 700 + 2] = b'A';
    rs[1][5 * 500 + 2] = b'A';
    rs[0].insert(5 * 500 + 2, b'C');
    let (repcn, mc) = consensus_call_q(&locus, ("AAGGG_exp", 1000), &rs, &[20, 30])?;
    assert_eq!((repcn, mc.iter().sum::<u32>()), (1000, 1000), "MC {mc:?}");
    let at = locus.motifs_ref_oriented.iter().position(|m| m == b"AAGGG");
    assert_eq!(mc[at.ok_or("no AAGGG")?], 1000, "MC spill {mc:?}");
    Ok(())
}
