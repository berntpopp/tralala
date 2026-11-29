//! A long-read cluster consensus keeps the bases its reads hold past the last whole unit or
//! before the first (#96): real HG002 `(CA)12 C` with a `C>T` on the last base lost that base on
//! both haplotypes, so the two equal-length alleles wrote one `ALT` and the het was called `1/1`.

use std::error::Error;

use tralala_core::automaton::{
    ConsensusRead, DecompScratch, LongConsensusParams, build_motif_guided_consensus,
};
use tralala_core::catalog::{LocusSpec, parse_trgt_catalog};
use tralala_core::rng::RngStream;

type TestResult = Result<(), Box<dyn Error>>;

fn ca_locus(len: u64) -> Result<LocusSpec, Box<dyn Error>> {
    let bed = format!("chr1\t3000\t{}\tID=T;MOTIFS=CA;STRUC=(CA)n\n", 3000 + len);
    Ok(parse_trgt_catalog(&bed)?.remove(0))
}

/// `n` reads of `truth`, each base miscalled with chance `err` (a deterministic stream).
fn reads(truth: &[u8], n: usize, (err, seed): (f64, u64)) -> Vec<Vec<u8>> {
    let mut rng = RngStream::new(seed, "tralala-caller/1\0");
    let mut miscall = |b: u8| {
        if rng.unit_f64() < err {
            b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)]
        } else {
            b
        }
    };
    (0..n)
        .map(|_| truth.iter().map(|&b| miscall(b)).collect())
        .collect()
}

/// Long-read consensus sequence of Q30 `reads` at `target` units on the default branch, with
/// reference tract `tract`.
fn consensus(
    (locus, tract): (&LocusSpec, &[u8]),
    target: u32,
    reads: &[Vec<u8>],
) -> Result<Vec<u8>, Box<dyn Error>> {
    let quals: Vec<Vec<u8>> = reads.iter().map(|r| vec![30; r.len()]).collect();
    let cons_reads: Vec<ConsensusRead<'_>> = (reads.iter().zip(&quals))
        .map(|(r, q)| ConsensusRead {
            seq_ref_plus: r,
            quals_ref_plus: Some(q),
        })
        .collect();
    let mut sc =
        DecompScratch::for_long_reads(LongConsensusParams::DEFAULT).with_edge_template(tract);
    Ok(build_motif_guided_consensus(locus, 0, target, &cons_reads, &mut sc)?.seq_ref_plus)
}

/// `(CA)12 C` and `(CA)12 T` (HG002 `chr5:4985433`, 25 bp): each haplotype's consensus is its
/// reads' 25 bases, clean (HiFi) and with 3 % base errors (ONT), so the two alleles differ.
#[test]
fn trailing_partial_unit_base_is_kept() -> TestResult {
    let locus = ca_locus(25)?;
    let refh = [b"CA".repeat(12), b"C".to_vec()].concat();
    let alth = [b"CA".repeat(12), b"T".to_vec()].concat();
    for (err, seed) in [(0.0, 1), (0.03, 2), (0.03, 3)] {
        let at = (&locus, refh.as_slice());
        assert_eq!(
            consensus(at, 12, &reads(&refh, 20, (err, seed)))?,
            refh,
            "err {err}"
        );
        assert_eq!(
            consensus(at, 12, &reads(&alth, 20, (err, seed)))?,
            alth,
            "err {err}"
        );
    }
    Ok(())
}

/// A leading partial unit (`A (CA)12` vs `G (CA)12`) is kept the same way.
#[test]
fn leading_partial_unit_base_is_kept() -> TestResult {
    let locus = ca_locus(25)?;
    let tract = [b"A".to_vec(), b"CA".repeat(12)].concat();
    for lead in [b"A", b"G"] {
        let hap = [lead.to_vec(), b"CA".repeat(12)].concat();
        assert_eq!(
            consensus((&locus, &tract), 12, &reads(&hap, 20, (0.0, 1)))?,
            hap
        );
    }
    Ok(())
}

/// Junction noise cannot give two clusters of a hom different lengths (real HG002 ONT
/// `(TG)9 T` before a poly-T flank: one cluster's reads mostly ended before the last `T`): the
/// edge keeps the tract's length, voted by any read holding it or else the tract's base, and a
/// flank base past the tract (a flank `SNV` that extends the repeat, `G>A` before `(CA)9`) is
/// not added.
#[test]
fn edge_length_follows_the_tract_not_the_cluster() -> TestResult {
    let tract = [b"TG".repeat(9), b"T".to_vec()].concat();
    let short = b"TG".repeat(9);
    let cluster = [reads(&short, 7, (0.0, 1)), reads(&tract, 3, (0.0, 2))].concat();
    let tg = parse_trgt_catalog("chr1\t3000\t3019\tID=T;MOTIFS=TG;STRUC=(TG)n\n")?.remove(0);
    assert_eq!(consensus((&tg, &tract), 9, &cluster)?, tract);
    assert_eq!(
        consensus((&tg, &tract), 9, &reads(&short, 7, (0.0, 4)))?,
        tract
    );
    // Real HG002 `chr11:30725017` `(AGAA)19 A` with a flank `G>A` past it: reads holding two
    // bases past the last unit do not vote the one-base piece.
    let ca25 = [b"CA".repeat(12), b"C".to_vec()].concat();
    let past = [b"CA".repeat(12), b"TG".to_vec()].concat();
    let at = (&ca_locus(25)?, ca25.as_slice());
    assert_eq!(consensus(at, 12, &reads(&past, 10, (0.0, 5)))?, ca25);
    let ca = b"CA".repeat(9);
    let ext = [b"A".to_vec(), ca.clone()].concat();
    assert_eq!(
        consensus((&ca_locus(18)?, &ca), 9, &reads(&ext, 10, (0.0, 3)))?,
        ca
    );
    Ok(())
}

/// Without a template (short reads) the consensus keeps whole units, as before.
#[test]
fn no_template_keeps_whole_units() -> TestResult {
    let locus = ca_locus(25)?;
    let refh = [b"CA".repeat(12), b"C".to_vec()].concat();
    let quals = vec![30; refh.len()];
    let read = ConsensusRead {
        seq_ref_plus: &refh,
        quals_ref_plus: Some(&quals),
    };
    let mut sc = DecompScratch::for_long_reads(LongConsensusParams::DEFAULT);
    let cons = build_motif_guided_consensus(&locus, 0, 12, &[read], &mut sc)?;
    assert_eq!(cons.seq_ref_plus, b"CA".repeat(12));
    Ok(())
}

/// Sim referee fixture (#96): `(GT)10 G` with a `G>A` het on the trailing partial-unit `G`, the
/// interval covering it: the two haplotypes' consensuses differ (`0/1`). An interval ending
/// before that base (`(GT)10`) keeps whole units, so the read's extra base stays out (hom).
#[test]
fn gt_trailing_partial_unit_het_and_interval_without_it() -> TestResult {
    let gt = |len: u64| -> Result<LocusSpec, Box<dyn Error>> {
        let bed = format!("chr1\t3000\t{}\tID=T;MOTIFS=GT;STRUC=(GT)n\n", 3000 + len);
        Ok(parse_trgt_catalog(&bed)?.remove(0))
    };
    let refh = [b"GT".repeat(10), b"G".to_vec()].concat();
    let alth = [b"GT".repeat(10), b"A".to_vec()].concat();
    for (err, seed) in [(0.0, 5), (0.03, 6)] {
        let at = (&gt(21)?, refh.as_slice());
        assert_eq!(consensus(at, 10, &reads(&refh, 12, (err, seed)))?, refh);
        assert_eq!(consensus(at, 10, &reads(&alth, 12, (err, seed)))?, alth);
    }
    let whole = b"GT".repeat(10);
    let at = (&gt(20)?, whole.as_slice());
    assert_eq!(consensus(at, 10, &reads(&alth, 12, (0.0, 7)))?, whole);
    Ok(())
}

/// Sim referee `lastT_copyflank_G` (#97): a copy `(GT)(n-1) GGG` at the `(GT)34 G` interval
/// whose reads parse `GTG GG` (the edge `G` inside the units) is not given the tract's `G` on
/// top: each consensus is its reads' `2n + 1` bases.
#[test]
fn edge_base_held_inside_the_units_is_not_added_again() -> TestResult {
    let gt = parse_trgt_catalog("chr1\t3000\t3069\tID=T;MOTIFS=GT;STRUC=(GT)n\n")?.remove(0);
    let tract = [b"GT".repeat(34), b"G".to_vec()].concat();
    for n in [10, 15, 24] {
        let hap = [b"GT".repeat(n - 1), b"GGG".to_vec()].concat();
        let target = u32::try_from(n)?;
        for (err, seed) in [(0.0, 1), (0.03, 2)] {
            let cons = consensus((&gt, &tract), target, &reads(&hap, 15, (err, seed)))?;
            assert_eq!(cons, hap, "n{n} err {err}");
        }
    }
    Ok(())
}
