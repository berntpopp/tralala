//! Per-motif counts (`MC`) of sequence-less long alleles on locus packs: only counted repeat
//! units vote (`HD_HTT` CCG run), and tails decoded on another pack class lend their units
//! (`FXS_FMR1`).

use std::error::Error;
use std::fs;
use std::path::PathBuf;

use tralala_core::catalog::{LocusSpec, load_pack_json};
use tralala_core::genotype::{GenotypeConfig, LocusRefContext, RawReadRecord, genotype_locus};
use tralala_core::rng::RngStream;

type TestResult = Result<(), Box<dyn Error>>;

const FLANK: usize = 2_000;
const READ_LEN: usize = 150;

fn pack(name: &str) -> Result<LocusSpec, Box<dyn Error>> {
    let p = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../packs");
    Ok(load_pack_json(
        &fs::read_to_string(p.join(name).join("pack.json"))?,
        "hg38",
    )?)
}

fn random_seq(len: usize, rng: &mut RngStream) -> Vec<u8> {
    (0..len)
        .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
        .collect()
}

fn read(seq: &[u8], pos0: i64, flag: u16, mate: (i64, i32)) -> RawReadRecord {
    let len = u32::try_from(seq.len()).unwrap_or(150);
    RawReadRecord {
        seq: seq.to_vec(),
        qual: vec![37; seq.len()],
        ref_id: 0,
        pos0,
        end0: pos0 + i64::from(len),
        mapq: 60,
        flag,
        next_ref_id: 0,
        next_pos0: mate.0,
        tlen: mate.1,
        cigar_ops: vec![len << 4],
        ..RawReadRecord::default()
    }
}

/// Error-free pairs (1-4 bp steps, insert 380-459 bp) over flank + `seq` + flank; a read inside
/// the tract sits at the tract start, as an aligner would soft-clip it.
fn tile(
    flanks: (&[u8], &[u8]),
    (seq, ref_len): (&[u8], usize),
    tag: &str,
    rng: &mut RngStream,
) -> Vec<RawReadRecord> {
    let hap = [flanks.0, seq, flanks.1].concat();
    let to_ref = |x: usize| {
        let r = if x < FLANK {
            x
        } else if x >= FLANK + seq.len() {
            x - FLANK - seq.len() + FLANK + ref_len
        } else {
            FLANK
        };
        i64::try_from(r).unwrap_or(0)
    };
    let (mut out, mut pos) = (Vec::new(), 1_200_usize);
    while pos + 460 < FLANK + seq.len() + 800 {
        let ins = 380 + usize::try_from(rng.below(80)).unwrap_or(0);
        let r2s = pos + ins - READ_LEN;
        let (p1, p2) = (to_ref(pos), to_ref(r2s));
        let tlen = i32::try_from(p2 + 150 - p1).unwrap_or(400);
        let mut r1 = read(&hap[pos..pos + READ_LEN], p1, 0x63, (p2, tlen));
        let mut r2 = read(&hap[r2s..r2s + READ_LEN], p2, 0x93, (p1, -tlen));
        r1.qname = format!("{tag}_{pos}").into_bytes();
        r2.qname.clone_from(&r1.qname);
        out.extend([r1, r2]);
        pos += 1 + usize::try_from(rng.below(4)).unwrap_or(0);
    }
    out
}

/// `(REPCN, MC)` per allele, sorted, of a diploid sample of `haps` on `locus` (reference tract
/// `haps[0]`).
fn call(mut locus: LocusSpec, haps: &[Vec<u8>; 2], seed: u64) -> Vec<(u32, Vec<u32>)> {
    let mut rng = RngStream::new(seed, "MCPACK_FLANK");
    let (left, right) = (random_seq(FLANK, &mut rng), random_seq(FLANK, &mut rng));
    locus.start0 = FLANK as u64;
    locus.end = (FLANK + haps[0].len()) as u64;
    let window = [left.as_slice(), &haps[0], &right].concat();
    let Ok(ref_ctx) = LocusRefContext::from_window(&locus, 0, &window) else {
        return Vec::new();
    };
    let mut rr = RngStream::new(seed, "MCPACK_READS");
    let mut reads = Vec::new();
    for (i, h) in haps.iter().enumerate() {
        let src = (h.as_slice(), haps[0].len());
        reads.extend(tile((&left, &right), src, &format!("h{i}"), &mut rr));
    }
    let c = genotype_locus(&locus, &ref_ctx, &reads, &GenotypeConfig::default(), None);
    let mut got: Vec<(u32, Vec<u32>)> = c
        .alleles
        .iter()
        .map(|a| (a.repcn, a.motif_counts.clone()))
        .collect();
    got.sort();
    got
}

fn htt(cag: usize) -> Vec<u8> {
    [
        b"CAG".repeat(cag),
        b"CAACAGCCGCCA".to_vec(),
        b"CCG".repeat(7),
    ]
    .concat()
}

/// `HD_HTT` `(CAG)60`: the pack counts CAG only, so a 3'-anchored tail's uncounted CCG run
/// must not vote on the last CAG units (it gave `53_7` for REPCN 60); the CCG count comes from
/// the reads that close that run.
#[test]
fn htt_expanded_cag_counts_no_ccg() -> TestResult {
    let locus = pack("HD_HTT")?;
    let ccg = locus.motifs_ref_oriented.iter().position(|m| m == b"CCG");
    for seed in 1..=3 {
        let got = call(locus.clone(), &[htt(18), htt(60)], seed);
        assert_eq!(got.len(), 2, "seed {seed}: {got:?}");
        let (n, mc) = &got[1];
        assert!(n.abs_diff(60) <= 2, "seed {seed}: {got:?}");
        assert!(!mc.is_empty(), "seed {seed}: {got:?}");
        let cag: u32 = mc
            .iter()
            .enumerate()
            .filter(|(i, _)| Some(*i) != ccg)
            .map(|t| *t.1)
            .sum();
        assert_eq!(cag, *n, "seed {seed}: {got:?}");
        assert_eq!(
            ccg.and_then(|i| mc.get(i)),
            Some(&7),
            "seed {seed}: {got:?}"
        );
    }
    Ok(())
}

fn fmr1(runs: &[usize]) -> Vec<u8> {
    let mut s = Vec::new();
    for (i, &r) in runs.iter().enumerate() {
        if i > 0 {
            s.extend_from_slice(b"AGG");
        }
        s.extend(b"CGG".repeat(r));
    }
    s
}

/// `FXS_FMR1` pack: a 60-unit allele with two AGGs is called on a class no tail decodes on, yet
/// the tails (decoded on the AGG classes) show both AGGs, so `MC` holds 2 AGG.
#[test]
fn fmr1_pack_long_allele_borrows_tails_of_other_classes() -> TestResult {
    let locus = pack("FXS_FMR1")?;
    let agg = locus
        .motifs_ref_oriented
        .iter()
        .position(|m| m == b"AGG")
        .ok_or("no AGG motif")?;
    for seed in 1..=3 {
        let got = call(locus.clone(), &[fmr1(&[10, 9, 9]), fmr1(&[9, 9, 40])], seed);
        assert_eq!(got.len(), 2, "seed {seed}: {got:?}");
        let (n, mc) = &got[1];
        assert_eq!(mc.get(agg), Some(&2), "seed {seed}: {got:?}");
        assert_eq!(mc.iter().sum::<u32>(), *n, "seed {seed}: {got:?}");
    }
    Ok(())
}
