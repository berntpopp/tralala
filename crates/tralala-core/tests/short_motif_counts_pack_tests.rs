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
/// `(REPCN, AL, MC, (CI low, CI high))` of one called allele.
type CallRow = (u32, u32, Vec<u32>, (u32, u32));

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
fn call(locus: LocusSpec, haps: &[Vec<u8>; 2], seed: u64) -> Vec<(u32, Vec<u32>)> {
    let alleles = call_on(
        locus,
        &haps[0],
        &[(&haps[0], 37), (&haps[1], 37)],
        (seed, 1),
    );
    let mut got: Vec<(u32, Vec<u32>)> = alleles.into_iter().map(|a| (a.0, a.2)).collect();
    got.sort();
    got
}

/// `(REPCN, AL, MC, CI)` per allele of a diploid sample whose reads tile each `(tract, base
/// quality)` of `haps` once, keeping every `thin`-th pair, on `locus` with reference tract
/// `ref_body`.
fn call_on(
    mut locus: LocusSpec,
    ref_body: &[u8],
    haps: &[(&[u8], u8)],
    (seed, thin): (u64, usize),
) -> Vec<CallRow> {
    let mut rng = RngStream::new(seed, "MCPACK_FLANK");
    let (left, right) = (random_seq(FLANK, &mut rng), random_seq(FLANK, &mut rng));
    locus.start0 = FLANK as u64;
    locus.end = (FLANK + ref_body.len()) as u64;
    let window = [left.as_slice(), ref_body, &right].concat();
    let Ok(ref_ctx) = LocusRefContext::from_window(&locus, 0, &window) else {
        return Vec::new();
    };
    let mut rr = RngStream::new(seed, "MCPACK_READS");
    let mut reads = Vec::new();
    for (i, &(h, q)) in haps.iter().enumerate() {
        let mut tiles = tile(
            (&left, &right),
            (h, ref_body.len()),
            &format!("h{i}"),
            &mut rr,
        );
        for r in &mut tiles {
            r.qual.fill(q);
        }
        reads.extend(tiles.chunks(2).step_by(thin).flatten().cloned());
    }
    // The tiles cover every base evenly: no `GC`-rich tract dropout to model.
    let mut cfg = GenotypeConfig::default();
    cfg.short_model.gc_dropout.tract_efficiency_enabled = false;
    let c = genotype_locus(&locus, &ref_ctx, &reads, &cfg, None);
    (c.alleles.into_iter())
        .map(|a| (a.repcn, a.allele_bp, a.motif_counts, (a.ci_lo, a.ci_hi)))
        .collect()
}

fn htt(cag: usize, ccg: usize) -> Vec<u8> {
    [
        b"CAG".repeat(cag),
        b"CAACAGCCGCCA".to_vec(),
        b"CCG".repeat(ccg),
    ]
    .concat()
}

/// `MC` of the long allele of `HD_HTT` `(CAG)18(CCG)short / (CAG)60(CCG)long` over 3 seeds:
/// CAG equal to REPCN, CCG `long`, and REPCN within `tol` of 60 when given.
fn htt_long_mc(ccg: [usize; 2], tol: Option<u32>) -> TestResult {
    let locus = pack("HD_HTT")?;
    let ccg_slot = locus.motifs_ref_oriented.iter().position(|m| m == b"CCG");
    for seed in 1..=3 {
        let got = call(locus.clone(), &[htt(18, ccg[0]), htt(60, ccg[1])], seed);
        assert_eq!(got.len(), 2, "seed {seed}: {got:?}");
        let (n, mc) = &got[1];
        assert!(
            tol.is_none_or(|t| n.abs_diff(60) <= t),
            "seed {seed}: {got:?}"
        );
        let cag: u32 = mc
            .iter()
            .enumerate()
            .filter(|(i, _)| Some(*i) != ccg_slot)
            .map(|t| *t.1)
            .sum();
        assert_eq!(cag, *n, "seed {seed}: {got:?}");
        let want = u32::try_from(ccg[1])?;
        assert_eq!(
            ccg_slot.and_then(|i| mc.get(i)),
            Some(&want),
            "seed {seed}: {got:?}"
        );
    }
    Ok(())
}

/// The pack counts CAG only, so a 3'-anchored tail's uncounted CCG run must not vote on the
/// last CAG units (it gave `53_7` for REPCN 60).
#[test]
fn htt_expanded_cag_counts_no_ccg() -> TestResult {
    htt_long_mc([7, 7], Some(1))
}

/// The long allele's CCG run is read off its own tails only, never the short allele's reads
/// (`(CCG)10` short gave the long allele `60_10`).
#[test]
fn htt_long_allele_ccg_is_its_own_not_the_short_alleles() -> TestResult {
    htt_long_mc([10, 7], Some(1))
}

/// The long allele's own `(CCG)10`, not the short allele's 7, enters its length: 9 extra CCG
/// bp were read as 3 extra CAG (62-63 for 60). Within 1: the spanning-pair length of a
/// 222 bp allele calls `(CAG)60(CCG)7` beside `(CAG)18(CCG)7` 59-60 too.
#[test]
fn htt_long_allele_ccg10_beside_a_short_ccg7() -> TestResult {
    htt_long_mc([7, 10], Some(1))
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

/// `REPCN`s, sorted, of `HD_HTT` `htt(a) / htt(b)` for seeds 1-3.
fn htt_repcns(a: (usize, usize), b: (usize, usize)) -> Result<Vec<Vec<u32>>, Box<dyn Error>> {
    let locus = pack("HD_HTT")?;
    Ok((1..=3)
        .map(|seed| {
            let got = call(locus.clone(), &[htt(a.0, a.1), htt(b.0, b.1)], seed);
            got.into_iter().map(|t| t.0).collect()
        })
        .collect())
}

/// A reduced-penetrance 36 (or 39) beside a normal allele keeps its count whichever allele has
/// the longer CCG run (`(CCG)10` on the 36 was called 38-39, on the 39 41-42).
#[test]
fn htt_36_beside_a_normal_allele_with_another_ccg_run_is_exact() -> TestResult {
    for (a, b) in [
        ((17, 7), (36, 10)),
        ((17, 10), (36, 7)),
        ((17, 7), (39, 10)),
    ] {
        for got in htt_repcns(a, b)? {
            assert_eq!(got, vec![17, u32::try_from(b.0)?], "{a:?}/{b:?}");
        }
    }
    Ok(())
}

/// 36/39 (141/159 bp, no enclosing read at 150 bp) is exact whichever allele has `(CCG)10`
/// (both were called 39), as is its same-CCG control (39/39 on one seed).
#[test]
fn htt_36_39_with_different_ccg_runs_are_exact() -> TestResult {
    for (a, b) in [((36, 7), (39, 10)), ((36, 10), (39, 7)), ((36, 7), (39, 7))] {
        for got in htt_repcns(a, b)? {
            assert_eq!(got, vec![36, 39], "{a:?}/{b:?}");
        }
    }
    Ok(())
}

fn dm2(cctg: usize, tctg: usize, tg: usize) -> Vec<u8> {
    [b"CAGG".repeat(cctg), b"CAGA".repeat(tctg), b"CA".repeat(tg)].concat()
}

/// `DM2_CNBP` counts the CCTG tract only: the uncounted TCTG and TG runs differ between the
/// alleles (18 bp, 4.5 CCTG units) and each allele's own runs enter its length.
#[test]
fn dm2_alleles_with_different_uncounted_runs_count_cctg_only() -> TestResult {
    let locus = pack("DM2_CNBP")?;
    for (a, b) in [((7, 18), (10, 21)), ((10, 21), (7, 18))] {
        for seed in 1..=3 {
            let haps = [dm2(12, a.0, a.1), dm2(40, b.0, b.1)];
            let got: Vec<u32> = call(locus.clone(), &haps, seed)
                .iter()
                .map(|t| t.0)
                .collect();
            assert_eq!(got, vec![12, 40], "seed {seed} {a:?}/{b:?}");
        }
    }
    Ok(())
}

/// Neither allele is enclosed (144 / 220 bp): tails closing the CCTG tract tie its count to
/// the allele, so the runs cannot swap and shift both counts by their 9-unit difference (21/30).
#[test]
fn dm2_unenclosed_alleles_keep_their_own_runs() -> TestResult {
    let locus = pack("DM2_CNBP")?;
    for seed in 1..=3 {
        let haps = [dm2(12, 12, 24), dm2(40, 7, 16)];
        let got: Vec<u32> = call(locus.clone(), &haps, seed)
            .iter()
            .map(|t| t.0)
            .collect();
        assert!(
            got.len() == 2 && got[0] == 12 && got[1].abs_diff(40) <= 1,
            "seed {seed}: {got:?}"
        );
    }
    Ok(())
}

/// `CCD_RUNX2` reference allele `(CAA/CAG)23 GAG (GCN)17`, the last CAG and first GCG runs
/// resized to `gln` polyQ and `ala` polyA units (`gln >= 17`, `ala >= 13`).
fn runx2(gln: usize, ala: usize) -> Vec<u8> {
    let q = [
        b"CAA".as_slice(),
        &b"CAG".repeat(3),
        b"CAA",
        &b"CAG".repeat(4),
        b"CAA",
    ]
    .concat();
    let q = [
        q,
        b"CAG".repeat(6),
        b"CAA".to_vec(),
        b"CAG".repeat(gln - 17),
    ]
    .concat();
    let a = [
        b"GCG".repeat(ala - 13),
        b"GCT".to_vec(),
        b"GCG".repeat(5),
        b"GCT".to_vec(),
    ]
    .concat();
    [
        q,
        b"GAG".to_vec(),
        a,
        b"GCG".repeat(3),
        b"GCAGCTGCA".to_vec(),
    ]
    .concat()
}

/// `DBQD2_XYLT1` `(GCC)internal spacer (GCC)8 GCT (GCC)(body - 9) tail` (`body >= 9`).
fn xylt1(internal: usize, body: usize) -> Vec<u8> {
    let spacer = b"TCGGCTCGCCGCTGCTCCTCCTCC".to_vec();
    let tail = b"TCCACCGCCGCGGCGCGGAGTTTTCAGACGGGCAGGGACCCGGACGTCACCAGGAGGAGGAGAAGGCGGGAGGCGGGAGCGGGGAGGCCGCGGAGGGGGGCGCCGGGCGCGCGCTCGGGGACGGGGCGCGCAGGGAGGGGCGGGCGCCTGGCCCGCGCGGCGC".to_vec();
    let b = [b"GCC".repeat(8), b"GCT".to_vec(), b"GCC".repeat(body - 9)].concat();
    [b"GCC".repeat(internal), spacer, b, tail].concat()
}

/// `REPCN`s, sorted, of `name` with alleles `hap(a) / hap(b)` for seeds 1-3.
fn pack_repcns(
    name: &str,
    hap: fn(usize, usize) -> Vec<u8>,
    (a, b): ((usize, usize), (usize, usize)),
) -> Result<Vec<Vec<u32>>, Box<dyn Error>> {
    let locus = pack(name)?;
    Ok((1..=3)
        .map(|seed| {
            let got = call(locus.clone(), &[hap(a.0, a.1), hap(b.0, b.1)], seed);
            got.into_iter().map(|t| t.0).collect()
        })
        .collect())
}

/// `CCD_RUNX2` counts the polyA only; the uncounted polyQ (fixed 23 in the pack) is each
/// allele's own: exact with the same polyQ (control) and with 17/23/30 on either allele,
/// including a 40-unit polyA allele (192 bp, beyond the 150 bp reads).
#[test]
fn runx2_alleles_with_different_polyq_count_polya_exactly() -> TestResult {
    for (a, b) in [
        ((23, 17), (23, 27)),
        ((23, 17), (23, 40)),
        ((23, 17), (30, 27)),
        ((30, 17), (23, 27)),
        ((23, 17), (30, 40)),
        ((30, 17), (23, 40)),
        ((23, 17), (17, 40)),
        ((17, 17), (23, 40)),
    ] {
        for got in pack_repcns("CCD_RUNX2", runx2, (a, b))? {
            assert_eq!(got, vec![17, u32::try_from(b.1)?], "{a:?}/{b:?}");
        }
    }
    Ok(())
}

/// `DBQD2_XYLT1` alleles (307 bp at the reference) are never enclosed. Same `internal` run
/// (control): 16/25 is exact on the long allele, the short within 1 (17 on one seed).
#[test]
fn xylt1_same_internal_run_control() -> TestResult {
    for got in pack_repcns("DBQD2_XYLT1", xylt1, ((7, 16), (7, 25)))? {
        assert!(
            got.len() == 2 && got[0].abs_diff(16) <= 1 && got[1] == 25,
            "{got:?}"
        );
    }
    Ok(())
}

/// `DBQD2_XYLT1` counts the body only; an `internal` run of 12 (pack: fixed 7) on either
/// allele leaves both counts exact.
#[test]
fn xylt1_alleles_with_different_internal_runs_count_body_exactly() -> TestResult {
    for (a, b) in [
        ((7, 16), (12, 20)),
        ((12, 16), (7, 20)),
        ((12, 16), (7, 25)),
    ] {
        for got in pack_repcns("DBQD2_XYLT1", xylt1, (a, b))? {
            assert_eq!(got, vec![16, u32::try_from(b.1)?], "{a:?}/{b:?}");
        }
    }
    Ok(())
}

/// `DBQD2_XYLT1` normal alleles at ~30x (every 8th pair, ~15x per allele): too few tiles
/// for spanning pairs to pin the body. 5'-anchored reads that run through the body into the
/// 163 bp `tail` literal show the count (ws-16; sim 14/16 called 0/16, inconclusive).
#[test]
fn xylt1_normal_alleles_at_30x_are_exact() -> TestResult {
    let locus = pack("DBQD2_XYLT1")?;
    for (a, b) in [(14, 16), (12, 15), (9, 17)] {
        for seed in 1..=3 {
            let haps = [xylt1(7, a), xylt1(7, b)];
            let mut got: Vec<u32> = call_on(
                locus.clone(),
                &haps[0],
                &[(&haps[0], 37), (&haps[1], 37)],
                (seed, 8),
            )
            .into_iter()
            .map(|t| t.0)
            .collect();
            got.sort_unstable();
            assert_eq!(
                got,
                vec![u32::try_from(a)?, u32::try_from(b)?],
                "{a}/{b} seed {seed}"
            );
        }
    }
    Ok(())
}

/// `DBQD2_XYLT1` 16/40 at ~30x (every 8th pair): no read reaches the 40-unit body's end, so the
/// long allele is >= 40 or its CI reaches 40; never an exact lower count (ws-16 review).
#[test]
fn xylt1_expanded_allele_at_30x_is_never_an_exact_undercount() -> TestResult {
    let locus = pack("DBQD2_XYLT1")?;
    let haps = [xylt1(7, 16), xylt1(7, 40)];
    for seed in 1..=3 {
        let got = call_on(
            locus.clone(),
            &haps[0],
            &[(&haps[0], 37), (&haps[1], 37)],
            (seed, 8),
        );
        let long = got.iter().max_by_key(|a| a.0).ok_or("no allele")?;
        assert!(long.0 >= 40 || long.3.1 >= 40, "seed {seed}: {got:?}");
    }
    Ok(())
}

/// `OPDM_TBC1D7` normals at ~30x (every 8th pair) on random flanks: an 18 bp uncounted `prefix`
/// literal sits between the 5' flank and the `(CCG)n` body. A control only: these short alleles
/// are enclosed, so it is exact with or without the literal closure, and it does not model the
/// genome's longer `CCGCTG` run (`tail_anchor`'s recurring-window test covers that).
#[test]
fn tbc1d7_alleles_at_30x_are_exact() -> TestResult {
    let locus = pack("OPDM_TBC1D7")?;
    let hap = |n: usize| [&b"CCGCTGCCGCTGCCGCTG"[..], &b"CCG".repeat(n)].concat();
    for (a, b) in [(4, 14), (4, 10), (6, 16), (8, 20)] {
        for seed in 1..=3 {
            let haps = [hap(a), hap(b)];
            let got = call_on(
                locus.clone(),
                &haps[0],
                &[(&haps[0], 37), (&haps[1], 37)],
                (seed, 8),
            );
            let mut n: Vec<u32> = got.iter().map(|t| t.0).collect();
            n.sort_unstable();
            assert_eq!(
                n,
                vec![u32::try_from(a)?, u32::try_from(b)?],
                "{a}/{b} seed {seed}"
            );
        }
    }
    Ok(())
}

/// `DBQD2_XYLT1` long allele with a longer uncounted internal run: `non_repeat_bp` excludes the
/// non-repeat `spacer` (24 bp) and `tail` (163 bp) from in-repeat expected counts while keeping
/// full `len_bp` for spanning/partial geometry. `(7,16)/(12,25)` is exact (`[16, 25]` across all
/// seeds, was `23-24`); `(7,16)/(17,25)` (150 bp before `tail`, zero closing 150 bp reads, pure
/// spanning-pair sizing) is unbiased within 1 unit (`24..=26`, was `21-23`).
#[test]
fn xylt1_long_allele_with_longer_internal_run_is_exact() -> TestResult {
    for got in pack_repcns("DBQD2_XYLT1", xylt1, ((7, 16), (12, 25)))? {
        assert_eq!(got, vec![16, 25], "(7, 16)/(12, 25)");
    }
    for got in pack_repcns("DBQD2_XYLT1", xylt1, ((7, 16), (17, 25)))? {
        assert!(
            got.len() == 2 && got[0] == 16 && got[1].abs_diff(25) <= 1,
            "(7, 16)/(17, 25): {got:?}"
        );
    }
    Ok(())
}

/// Sim multi3/ml3 `FAME8_RAI1` pack 89/98 bp (`MC` `15_4_2_0`, `18_1_2_0`): the 98 bp allele's
/// reads are a clean one at low base quality and a sharper one with errors, whose units split
/// differently. The per-slot consensus mixed them into 100 bp, was rejected, and the template
/// reported `MC` `21_0_0_0` at 98 bp. Each allele keeps its length and motif counts that sum to
/// that length.
#[test]
fn rai1_pack_noisy_allele_keeps_length_and_motif_counts() -> TestResult {
    let locus = pack("FAME8_RAI1")?;
    let ref_body = b"TTTTATTTTATTTTATATTTTATTTTATTATTTTATTTTATTTTATTTTATTTTATTATTTTATTTTATTTTATTTTATTTTATTTTATTTTATTTTA";
    let h1 = b"TTTTATTATTTTATTTTATTTTATATTTTATATTTTATATTTTATTTTATATTTTATTTTATTATTTTATTTTATTTTATTTTATTTTA";
    let h2 = b"TTTTATTTTATTTTATTTTATTTTATTTTATTTTATTATTTTATTTTATTTTATTTTATTTTATTTTATATTTTATTTTATTTTATTTTATTATTTTA";
    // The sim's second 98 bp read of h2, with its sequencing errors.
    let noisy = b"TTTTATTTTATTTTATTTTATTTTATTTTATTTTTTTATTTTATATTATTTTATTTTATTTTATTTTATATTTAATTTAATTTTATTATATTATTTTA";
    let lens: Vec<u32> = (locus.motifs_ref_oriented.iter())
        .map(|m| u32::try_from(m.len()))
        .collect::<Result<_, _>>()?;
    let haps: [(&[u8], u8); 3] = [(h1, 37), (h2, 15), (noisy, 37)];
    for seed in 1..=3 {
        let got = call_on(locus.clone(), ref_body, &haps, (seed, 1));
        let mut al_mc: Vec<(u32, Vec<u32>)> = got.iter().map(|a| (a.1, a.2.clone())).collect();
        al_mc.sort();
        assert_eq!(
            al_mc,
            [(89, vec![15, 4, 2, 0]), (98, vec![18, 1, 2, 0])],
            "seed {seed}"
        );
        for (_, al, mc, _) in &got {
            let sum: u32 = mc.iter().zip(&lens).map(|(c, l)| c * l).sum();
            assert_eq!(sum, *al, "seed {seed}: MC {mc:?} vs AL {al}");
        }
    }
    Ok(())
}

/// Codons (`GGC CGC ..`) concatenated.
fn codons(names: &str) -> Vec<u8> {
    names.split(' ').flat_map(str::bytes).collect()
}

/// Sim multi `EIEE1_ARX`: two 16-codon alleles of one length but another codon mix were both
/// reported with one `MC` (`2_12_2`). Each allele keeps its own reads' counts; one tract on both
/// alleles keeps one `MC`.
#[test]
fn arx_equal_length_alleles_keep_their_own_motif_counts() -> TestResult {
    let locus = pack("EIEE1_ARX")?;
    let ml3 = [
        codons("GGC CGC TGC CGC CGC TGC CGC CGC CGC CGC CGC CGC CGC CGC CGC CGC"),
        codons("GGC CGC CGC CGC CGC CGC CGC CGC CGC CGC CGC CGC CGC CGC CGC CGC"),
    ];
    let ml1 = [
        codons("GGC GGC CGC CGC CGC CGC TGC CGC CGC CGC TGC CGC CGC CGC CGC CGC"),
        codons("GGC GGC GGC GGC GGC CGC CGC CGC CGC TGC CGC CGC CGC CGC CGC CGC"),
    ];
    let hom = [ml1[1].clone(), ml1[1].clone()];
    for seed in 1..=3 {
        let got = call(locus.clone(), &ml3, seed);
        assert_eq!(got, [(16, vec![1, 13, 2]), (16, vec![1, 15, 0])], "{seed}");
        let got = call(locus.clone(), &ml1, seed);
        assert_eq!(got, [(16, vec![2, 12, 2]), (16, vec![5, 10, 1])], "{seed}");
        let got = call(locus.clone(), &hom, seed);
        assert_eq!(got, [(16, vec![5, 10, 1]), (16, vec![5, 10, 1])], "{seed}");
    }
    Ok(())
}

/// #59: 25 satellite anchored IRRs at an implausible `anchor_dist_bp = 1100` (far past the
/// empirical `f99 + 3*sd`) must not accumulate `pmf_floor` mass over hundreds of bins to turn
/// a normal homozygous `24/24` ATCC locus into a false expansion.
#[test]
fn implausible_anchor_dist_irrs_do_not_call_false_expansion() -> TestResult {
    let mut locus = tralala_core::catalog::parse_trgt_catalog(
        "chr13\t2000\t2096\tID=T59;MOTIFS=ATCC;STRUC=(ATCC)n\n",
    )?
    .remove(0);
    let ref_body = b"ATCC".repeat(24);
    let mut rng = RngStream::new(59, "ISSUE59_FLANK");
    let (left, right) = (random_seq(FLANK, &mut rng), random_seq(FLANK, &mut rng));
    locus.start0 = FLANK as u64;
    locus.end = (FLANK + ref_body.len()) as u64;
    let window = [left.as_slice(), &ref_body, &right].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    let mut rr = RngStream::new(59, "ISSUE59_READS");
    let mut reads = Vec::new();
    for h in 0..2 {
        let tiles = tile(
            (&left, &right),
            (&ref_body, ref_body.len()),
            &format!("h{h}"),
            &mut rr,
        );
        reads.extend(tiles.chunks(2).step_by(8).flatten().cloned());
    }
    let irr_seq = b"ATCC".repeat(38)[..READ_LEN].to_vec();
    let anc_pos = FLANK - 1_100;
    let anc_i64 = i64::try_from(anc_pos)?;
    let loc_i64 = i64::try_from(FLANK)?;
    for k in 0..25_usize {
        let qn = format!("sat_{k}").into_bytes();
        let mut anc = read(
            &left[anc_pos..anc_pos + READ_LEN],
            anc_i64,
            0x61,
            (loc_i64, 0),
        );
        let mut irr = read(&irr_seq, loc_i64, 0x95, (anc_i64, 0));
        (anc.qname, irr.qname) = (qn.clone(), qn);
        (irr.mapq, irr.cigar_ops) = (0, Vec::new());
        reads.extend([anc, irr]);
    }
    let mut cfg = GenotypeConfig::default();
    cfg.short_model.default_max_insert_bp = 2_500;
    let got: Vec<u32> = genotype_locus(&locus, &ref_ctx, &reads, &cfg, None)
        .alleles
        .into_iter()
        .map(|a| a.repcn)
        .collect();
    assert_eq!(got, vec![24, 24], "got {got:?}");
    Ok(())
}
