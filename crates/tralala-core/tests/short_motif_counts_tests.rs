//! Per-motif counts (`MC`) of a two-segment catalogue locus `(AAAAT)n(GAAAT)n` (`SCA37_DAB1`)
//! whose long allele no 150 bp read encloses: the split must come from the reads that close a
//! segment, not from a default allocation of the total.

use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::genotype::{
    GenotypeConfig, LocusCall, LocusRefContext, RawReadRecord, genotype_locus,
};
use tralala_core::rng::RngStream;

const FLANK: usize = 2_000;
const READ_LEN: usize = 150;
const REF_UNITS: usize = 15;
/// hg38 bases after the `SCA37_DAB1` tract: a partial `AAAT` unit pair opens the flank.
const RIGHT_HEAD: &[u8] = b"AAATAAATTAGCCAGGCATGGTGCCATACATCTGTAATCCTA";
const LEFT_TAIL: &[u8] = b"GTGAGACCCTGTCTCCAC";

fn body([a, g]: [usize; 2]) -> Vec<u8> {
    [b"AAAAT".repeat(a), b"GAAAT".repeat(g)].concat()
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

/// Error-free pairs (1-4 bp steps, insert 380-459 bp) over flank + `truth` + flank; a read
/// inside the tract is placed at the tract start, as an aligner would soft-clip it.
fn tile(flanks: (&[u8], &[u8]), seq: &[u8], tag: &str, rng: &mut RngStream) -> Vec<RawReadRecord> {
    let ref_end = FLANK + REF_UNITS * 5;
    let hap = [flanks.0, seq, flanks.1].concat();
    let to_ref = |x: usize| {
        let r = if x < FLANK {
            x
        } else if x >= FLANK + seq.len() {
            x - FLANK - seq.len() + ref_end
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

fn locus_call(haps: &[Vec<u8>; 2], seed: u64) -> Option<LocusCall> {
    let ref_end = FLANK + REF_UNITS * 5;
    let bed =
        format!("chr1\t{FLANK}\t{ref_end}\tID=SCA37L;MOTIFS=AAAAT,GAAAT;STRUC=(AAAAT)n(GAAAT)n\n");
    let locus = parse_trgt_catalog(&bed).ok()?.remove(0);
    let mut rng = RngStream::new(seed, "SCA37L_FLANK");
    let left = [
        random_seq(FLANK - LEFT_TAIL.len(), &mut rng),
        LEFT_TAIL.to_vec(),
    ]
    .concat();
    let right = [
        RIGHT_HEAD.to_vec(),
        random_seq(FLANK - RIGHT_HEAD.len(), &mut rng),
    ]
    .concat();
    let window = [left.as_slice(), &body([REF_UNITS, 0]), &right].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window).ok()?;
    let mut rr = RngStream::new(seed, "SCA37L_READS");
    let mut reads = Vec::new();
    for (i, truth) in haps.iter().enumerate() {
        reads.extend(tile((&left, &right), truth, &format!("h{i}"), &mut rr));
    }
    Some(genotype_locus(
        &locus,
        &ref_ctx,
        &reads,
        &GenotypeConfig::default(),
        None,
    ))
}

/// Called `(REPCN, MC)` per allele, sorted.
fn call(haps: [[usize; 2]; 2], seed: u64) -> Vec<(u32, Vec<u32>)> {
    call_seqs(&haps.map(body), seed)
}

fn call_seqs(haps: &[Vec<u8>; 2], seed: u64) -> Vec<(u32, Vec<u32>)> {
    let mut got: Vec<(u32, Vec<u32>)> = locus_call(haps, seed)
        .map(|c| {
            c.alleles
                .iter()
                .map(|a| (a.repcn, a.motif_counts.clone()))
                .collect()
        })
        .unwrap_or_default();
    got.sort();
    got
}

/// A 200 bp pure-`AAAAT` allele: right-flank partials close `GAAAT` at 0, so `MC = [n, 0]`
/// (the default split gave `[1, 40]`).
#[test]
fn pure_aaaat_long_allele_reports_no_gaaat() {
    for seed in 1..=3 {
        let got = call([[18, 0], [40, 0]], seed);
        assert_eq!(got.len(), 2, "seed {seed}: {got:?}");
        assert_eq!(got[0], (18, vec![18, 0]), "seed {seed}: {got:?}");
        let (n, mc) = &got[1];
        assert!(n.abs_diff(40) <= 2, "seed {seed}: {got:?}");
        assert_eq!(mc, &vec![*n, 0], "seed {seed}: {got:?}");
    }
}

/// A 200 bp `(AAAAT)20(GAAAT)20` allele: each flank's partials close one segment at 20.
#[test]
fn mixed_long_allele_reports_its_split() {
    for seed in 1..=3 {
        let got = call([[18, 0], [20, 20]], seed);
        assert_eq!(got.len(), 2, "seed {seed}: {got:?}");
        let mc = &got[1].1;
        assert_eq!(mc.len(), 2, "seed {seed}: {got:?}");
        assert!(
            mc[0].abs_diff(20) <= 1 && mc[1].abs_diff(20) <= 2,
            "seed {seed}: {got:?}"
        );
    }
}

/// Both segments longer than a read: no read closes either, so the split is unknown (empty MC),
/// never a guess.
#[test]
fn unsplittable_long_allele_reports_unknown_counts() {
    let got = call([[18, 0], [40, 40]], 1);
    assert_eq!(got.len(), 2, "{got:?}");
    assert!(got[1].1.is_empty(), "{got:?}");
}

/// A 200 bp `AAAAT` allele with one interior `GAAAT` (unit 11): the grammar puts it in the
/// `AAAAT` segment as a mismatch, but the flank partials read it, so `MC = [n - 1, 1]`.
#[test]
fn interior_gaaat_of_a_long_allele_is_counted() {
    let long = [b"AAAAT".repeat(10), b"GAAAT".to_vec(), b"AAAAT".repeat(29)].concat();
    for seed in 1..=3 {
        let got = call_seqs(&[body([18, 0]), long.clone()], seed);
        assert_eq!(got.len(), 2, "seed {seed}: {got:?}");
        let (n, mc) = &got[1];
        assert_eq!(mc, &vec![n - 1, 1], "seed {seed}: {got:?}");
    }
}

/// A 355 bp `AAAAT` allele with an interior `GAAAT`: the tails cannot cover it end to end, and a
/// segment split would hide the `GAAAT` they show, so `MC` is unknown (empty), never `[n, 0]`.
#[test]
fn uncovered_allele_with_an_interior_unit_reports_unknown_counts() {
    let long = [b"AAAAT".repeat(10), b"GAAAT".to_vec(), b"AAAAT".repeat(60)].concat();
    let got = call_seqs(&[body([18, 0]), long], 1);
    assert_eq!(got.len(), 2, "{got:?}");
    assert!(got[1].1.is_empty(), "{got:?}");
}
