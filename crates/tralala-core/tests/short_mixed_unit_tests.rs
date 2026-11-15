//! Mixed unit-length catalog branches (FAME1-like `(TGAAA)n(TAAAA)n(TAA)n`).
//!
//! The branch's bp-per-unit must come from the reads, not the mean of the unit alphabet
//! (5, 5, 3 → 4): a 4 bp/unit projection shifts every spanning pair's implied insert by
//! ~20 bp, which buys a spurious long second allele (gate-4 FAME1 21/21 → 21/26).

use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::genotype::{GenotypeConfig, LocusRefContext, RawReadRecord, genotype_locus};
use tralala_core::rng::RngStream;

type TestResult = Result<(), Box<dyn std::error::Error>>;

const FLANK: usize = 2_000;
const READ_LEN: usize = 150;
const REF_UNITS: usize = 21;
const UNIT: &[u8] = b"TAAAA";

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

/// Error-free read pairs (1–40 bp steps, insert 380–459 bp) over one haplotype; reads starting
/// inside the repeat are placed at the repeat start, as an aligner would.
fn tile(flanks: (&[u8], &[u8]), body: &[u8], tag: &str, rng: &mut RngStream) -> Vec<RawReadRecord> {
    let hap = [flanks.0, body, flanks.1].concat();
    let rep = (FLANK, FLANK + body.len());
    let to_ref = |h: usize| {
        let r = if h < rep.0 {
            h
        } else if h >= rep.1 {
            h - rep.1 + FLANK + UNIT.len() * REF_UNITS
        } else {
            rep.0
        };
        i64::try_from(r).unwrap_or(0)
    };
    let mut out = Vec::new();
    let mut h = 200_usize;
    while h + 460 < hap.len() - 200 {
        let ins = 380 + usize::try_from(rng.below(80)).unwrap_or(0);
        let r2s = h + ins - READ_LEN;
        let (p1, p2) = (to_ref(h), to_ref(r2s));
        let tlen = i32::try_from(p2 + 150 - p1).unwrap_or(400);
        let mut a = read(
            &hap[h..h + READ_LEN],
            p1,
            0x1 | 0x2 | 0x20 | 0x40,
            (p2, tlen),
        );
        let mut b = read(
            &hap[r2s..r2s + READ_LEN],
            p2,
            0x1 | 0x2 | 0x10 | 0x80,
            (p1, -tlen),
        );
        a.qname = format!("{tag}_{h}").into_bytes();
        b.qname.clone_from(&a.qname);
        out.extend([a, b]);
        h += 1 + usize::try_from(rng.below(40)).unwrap_or(0);
    }
    out
}

fn call(truth: (usize, usize), seed: u64) -> Result<Vec<u32>, Box<dyn std::error::Error>> {
    let c = call_bodies((&UNIT.repeat(truth.0), &UNIT.repeat(truth.1)), seed)?;
    let mut got: Vec<u32> = c.iter().map(|a| a.0).collect();
    got.sort_unstable();
    Ok(got)
}

/// Called `(repcn, len_bp)` per allele for two haplotype bodies.
fn call_bodies(
    bodies: (&[u8], &[u8]),
    seed: u64,
) -> Result<Vec<(u32, u32)>, Box<dyn std::error::Error>> {
    let end = FLANK + UNIT.len() * REF_UNITS;
    let bed = format!(
        "chr8\t{FLANK}\t{end}\tID=MIX;MOTIFS=TGAAA,TAAAA,TAA;STRUC=(TGAAA)n(TAAAA)n(TAA)n\n"
    );
    let mut locus = parse_trgt_catalog(&bed)?.remove(0);
    let mut rng = RngStream::new(seed, "MIX_FLANK");
    let (left, right) = (random_seq(FLANK, &mut rng), random_seq(FLANK, &mut rng));
    locus.start0 = FLANK as u64;
    locus.end = end as u64;
    let window = [left.as_slice(), &UNIT.repeat(REF_UNITS), &right].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    let mut rr = RngStream::new(seed, "MIX_READS");
    let mut reads = tile((&left, &right), bodies.0, "h1", &mut rr);
    reads.extend(tile((&left, &right), bodies.1, "h2", &mut rr));
    let c = genotype_locus(&locus, &ref_ctx, &reads, &GenotypeConfig::default(), None);
    Ok(c.alleles.iter().map(|a| (a.repcn, a.allele_bp)).collect())
}

#[test]
fn mixed_unit_branch_calls_reference_homozygote_without_spurious_long_allele() -> TestResult {
    let mut misses = Vec::new();
    for truth in [(21, 21), (19, 21), (21, 23)] {
        for seed in [3_u64, 17, 41, 77] {
            let got = call(truth, seed)?;
            let want = vec![u32::try_from(truth.0)?, u32::try_from(truth.1)?];
            if got != want {
                misses.push(format!("{truth:?} seed {seed}: {got:?}"));
            }
        }
    }
    assert!(misses.is_empty(), "mixed-unit misses: {misses:?}");
    Ok(())
}

/// FAME8 reseq2: 96 and 102 bp alleles both decompose to 21 mixed units, so enclosing reads
/// keyed on unit count could not tell them apart (called 102/102). Here 16 TAAAA + 4 TAA
/// (92 bp) and 20 TAAAA (100 bp) are both 20 units; the call must resolve the two lengths.
#[test]
fn mixed_unit_enclosing_reads_resolve_alleles_by_length() -> TestResult {
    let short = [UNIT.repeat(16), b"TAA".repeat(4)].concat();
    let long = UNIT.repeat(20);
    let mut misses = Vec::new();
    for seed in [3_u64, 17, 41, 77] {
        let mut bp: Vec<u32> = call_bodies((&short, &long), seed)?
            .iter()
            .map(|a| a.1)
            .collect();
        bp.sort_unstable();
        // 92 and 100 differ by 8 bp on a 5 bp grid: within half a step each, and distinct.
        let near = |got: Option<&u32>, want: u32| got.is_some_and(|&b| b.abs_diff(want) <= 3);
        if !(near(bp.first(), 92) && near(bp.last(), 100) && bp[1] >= bp[0] + 5) {
            misses.push(format!("seed {seed}: {bp:?}"));
        }
    }
    assert!(misses.is_empty(), "length misses: {misses:?}");
    Ok(())
}
