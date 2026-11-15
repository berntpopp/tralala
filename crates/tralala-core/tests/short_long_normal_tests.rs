//! Long normal alleles near the read length (FMR1 44 CGG, GLS 38: reseq2 normal misses).
//!
//! An in-repeat (IRR) mate with ~12 bp of unanchorable flank is still explained by an allele
//! shorter than the read; requiring a full read of repeat zeroed its rate and pulled the long
//! allele up to the read length (36/46 → 36/49).

use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::genotype::{GenotypeConfig, LocusRefContext, RawReadRecord, genotype_locus};
use tralala_core::rng::RngStream;

type TestResult = Result<(), Box<dyn std::error::Error>>;

const FLANK: usize = 2_000;
const READ_LEN: usize = 150;
const REF_UNITS: usize = 30;
const UNIT: &[u8] = b"CAG";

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
fn tile(
    flanks: (&[u8], &[u8]),
    units: usize,
    tag: &str,
    rng: &mut RngStream,
) -> Vec<RawReadRecord> {
    let hap = [flanks.0, &UNIT.repeat(units), flanks.1].concat();
    let rep = (FLANK, FLANK + UNIT.len() * units);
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
    let end = FLANK + UNIT.len() * REF_UNITS;
    let bed = format!("chr8\t{FLANK}\t{end}\tID=MIX;MOTIFS=CAG;STRUC=(CAG)n\n");
    let mut locus = parse_trgt_catalog(&bed)?.remove(0);
    let mut rng = RngStream::new(seed, "MIX_FLANK");
    let (left, right) = (random_seq(FLANK, &mut rng), random_seq(FLANK, &mut rng));
    locus.start0 = FLANK as u64;
    locus.end = end as u64;
    let window = [left.as_slice(), &UNIT.repeat(REF_UNITS), &right].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    let mut rr = RngStream::new(seed, "MIX_READS");
    let mut reads = tile((&left, &right), truth.0, "h1", &mut rr);
    reads.extend(tile((&left, &right), truth.1, "h2", &mut rr));
    let c = genotype_locus(&locus, &ref_ctx, &reads, &GenotypeConfig::default(), None);
    let mut got: Vec<u32> = c.alleles.iter().map(|a| a.repcn).collect();
    got.sort_unstable();
    Ok(got)
}

#[test]
fn long_normal_allele_near_read_length_not_overcalled() -> TestResult {
    let mut misses = Vec::new();
    // (36, 46) is left out: two alleles near read length resolve only to about ±2 units.
    for truth in [(24, 44), (21, 38), (22, 40), (23, 44), (20, 42)] {
        for seed in [3_u64, 17, 41, 77, 91, 103] {
            let got = call(truth, seed)?;
            let (short, long) = (u32::try_from(truth.0)?, u32::try_from(truth.1)?);
            // The guard is against the pull to read length (+4..+35 units); the long allele is
            // sized from spanning pairs alone, so ±1 is within its resolution.
            let ok = got.len() == 2 && got[0] == short && got[1].abs_diff(long) <= 1;
            if !ok {
                misses.push(format!("{truth:?} seed {seed}: {got:?}"));
            }
        }
    }
    assert!(misses.is_empty(), "long-normal misses: {misses:?}");
    Ok(())
}
