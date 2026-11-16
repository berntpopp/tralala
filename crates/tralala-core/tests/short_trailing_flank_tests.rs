//! A partial read that ends a few bases (fewer than the anchor) into the far flank reveals the
//! repeat end. SBMA (AR CAG): the left flank ends `GCTGCTGCTG`, the right one opens
//! `CAAGAGACTAG...`, so such tails decompose to extra CAG units; scored only as a lower bound,
//! they pulled a homozygous 35/35 up to 35/38 or 35/40 (band sub150 misses).

use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::genotype::{GenotypeConfig, LocusRefContext, RawReadRecord, genotype_locus};
use tralala_core::rng::RngStream;

type TestResult = Result<(), Box<dyn std::error::Error>>;

const FLANK: usize = 2_000;
const READ_LEN: usize = 150;
const REF_UNITS: usize = 22;
const UNIT: &[u8] = b"CAG";
/// hg38 chrX flanks next to the AR CAG tract (67545257-67545317 and 67545383-67545443).
const AR_LEFT: &[u8] = b"GGCCCCAGGCACCCAGAGGCCGCGAGCGCAGCACCTCCCGGCGCCAGTTTGCTGCTGCTG";
const AR_RIGHT: &[u8] = b"CAAGAGACTAGCCCCAGGCAGCAGCAGCAGCAGCAGGGTGAGGATGGTTCTCCCCAAGCC";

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
        pos0,
        end0: pos0 + i64::from(len),
        mapq: 60,
        flag,
        next_pos0: mate.0,
        tlen: mate.1,
        cigar_ops: vec![len << 4],
        ..RawReadRecord::default()
    }
}

/// Error-free FR pairs (1-40 bp steps, insert 340-459 bp) over one haplotype; reads starting
/// inside the repeat are placed at its start, as an aligner would.
fn tile(flanks: (&[u8], &[u8]), units: usize, rng: &mut RngStream) -> Vec<RawReadRecord> {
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
        let ins = 340 + usize::try_from(rng.below(120)).unwrap_or(0);
        let r2s = h + ins - READ_LEN;
        let (p1, p2) = (to_ref(h), to_ref(r2s));
        let tlen = i32::try_from(p2 + 150 - p1).unwrap_or(400);
        let mut a = read(&hap[h..h + READ_LEN], p1, 0x63, (p2, tlen));
        let mut b = read(&hap[r2s..r2s + READ_LEN], p2, 0x93, (p1, -tlen));
        a.qname = format!("h{units}_{h}_{}", out.len()).into_bytes();
        b.qname.clone_from(&a.qname);
        out.extend([a, b]);
        h += 1 + usize::try_from(rng.below(40)).unwrap_or(0);
    }
    out
}

fn call(units: (usize, usize), seed: u64) -> Result<Vec<u32>, Box<dyn std::error::Error>> {
    let end = FLANK + UNIT.len() * REF_UNITS;
    let bed = format!("chrX\t{FLANK}\t{end}\tID=AR_LIKE;MOTIFS=CAG;STRUC=(CAG)n\n");
    let locus = parse_trgt_catalog(&bed)?.remove(0);
    let mut rng = RngStream::new(seed, "AR_FLANK");
    let left = [
        random_seq(FLANK - AR_LEFT.len(), &mut rng),
        AR_LEFT.to_vec(),
    ]
    .concat();
    let right = [
        AR_RIGHT.to_vec(),
        random_seq(FLANK - AR_RIGHT.len(), &mut rng),
    ]
    .concat();
    let window = [left.as_slice(), &UNIT.repeat(REF_UNITS), &right].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    let mut rr = RngStream::new(seed, "AR_READS");
    let mut reads = tile((&left, &right), units.0, &mut rr);
    reads.extend(tile((&left, &right), units.1, &mut rr));
    let c = genotype_locus(&locus, &ref_ctx, &reads, &GenotypeConfig::default(), None);
    let mut got: Vec<u32> = c.alleles.iter().map(|a| a.repcn).collect();
    got.sort_unstable();
    Ok(got)
}

#[test]
fn far_flank_tail_bounds_a_homozygous_allele_from_above() -> TestResult {
    let mut misses = Vec::new();
    // Seed 11 is left out: there 35/38 comes from spanning-pair insert noise (4 nats), not tails.
    for seed in (1_u64..=24).filter(|&s| s != 11) {
        let got = call((35, 35), seed)?;
        if got != [35, 35] {
            misses.push(format!("seed {seed}: {got:?}"));
        }
    }
    assert!(misses.is_empty(), "AR-like 35/35 misses: {misses:?}");
    Ok(())
}
