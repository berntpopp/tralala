//! An interrupted tract whose decomposed unit count and catalogue bp geometry disagree by a unit
//! (SCA3 `(CTG)n TTGCTGCTTTTGCTGCTG`: the decomposer reads a 102 bp allele as 33 units, the
//! geometry puts 34 units at 102 bp). Enclosing reads scored in count space and partial tails
//! scored in bp then disagreed, and the allele materialized one unit long (102 -> 105 bp).

use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::genotype::{GenotypeConfig, LocusRefContext, RawReadRecord, genotype_locus};
use tralala_core::rng::RngStream;

type TestResult = Result<(), Box<dyn std::error::Error>>;

const FLANK: usize = 2_000;
const READ_LEN: usize = 150;
const REF_UNITS: usize = 7;
const TAIL: &[u8] = b"TTGCTGCTTTTGCTGCTG";

fn tract(units: usize) -> Vec<u8> {
    [b"CTG".repeat(units).as_slice(), TAIL].concat()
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
/// inside the tract are placed at its start, as an aligner would.
fn tile(flanks: (&[u8], &[u8]), units: usize, rng: &mut RngStream) -> Vec<RawReadRecord> {
    let body = tract(units);
    let hap = [flanks.0, &body, flanks.1].concat();
    let rep = (FLANK, FLANK + body.len());
    let ref_len = tract(REF_UNITS).len();
    let to_ref = |h: usize| {
        let r = if h < rep.0 {
            h
        } else if h >= rep.1 {
            h - rep.1 + FLANK + ref_len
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

/// Called allele lengths (bp, sorted) for a het of `units` leading CTG units.
fn call_bp(units: (usize, usize), seed: u64) -> Result<Vec<u32>, Box<dyn std::error::Error>> {
    let end = FLANK + tract(REF_UNITS).len();
    let bed = format!("chr14\t{FLANK}\t{end}\tID=SCA3_LIKE;MOTIFS=CTG;STRUC=(CTG)n\n");
    let locus = parse_trgt_catalog(&bed)?.remove(0);
    let mut rng = RngStream::new(seed, "INT_FLANK");
    let (left, right) = (random_seq(FLANK, &mut rng), random_seq(FLANK, &mut rng));
    let window = [left.as_slice(), &tract(REF_UNITS), &right].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    let mut rr = RngStream::new(seed, "INT_READS");
    let mut reads = tile((&left, &right), units.0, &mut rr);
    reads.extend(tile((&left, &right), units.1, &mut rr));
    let c = genotype_locus(&locus, &ref_ctx, &reads, &GenotypeConfig::default(), None);
    let mut got: Vec<u32> = c.alleles.iter().map(|a| a.allele_bp).collect();
    got.sort_unstable();
    Ok(got)
}

#[test]
fn interrupted_tract_alleles_keep_their_bp_length() -> TestResult {
    let mut misses = Vec::new();
    for seed in 1_u64..=12 {
        let units = (21, 31);
        let want: Vec<u32> = [units.0, units.1]
            .iter()
            .map(|&u| u32::try_from(tract(u).len()).unwrap_or(0))
            .collect();
        let got = call_bp(units, seed)?;
        if got != want {
            misses.push(format!("seed {seed}: {got:?} vs {want:?}"));
        }
    }
    assert!(misses.is_empty(), "interrupted-tract bp misses: {misses:?}");
    Ok(())
}
