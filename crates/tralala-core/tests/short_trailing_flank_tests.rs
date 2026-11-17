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

fn call(
    (units, struc): ((usize, usize), &str),
    seed: u64,
    cfg: &GenotypeConfig,
) -> Result<Vec<u32>, Box<dyn std::error::Error>> {
    let end = FLANK + UNIT.len() * REF_UNITS;
    let bed = format!("chrX\t{FLANK}\t{end}\tID=AR_LIKE;{struc}\n");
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
    let c = genotype_locus(&locus, &ref_ctx, &reads, cfg, None);
    let mut got: Vec<u32> = c.alleles.iter().map(|a| a.repcn).collect();
    got.sort_unstable();
    Ok(got)
}

/// Seeds (of 60) whose homozygous 35/35 is not called, with far-flank tails weighed up to
/// `far_bp` bases (`0`: the unit lower bound only) and chance-level read ends cut at `edge_llr`.
fn misses(far_bp: usize, edge_llr: f64) -> Result<Vec<String>, Box<dyn std::error::Error>> {
    misses_with(far_bp, edge_llr, "MOTIFS=CAG;STRUC=(CAG)n")
}

fn misses_with(
    far_bp: usize,
    edge_llr: f64,
    struc: &str,
) -> Result<Vec<String>, Box<dyn std::error::Error>> {
    let mut cfg = GenotypeConfig::default();
    cfg.short_model.partial_far_flank_max_bp = far_bp;
    cfg.short_model.edge_chance_min_llr = edge_llr;
    let mut out = Vec::new();
    for seed in 1_u64..=60 {
        let got = call(((35, 35), struc), seed, &cfg)?;
        if got != [35, 35] {
            out.push(format!("seed {seed}: {got:?}"));
        }
    }
    Ok(out)
}

/// The remaining misses (4 of 60) are spanning-pair insert noise (seed 11: 4 nats), not tails.
/// The unit bound is measured without the WS-2K edge cut, which also drops those flank tails.
#[test]
fn far_flank_tail_bounds_a_homozygous_allele_from_above() -> TestResult {
    let edge = GenotypeConfig::default().short_model.edge_chance_min_llr;
    let (new, old) = (misses(150, edge)?, misses(0, f64::INFINITY)?);
    assert!(new.len() <= 4, "AR-like 35/35 misses: {new:?}");
    assert!(
        old.len() > new.len(),
        "unit bound {old:?} vs far tails {new:?}"
    );
    Ok(())
}

/// A TRGT catalog that lists the tract's two strands as segments (DM1 `(CAG)n(CTG)n` for a pure
/// `+`-strand CAG tract) weighs far-flank tails as the single-motif one does: unit-bound tails
/// read extra units into the far flank (DM1 19/35 called 19/39 and 19/40).
#[test]
fn two_strand_struc_weighs_far_flank_tails() -> TestResult {
    let edge = GenotypeConfig::default().short_model.edge_chance_min_llr;
    let two = misses_with(150, edge, "MOTIFS=CAG,CTG;STRUC=(CAG)n(CTG)n")?;
    assert_eq!(two, misses(150, edge)?, "two-strand struc vs (CAG)n");
    Ok(())
}

/// A second TRGT segment of another family (FXS `(CGG)n(AGG)n`) or unit length (FRDA
/// `(GAA)n(GAAGGA)n`) that the sample's tract does not use: a tail through the first tract alone
/// is one repeat up to the far flank, so it is weighed there as under the single-motif STRUC
/// (unit-bound tails called FXS 24/44 as 24/45, FRDA 19/33 as 19/37).
#[test]
fn unused_second_segment_weighs_one_tract_tails() -> TestResult {
    let edge = GenotypeConfig::default().short_model.edge_chance_min_llr;
    let one = misses(150, edge)?;
    for struc in [
        "MOTIFS=CAG,CAA;STRUC=(CAG)n(CAA)n",
        "MOTIFS=CAG,CAGCTG;STRUC=(CAG)n(CAGCTG)n",
    ] {
        assert_eq!(misses_with(150, edge, struc)?, one, "{struc} vs (CAG)n");
    }
    Ok(())
}
