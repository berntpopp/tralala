//! Pack loci whose variable counted repeat sits next to a fixed-length one (`CCD_RUNX2`
//! polyQ(23) | GAG | polyA(n)).
//!
//! At 114-129 bp the whole locus barely fits a 150 bp read, so 0-2 reads per allele enclose it
//! and the short allele was outvoted (14/19 called 19/19). A read starting inside the fixed
//! polyQ and ending in the 3' flank still shows the whole polyA: its count is exact, not a bound.

use std::fs;
use std::path::PathBuf;

use tralala_core::catalog::load_pack_json;
use tralala_core::genotype::{GenotypeConfig, LocusRefContext, RawReadRecord, genotype_locus};
use tralala_core::rng::RngStream;

type TestResult = Result<(), Box<dyn std::error::Error>>;

const FLANK: usize = 2_000;
const READ_LEN: usize = 150;
/// hg38 polyQ (23 units) and spacer, in pack (`+`) orientation.
const POLYQ_GAG: &[u8] =
    b"CAACAGCAGCAGCAACAGCAGCAGCAGCAACAGCAGCAGCAGCAGCAGCAACAGCAGCAGCAGCAGCAGGAG";

fn random_seq(len: usize, rng: &mut RngStream) -> Vec<u8> {
    (0..len)
        .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
        .collect()
}

fn body(poly_a: usize) -> Vec<u8> {
    [POLYQ_GAG, &b"GCG".repeat(poly_a)].concat()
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

/// Error-free pairs (1-40 bp steps, insert 380-459 bp, ~15x per haplotype); reads starting
/// inside the repeat are placed at the repeat start, as an aligner would.
fn tile(
    flanks: (&[u8], &[u8]),
    (hap_body, ref_body_bp): (&[u8], usize),
    tag: &str,
    rng: &mut RngStream,
) -> Vec<RawReadRecord> {
    let hap = [flanks.0, hap_body, flanks.1].concat();
    let rep = (FLANK, FLANK + hap_body.len());
    let to_ref = |h: usize| {
        let r = if h < rep.0 {
            h
        } else if h >= rep.1 {
            h - rep.1 + FLANK + ref_body_bp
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
        let mut a = read(&hap[h..h + READ_LEN], p1, 0x63, (p2, tlen));
        let mut b = read(&hap[r2s..r2s + READ_LEN], p2, 0x93, (p1, -tlen));
        a.qname = format!("{tag}_{h}").into_bytes();
        b.qname.clone_from(&a.qname);
        out.extend([a, b]);
        h += 1 + usize::try_from(rng.below(40)).unwrap_or(0);
    }
    out
}

#[test]
fn reads_from_a_fixed_length_segment_fix_the_variable_count() -> TestResult {
    let pack = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../packs/CCD_RUNX2/pack.json");
    let mut locus = load_pack_json(&fs::read_to_string(pack)?, "hg38")?;
    let ref_body = body(17);
    locus.start0 = FLANK as u64;
    locus.end = (FLANK + ref_body.len()) as u64;
    let mut misses = Vec::new();
    for seed in [1_u64, 2, 3, 4, 5, 6] {
        let mut rng = RngStream::new(seed, "FIXSEG_FLANK");
        let (left, right) = (random_seq(FLANK, &mut rng), random_seq(FLANK, &mut rng));
        let window = [left.as_slice(), &ref_body, &right].concat();
        let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
        let mut rr = RngStream::new(seed, "FIXSEG_READS");
        let flanks = (left.as_slice(), right.as_slice());
        let mut reads = tile(flanks, (&body(14), ref_body.len()), "h1", &mut rr);
        reads.extend(tile(flanks, (&body(19), ref_body.len()), "h2", &mut rr));
        let c = genotype_locus(&locus, &ref_ctx, &reads, &GenotypeConfig::default(), None);
        let mut n: Vec<u32> = c.alleles.iter().map(|a| a.repcn).collect();
        n.sort_unstable();
        if n != [14, 19] {
            misses.push(format!("seed {seed}: {n:?}"));
        }
    }
    assert!(misses.is_empty(), "polyA 14/19 misses: {misses:?}");
    Ok(())
}
