//! Segment-vector states on a DM2-like catalogue locus `(CAGG)n(CAGA)n(CA)n` with one-unit
//! stutter reads: a stutter read must pay the stutter once (per segment), not again on its total.

use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::genotype::{GenotypeConfig, LocusRefContext, RawReadRecord, genotype_locus};
use tralala_core::rng::RngStream;

const FLANK: usize = 2_000;
const READ_LEN: usize = 150;
const REF_BODY: [usize; 3] = [7, 3, 10];
const UNITS: [&[u8]; 3] = [b"CAGG", b"CAGA", b"CA"];

fn body(v: [usize; 3]) -> Vec<u8> {
    UNITS.iter().zip(v).flat_map(|(u, n)| u.repeat(n)).collect()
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

/// Error-free pairs (1–`step` bp steps, insert 380–459 bp); each pair is drawn from `stutter`
/// with probability `pct`/100 (cycling through it), else from `truth`.
fn tile(
    flanks: (&[u8], &[u8]),
    (truth, stutter, pct): ([usize; 3], &[[usize; 3]], u64),
    (tag, step): (&str, u64),
    rng: &mut RngStream,
) -> Vec<RawReadRecord> {
    let ref_end = FLANK + body(REF_BODY).len();
    let (mut out, mut pos, mut drawn) = (Vec::new(), 200_usize, 0_usize);
    while pos + 660 < 2 * FLANK {
        let v = match stutter.get(drawn % stutter.len().max(1)) {
            Some(&st) if rng.below(100) < pct => {
                drawn += 1;
                st
            }
            _ => truth,
        };
        let seq = body(v);
        let hap = [flanks.0, &seq, flanks.1].concat();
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
        let ins = 380 + usize::try_from(rng.below(80)).unwrap_or(0);
        let r2s = pos + ins - READ_LEN;
        let (p1, p2) = (to_ref(pos), to_ref(r2s));
        let tlen = i32::try_from(p2 + 150 - p1).unwrap_or(400);
        let mut r1 = read(&hap[pos..pos + READ_LEN], p1, 0x63, (p2, tlen));
        let mut r2 = read(&hap[r2s..r2s + READ_LEN], p2, 0x93, (p1, -tlen));
        r1.qname = format!("{tag}_{pos}").into_bytes();
        r2.qname.clone_from(&r1.qname);
        out.extend([r1, r2]);
        pos += 1 + usize::try_from(rng.below(step)).unwrap_or(0);
    }
    out
}

/// Called `(MC, AL)` per allele, sorted.
fn call(
    haps: [([usize; 3], &[[usize; 3]]); 2],
    (pct, step): (u64, u64),
    seed: u64,
) -> Vec<(Vec<u32>, u32)> {
    let ref_end = FLANK + body(REF_BODY).len();
    let bed = format!(
        "chr3\t{FLANK}\t{ref_end}\tID=DM2L;MOTIFS=CAGG,CAGA,CA;STRUC=(CAGG)n(CAGA)n(CA)n\n"
    );
    let Ok(mut loci) = parse_trgt_catalog(&bed) else {
        return Vec::new();
    };
    let locus = loci.remove(0);
    let mut rng = RngStream::new(seed, "DM2L_FLANK");
    let (left, right) = (random_seq(FLANK, &mut rng), random_seq(FLANK, &mut rng));
    let window = [left.as_slice(), &body(REF_BODY), &right].concat();
    let Ok(ref_ctx) = LocusRefContext::from_window(&locus, 0, &window) else {
        return Vec::new();
    };
    let mut rr = RngStream::new(seed, "DM2L_READS");
    let mut reads = Vec::new();
    for (i, (truth, stutter)) in haps.into_iter().enumerate() {
        let tag = format!("h{i}");
        reads.extend(tile(
            (&left, &right),
            (truth, stutter, pct),
            (&tag, step),
            &mut rr,
        ));
    }
    let c = genotype_locus(&locus, &ref_ctx, &reads, &GenotypeConfig::default(), None);
    let mut got: Vec<(Vec<u32>, u32)> = c
        .alleles
        .iter()
        .map(|a| (a.motif_counts.clone(), a.allele_bp))
        .collect();
    got.sort();
    got
}

fn al(v: [usize; 3]) -> u32 {
    u32::try_from(body(v).len()).unwrap_or(0)
}

fn mc(v: [usize; 3]) -> Vec<u32> {
    v.iter().map(|&n| u32::try_from(n).unwrap_or(0)).collect()
}

#[test]
fn het_with_one_unit_stutter_reads_calls_exact_segment_vectors() {
    let (h1, h2) = ([7, 3, 10], [9, 4, 12]);
    // One-unit contractions, the dominant PCR stutter.
    let s1 = [[7, 3, 9], [6, 3, 10]];
    let s2 = [[9, 4, 11], [8, 4, 12]];
    let want = vec![(mc(h1), al(h1)), (mc(h2), al(h2))];
    let mut misses = Vec::new();
    for seed in [3_u64, 17, 41, 77] {
        let got = call([(h1, &s1), (h2, &s2)], (15, 30), seed);
        if got != want {
            misses.push(format!("seed {seed}: {got:?}"));
        }
    }
    assert!(misses.is_empty(), "want {want:?}, misses: {misses:?}");
}

#[test]
fn homozygote_with_stutter_reads_stays_homozygous() {
    let h = [8, 3, 11];
    let s = [[8, 3, 10], [7, 3, 11]];
    let want = vec![(mc(h), al(h)); 2];
    let mut misses = Vec::new();
    for seed in [3_u64, 17, 41, 77] {
        // ~35 enclosing reads per locus, ~15% one-unit stutter.
        let got = call([(h, &s), (h, &s)], (16, 16), seed);
        if got != want {
            misses.push(format!("seed {seed}: {got:?}"));
        }
    }
    assert!(misses.is_empty(), "want {want:?}, misses: {misses:?}");
}
