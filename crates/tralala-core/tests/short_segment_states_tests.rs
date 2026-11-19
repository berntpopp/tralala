//! Segment-vector states on a DM2-like catalogue locus `(CAGG)n(CAGA)n(CA)n` with one-unit
//! stutter reads: a stutter read must pay the stutter once (per segment), not again on its total.

use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::genotype::{
    GenotypeConfig, LocusCall, LocusRefContext, PcrMode, RawReadRecord, genotype_locus,
};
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
    // An expanded haplotype is tiled end to end; normal ones keep their original read set.
    let reach = Some(body(truth).len())
        .filter(|&n| n > READ_LEN)
        .unwrap_or(0);
    while pos + 660 < 2 * FLANK + reach {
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
        // Expanded haplotypes yield no partials: only flank, anchored-IRR and IRR pairs remain.
        let edges = [FLANK, FLANK + seq.len()];
        let straddles = |s: usize| edges.iter().any(|&e| s < e && e < s + READ_LEN);
        if reach > 0 && (straddles(pos) || straddles(r2s)) {
            pos += 1 + usize::try_from(rng.below(step)).unwrap_or(0);
            continue;
        }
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

fn locus_call(
    haps: [([usize; 3], &[[usize; 3]]); 2],
    (pct, steps): (u64, [u64; 2]),
    (seed, cfg): (u64, &GenotypeConfig),
) -> Option<LocusCall> {
    let ref_end = FLANK + body(REF_BODY).len();
    let bed = format!(
        "chr3\t{FLANK}\t{ref_end}\tID=DM2L;MOTIFS=CAGG,CAGA,CA;STRUC=(CAGG)n(CAGA)n(CA)n\n"
    );
    let locus = parse_trgt_catalog(&bed).ok()?.remove(0);
    let mut rng = RngStream::new(seed, "DM2L_FLANK");
    let (left, right) = (random_seq(FLANK, &mut rng), random_seq(FLANK, &mut rng));
    let window = [left.as_slice(), &body(REF_BODY), &right].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window).ok()?;
    let mut rr = RngStream::new(seed, "DM2L_READS");
    let mut reads = Vec::new();
    for (i, ((truth, stutter), step)) in haps.into_iter().zip(steps).enumerate() {
        let tag = format!("h{i}");
        reads.extend(tile(
            (&left, &right),
            (truth, stutter, pct),
            (&tag, step),
            &mut rr,
        ));
    }
    Some(genotype_locus(&locus, &ref_ctx, &reads, cfg, None))
}

/// Called `(MC, AL)` per allele, sorted.
fn call(
    haps: [([usize; 3], &[[usize; 3]]); 2],
    reads: (u64, [u64; 2]),
    run: (u64, &GenotypeConfig),
) -> Vec<(Vec<u32>, u32)> {
    let Some(c) = locus_call(haps, reads, run) else {
        return Vec::new();
    };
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
        let got = call(
            [(h1, &s1), (h2, &s2)],
            (15, [30, 30]),
            (seed, &GenotypeConfig::default()),
        );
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
    // Contraction-only stutter at ~15% is a PCR library's: PCR-free slips are rarer and 35%
    // expansions (WS-3E), so a PCR-free model reads this many contractions as a second allele.
    let cfg = GenotypeConfig {
        pcr: PcrMode::Pcr,
        ..GenotypeConfig::default()
    };
    let mut misses = Vec::new();
    for seed in [3_u64, 17, 41, 77] {
        // ~35 enclosing reads per locus, ~15% one-unit stutter.
        let got = call([(h, &s), (h, &s)], (16, [16, 16]), (seed, &cfg));
        if got != want {
            misses.push(format!("seed {seed}: {got:?}"));
        }
    }
    assert!(misses.is_empty(), "want {want:?}, misses: {misses:?}");
}

/// A DM2-like expansion (393 CAGG, 1592 bp) seen only through anchored-IRR and IRR pairs: no
/// read completes or opens the expanded segment, so every segment state is a normal sum.
const EXPANDED: [usize; 3] = [393, 3, 10];

#[test]
fn expansion_without_partials_is_not_called_normal() {
    let (h1, none) = ([7, 3, 10], &[] as &[[usize; 3]]);
    let mut misses = Vec::new();
    for seed in [3_u64, 17, 41, 77] {
        let got = call(
            [(h1, none), (EXPANDED, none)],
            (0, [30, 30]),
            (seed, &GenotypeConfig::default()),
        );
        if got.iter().all(|a| a.1 < 400) {
            misses.push(format!("seed {seed}: {got:?}"));
        }
    }
    assert!(misses.is_empty(), "expansion lost: {misses:?}");
}

#[test]
fn sparse_expansion_mass_survives_a_normal_coarse_map() {
    // Few expanded pairs: the coarse MAP is normal/normal, but the 1-D posterior keeps the
    // expansion inside the top allele's CI and the GQ low; segment states must not drop it.
    let (h1, none) = ([7, 3, 10], &[] as &[[usize; 3]]);
    let cfg = GenotypeConfig::default();
    let c = locus_call([(h1, none), (EXPANDED, none)], (0, [30, 600]), (91, &cfg));
    let top = c
        .as_ref()
        .and_then(|c| c.alleles.iter().map(|a| a.ci_hi).max());
    let gq = c.as_ref().map(|c| c.gq);
    assert!(top.is_some_and(|hi| hi >= 100), "CI hi {top:?}, GQ {gq:?}");
    assert!(gq.is_some_and(|g| g < 10), "GQ {gq:?}");
}

/// `DM2` multi2 ml6 (truth 130/134 bp, called 132/132 GQ 59): two alleles of one total (43
/// units) whose segment vectors differ in length. The MAP held both states; each allele must
/// keep its own state's reads and length, not one consensus of both.
#[test]
fn equal_total_alleles_keep_their_own_segment_lengths() {
    let (h1, h2, none) = ([15, 7, 21], [16, 8, 19], &[] as &[[usize; 3]]);
    let want = vec![(mc(h1), al(h1)), (mc(h2), al(h2))];
    let mut misses = Vec::new();
    for seed in [3_u64, 17, 41, 77] {
        let got = call(
            [(h1, none), (h2, none)],
            (0, [30, 30]),
            (seed, &GenotypeConfig::default()),
        );
        if got != want {
            misses.push(format!("seed {seed}: {got:?}"));
        }
    }
    assert!(misses.is_empty(), "want {want:?}, misses: {misses:?}");
}

/// Two segment states of one length (130 bp) but counts one apart (43 / 44 units): a keyed
/// state's consensus takes only reads of its own count, or both alleles share one sequence.
#[test]
fn equal_length_alleles_one_unit_apart_keep_their_own_reads() {
    let (h1, h2, none) = ([15, 7, 21], [14, 7, 23], &[] as &[[usize; 3]]);
    let want = vec![(mc(h2), al(h2)), (mc(h1), al(h1))];
    let mut misses = Vec::new();
    for seed in [3_u64, 17, 41, 77] {
        let got = call(
            [(h1, none), (h2, none)],
            (0, [30, 30]),
            (seed, &GenotypeConfig::default()),
        );
        if got != want {
            misses.push(format!("seed {seed}: {got:?}"));
        }
    }
    assert!(misses.is_empty(), "want {want:?}, misses: {misses:?}");
}
