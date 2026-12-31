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
/// Tiles read pairs over one haplotype; `(ref_body_len, err_per_mille)` place the right flank
/// and substitute bases at that rate.
fn tile(
    flanks: (&[u8], &[u8]),
    body: &[u8],
    (ref_len, err): (usize, u64),
    tag: &str,
    rng: &mut RngStream,
) -> Vec<RawReadRecord> {
    let hap = [flanks.0, body, flanks.1].concat();
    let rep = (FLANK, FLANK + body.len());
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
        let ins = 380 + usize::try_from(rng.below(80)).unwrap_or(0);
        let r2s = h + ins - READ_LEN;
        let (p1, p2) = (to_ref(h), to_ref(r2s));
        let tlen = i32::try_from(p2 + 150 - p1).unwrap_or(400);
        let (mut s1, mut s2) = (
            hap[h..h + READ_LEN].to_vec(),
            hap[r2s..r2s + READ_LEN].to_vec(),
        );
        for x in s1.iter_mut().chain(s2.iter_mut()) {
            if rng.below(1000) < err {
                *x = if *x == b'A' { b'C' } else { b'A' };
            }
        }
        let mut a = read(&s1, p1, 0x1 | 0x2 | 0x20 | 0x40, (p2, tlen));
        let mut b = read(&s2, p2, 0x1 | 0x2 | 0x10 | 0x80, (p1, -tlen));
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
    let info = "ID=MIX;MOTIFS=TGAAA,TAAAA,TAA;STRUC=(TGAAA)n(TAAAA)n(TAA)n";
    call_bodies_at((info, &UNIT.repeat(REF_UNITS), 0, 1), bodies, seed)
}

/// [`call_bodies`] on a catalog entry `info` whose reference body is `ref_body`, each haplotype
/// tiled `reps` times.
fn call_bodies_at(
    (info, ref_body, err, reps): (&str, &[u8], u64, usize),
    bodies: (&[u8], &[u8]),
    seed: u64,
) -> Result<Vec<(u32, u32)>, Box<dyn std::error::Error>> {
    let mut haps = Vec::new();
    for r in 0..reps {
        for (h, body) in [("h1", bodies.0), ("h2", bodies.1)] {
            let tag = if r == 0 {
                h.to_owned()
            } else {
                format!("{h}r{r}")
            };
            haps.push((tag, body));
        }
    }
    call_tiles_at((info, ref_body, err), &haps, seed)
}

/// Called `(repcn, len_bp)` of one read pool: each `(tag, body)` tiled once, so a body's share
/// of the tiles is its share of the reads.
fn call_tiles_at(
    (info, ref_body, err): (&str, &[u8], u64),
    haps: &[(String, &[u8])],
    seed: u64,
) -> Result<Vec<(u32, u32)>, Box<dyn std::error::Error>> {
    let end = FLANK + ref_body.len();
    let bed = format!("chr8\t{FLANK}\t{end}\t{info}\n");
    let mut locus = parse_trgt_catalog(&bed)?.remove(0);
    let mut rng = RngStream::new(seed, "MIX_FLANK");
    let (left, right) = (random_seq(FLANK, &mut rng), random_seq(FLANK, &mut rng));
    locus.start0 = FLANK as u64;
    locus.end = end as u64;
    let window = [left.as_slice(), ref_body, &right].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    let mut rr = RngStream::new(seed, "MIX_READS");
    let mut reads = Vec::new();
    for (tag, body) in haps {
        let flanks = (left.as_slice(), right.as_slice());
        reads.extend(tile(flanks, body, (ref_body.len(), err), tag, &mut rr));
    }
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

/// Gate-4 FAME8 (error-free, pack mode): alleles 1 TA apart (93/95 bp, 20/21 units) collapsed
/// to a homozygote when enclosing reads were counted by bp on the 5 bp grid (d1780e0, reverted:
/// one count-to-bp map cannot hold both equal-count/different-bp and close-bp/different-count). Here 19 TAAAA
/// (95 bp, 19 units) vs 18 TAAAA + 2 TAA (96 bp, 20 units): the counts must stay distinct.
#[test]
fn mixed_unit_alleles_one_unit_apart_but_close_in_bp_stay_het() -> TestResult {
    let a = UNIT.repeat(19);
    let b = [UNIT.repeat(18), b"TAA".repeat(2)].concat();
    let mut misses = Vec::new();
    for seed in [3_u64, 17, 41, 77] {
        let mut cn: Vec<u32> = call_bodies((&a, &b), seed)?.iter().map(|x| x.0).collect();
        cn.sort_unstable();
        if cn.first() == cn.last() {
            misses.push(format!("seed {seed}: {cn:?}"));
        }
    }
    assert!(misses.is_empty(), "collapsed: {misses:?}");
    Ok(())
}

/// SUB150 FAME8 (caller arm, PASS GQ 94): units interleaved against the catalog's STRUC order
/// decompose short of the read, and a consensus forced to that count reported 86 bp for 92 bp
/// reads. Each called length must stay within 2 bp of a haplotype's, and each haplotype
/// must be called.
#[test]
fn mixed_unit_interleaved_allele_keeps_its_read_length() -> TestResult {
    let info = "ID=RAI1;MOTIFS=TTTTA,TA,TTA,TTTCA;STRUC=(TTTTA)n(TA)n(TTA)n(TTTCA)n";
    let ref_body: &[u8] = b"TTTTATTTTATTTTATATTTTATTTTATTATTTTATTTTATTTTATTTTATTTTATTATTTTATTTTATTTTATTTTATTTTATTTTATTTTATTTTA";
    let h1: &[u8] = b"TTTTATTTTATTTTATTTTATTTTATTTTATTTTATATTTTATTTTATATTTTATTTTATTTTATTTTATTATTTTATTTTATTTTATTTTA";
    let h2: &[u8] = b"TTTTATTTTATTTTATTTTATATTTTATTTTATTTTATTTTATTATTTTATTTTATTTTATTTTATTTTATTATTTTATTATTTTATTTTATTTTA";
    let want = [u32::try_from(h1.len())?, u32::try_from(h2.len())?];
    let mut misses = Vec::new();
    for seed in [3_u64, 17, 41, 77, 101, 202] {
        let got = call_bodies_at((info, ref_body, 8, 1), (h1, h2), seed)?;
        let drifted = got
            .iter()
            .any(|&(_, bp)| want.iter().all(|&w| bp.abs_diff(w) > 2));
        let lost = !want
            .iter()
            .all(|&w| got.iter().any(|&(_, bp)| bp.abs_diff(w) <= 2));
        if drifted || lost {
            misses.push(format!("seed {seed}: {got:?} vs {want:?}"));
        }
    }
    assert!(misses.is_empty(), "length drifted: {misses:?}");
    Ok(())
}

const RAI1: &str = "ID=RAI1;MOTIFS=TTTTA,TA,TTA,TTTCA;STRUC=(TTTTA)n(TA)n(TTA)n(TTTCA)n";
const RAI1_REF: &[u8] = b"TTTTATTTTATTTTATATTTTATTTTATTATTTTATTTTATTTTATTTTATTTTATTATTTTATTTTATTTTATTTTATTTTATTTTATTTTATTTTA";

type Calls = Vec<Vec<(u32, u32)>>;

/// Sorted called `(allele_bp, repcn)` per seed on the RAI1 catalog entry.
fn rai1_calls(h: (&[u8], &[u8]), err: u64) -> Result<Calls, Box<dyn std::error::Error>> {
    let mut out = Vec::new();
    for seed in [3_u64, 17, 41, 77] {
        let mut got: Vec<(u32, u32)> = call_bodies_at((RAI1, RAI1_REF, err, 2), h, seed)?
            .into_iter()
            .map(|(c, bp)| (bp, c))
            .collect();
        got.sort_unstable();
        out.push(got);
    }
    Ok(out)
}

/// SUB150 `FAME8_RAI1` s4 (caller arm, 89/89 PASS GQ 21): interleaved alleles of 89 and 99 bp
/// both decompose to 21 units, so a count-only state cannot tell them apart. Each length must be
/// called within 1 bp (the consensus of 8/1000-error reads can lose a base) at one shared count.
#[test]
fn mixed_unit_equal_count_alleles_ten_bp_apart_stay_het() -> TestResult {
    let a: &[u8] = b"TTTTATTTTATTATTTTATATTTTATTTTATTTTATTTTATTATTTTATTTTATTTTATTTTATTTTATTATTTTATTTTATTATTTTA";
    let b: &[u8] = b"TTTTATTTTATTTTATTTTATTTTATTTTATTTTATTTTATTATTTTATTTTATTTTATTTTATTATTTTATTATTTTATTTTATTTTATTTTATTTTA";
    let calls = rai1_calls((a, b), 8)?;
    let bad: Vec<_> = calls
        .iter()
        .filter(|g| g[0].0.abs_diff(89) > 1 || g[1].0.abs_diff(99) > 1 || g[0].1 != g[1].1)
        .collect();
    assert!(bad.is_empty(), "equal-count alleles: {bad:?}");
    Ok(())
}

/// RAI1 bodies of 98 bp (the reference) and 89 bp, each a homozygote. The 1-D grid called them
/// 20/93 + 21/98 and 20/85 + 21/89: a false het on a mixed-unit locus.
#[test]
fn mixed_unit_homozygotes_stay_homozygous() -> TestResult {
    let a: &[u8] = b"TTTTATTTTATTATTTTATATTTTATTTTATTTTATTTTATTATTTTATTTTATTTTATTTTATTTTATTATTTTATTTTATTATTTTA";
    let mut bad = Vec::new();
    for h in [RAI1_REF, a] {
        let want = u32::try_from(h.len())?;
        for g in rai1_calls((h, h), 8)? {
            if g[0].0.abs_diff(want) > 1 || g[1].0.abs_diff(want) > 1 || g[0].1 != g[1].1 {
                bad.push((want, g));
            }
        }
    }
    assert!(bad.is_empty(), "false het: {bad:?}");
    Ok(())
}

const RAI1_99: &[u8] = b"TTTTATTTTATTTTATTTTATTTTATTTTATTTTATTTTATTATTTTATTTTATTTTATTTTATTATTTTATTATTTTATTTTATTTTATTTTATTTTA";

/// Sorted called `(allele_bp, repcn)` per seed of the RAI1 99 bp homozygote whose reads come
/// `n_main` tiles from the true body and one tile from each `noise` body.
fn rai1_hom_with_noise(
    n_main: usize,
    noise: &[&[u8]],
) -> Result<Calls, Box<dyn std::error::Error>> {
    let mut haps: Vec<(String, &[u8])> = (0..n_main).map(|i| (format!("m{i}"), RAI1_99)).collect();
    haps.extend(noise.iter().enumerate().map(|(i, &b)| (format!("n{i}"), b)));
    let mut out = Vec::new();
    for seed in [3_u64, 17, 41, 77] {
        let mut got: Vec<(u32, u32)> = call_tiles_at((RAI1, RAI1_REF, 8), &haps, seed)?
            .into_iter()
            .map(|(c, bp)| (bp, c))
            .collect();
        got.sort_unstable();
        out.push(got);
    }
    Ok(out)
}

/// Every seed's call is the 99 bp homozygote at one count.
fn all_hom_99(calls: &Calls) -> bool {
    calls
        .iter()
        .all(|g| g.len() == 2 && g[0].0 == 99 && g[1].0 == 99 && g[0].1 == g[1].1)
}

/// T6: 5 % of reads carry a 1 bp homopolymer indel (`TTTTA` → `TTTA` / `TTTTTA`). Clusters
/// merge reads within 1 bp, so the jitter must not buy a 98/99 (or 99/100) split.
#[test]
fn mixed_unit_hom_with_one_bp_indel_reads_stays_hom() -> TestResult {
    let del = [&RAI1_99[..21], &RAI1_99[22..]].concat();
    let ins = [&RAI1_99[..21], b"T", &RAI1_99[21..]].concat();
    for noise in [del, ins] {
        let calls = rai1_hom_with_noise(19, &[&noise])?;
        assert!(all_hom_99(&calls), "1 bp indel split: {calls:?}");
    }
    Ok(())
}

/// T4: PCR-level stutter, 10 % of reads one unit off (a `TTTTA` lost, a `TA` gained): no
/// false het.
#[test]
fn mixed_unit_hom_with_pcr_stutter_reads_stays_hom() -> TestResult {
    let minus = [&RAI1_99[..20], &RAI1_99[25..]].concat();
    let plus = [&RAI1_99[..40], b"TA", &RAI1_99[40..]].concat();
    let calls = rai1_hom_with_noise(18, &[&minus, &plus])?;
    assert!(all_hom_99(&calls), "stutter het: {calls:?}");
    Ok(())
}

/// Fullexact `FAME8_RAI1` s3 haplotype (96 bp, `TTA` interleaved): the fitted geometry is not one
/// unit's length with offset 0, so a partial tail decomposed to one segment stays a lower bound
/// (`single_unit_geometry`). Weighed at the far flank, such tails called this homozygote 96/101
/// (seed 11) and the gate's 96/102 het as 87/102.
#[test]
fn mixed_unit_interleaved_tails_stay_bounds() -> TestResult {
    let h: &[u8] = b"TTTTATTTTATTTTATTTTATTATTTTATTTTATTTTATTTTATTTTATTATTTTATTTTATTTTATTTTATTTTATTTTATTTTATTTTATTTTA";
    let haps: Vec<(String, &[u8])> = vec![("a".into(), h), ("b".into(), h)];
    let mut bad = Vec::new();
    for seed in 1_u64..=40 {
        let g = call_tiles_at((RAI1, RAI1_REF, 8), &haps, seed)?;
        if g.iter().any(|&(_, bp)| bp != 96) {
            bad.push((seed, g));
        }
    }
    assert!(bad.is_empty(), "interleaved homozygote: {bad:?}");
    Ok(())
}

/// Sim multi3/ml5 `FAME8_RAI1` 88/90 bp (called 87/90, PASS GQ 77; ml3 89/98 called 87/98): a
/// `TTTTA TA` run decomposes as unit `TTTATA` plus one inserted `T`, and the consensus built
/// from unit spans dropped the inserted base. Error-free reads must give their exact length.
#[test]
fn mixed_unit_consensus_keeps_bases_between_unit_spans() -> TestResult {
    let h1: &[u8] =
        b"TTTTATTATTTTATTTTATTTTATATTTTATTTTATTTTATTTTATTTTATTATTTTATTTTATTTTATTTTATTTTATTTTATTTTA";
    let h2: &[u8] = b"TTTTATTTTATTTTATTTTATTTTATATTTTATTTTATTATTTTATTTTATTTTATTTTATTTTATTTTATTTTATTTTATTTTATTTTA";
    let bad: Vec<_> = rai1_calls((h1, h2), 0)?
        .into_iter()
        .filter(|g| g.iter().map(|a| a.0).collect::<Vec<_>>() != [88, 90])
        .collect();
    assert!(bad.is_empty(), "consensus lengths: {bad:?}");
    Ok(())
}

/// Alleles past the read length, which no read encloses, are sized at 5 bp per `TAAAA` unit,
/// not at the motif alphabet's mean of 4.
#[test]
fn unenclosed_mixed_unit_alleles_are_sized_by_the_primary_motif() -> TestResult {
    for seed in 1..=3 {
        let got = call((50, 50), seed)?;
        assert!(
            got.iter().all(|c| c.abs_diff(50) <= 5),
            "seed {seed}: {got:?}"
        );
    }
    Ok(())
}
