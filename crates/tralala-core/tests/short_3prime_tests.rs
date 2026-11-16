//! Short-read 3'-error perturbation set (design §4.5, PR 4).
//!
//! Simulated diploid CAG loci, read with a per-read Illumina 3' degradation model, scored
//! against truth. The clean control runs the same cases without degradation.

use tralala_core::catalog::{LocusSpec, parse_trgt_catalog};
use tralala_core::genotype::{GenotypeConfig, LocusRefContext, RawReadRecord, genotype_locus};
use tralala_core::rng::RngStream;

type TestResult = Result<(), Box<dyn std::error::Error>>;

const FLANK: usize = 2_000;
const READ_LEN: usize = 150;
const REF_UNITS: usize = 20;

/// Truth genotypes: 13 normal/intermediate pairs and 4 with one allele beyond read length,
/// each with two seeds (34 cases, 8 beyond read length).
const NORMAL: [(usize, usize); 13] = [
    (15, 15),
    (17, 17),
    (17, 19),
    (18, 22),
    (19, 19),
    (15, 24),
    (21, 26),
    (16, 23),
    (17, 27),
    (20, 30),
    (22, 33),
    (28, 35),
    (27, 27),
];
const LONG: [(usize, usize); 4] = [(18, 60), (20, 75), (17, 90), (22, 120)];

fn random_seq(len: usize, rng: &mut RngStream) -> Vec<u8> {
    (0..len)
        .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
        .collect()
}

struct Window {
    locus: LocusSpec,
    ref_ctx: LocusRefContext,
    left: Vec<u8>,
    right: Vec<u8>,
}

fn build_window(seed: u64) -> Result<Window, Box<dyn std::error::Error>> {
    let mut specs = parse_trgt_catalog("chr4\t2000\t2060\tID=CAG3P;MOTIFS=CAG;STRUC=(CAG)n\n")?;
    let mut locus = specs.remove(0);
    let mut rng = RngStream::new(seed, "3P_FLANK");
    let (left, right) = (random_seq(FLANK, &mut rng), random_seq(FLANK, &mut rng));
    locus.start0 = FLANK as u64;
    locus.end = (FLANK + 3 * REF_UNITS) as u64;
    let window = [left.as_slice(), &b"CAG".repeat(REF_UNITS), &right].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    Ok(Window {
        locus,
        ref_ctx,
        left,
        right,
    })
}

/// Bad-tail model: (fraction of reads with a 15–50 bp Q2–Q11 tail, substitution rate in it).
type TailModel = (f64, f64);
const MILD: TailModel = (0.25, 0.15);
const HARSH: TailModel = (0.7, 0.3);

/// Illumina-like 3' degradation: error rising toward the sequenced 3' end, plus a fraction of
/// reads with a low-quality tail. Reverse-strand reads store the sequenced 3' end at index 0.
fn degrade_3prime(rec: &mut RawReadRecord, rng: &mut RngStream, model: TailModel) {
    let n = rec.seq.len();
    let tail = if rng.unit_f64() < model.0 {
        15 + usize::try_from(rng.below(36)).unwrap_or(0)
    } else {
        0
    };
    for i in 0..n {
        let from3 = if rec.flag & 0x10 != 0 { i } else { n - 1 - i };
        let (p_err, qual) = if from3 < tail {
            (model.1, 2 + u8::try_from(rng.below(10)).unwrap_or(0))
        } else {
            #[expect(clippy::cast_precision_loss, reason = "read offsets are < 2^53")]
            let p = 0.001 + 0.02 * (-(from3 as f64) / 15.0).exp();
            #[expect(
                clippy::cast_possible_truncation,
                clippy::cast_sign_loss,
                reason = "phred of p in (0.001, 0.021] lies in 16..=30"
            )]
            let q = (-10.0 * p.log10()).round() as u8;
            (p, q)
        };
        if rng.unit_f64() < p_err {
            let alt = usize::try_from(1 + rng.below(3)).unwrap_or(1);
            let cur = b"ACGT".iter().position(|&b| b == rec.seq[i]).unwrap_or(0);
            rec.seq[i] = b"ACGT"[(cur + alt) % 4];
        }
        rec.qual[i] = qual;
    }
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

/// Map a haplotype coordinate to the reference; reads starting inside the repeat get the
/// repeat start (as an aligner would place them), and pure-repeat reads become unmapped.
fn hap_to_ref(h: usize, rep: (usize, usize)) -> i64 {
    let r = if h < rep.0 {
        h
    } else if h >= rep.1 {
        h - rep.1 + FLANK + 3 * REF_UNITS
    } else {
        rep.0
    };
    i64::try_from(r).unwrap_or(0)
}

fn unmap(rec: &mut RawReadRecord, self_pure: bool, mate_pure: bool, mate_pos: i64) {
    if self_pure {
        rec.ref_id = if mate_pure { -1 } else { 0 };
        rec.pos0 = if mate_pure { -1 } else { mate_pos };
        rec.end0 = rec.pos0 + 1;
        rec.mapq = 0;
        rec.flag = (rec.flag | 0x4) & !0x2;
        rec.cigar_ops.clear();
    }
    if mate_pure {
        rec.flag = (rec.flag | 0x8) & !0x2;
        rec.next_ref_id = if self_pure { -1 } else { 0 };
        rec.next_pos0 = if self_pure { -1 } else { rec.pos0 };
    }
}

/// Tile read pairs (random 1–40 bp steps, insert 380–459 bp) over one haplotype.
fn tile(win: &Window, allele_units: usize, tag: &str, rng: &mut RngStream) -> Vec<RawReadRecord> {
    let hap = [
        win.left.as_slice(),
        &b"CAG".repeat(allele_units),
        &win.right,
    ]
    .concat();
    let rep = (FLANK, FLANK + 3 * allele_units);
    let mut out = Vec::new();
    let mut h = 200_usize;
    while h + 460 < hap.len() - 200 {
        let ins = 380 + usize::try_from(rng.below(80)).unwrap_or(0);
        let r2s = h + ins - READ_LEN;
        let (p1, p2) = (hap_to_ref(h, rep), hap_to_ref(r2s, rep));
        let pure = |s: usize| s >= rep.0 && s + READ_LEN <= rep.1;
        let (pure1, pure2) = (pure(h), pure(r2s));
        let tlen = if pure1 || pure2 {
            0
        } else {
            i32::try_from(p2 + 150 - p1).unwrap_or(400)
        };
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
        unmap(&mut a, pure1, pure2, p2);
        unmap(&mut b, pure2, pure1, p1);
        a.qname = format!("{tag}_{h}").into_bytes();
        b.qname.clone_from(&a.qname);
        out.extend([a, b]);
        h += 1 + usize::try_from(rng.below(40)).unwrap_or(0);
    }
    out
}

struct Case {
    truth: (usize, usize),
    seed: u64,
}

fn cases() -> Vec<Case> {
    let pairs = NORMAL.iter().chain(LONG.iter());
    pairs
        .flat_map(|&truth| [11_u64, 29].map(|s| (truth, s)))
        .enumerate()
        .map(|(i, (truth, s))| Case {
            truth,
            seed: s * 1_000 + u64::try_from(i).unwrap_or(0),
        })
        .collect()
}

/// Returns (called short allele, called long allele, `low_support`) for one case.
fn call_case(
    case: &Case,
    perturb: Option<TailModel>,
) -> Result<(u32, u32, bool), Box<dyn std::error::Error>> {
    call_case_q_shift(case, perturb, 0)
}

/// [`call_case`] with every base quality lowered by `q_drop` (floor Q2) after degradation.
fn call_case_q_shift(
    case: &Case,
    perturb: Option<TailModel>,
    q_drop: u8,
) -> Result<(u32, u32, bool), Box<dyn std::error::Error>> {
    let win = build_window(case.seed)?;
    let mut rng = RngStream::new(case.seed, "3P_READS");
    let mut reads = tile(&win, case.truth.0, "h1", &mut rng);
    reads.extend(tile(&win, case.truth.1, "h2", &mut rng));
    if let Some(model) = perturb {
        let mut err_rng = RngStream::new(case.seed, "3P_ERRORS");
        for r in &mut reads {
            degrade_3prime(r, &mut err_rng, model);
        }
    }
    for q in reads.iter_mut().flat_map(|r| r.qual.iter_mut()) {
        *q = q.saturating_sub(q_drop).max(2);
    }
    let call = genotype_locus(
        &win.locus,
        &win.ref_ctx,
        &reads,
        &GenotypeConfig::default(),
        None,
    );
    let mut got: Vec<u32> = call.alleles.iter().map(|a| a.repcn).collect();
    got.sort_unstable();
    Ok((
        got.first().copied().unwrap_or(0),
        got.last().copied().unwrap_or(0),
        call.low_support,
    ))
}

#[derive(Default)]
struct Score {
    exact: usize,
    long_ok: usize,
    misses: Vec<String>,
    flagged_misses: usize,
    flagged_hits: usize,
}

/// Scores the panel: exact normal/intermediate, beyond-read-length within 10%, `LowSupport`.
fn score(perturb: Option<TailModel>) -> Result<Score, Box<dyn std::error::Error>> {
    let mut sc = Score::default();
    for case in cases() {
        let (lo, hi, low_support) = call_case(&case, perturb)?;
        let t = (u32::try_from(case.truth.0)?, u32::try_from(case.truth.1)?);
        let is_long = case.truth.1 * 3 > READ_LEN;
        let hit = if is_long {
            lo == t.0 && hi.abs_diff(t.1) * 10 <= t.1
        } else {
            (lo, hi) == t
        };
        if hit {
            sc.flagged_hits += usize::from(low_support);
            *(if is_long {
                &mut sc.long_ok
            } else {
                &mut sc.exact
            }) += 1;
        } else {
            sc.misses.push(format!("truth={t:?} got={:?}", (lo, hi)));
            sc.flagged_misses += usize::from(low_support);
        }
    }
    Ok(sc)
}

#[test]
fn three_prime_errors_keep_true_genotype() -> TestResult {
    // v0.1.0 (hard floor): 22/26 exact, 8/8 long; every miss a homozygote with a spurious
    // longer second allele at GQ 4-7.
    let sc = score(Some(MILD))?;
    let (exact, long_ok, misses) = (sc.exact, sc.long_ok, &sc.misses);
    assert!(
        exact >= 25 && long_ok >= 8,
        "exact {exact}/26, long {long_ok}/8: {misses:?}"
    );
    Ok(())
}

/// Near-random tails (70 % of reads, 75 % substitutions at Q2-Q11, like Illumina's Q2 junk
/// tails) at the original Q: the weak-anchor error ceiling must not make those bases count as
/// reliable. Summed allele distance to truth over the panel, in units: R35 6c696fb 36; a 0.2
/// ceiling gave 38.
#[test]
fn near_random_tails_keep_allele_distance() -> TestResult {
    let mut dist = 0;
    for case in cases() {
        let (lo, hi, _) = call_case(&case, Some((0.7, 0.75)))?;
        let t = (u32::try_from(case.truth.0)?, u32::try_from(case.truth.1)?);
        dist += lo.abs_diff(t.0) + hi.abs_diff(t.1);
    }
    assert!(dist <= 36, "near-random tails: allele distance {dist} > 36");
    Ok(())
}

#[test]
fn clean_reads_control() -> TestResult {
    let sc = score(None)?;
    let (exact, long_ok, misses) = (sc.exact, sc.long_ok, &sc.misses);
    assert!(
        exact >= 26 && long_ok >= 8,
        "exact {exact}/26, long {long_ok}/8: {misses:?}"
    );
    assert_eq!(sc.flagged_hits, 0, "clean calls flagged LowSupport");
    Ok(())
}

/// Harsh tails leave a few spurious second alleles at GQ <= 5 with no enclosing or IRR read
/// behind them; those must carry `FILTER=LowSupport` (design §4.5). Since WS-2K cuts the
/// chance-level junk ends that carried them, the panel has none.
#[test]
fn harsh_three_prime_misses_are_flagged_low_support() -> TestResult {
    let sc = score(Some(HARSH))?;
    assert!(
        sc.misses.is_empty() || sc.flagged_misses >= 1,
        "no flagged miss among {:?}",
        sc.misses
    );
    Ok(())
}

/// Pure-repeat pairs placed at the locus with no anchored IRR, long partial or missing
/// enclosing evidence must not open the paired-IRR channel (design §4.5 #1).
#[test]
fn stray_local_paired_irrs_do_not_expand_a_normal_genotype() -> TestResult {
    let case = Case {
        truth: (20, 20),
        seed: 7_001,
    };
    let win = build_window(case.seed)?;
    let mut rng = RngStream::new(case.seed, "3P_READS");
    let mut reads = tile(&win, 20, "h1", &mut rng);
    reads.extend(tile(&win, 20, "h2", &mut rng));
    let pure = b"CAG".repeat(50);
    let p0 = i64::try_from(FLANK)?;
    for i in 0..12 {
        let mut a = read(&pure, p0, 0x1 | 0x20 | 0x40, (p0, 0));
        let mut b = read(&pure, p0, 0x1 | 0x10 | 0x80, (p0, 0));
        a.mapq = 0;
        b.mapq = 0;
        a.qname = format!("stray_{i}").into_bytes();
        b.qname.clone_from(&a.qname);
        reads.extend([a, b]);
    }
    let call = genotype_locus(
        &win.locus,
        &win.ref_ctx,
        &reads,
        &GenotypeConfig::default(),
        None,
    );
    let got: Vec<u32> = call.alleles.iter().map(|a| a.repcn).collect();
    assert_eq!(got, vec![20, 20], "counts {:?}", call.read_counts);
    Ok(())
}

/// Issue #18.1: two equal alleles longer than a read must not split into short/long. Mates
/// whose only overlap lies inside the repeat merge at a periodic alias and fake an enclosing
/// read of a short allele (100/100 called 36/99).
#[test]
fn equal_long_alleles_are_not_split() -> TestResult {
    // (truth units, seed): 40/40 seed 50_110 merged a 16 bp CAG overlap into a fake 7-unit read.
    let seeds = (0..6_u64)
        .map(|s| (100, 50_100 + s * 7))
        .chain([(40, 50_110)]);
    for (u, seed) in seeds {
        let (lo, hi, _) = call_case(
            &Case {
                truth: (u, u),
                seed,
            },
            None,
        )?;
        let u32_u = u32::try_from(u)?;
        assert!(
            lo.abs_diff(hi) * 10 <= u32_u && hi.abs_diff(u32_u) * 10 <= u32_u,
            "seed {seed}: {u}/{u} called {lo}/{hi}"
        );
    }
    Ok(())
}

/// Reported base qualities are not calibrated at the few-Q level (ReSeq2 reports ~Q35 for a
/// 0.3-0.6 % error; real Illumina is ~3-4x overconfident). The same reads with every Q lowered
/// by 6, floor Q2 (Q37 -> Q31; tails Q2-Q11 collapse to Q2-Q5, as in the reseq2 q6 copy), must
/// give the same confident genotype. Calls flagged `LowSupport` in either run are exempt, and an
/// allele beyond read length, estimated from fragment counts, may move by one unit.
#[test]
fn uniform_quality_shift_keeps_the_call() -> TestResult {
    // Two fresh seed sets for the panel (the base set has no flip; R35 6c696fb had 3 here).
    let panel: Vec<Case> = (1..=2_u64)
        .flat_map(|k| {
            cases().into_iter().map(move |c| Case {
                truth: c.truth,
                seed: c.seed + 100_000 * k,
            })
        })
        .collect();
    let mut flips = Vec::new();
    for model in [None, Some(MILD), Some(HARSH)] {
        for case in &panel {
            let (a, b) = (
                call_case_q_shift(case, model, 0)?,
                call_case_q_shift(case, model, 6)?,
            );
            let long_slack = u32::from(case.truth.1 * 3 > READ_LEN);
            if (a.0 != b.0 || a.1.abs_diff(b.1) > long_slack) && !a.2 && !b.2 {
                flips.push(format!(
                    "{:?} seed {}: {a:?} -> {b:?}",
                    case.truth, case.seed
                ));
            }
        }
    }
    assert!(
        flips.is_empty(),
        "Q-6 changed {} calls: {flips:?}",
        flips.len()
    );
    Ok(())
}
