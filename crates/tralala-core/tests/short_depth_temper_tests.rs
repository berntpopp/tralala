//! WS-6K: a supra-read allele is sized only by spanning pairs, flanking partials, anchored
//! `IRR`s and read-class shares. Scored as independent reads their information grew linearly with depth while the
//! model's systematic error does not shrink (R71: unenclosed PASS `GQ` 20-29 was 30 % wrong),
//! so `GQ` must saturate with depth (`depth_temper`).

use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::genotype::{GenotypeConfig, LocusRefContext, RawReadRecord, genotype_locus};
use tralala_core::num::f64_to_u32_clamped;
use tralala_core::rng::RngStream;

type TestResult = Result<(), Box<dyn std::error::Error>>;

const FLANK: usize = 2_000;
const READ_LEN: usize = 150;
const REF_UNITS: usize = 10;
const UNIT: &[u8] = b"GAA";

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

/// Gaussian insert `N(450, 50)` (Box-Muller), redrawn outside `[160, 1500)`.
fn insert(rng: &mut RngStream) -> usize {
    loop {
        let (u1, u2) = (rng.unit_f64().max(1e-12), rng.unit_f64());
        let z = (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos();
        let x = 50.0f64.mul_add(z, 450.0).round();
        if (160.0..1_500.0).contains(&x) {
            return f64_to_u32_clamped(x) as usize;
        }
    }
}

/// Error-free pairs over one haplotype at `depth` (per haplotype, mean step `2 * 150 / depth`);
/// reads starting in the repeat sit at its start, as an aligner would soft-clip them.
fn tile(
    flanks: (&[u8], &[u8]),
    (units, depth): (usize, usize),
    tag: &str,
    rng: &mut RngStream,
) -> Vec<RawReadRecord> {
    let rep_len = UNIT.len() * units;
    let hap = [flanks.0, &UNIT.repeat(units), flanks.1].concat();
    let to_ref = |x: usize| {
        let r = if x < FLANK {
            x
        } else if x >= FLANK + rep_len {
            x - rep_len + UNIT.len() * REF_UNITS
        } else {
            FLANK
        };
        i64::try_from(r).unwrap_or(0)
    };
    let max_step = (4 * READ_LEN).checked_div(depth).unwrap_or(1).max(1);
    let (mut out, mut pos) = (Vec::new(), 600_usize);
    while pos + 1_200 < hap.len() {
        let x = insert(rng);
        if pos + x <= hap.len() {
            let r2s = pos + x - READ_LEN;
            let (p1, p2) = (to_ref(pos), to_ref(r2s));
            let tlen = i32::try_from(p2 + 150 - p1).unwrap_or(400);
            let mut r1 = read(&hap[pos..pos + READ_LEN], p1, 0x63, (p2, tlen));
            let mut r2 = read(&hap[r2s..r2s + READ_LEN], p2, 0x93, (p1, -tlen));
            r1.qname = format!("{tag}_{pos}").into_bytes();
            r2.qname.clone_from(&r1.qname);
            out.extend([r1, r2]);
        }
        pos += 1 + usize::try_from(rng.below(u64::try_from(max_step).unwrap_or(1))).unwrap_or(0);
    }
    out
}

/// `(GQ, allele bp)` of a 10 / `long` GAA sample at `depth` per haplotype, `n0` the temper.
fn call(
    long: usize,
    depth: usize,
    (seed, n0): (u64, f64),
) -> Result<(u32, Vec<u32>), Box<dyn std::error::Error>> {
    let line = format!(
        "chr1\t{FLANK}\t{}\tID=T;MOTIFS=GAA;STRUC=(GAA)n\n",
        FLANK + UNIT.len() * REF_UNITS
    );
    let locus = parse_trgt_catalog(&line)?.remove(0);
    let mut rng = RngStream::new(seed, "WS6K_FLANK");
    let (left, right) = (random_seq(FLANK, &mut rng), random_seq(FLANK, &mut rng));
    let window = [left.as_slice(), &UNIT.repeat(REF_UNITS), &right].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    let mut rr = RngStream::new(seed, "WS6K_READS");
    let mut reads = tile((&left, &right), (REF_UNITS, depth), "h0", &mut rr);
    reads.extend(tile((&left, &right), (long, depth), "h1", &mut rr));
    let mut cfg = GenotypeConfig::default();
    cfg.short_model.depth_temper.n0 = n0;
    let c = genotype_locus(&locus, &ref_ctx, &reads, &cfg, None);
    Ok((c.gq, c.alleles.iter().map(|a| a.allele_bp).collect()))
}

/// `GQ` of a 10 / `long` GAA sample at `depth` per haplotype, temper at its default.
fn gq(long: usize, depth: usize, seed: u64) -> Result<u32, Box<dyn std::error::Error>> {
    Ok(call(long, depth, (seed, 80.0))?.0)
}

/// 56 units (168 bp, past the 150 bp reads): untempered, `GQ` rose 11 -> 46-50 -> 55-59 from
/// 30x to 300x to 600x. Tempered it saturates: at most 30 at 300x, flat (+3) on to 1200x.
#[test]
fn unenclosed_allele_gq_saturates_with_depth() -> TestResult {
    for seed in 1..=3 {
        let (lo, mid, hi) = (gq(56, 15, seed)?, gq(56, 150, seed)?, gq(56, 600, seed)?);
        assert!(
            mid <= 30 && hi <= mid + 3,
            "seed {seed}: GQ 30x {lo}, 300x {mid}, 1200x {hi}"
        );
    }
    Ok(())
}

/// At 30x the locus has fewer than `n0` reads: nothing is re-solved and `GQ` is unchanged.
#[test]
fn shallow_unenclosed_gq_is_untempered() -> TestResult {
    for seed in 1..=3 {
        assert_eq!(call(56, 15, (seed, 80.0))?, call(56, 15, (seed, 0.0))?);
    }
    Ok(())
}

/// The temper only saturates `GQ`: the called alleles stay those of the untempered solve.
#[test]
fn temper_keeps_the_call() -> TestResult {
    for (seed, depth) in [(1, 150), (2, 300), (3, 600)] {
        let (on, off) = (
            call(56, depth, (seed, 80.0))?,
            call(56, depth, (seed, 0.0))?,
        );
        assert_eq!(on.1, off.1, "seed {seed} depth {depth}");
        assert!(
            on.0 <= off.0,
            "seed {seed} depth {depth}: GQ {} > {}",
            on.0,
            off.0
        );
    }
    Ok(())
}
