//! One enclosing read off a 30x het's long allele must not set that allele with enclosing-level
//! certainty (WS-7C, v4/tune: GLS 21/39 -> 21/38 PASS GQ 17, TCF4 25/39 -> 25/38 GQ 15, TBX1
//! 15/15 -> 7/15 GQ 19 from one 22 bp read). The allele's other reads (spanning pairs, partials)
//! do not resolve its length; the enclosing outlier mixture (`enclosing_robust`) bounds the read.
//! At the default share (`0.01`) a read 9 units off no longer makes an allele; one a unit short
//! loses `GQ` (here 17 -> 15) but can still sit at the floor, as GLS does on the tune data.

use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::genotype::{GenotypeConfig, LocusRefContext, RawReadRecord, genotype_locus};
use tralala_core::rng::RngStream;

type TestResult = Result<(), Box<dyn std::error::Error>>;

const FLANK: usize = 2_000;
const READ_LEN: usize = 150;
const REF_UNITS: usize = 21;
const UNIT: &[u8] = b"CAG";
/// The short-read `LowGQ` floor (`pass_gq.low_gq_below_short`).
const FLOOR: u32 = 15;

fn random_seq(len: usize, rng: &mut RngStream) -> Vec<u8> {
    (0..len)
        .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
        .collect()
}

fn read(seq: &[u8], pos0: i64, flag: u16, mate: (i64, i32)) -> RawReadRecord {
    let len = u32::try_from(seq.len()).unwrap_or(150);
    RawReadRecord {
        seq: seq.to_vec(),
        qual: vec![30; seq.len()],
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

/// Pairs every 1-40 bp (~15x per haplotype, insert 380-459 bp); `keep(start)` drops a pair
/// whose read starting at haplotype offset `start` is not wanted.
fn tile(
    hap: &[u8],
    rep_bp: usize,
    tag: &str,
    keep: &dyn Fn(usize) -> bool,
    rng: &mut RngStream,
) -> Vec<RawReadRecord> {
    let ref_rep_bp = REF_UNITS * UNIT.len();
    let to_ref = |h: usize| {
        let r = if h < FLANK {
            h
        } else if h >= FLANK + rep_bp {
            h - rep_bp + ref_rep_bp
        } else {
            FLANK
        };
        i64::try_from(r).unwrap_or(0)
    };
    let mut out = Vec::new();
    let mut h = 200_usize;
    while h + 460 < hap.len() - 200 {
        let ins = 380 + usize::try_from(rng.below(80)).unwrap_or(0);
        let r2s = h + ins - READ_LEN;
        if keep(h) && keep(r2s) {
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
        }
        h += 1 + usize::try_from(rng.below(40)).unwrap_or(0);
    }
    out
}

type Call = Result<(Vec<u32>, u32), Box<dyn std::error::Error>>;

/// 21/`long` reads (a long allele without its enclosing reads) plus one enclosing read showing
/// `shown` units; the call.
fn one_read_call(seed: u64, (long, shown): (usize, usize), cfg: &GenotypeConfig) -> Call {
    let allele = |n: usize| UNIT.repeat(n);
    let end = FLANK + REF_UNITS * UNIT.len();
    let bed = format!("chr8\t{FLANK}\t{end}\tID=EO;MOTIFS=CAG;STRUC=(CAG)n\n");
    let mut locus = parse_trgt_catalog(&bed)?.remove(0);
    let mut rng = RngStream::new(seed, "ENC_OUTLIER_FLANK");
    let (left, right) = (random_seq(FLANK, &mut rng), random_seq(FLANK, &mut rng));
    locus.start0 = FLANK as u64;
    locus.end = end as u64;
    let window = [left.as_slice(), &allele(REF_UNITS), &right].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    let mut rr = RngStream::new(seed, "ENC_OUTLIER_READS");
    let hap = |n: usize| [left.as_slice(), &allele(n), &right].concat();
    let mut reads = tile(&hap(21), 63, "h1", &|_| true, &mut rr);
    // A long allele: every read that would enclose it is dropped (a 21 copy keeps them).
    let (long_bp, hom) = (long * UNIT.len(), long == REF_UNITS);
    let encloses = |h: usize| h + 4 < FLANK && h + READ_LEN > FLANK + long_bp + 4;
    reads.extend(tile(
        &hap(long),
        long_bp,
        "h2",
        &|h| hom || !encloses(h),
        &mut rr,
    ));
    // ...but one, from a `shown`-unit read centred on the repeat, and its mate.
    let (short, rep) = (hap(shown), shown * UNIT.len());
    let h = FLANK - (READ_LEN - rep).div_ceil(2);
    let mate = h + 300;
    let p2 = i64::try_from(mate - rep + 63)?;
    let mut a = read(
        &short[h..h + READ_LEN],
        i64::try_from(h)?,
        0x1 | 0x2 | 0x20 | 0x40,
        (p2, 450),
    );
    let mut b = read(
        &short[mate..mate + READ_LEN],
        p2,
        0x1 | 0x2 | 0x10 | 0x80,
        (a.pos0, -450),
    );
    a.qname = b"short_one".to_vec();
    b.qname.clone_from(&a.qname);
    reads.extend([a, b]);
    let c = genotype_locus(&locus, &ref_ctx, &reads, cfg, None);
    let mut got: Vec<u32> = c.alleles.iter().map(|a| a.repcn).collect();
    got.sort_unstable();
    Ok((got, c.gq))
}

fn no_mixture() -> GenotypeConfig {
    let mut cfg = GenotypeConfig::default();
    cfg.short_model.enclosing_robust.outlier_share = 0.0;
    cfg
}

#[test]
fn one_read_a_unit_short_loses_gq() -> TestResult {
    let mut base_pass = 0;
    for seed in 1_u64..=5 {
        let (got, gq) = one_read_call(seed, (39, 38), &GenotypeConfig::default())?;
        let (got0, gq0) = one_read_call(seed, (39, 38), &no_mixture())?;
        if got0 == [21, 38] {
            base_pass += usize::from(gq0 >= FLOOR);
            assert!(
                got != [21, 38] || gq < gq0,
                "seed {seed}: GQ {gq} vs {gq0} unmixed"
            );
        }
    }
    assert!(
        base_pass > 0,
        "fixture never passes 21/38 without the mixture"
    );
    Ok(())
}

#[test]
fn one_read_far_off_cannot_make_an_allele_alone() -> TestResult {
    let (mut base_false, mut bad) = (0, Vec::new());
    for seed in 1_u64..=5 {
        let (got, gq) = one_read_call(seed, (21, 12), &GenotypeConfig::default())?;
        let (got0, _) = one_read_call(seed, (21, 12), &no_mixture())?;
        base_false += usize::from(got0 == [12, 21]);
        if got != [21, 21] {
            bad.push(format!("seed {seed}: {got:?} GQ {gq} (unmixed {got0:?})"));
        }
    }
    // Without the mixture the one 36 bp read makes a 12-unit allele of a 21/21 normal.
    assert!(
        base_false > 0,
        "fixture never calls 12/21 without the mixture"
    );
    assert!(bad.is_empty(), "{bad:?}");
    Ok(())
}
