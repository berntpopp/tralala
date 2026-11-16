//! Flank realigner `on` (#53 stage 2), end to end through `genotype_locus`: a period-3
//! near-repeat flank (`GGA` before `(GCA)n`, the T1 / WS-3C class) can shift a short anchor's
//! junction by a unit. Off already calls these error-free draws exactly (WS-3C); `on` must keep
//! every near-repeat and random-flank case exact (the read-level correction is `t12` in the lib).

use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::genotype::{GenotypeConfig, LocusRefContext, RawReadRecord, genotype_locus};
use tralala_core::rng::RngStream;

type TestResult = Result<(), Box<dyn std::error::Error>>;

const FLANK: usize = 2_000;
const READ_LEN: usize = 150;
const REF_UNITS: usize = 20;

const SEEDS: u64 = 12;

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

/// Error-free pairs (1-40 bp steps, insert 380-459 bp) over one haplotype; reads starting inside
/// the repeat are placed at the repeat start, as an aligner would.
fn tile(
    unit: &[u8],
    flanks: (&[u8], &[u8]),
    units: usize,
    tag: &str,
    rng: &mut RngStream,
) -> Vec<RawReadRecord> {
    let hap = [flanks.0, &unit.repeat(units), flanks.1].concat();
    let rep = (FLANK, FLANK + unit.len() * units);
    let to_ref = |h: usize| {
        let r = if h < rep.0 {
            h
        } else if h >= rep.1 {
            h - rep.1 + FLANK + unit.len() * REF_UNITS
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
        for r in [&mut a, &mut b] {
            for base in &mut r.seq {
                if rng.below(100) == 0 {
                    *base = if *base == b'A' { b'C' } else { b'A' };
                }
            }
        }
        a.qname = format!("{tag}_{h}").into_bytes();
        b.qname.clone_from(&a.qname);
        out.extend([a, b]);
        h += 1 + usize::try_from(rng.below(40)).unwrap_or(0);
    }
    out
}

fn call(
    (near, unit): (&[u8], &[u8]),
    units: (usize, usize),
    seed: u64,
    cfg: &GenotypeConfig,
) -> Result<Vec<u32>, Box<dyn std::error::Error>> {
    let end = FLANK + unit.len() * REF_UNITS;
    let m = String::from_utf8_lossy(unit);
    let bed = format!("chr4\t{FLANK}\t{end}\tID=T1;MOTIFS={m};STRUC=({m})n\n");
    let locus = parse_trgt_catalog(&bed)?.remove(0);
    let mut rng = RngStream::new(seed, "tralala-caller/1\0");
    let left = [random_seq(FLANK - near.len(), &mut rng), near.to_vec()].concat();
    let right = [b"T".to_vec(), random_seq(FLANK - 1, &mut rng)].concat();
    let window = [left.as_slice(), &unit.repeat(REF_UNITS), &right].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    let mut rr = RngStream::new(seed, "FLANK_REALIGN_READS");
    let fl = (left.as_slice(), right.as_slice());
    let mut reads = tile(unit, fl, units.0, "c1", &mut rr);
    reads.extend(tile(unit, fl, units.1, "c2", &mut rr));
    let c = genotype_locus(&locus, &ref_ctx, &reads, cfg, None);
    Ok(c.alleles.iter().map(|a| a.repcn).collect())
}

/// Seeds `1..=SEEDS` not called `units` exactly under `mode`.
fn misses(
    near: (&[u8], &[u8]),
    units: (usize, usize),
    mode: &str,
) -> Result<Vec<String>, Box<dyn std::error::Error>> {
    let cfg = GenotypeConfig {
        short_model: serde_json::from_str(&format!(r#"{{"flank_realign":{{"mode":"{mode}"}}}}"#))?,
        ..GenotypeConfig::default()
    };
    let want = vec![u32::try_from(units.0)?, u32::try_from(units.1)?];
    let mut out = Vec::new();
    for seed in 1..=SEEDS {
        let got = call(near, units, seed, &cfg)?;
        if got != want {
            out.push(format!("seed {seed}: {got:?}"));
        }
    }
    Ok(out)
}

#[test]
fn on_keeps_near_repeat_and_control_calls_exact() -> TestResult {
    let gga = b"GGA".repeat(4);
    let gag = b"GAGGAGGAGGAGGAGAAGGAGGAGGAGGAGGAGGAG".to_vec();
    let poly_a = b"A".repeat(20);
    let cases: [(&[u8], &[u8]); 6] = [
        (&gga, b"GCA"),
        (&gag, b"CAG"),
        (&poly_a, b"GAA"),
        (b"T", b"GCA"),
        (b"T", b"CAG"),
        (b"T", b"GAA"),
    ];
    for near in cases {
        for units in [(12, 20), (18, 22)] {
            let on = misses(near, units, "on")?;
            assert!(
                on.is_empty(),
                "{} {units:?}: {on:?}",
                String::from_utf8_lossy(near.1)
            );
        }
    }
    Ok(())
}
