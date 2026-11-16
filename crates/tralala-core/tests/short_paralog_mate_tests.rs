//! Paralog-origin mates (WS-2P, NOTCH2NLC): a paralogous copy shares the locus flanks but carries
//! its own 7-unit tract. Its pairs leave the flank mate on the locus at `MAPQ` 0 and the tract
//! mate cleanly aligned at the copy; mate rescue brings that mate back as an enclosing read. It
//! must not count for the locus, or it becomes a false short allele that takes the expanded slot.

use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::genotype::{GenotypeConfig, LocusRefContext, RawReadRecord, genotype_locus};
use tralala_core::rng::RngStream;

type TestResult = Result<(), Box<dyn std::error::Error>>;

const FLANK: usize = 2_000;
const READ_LEN: usize = 150;
const REF_UNITS: usize = 10;
const PAR_UNITS: usize = 7;
const PAR_POS: i64 = 40_000_000;

fn random_seq(len: usize, rng: &mut RngStream) -> Vec<u8> {
    (0..len)
        .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
        .collect()
}

fn read(seq: &[u8], pos0: i64, flag: u16, mapq: u8) -> RawReadRecord {
    let len = u32::try_from(seq.len()).unwrap_or(150);
    RawReadRecord {
        seq: seq.to_vec(),
        qual: vec![37; seq.len()],
        ref_id: 0,
        pos0,
        end0: pos0 + i64::from(len),
        mapq,
        flag,
        next_ref_id: 0,
        cigar_ops: vec![len << 4],
        ..RawReadRecord::default()
    }
}

/// Read pairs tiled over `units` of GGC between the flanks. With `paralog`, only pairs with one
/// mate touching the tract are kept: that mate sits at `PAR_POS` (`MAPQ` 30, clean `150M`), its
/// flank mate on the locus at `MAPQ` 0.
fn tile(
    flanks: (&[u8], &[u8]),
    (units, paralog): (usize, bool),
    rng: &mut RngStream,
) -> Vec<RawReadRecord> {
    let hap = [flanks.0, &b"GGC".repeat(units), flanks.1].concat();
    let rep = (FLANK, FLANK + 3 * units);
    let to_ref = |h: usize| {
        let r = if h < rep.0 {
            h
        } else if h >= rep.1 {
            h - rep.1 + FLANK + 3 * REF_UNITS
        } else {
            rep.0
        };
        i64::try_from(r).unwrap_or(0)
    };
    let touches = |s: usize| s < rep.1 && s + READ_LEN > rep.0;
    let mut out = Vec::new();
    let mut h = 200_usize;
    while h + 460 < hap.len() - 200 {
        let ins = 380 + usize::try_from(rng.below(80)).unwrap_or(0);
        let r2s = h + ins - READ_LEN;
        let (mut p1, mut p2) = (to_ref(h), to_ref(r2s));
        let (mut q1, mut q2) = (60, 60);
        let keep = if paralog {
            let (t1, t2) = (touches(h), touches(r2s));
            if t1 {
                (p1, q1, q2) = (PAR_POS + i64::try_from(h).unwrap_or(0), 30, 0);
            } else if t2 {
                (p2, q1, q2) = (PAR_POS + i64::try_from(r2s).unwrap_or(0), 0, 30);
            }
            t1 != t2
        } else {
            true
        };
        if keep {
            let mut a = read(&hap[h..h + READ_LEN], p1, 0x1 | 0x20 | 0x40, q1);
            let mut b = read(&hap[r2s..r2s + READ_LEN], p2, 0x1 | 0x10 | 0x80, q2);
            (a.next_pos0, b.next_pos0) = (p2, p1);
            a.qname = format!("{}{units}_{h}", if paralog { "p" } else { "h" }).into_bytes();
            b.qname.clone_from(&a.qname);
            out.extend([a, b]);
        }
        h += 1 + usize::try_from(rng.below(40)).unwrap_or(0);
    }
    out
}

fn call(seed: u64, with_paralog: bool) -> Result<Vec<u32>, Box<dyn std::error::Error>> {
    let end = FLANK + 3 * REF_UNITS;
    let bed = format!("chr1\t{FLANK}\t{end}\tID=GGC;MOTIFS=GGC;STRUC=(GGC)n\n");
    let locus = parse_trgt_catalog(&bed)?.remove(0);
    let mut rng = RngStream::new(seed, "PARALOG_FLANK");
    let (left, right) = (random_seq(FLANK, &mut rng), random_seq(FLANK, &mut rng));
    let window = [left.as_slice(), &b"GGC".repeat(REF_UNITS), &right].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    let mut rr = RngStream::new(seed, "PARALOG_READS");
    let mut reads = tile((&left, &right), (16, false), &mut rr);
    reads.extend(tile((&left, &right), (60, false), &mut rr));
    if with_paralog {
        reads.extend(tile((&left, &right), (PAR_UNITS, true), &mut rr));
    }
    let c = genotype_locus(&locus, &ref_ctx, &reads, &GenotypeConfig::default(), None);
    let mut got: Vec<u32> = c.alleles.iter().map(|a| a.repcn).collect();
    got.sort_unstable();
    Ok(got)
}

#[test]
fn clean_paralog_mates_do_not_take_the_expanded_allele_slot() -> TestResult {
    for seed in [3_u64, 17, 41] {
        let clean = call(seed, false)?;
        let got = call(seed, true)?;
        assert_eq!(
            got.first(),
            Some(&16),
            "seed {seed}: {got:?} (no paralog {clean:?})"
        );
        assert!(
            got.get(1).is_some_and(|&l| l >= 40),
            "seed {seed}: expanded status lost {got:?} (no paralog {clean:?})"
        );
    }
    Ok(())
}
