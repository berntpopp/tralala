//! WS-3T `LowerBound` decision path at an unfitted motif `GC` (`GGGGCC` in random flanks).
//!
//! A 13/28 allele (168 bp, past 150 bp reads, well inside the insert) is bounded from above by
//! spanning pairs: no pure pairs are expected there, so their absence must not flag it.

use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::genotype::{
    GenotypeConfig, LocusCall, LocusRefContext, RawReadRecord, genotype_locus,
};
use tralala_core::rng::RngStream;

type TestResult = Result<(), Box<dyn std::error::Error>>;

const FLANK: usize = 2_000;
const READ_LEN: usize = 150;
const REF_UNITS: usize = 13;
const UNIT: &[u8] = b"GGGGCC";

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

/// Error-free pairs (1-20 bp steps, insert 380-459 bp) over one haplotype; reads starting in
/// the repeat are placed at its start, as an aligner would.
fn tile(
    flanks: (&[u8], &[u8]),
    units: usize,
    tag: &str,
    rng: &mut RngStream,
) -> Vec<RawReadRecord> {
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
        let ins = 380 + usize::try_from(rng.below(80)).unwrap_or(0);
        let r2s = h + ins - READ_LEN;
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
        h += 1 + usize::try_from(rng.below(20)).unwrap_or(0);
    }
    out
}

/// `(truth, GC dropout)`: `Pure` drops pure in-repeat pairs; `Templates` also keeps only one
/// in 16 templates holding over 200 bp of repeat, as `PCR` `GC` selection would.
fn call(
    (truth, dropout): ((usize, usize), Drop),
    seed: u64,
    enabled: bool,
) -> Result<LocusCall, Box<dyn std::error::Error>> {
    let end = FLANK + UNIT.len() * REF_UNITS;
    let bed = format!("chr9\t{FLANK}\t{end}\tID=C9;MOTIFS=GGGGCC;STRUC=(GGGGCC)n\n");
    let mut locus = parse_trgt_catalog(&bed)?.remove(0);
    let mut rng = RngStream::new(seed, "LB_FLANK");
    let (left, right) = (random_seq(FLANK, &mut rng), random_seq(FLANK, &mut rng));
    locus.start0 = FLANK as u64;
    locus.end = end as u64;
    let window = [left.as_slice(), &UNIT.repeat(REF_UNITS), &right].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    let mut rr = RngStream::new(seed, "LB_READS");
    let mut reads = tile((&left, &right), truth.0, "h1", &mut rr);
    reads.extend(tile((&left, &right), truth.1, "h2", &mut rr));
    if dropout != Drop::None {
        // Pure-repeat templates (both mates without an A or T) are lost.
        let at = |r: &RawReadRecord| r.seq.iter().filter(|b| matches!(b, b'A' | b'T')).count();
        let mut n = 0_usize;
        let lost: Vec<Vec<u8>> = (reads.chunks(2))
            .filter(|p| {
                // Few A/T over both mates (random flanks give ~150): the template is mostly repeat.
                let gc_rich = at(&p[0]) + at(&p[1]) < 120 && dropout == Drop::Templates;
                n += usize::from(gc_rich);
                p.iter().all(|r| at(r) == 0) || (gc_rich && !n.is_multiple_of(16))
            })
            .map(|p| p[0].qname.clone())
            .collect();
        reads.retain(|r| !lost.contains(&r.qname));
    }
    let mut cfg = GenotypeConfig::default();
    cfg.short_model.gc_dropout.enabled = enabled;
    Ok(genotype_locus(&locus, &ref_ctx, &reads, &cfg, None))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Drop {
    None,
    Pure,
    Templates,
}

fn repcns(c: &LocusCall) -> Vec<u32> {
    c.alleles.iter().map(|a| a.repcn).collect()
}

#[test]
fn spanning_bounded_supra_read_allele_is_no_lower_bound() -> TestResult {
    for seed in [3_u64, 17, 41] {
        let on = call(((13, 28), Drop::None), seed, true)?;
        let off = call(((13, 28), Drop::None), seed, false)?;
        assert_eq!(on.lower_bound_bp, None, "seed {seed}: {:?}", repcns(&on));
        assert_eq!((repcns(&on), on.gq), (repcns(&off), off.gq), "seed {seed}");
    }
    Ok(())
}

#[test]
fn allele_past_the_insert_without_pure_pairs_is_a_lower_bound() -> TestResult {
    // 150 units = 900 bp: pure pairs keep the call sized; with them dropped out it is open.
    let kept = call(((13, 150), Drop::None), 3, true)?;
    assert_eq!(kept.lower_bound_bp, None, "{:?}", repcns(&kept));
    let on = call(((13, 150), Drop::Pure), 3, true)?;
    assert_eq!(on.lower_bound_bp, Some(150), "{:?}", repcns(&on));
    let off = call(((13, 150), Drop::Pure), 3, false)?;
    assert_eq!(repcns(&on), repcns(&off), "the call itself never changes");
    assert!(on.gq <= 5);
    Ok(())
}

#[test]
fn spanning_pairs_lost_with_the_long_repeat_leave_a_lower_bound() -> TestResult {
    // 13/50 (300 bp): too few pure pairs to tell; its spanning templates (> 600 bp ref span,
    // mostly repeat) kept one in 16 against the 13's all, so they no longer bound it.
    let on = call(((13, 50), Drop::Templates), 3, true)?;
    assert_eq!(on.lower_bound_bp, Some(150), "{:?}", repcns(&on));
    let off = call(((13, 50), Drop::Templates), 3, false)?;
    assert_eq!(repcns(&on), repcns(&off));
    assert_eq!(call(((13, 50), Drop::None), 3, true)?.lower_bound_bp, None);
    Ok(())
}
