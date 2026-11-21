//! WS-3T `LowerBound` decision path at an unfitted motif `GC` (`GGGGCC` in random flanks).
//!
//! A 13/28 allele (168 bp, past 150 bp reads, well inside the insert) is bounded from above by
//! spanning pairs: no pure pairs are expected there, so their absence must not flag it.

use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::clinical::{Band, ClinicalSpec, locus_fields};
use tralala_core::genotype::{
    GenotypeConfig, LocusCall, LocusRefContext, RawReadRecord, genotype_locus,
};
use tralala_core::rng::RngStream;
use tralala_core::vcf::write_tsv_report;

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

/// Error-free pairs (1 to `max_step` bp steps, insert 380-459 bp) over one haplotype; reads
/// starting in the repeat are placed at its start, as an aligner would.
fn tile(
    flanks: (&[u8], &[u8]),
    (units, max_step): (usize, u64),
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
        h += 1 + usize::try_from(rng.below(max_step)).unwrap_or(0);
    }
    out
}

/// One simulated sample: alleles, `GC` dropout, template step (20: ~60x, 40: ~30x), config.
struct Sim {
    truth: (usize, usize),
    drop: Drop,
    max_step: u64,
    cfg: GenotypeConfig,
    clinical: Option<ClinicalSpec>,
}

/// `Pure` keeps one in 10 pure in-repeat pairs; `Templates(k)` drops them all and keeps one in
/// `k` templates whose mates are mostly repeat, as `PCR` `GC` selection would.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Drop {
    None,
    Pure,
    Templates(usize),
}

fn sim(truth: (usize, usize), drop: Drop, enabled: bool) -> Sim {
    let mut cfg = GenotypeConfig::default();
    cfg.short_model.gc_dropout.enabled = enabled;
    Sim {
        truth,
        drop,
        max_step: 20,
        cfg,
        clinical: None,
    }
}

fn apply_dropout(reads: &mut Vec<RawReadRecord>, drop: Drop) {
    if drop == Drop::None {
        return;
    }
    let keep_one_in = if let Drop::Templates(k) = drop { k } else { 0 };
    let at = |r: &RawReadRecord| r.seq.iter().filter(|b| matches!(b, b'A' | b'T')).count();
    let (mut n, mut n_pure) = (0_usize, 0_usize);
    let lost: Vec<Vec<u8>> = (reads.chunks(2))
        .filter(|p| {
            // Few A/T over both mates (random flanks give ~150): the template is mostly repeat.
            let gc_rich = keep_one_in > 0 && at(&p[0]) + at(&p[1]) < 120;
            n += usize::from(gc_rich);
            let pure = p.iter().all(|r| at(r) == 0);
            n_pure += usize::from(pure);
            let pure_lost = pure && (keep_one_in > 0 || !n_pure.is_multiple_of(10));
            pure_lost || (!pure && gc_rich && !n.is_multiple_of(keep_one_in))
        })
        .map(|p| p[0].qname.clone())
        .collect();
    reads.retain(|r| !lost.contains(&r.qname));
}

fn call(s: &Sim, seed: u64) -> Result<LocusCall, Box<dyn std::error::Error>> {
    let end = FLANK + UNIT.len() * REF_UNITS;
    let bed = format!("chr9\t{FLANK}\t{end}\tID=C9;MOTIFS=GGGGCC;STRUC=(GGGGCC)n\n");
    let mut locus = parse_trgt_catalog(&bed)?.remove(0);
    let mut rng = RngStream::new(seed, "LB_FLANK");
    let (left, right) = (random_seq(FLANK, &mut rng), random_seq(FLANK, &mut rng));
    locus.start0 = FLANK as u64;
    locus.end = end as u64;
    locus.clinical.clone_from(&s.clinical);
    let window = [left.as_slice(), &UNIT.repeat(REF_UNITS), &right].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    let mut rr = RngStream::new(seed, "LB_READS");
    let mut reads = tile((&left, &right), (s.truth.0, s.max_step), "h1", &mut rr);
    reads.extend(tile(
        (&left, &right),
        (s.truth.1, s.max_step),
        "h2",
        &mut rr,
    ));
    apply_dropout(&mut reads, s.drop);
    Ok(genotype_locus(&locus, &ref_ctx, &reads, &s.cfg, None))
}

fn repcns(c: &LocusCall) -> Vec<u32> {
    c.alleles.iter().map(|a| a.repcn).collect()
}

#[test]
fn spanning_bounded_supra_read_allele_is_no_lower_bound() -> TestResult {
    for seed in [3_u64, 17, 41] {
        let on = call(&sim((13, 28), Drop::None, true), seed)?;
        let off = call(&sim((13, 28), Drop::None, false), seed)?;
        assert_eq!(on.lower_bound_bp, None, "seed {seed}: {:?}", repcns(&on));
        assert_eq!((repcns(&on), on.gq), (repcns(&off), off.gq), "seed {seed}");
    }
    Ok(())
}

#[test]
fn pure_pairs_at_the_fitted_length_still_leave_a_lower_bound() -> TestResult {
    // 150 units = 900 bp past the insert. With all pure pairs, or one in 10, the pure-pair test
    // is powered and shown, but kept pure pairs bound nothing: an efficiency anywhere in
    // [min_pure_ratio, 1] passes and sizes the allele down (WS-6N, FXS 24/500 -> 379). No
    // spanning pair reaches it, so it is a lower bound; the call itself is unchanged.
    for drop in [Drop::None, Drop::Pure] {
        let c = call(&sim((13, 150), drop, true), 3)?;
        assert_eq!(c.lower_bound_bp, Some(150), "{drop:?}: {:?}", repcns(&c));
        let off = call(&sim((13, 150), drop, false), 3)?;
        assert_eq!(off.lower_bound_bp, None, "{drop:?}");
        assert_eq!(repcns(&c), repcns(&off), "{drop:?}");
    }
    Ok(())
}

#[test]
fn spanning_pairs_lost_with_the_long_repeat_leave_a_lower_bound() -> TestResult {
    // 13/40 (240 bp) at ~120x: too few pure pairs to tell. One in 8 of its spanning templates
    // (mostly repeat) survives against all of the 13's: a few still support it, but per
    // expected pair far fewer than the 13's (min_span_ratio).
    let mut s = sim((13, 40), Drop::Templates(8), true);
    s.max_step = 10;
    let on = call(&s, 3)?;
    assert_eq!(on.lower_bound_bp, Some(150), "{:?}", repcns(&on));
    s.cfg.short_model.gc_dropout.min_span_ratio = 0.0;
    let ratio_off = call(&s, 3)?;
    assert_eq!(
        ratio_off.lower_bound_bp, None,
        "only the ratio test flags it"
    );
    assert_eq!(repcns(&on), repcns(&ratio_off));
    s.drop = Drop::None;
    s.cfg.short_model.gc_dropout.min_span_ratio = 0.2;
    assert_eq!(call(&s, 3)?.lower_bound_bp, None, "no dropout");
    Ok(())
}

#[test]
fn thirty_x_full_mutation_within_the_insert_has_no_lower_bound() -> TestResult {
    // 13/60 (360 bp) at ~30x: no evidence class has the power to show dropout, so the
    // model's CI stands on every seed (no coin flip).
    let mut s = sim((13, 60), Drop::None, true);
    s.max_step = 40;
    for seed in [3_u64, 17, 41, 77, 91, 103, 131, 157] {
        let c = call(&s, seed)?;
        assert_eq!(c.lower_bound_bp, None, "seed {seed}: {:?}", repcns(&c));
    }
    Ok(())
}

#[test]
fn thirty_x_spanned_allele_at_one_and_a_half_read_lengths_has_no_lower_bound() -> TestResult {
    // 13/38 (228 bp, ~1.5x the 150 bp reads) at ~30x: spanning pairs reach and support it,
    // so it is sized, not a lower bound (R63: 30x misfires in the 101-300 bp regime).
    for (truth, seed) in [
        (36, 3_u64),
        (38, 17),
        (38, 41),
        (40, 77),
        (42, 91),
        (45, 103),
        (38, 131),
    ] {
        let mut s = sim((13, truth), Drop::None, true);
        s.max_step = 40;
        let c = call(&s, seed)?;
        assert_eq!(
            c.lower_bound_bp,
            None,
            "13/{truth} seed {seed}: {:?}",
            repcns(&c)
        );
    }
    Ok(())
}

#[test]
fn capture_like_dropout_lower_end_is_what_the_reads_show() -> TestResult {
    // 13/40 and 13/45 at ~120x with one in 8 mostly-repeat templates kept: flagged, and the printed
    // lower end (`ci_lo`) never exceeds the truth or the longest repeat a read shows.
    for (truth, step) in [(40, 10), (45, 10)] {
        let mut s = sim((13, truth), Drop::Templates(8), true);
        s.max_step = step;
        let c = call(&s, 3)?;
        assert_eq!(c.lower_bound_bp, Some(150), "13/{truth}: {:?}", repcns(&c));
        let long = c
            .alleles
            .iter()
            .max_by_key(|a| a.repcn)
            .ok_or("no allele")?;
        assert!(
            long.ci_lo <= u32::try_from(truth)?,
            "13/{truth}: lower end {}",
            long.ci_lo
        );
        assert!(
            long.ci_lo >= 13,
            "13/{truth}: lower end {} below the reads",
            long.ci_lo
        );
    }
    Ok(())
}

fn c9_bands() -> ClinicalSpec {
    let band = |label: &str, min, max| Band {
        label: label.to_owned(),
        min,
        max,
    };
    ClinicalSpec {
        bands: vec![
            band("normal", 0, Some(24)),
            band("intermediate", 25, Some(30)),
            band("pathogenic", 31, None),
        ],
        zygosity_rule: Some("monoallelic".to_owned()),
        ..ClinicalSpec::default()
    }
}

#[test]
fn lower_bound_repci_is_the_interval_that_decided_the_band() -> TestResult {
    // ws-39 (user decision 2026-11-21): a 13/150 lower bound printed `REPCI` `..-.` with its
    // lower end lowered to the longest read, so the shown interval was not the one behind
    // `STR_BAND`. The displayed alleles must give back the reported bands.
    let mut s = sim((13, 150), Drop::None, true);
    s.clinical = Some(c9_bands());
    let c = call(&s, 3)?;
    assert_eq!(c.lower_bound_bp, Some(150), "{:?}", repcns(&c));
    let shown = locus_fields(&c9_bands(), &c.alleles, c.ploidy);
    assert_eq!(shown.0, c.str_band, "{:?}", c.alleles);
    assert_eq!(shown.1.map(str::to_owned), c.str_zyg, "{:?}", c.alleles);
    let long = &c.alleles[1];
    let repci = format!("13-13/{}-{}", long.ci_lo, long.ci_hi);
    let mut tsv = Vec::new();
    write_tsv_report(&mut tsv, "s", &[("chr9".to_owned(), 10_000)], &[c])?;
    let row = String::from_utf8(tsv)?
        .lines()
        .nth(1)
        .unwrap_or_default()
        .to_owned();
    assert_eq!(row.split('\t').nth(9), Some(repci.as_str()), "{row}");
    Ok(())
}
