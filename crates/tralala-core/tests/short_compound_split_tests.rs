//! Compound catalogue loci (`HD_HTT (CAG)n CAACAGCCGCCA (CCG)n`) whose whole interval is longer
//! than a read encloses are sized per counted segment, with the short literal as the flank
//! between them (as `ExpansionHunter` sizes each segment), and the segment calls summed.
//!
//! Sized as one interval, a 40 CAG + 10 CCG allele (162 bp, past 150 bp reads) sat on the
//! partial-read and spanning-pair evidence: sim R71 `HTT 28/50 -> 28/68`.

use tralala_core::catalog::{LocusSpec, parse_trgt_catalog};
use tralala_core::genotype::read_evidence::EvidenceKind;
use tralala_core::genotype::{
    GenotypeConfig, LocusCall, LocusRefContext, RawReadRecord, genotype_locus,
};
use tralala_core::rng::RngStream;

type TestResult = Result<(), Box<dyn std::error::Error>>;

const FLANK: usize = 2_000;
const READ_LEN: usize = 150;
const LITERAL: &[u8] = b"CAACAGCCGCCA";
/// Reference body: 19 CAG + literal + 7 CCG.
const REF_BODY_BP: usize = 57 + 12 + 21;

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
fn tile(flanks: (&[u8], &[u8]), body: &[u8], tag: &str, rng: &mut RngStream) -> Vec<RawReadRecord> {
    let hap = [flanks.0, body, flanks.1].concat();
    let rep = (FLANK, FLANK + body.len());
    let to_ref = |h: usize| {
        let r = if h < rep.0 {
            h
        } else if h >= rep.1 {
            h - rep.1 + FLANK + REF_BODY_BP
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
        h += 1 + usize::try_from(rng.below(40)).unwrap_or(0);
    }
    out
}

fn body(cag: usize, ccg: usize) -> Vec<u8> {
    [b"CAG".repeat(cag).as_slice(), LITERAL, &b"CCG".repeat(ccg)].concat()
}

fn htt_locus() -> Result<LocusSpec, Box<dyn std::error::Error>> {
    let end = FLANK + REF_BODY_BP;
    let bed = format!(
        "chr4\t{FLANK}\t{end}\tID=HTT;MOTIFS=CAG,CCG;STRUC=(CAG)n{}(CCG)n\n",
        String::from_utf8_lossy(LITERAL)
    );
    Ok(parse_trgt_catalog(&bed)?.remove(0))
}

/// Calls of the `HTT`-like locus for haplotypes `(cag, ccg)` over three seeds.
fn calls(
    h1: (usize, usize),
    h2: (usize, usize),
    cfg: &GenotypeConfig,
) -> Result<Vec<LocusCall>, Box<dyn std::error::Error>> {
    let locus = htt_locus()?;
    let (b1, b2) = (body(h1.0, h1.1), body(h2.0, h2.1));
    let mut out = Vec::new();
    for seed in [3_u64, 17, 41] {
        let mut rng = RngStream::new(seed, "COMPOUND_FLANK");
        let (left, right) = (random_seq(FLANK, &mut rng), random_seq(FLANK, &mut rng));
        let window = [left.as_slice(), &body(19, 7), &right].concat();
        let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
        let mut rr = RngStream::new(seed, "COMPOUND_READS");
        let mut reads = tile((&left, &right), &b1, "h1", &mut rr);
        reads.extend(tile((&left, &right), &b2, "h2", &mut rr));
        out.push(genotype_locus(&locus, &ref_ctx, &reads, cfg, None));
    }
    Ok(out)
}

/// Sorted allele bp of the `HTT`-like call for haplotypes `(cag, ccg)`, over three seeds.
fn misses(
    h1: (usize, usize),
    h2: (usize, usize),
) -> Result<Vec<String>, Box<dyn std::error::Error>> {
    let mut want =
        [body(h1.0, h1.1).len(), body(h2.0, h2.1).len()].map(|n| u32::try_from(n).unwrap_or(0));
    want.sort_unstable();
    let mut out = Vec::new();
    for (seed, c) in [3_u64, 17, 41]
        .iter()
        .zip(calls(h1, h2, &GenotypeConfig::default())?)
    {
        let mut bp: Vec<u32> = c.alleles.iter().map(|a| a.allele_bp).collect();
        bp.sort_unstable();
        if bp != want {
            out.push(format!("seed {seed}: {bp:?} want {want:?} (GQ {})", c.gq));
        }
    }
    Ok(out)
}

/// Crossed segments 18+10 (96 bp) / 40+7 (153 bp): when reads enclose the short 18+10 allele,
/// `merge_tract_calls` selects the trans `(0+1, 1+0)` pairing matching `phased_short`, keeping
/// exact lengths/MC and lifting the unphased cap. When no read encloses either allele (e.g.
/// direct per-tract split without whole-locus phasing), it flags the call unphased (`GQ <= cap`,
/// `low_support`, `REPCI` covering both true lengths).
#[test]
fn crossed_segments_are_phased_when_short_enclosed_else_unphased() -> TestResult {
    let cfg = GenotypeConfig::default();
    let cap = cfg.short_model.unphased_gq;
    let literal_units = 4;
    let (short, long) = (18 + 10 + literal_units, 40 + 7 + literal_units);
    let mut phased = 0_usize;
    for c in calls((18, 10), (40, 7), &cfg)? {
        let mc: Vec<&[u32]> = c
            .alleles
            .iter()
            .map(|a| a.motif_counts.as_slice())
            .collect();
        let exact_trans = mc == [&[20, 12][..], &[42, 9][..]] && c.gq > cap && !c.low_support;
        let covered = c
            .alleles
            .iter()
            .all(|a| a.ci_lo <= short && a.ci_hi >= long);
        let safe_unphased = covered && c.gq <= cap && c.low_support;
        assert!(exact_trans || safe_unphased, "{c:?}");
        phased += usize::from(exact_trans);
    }
    assert!(phased >= 2, "expected trans-phased calls: {phased}");
    let mut unphased_cfg = cfg;
    unphased_cfg.short_model.split_literal_bp = 12;
    for c in calls((18, 10), (40, 7), &unphased_cfg)? {
        let covered = c
            .alleles
            .iter()
            .all(|a| a.ci_lo <= short && a.ci_hi >= long);
        assert!(covered && c.gq <= cap && c.low_support, "{c:?}");
    }
    Ok(())
}

/// 18+7 / 60+7 (213 bp): the 60-CAG segment is itself past a read, so the whole-interval call
/// stays (as with the split off) or is a lower bound.
#[test]
fn segment_past_a_read_keeps_the_whole_call() -> TestResult {
    let mut off = GenotypeConfig::default();
    off.short_model.compound.min_literal_bp = 0;
    let whole = calls((18, 7), (60, 7), &off)?;
    for (c, w) in calls((18, 7), (60, 7), &GenotypeConfig::default())?
        .iter()
        .zip(&whole)
    {
        assert!(c == w || c.lower_bound_bp.is_some(), "{c:?}");
    }
    Ok(())
}

/// 18+7 (87 bp) / 40+10 (162 bp): each segment fits a read with the literal as its flank.
#[test]
fn compound_longer_than_a_read_is_sized_per_segment() -> TestResult {
    let m = misses((18, 7), (40, 10))?;
    assert!(m.is_empty(), "compound misses: {m:?}");
    Ok(())
}

/// 18+7 / 40+10: both segments are het, but reads enclose the whole 18+7 allele, so the
/// pairing is known and the unphased `GQ` cap does not apply.
#[test]
fn enclosed_short_allele_lifts_the_unphased_cap() -> TestResult {
    let cfg = GenotypeConfig::default();
    for c in calls((18, 7), (40, 10), &cfg)? {
        assert!(
            c.gq > cfg.short_model.unphased_gq && !c.low_support,
            "{c:?}"
        );
    }
    Ok(())
}

/// 18+7 / 22+10 (108 bp): reads enclose the whole interval, which stays sized as one.
#[test]
fn enclosable_compound_stays_exact() -> TestResult {
    let m = misses((18, 7), (22, 10))?;
    assert!(m.is_empty(), "enclosable misses: {m:?}");
    Ok(())
}

/// 17+7 (84 bp) / 17+40 (183 bp), reference 19 CAG: the CCG segment's left flank holds the
/// sample's 2-unit-short CAG tract, which the flank realigner took for fixed flank and moved
/// short-anchored 7-CCG reads to 5 (sim `28/61 -> 26/28` PASS).
#[test]
fn neighbour_tract_in_a_segment_flank_keeps_the_short_allele_exact() -> TestResult {
    for c in calls((17, 7), (17, 40), &GenotypeConfig::default())? {
        let short = c.alleles.iter().map(|a| a.allele_bp).min();
        assert_eq!(short, Some(84), "{c:?}");
    }
    Ok(())
}

/// 17+7 / 40+10 and 17+7 / 36+10 (sim `HTT 28/54`, `28/50`: `PASS GQ29 -> GQ3`): the whole
/// call's `spacer_lost` branch (`CAG` then `CCG`, no literal) is not one tract, so a `CAG`
/// mate's far end is not weighed against the flank; the whole call's `GQ` caps the split call.
#[test]
fn spacer_lost_htt_ignores_one_tract_ends() -> TestResult {
    let mut off = GenotypeConfig::default();
    off.short_model.irr_robust.one_tract_ends = false;
    let gq = |v: &[LocusCall]| v.iter().map(|c| c.gq).collect::<Vec<_>>();
    for long in [(40, 10), (36, 10)] {
        let on = calls((17, 7), long, &GenotypeConfig::default())?;
        assert_eq!(gq(&on), gq(&calls((17, 7), long, &off)?), "{long:?}");
    }
    Ok(())
}

/// ws-22a: compound calls keep the per-read evidence, whether resized per segment (the 12 bp
/// literal) or genotyped per tract (`split_literal_bp` lowered to 12): spanning reads, CCG too.
#[test]
fn compound_calls_keep_read_evidence() -> TestResult {
    let mut resized = GenotypeConfig::default();
    resized.short_model.read_evidence.enabled = true;
    let mut native = resized;
    native.short_model.split_literal_bp = 12;
    for cfg in [resized, native] {
        for c in calls((18, 7), (40, 10), &cfg)? {
            let ev = c.read_evidence.as_deref().ok_or("no read_evidence")?;
            assert!(
                ev.iter().any(|e| e.kind == EvidenceKind::Spanning),
                "{ev:?}"
            );
            assert!(ev.iter().any(|e| e.segs.iter().any(|s| s.0 == 1)), "{ev:?}");
        }
    }
    Ok(())
}

/// Pooled `IRR`s (`extra_counts`) on a split-tract locus route to the tract with matching motif
/// and open support (not hardcoded to tract 0). Here tract 0 (`CAG`) is normal 19u while tract 1
/// (`CCG`) is expanded (220u = 660 bp, past the 460 bp insert) and relies on the `CCG` pooled
/// pairs to rise above the no-pool call.
#[test]
fn split_tracts_route_pooled_irrs_to_expanded_second_tract() -> TestResult {
    let locus = htt_locus()?;
    let mut rng = RngStream::new(7, "COMPOUND_IRR_FLANK");
    let (left, right) = (random_seq(FLANK, &mut rng), random_seq(FLANK, &mut rng));
    let window = [left.as_slice(), &body(19, 7), &right].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    let mut rr = RngStream::new(7, "COMPOUND_IRR_READS");
    let mut reads = tile((&left, &right), &body(19, 7), "h1", &mut rr);
    reads.extend(tile((&left, &right), &body(19, 220), "h2", &mut rr));
    let mut cfg = GenotypeConfig::default();
    cfg.short_model.split_literal_bp = 12;
    cfg.short_model.read_evidence.enabled = true;
    let inp = tralala_core::genotype::LocusHarvestInput {
        locus: &locus,
        ref_ctx: &ref_ctx,
        reads: &reads,
    };
    let no_pool = tralala_core::genotype::genotype_locus_with_irr_alloc(
        inp,
        &cfg,
        &std::collections::BTreeMap::new(),
        1.0,
    );
    let mut extra = std::collections::BTreeMap::new();
    extra.insert(b"CCG".to_vec(), 40_u32);
    let with_pool = tralala_core::genotype::genotype_locus_with_irr_alloc(inp, &cfg, &extra, 1.0);
    let hi_ccg = |c: &LocusCall| {
        c.alleles
            .iter()
            .filter_map(|a| a.motif_counts.get(1).copied())
            .max()
            .unwrap_or(0)
    };
    assert!(
        hi_ccg(&with_pool) > hi_ccg(&no_pool),
        "40 pooled CCG IRRs must raise expanded second tract CCG: with={} vs no_pool={}",
        hi_ccg(&with_pool),
        hi_ccg(&no_pool)
    );
    assert_eq!(
        with_pool
            .pool_evidence
            .as_ref()
            .map(|p| (p.motif.as_str(), p.pairs)),
        Some(("CCG", 40))
    );
    Ok(())
}
