//! [`resize_compound`] keeps a whole call whose length is open: a segment sized without the
//! pooled `IRR`s (they go to the first segment only) must not close a lower-bound or
//! pool-only expansion into a short exact `REPCN`.

use super::resize_compound;
use crate::catalog::parse_trgt_catalog;
use crate::genotype::pool_only::POOL_ONLY_FLAG;
use crate::genotype::short::{AllocatedIrrEvidence, genotype_short_locus};
use crate::genotype::types::{LocusCall, LocusJob};
use crate::genotype::{
    GenotypeConfig, LocusHarvestInput, LocusRefContext, RawReadRecord, SampleProfile,
};
use crate::rng::RngStream;

type TestResult = Result<(), Box<dyn std::error::Error>>;

const FLANK: usize = 2_000;
const LITERAL: &[u8] = b"CAACAGCCGCCA";

fn body(cag: usize, ccg: usize) -> Vec<u8> {
    [b"CAG".repeat(cag).as_slice(), LITERAL, &b"CCG".repeat(ccg)].concat()
}

fn read(seq: &[u8], pos0: usize, flag: u16, mate: (usize, i32)) -> RawReadRecord {
    let p = |x: usize| i64::try_from(x).unwrap_or(0);
    RawReadRecord {
        seq: seq.to_vec(),
        qual: vec![37; seq.len()],
        pos0: p(pos0),
        end0: p(pos0 + seq.len()),
        mapq: 60,
        flag,
        next_pos0: p(mate.0),
        tlen: mate.1,
        cigar_ops: vec![u32::try_from(seq.len()).unwrap_or(150) << 4],
        ..RawReadRecord::default()
    }
}

/// Error-free 150 bp pairs, insert 400, every 7 bp over `hap`; reads starting inside the
/// repeat are placed at its start.
fn tile(hap: &[u8], body_len: usize, ref_body: usize, tag: &str) -> Vec<RawReadRecord> {
    let to_ref = |h: usize| match h {
        h if h < FLANK => h,
        h if h >= FLANK + body_len => h - body_len + ref_body,
        _ => FLANK,
    };
    (200..hap.len() - 700)
        .step_by(7)
        .flat_map(|h| {
            let (p1, p2) = (to_ref(h), to_ref(h + 250));
            let tlen = i32::try_from(p2 + 150 - p1).unwrap_or(400);
            let mut a = read(&hap[h..h + 150], p1, 0x63, (p2, tlen));
            let mut b = read(&hap[h + 250..h + 400], p2, 0x93, (p1, -tlen));
            a.qname = format!("{tag}_{h}").into_bytes();
            b.qname.clone_from(&a.qname);
            [a, b]
        })
        .collect()
}

/// `resize_compound` of 18+7 / 40+10 (past a read whole; each segment fits one) with the
/// whole call doctored by `open`.
fn resized(open: fn(&mut LocusCall)) -> Result<(LocusCall, LocusCall), Box<dyn std::error::Error>> {
    resized_haps([(18, 7), (40, 10)], tile, open)
}

/// Error-free 100 bp single-end reads, one per base over `hap`, placed as [`tile`] places them.
fn tile_se100(hap: &[u8], body_len: usize, ref_body: usize, tag: &str) -> Vec<RawReadRecord> {
    let to_ref = |h: usize| match h {
        h if h < FLANK => h,
        h if h >= FLANK + body_len => h - body_len + ref_body,
        _ => FLANK,
    };
    (1_800..FLANK + body_len + 100)
        .map(|h| {
            let mut r = read(&hap[h..h + 100], to_ref(h), 0, (0, 0));
            r.qname = format!("{tag}_{h}").into_bytes();
            r
        })
        .collect()
}

type Tiler = fn(&[u8], usize, usize, &str) -> Vec<RawReadRecord>;

/// [`resized`] of the `(CAG, CCG)` haplotypes `haps` tiled by `tiler`.
fn resized_haps(
    haps: [(usize, usize); 2],
    tiler: Tiler,
    open: fn(&mut LocusCall),
) -> Result<(LocusCall, LocusCall), Box<dyn std::error::Error>> {
    let ref_body = body(19, 7);
    let end = FLANK + ref_body.len();
    let bed = format!(
        "chr4\t{FLANK}\t{end}\tID=HTT;MOTIFS=CAG,CCG;STRUC=(CAG)n{}(CCG)n\n",
        String::from_utf8_lossy(LITERAL)
    );
    let locus = parse_trgt_catalog(&bed)?.remove(0);
    let mut rng = RngStream::new(3, "COMPOUND_UNIT");
    let mut flank = || -> Vec<u8> {
        (0..FLANK)
            .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
            .collect()
    };
    let (left, right) = (flank(), flank());
    let ref_ctx =
        LocusRefContext::from_window(&locus, 0, &[left.as_slice(), &ref_body, &right].concat())?;
    let mut reads = Vec::new();
    for (tag, (cag, ccg)) in [("h1", haps[0]), ("h2", haps[1])] {
        let b = body(cag, ccg);
        reads.extend(tiler(
            &[left.as_slice(), &b, &right].concat(),
            b.len(),
            ref_body.len(),
            tag,
        ));
    }
    let cfg = GenotypeConfig::default();
    let profile = SampleProfile::calibrate(&reads, &locus, &ref_ctx, 2, &cfg);
    let job = LocusJob {
        locus: &locus,
        ref_ctx: &ref_ctx,
        reads: &reads,
        ploidy: 2,
        sex: cfg.sex,
        max_long_reads: 0,
        depth: crate::genotype::class_motif::MotifDepth::default(),
        class_motif: crate::genotype::class_motif::ClassMotifParams::DEFAULT,
    };
    let alloc = AllocatedIrrEvidence::default();
    let mut whole = genotype_short_locus(&job, &profile, &alloc, None);
    let inp = LocusHarvestInput {
        locus: &locus,
        ref_ctx: &ref_ctx,
        reads: &reads,
    };
    let resize =
        |w: &LocusCall| resize_compound(inp, (&cfg, &alloc), (&job, &profile), (w.clone(), w.gq));
    let split = resize(&whole);
    open(&mut whole);
    let kept = resize(&whole);
    assert_ne!(
        split.alleles, whole.alleles,
        "fixture must split: {:?}",
        split.alleles
    );
    Ok((whole, kept))
}

#[test]
fn lower_bound_whole_call_is_not_split() -> TestResult {
    let (whole, kept) = resized(|c| {
        c.lower_bound_bp = Some(150);
        c.gq = c.gq.min(5);
    })?;
    assert_eq!(kept, whole);
    Ok(())
}

#[test]
fn pool_only_whole_call_is_not_split() -> TestResult {
    let (whole, kept) = resized(|c| c.str_flags.push(POOL_ONLY_FLAG.to_owned()))?;
    assert_eq!(kept, whole);
    Ok(())
}

/// ws-35: a read enclosing one segment is a partial of the other, so per-field maxima over
/// segment calls counted it twice; the resized call reports the whole call's reads, once each.
#[test]
fn split_call_counts_each_read_once() -> TestResult {
    let (whole, split) = resized(|_| {})?;
    assert_ne!(split.alleles, whole.alleles, "fixture must split");
    assert_eq!(split.read_counts, whole.read_counts);
    Ok(())
}

/// ws-38: the CCG segment's left flank is the CAG segment, of another length than the
/// reference's 19. A 100 bp read starting in it placed that flank 3 units into the CCG tract
/// (TRGT-catalogue HTT 20/22 called `20_4,22_7`, sim htt30 se100); the slid-anchor test now
/// covers every read of a segment shorter than its reference tract.
#[test]
fn a_segment_beside_a_resized_sibling_keeps_its_length() -> TestResult {
    let (whole, split) = resized_haps([(20, 7), (22, 7)], tile_se100, |_| {})?;
    let mc: Vec<_> = split
        .alleles
        .iter()
        .map(|a| a.motif_counts.clone())
        .collect();
    assert_eq!(mc, [vec![20, 7], vec![22, 7]], "whole {:?}", whole.alleles);
    assert_ne!(split, whole, "fixture must split: {:?}", split.alleles);
    Ok(())
}

/// Trans-phased doubly het compound locus (`18_10 / 40_7`): enclosing reads phase the short
/// allele (`[18, 10]`), so `merge_tract_calls` must select the trans `(0+1, 1+0)` pairing
/// instead of keeping swapped `[18, 7] / [40, 10]` at `LowSupport` / `GQ 3`.
#[test]
fn trans_phased_diploid_compound_split_keeps_true_phase() -> TestResult {
    let (_whole, split) = resized_haps([(18, 10), (40, 7)], tile, |_| {})?;
    let mc: Vec<_> = split
        .alleles
        .iter()
        .map(|a| a.motif_counts.clone())
        .collect();
    assert_eq!(mc, [vec![18, 10], vec![40, 7]], "split {:?}", split.alleles);
    assert!(
        !split.low_support,
        "trans-phased call must not be LowSupport"
    );
    assert!(
        split.gq > 3,
        "trans-phased GQ must not collapse to 3: {}",
        split.gq
    );
    Ok(())
}
