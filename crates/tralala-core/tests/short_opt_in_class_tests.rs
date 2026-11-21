//! Opt-in (`"weight": 0`) pack classes stay callable from reads that show them (ws-17; the gate
//! itself: `genotype::opt_in` unit tests).
//!
//! Fixture: the tralala-sim `OPDM_TBC1D7` pack (sim 0076526) with its curated `CCGCYG` prefix
//! chain and the weight-0 class `pure_ccg` (empty prefix, pure `(CCG)n`).

use std::error::Error;
use std::path::PathBuf;

use tralala_core::catalog::{LocusSpec, load_pack_json};
use tralala_core::genotype::read_evidence::EvidenceKind;
use tralala_core::genotype::{GenotypeConfig, LocusRefContext, RawReadRecord, genotype_locus};
use tralala_core::rng::RngStream;

type TestResult = Result<(), Box<dyn Error>>;
/// `(REPCN, class branch id)` of one called allele.
type CallRow = (u32, String);

const FLANK: usize = 2_000;
const READ_LEN: usize = 150;

fn tbc1d7() -> Result<LocusSpec, Box<dyn Error>> {
    let p = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/opdm_tbc1d7_pure_ccg_pack.json");
    Ok(load_pack_json(&std::fs::read_to_string(p)?, "hg38")?)
}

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

/// Error-free pairs (1-4 bp steps, insert 380-459 bp) over flank + `seq` + flank; a read inside
/// the tract sits at the tract start, as an aligner would soft-clip it.
fn tile(
    flanks: (&[u8], &[u8]),
    (seq, ref_len): (&[u8], usize),
    tag: &str,
    rng: &mut RngStream,
) -> Vec<RawReadRecord> {
    let hap = [flanks.0, seq, flanks.1].concat();
    let to_ref = |x: usize| {
        let r = if x < FLANK {
            x
        } else if x >= FLANK + seq.len() {
            x - FLANK - seq.len() + FLANK + ref_len
        } else {
            FLANK
        };
        i64::try_from(r).unwrap_or(0)
    };
    let (mut out, mut pos) = (Vec::new(), 1_200_usize);
    while pos + 460 < FLANK + seq.len() + 800 {
        let ins = 380 + usize::try_from(rng.below(80)).unwrap_or(0);
        let r2s = pos + ins - READ_LEN;
        let (p1, p2) = (to_ref(pos), to_ref(r2s));
        let tlen = i32::try_from(p2 + 150 - p1).unwrap_or(400);
        let mut r1 = read(&hap[pos..pos + READ_LEN], p1, 0x63, (p2, tlen));
        let mut r2 = read(&hap[r2s..r2s + READ_LEN], p2, 0x93, (p1, -tlen));
        r1.qname = format!("{tag}_{pos}").into_bytes();
        r2.qname.clone_from(&r1.qname);
        out.extend([r1, r2]);
        pos += 1 + usize::try_from(rng.below(4)).unwrap_or(0);
    }
    out
}

/// Sorted `(REPCN, class)` of a diploid sample of `haps` (reference tract `haps[0]`), keeping
/// every `thin`-th pair.
fn call(haps: [&[u8]; 2], (seed, thin): (u64, usize)) -> Result<Vec<CallRow>, Box<dyn Error>> {
    let mut locus = tbc1d7()?;
    let mut rng = RngStream::new(seed, "OPT_IN_FLANK");
    let (left, right) = (random_seq(FLANK, &mut rng), random_seq(FLANK, &mut rng));
    locus.start0 = FLANK as u64;
    locus.end = (FLANK + haps[0].len()) as u64;
    let window = [left.as_slice(), haps[0], &right].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    let mut rr = RngStream::new(seed, "OPT_IN_READS");
    let mut reads = Vec::new();
    for (i, h) in haps.iter().enumerate() {
        let tiles = tile(
            (&left, &right),
            (h, haps[0].len()),
            &format!("h{i}"),
            &mut rr,
        );
        reads.extend(tiles.chunks(2).step_by(thin).flatten().cloned());
    }
    let mut cfg = GenotypeConfig::default();
    cfg.short_model.gc_dropout.tract_efficiency_enabled = false;
    let c = genotype_locus(&locus, &ref_ctx, &reads, &cfg, None);
    let mut got: Vec<CallRow> = (c.alleles.into_iter())
        .map(|a| (a.repcn, a.branch_id))
        .collect();
    got.sort();
    Ok(got)
}

fn prefixed(ctg: usize, ccg: usize) -> Vec<u8> {
    [b"CCGCTG".repeat(ctg), b"CCG".repeat(ccg)].concat()
}

/// Reads showing the flank directly beside a pure `(CCG)n` keep the class beside a
/// `(CCGCTG)3(CCG)4` normal: an enclosed `(CCG)30` is called `pure_ccg`, longer runs keep their
/// size (this error-free harness labels them `default` with or without the gate).
#[test]
fn pure_ccg_carriers_are_called() -> TestResult {
    let r = prefixed(3, 4);
    for (n, tol) in [(30, 1), (100, 10), (150, 15)] {
        let pure = b"CCG".repeat(n);
        for seed in 1..=3 {
            let got = call([&r, &pure], (seed, 2))?;
            let ok = got.len() == 2
                && got[0] == (4, "default".to_owned())
                && (n > 30 || got[1].1 == "pure_ccg")
                && got[1].0.abs_diff(u32::try_from(n)?) <= tol;
            assert!(ok, "pure {n} seed {seed}: {got:?}");
        }
    }
    Ok(())
}

/// A forward read anchored by 105 bp of 5' flank, 4 bp into the repeat, then a `42S` clip of
/// `(CCGCTG)n` without adapter beside a `TLEN` of 109: `TLEN` omits soft-clipped mate bases, so
/// this is no read-through and the read keeps its tail and counts (real exomes lost calls when
/// a `TLEN`-only clip cut such reads, ws-24).
#[test]
fn clipped_read_through_read_still_counts() -> TestResult {
    let mut locus = tbc1d7()?;
    let mut rng = RngStream::new(1, "OPT_IN_FLANK");
    let (left, right) = (random_seq(FLANK, &mut rng), random_seq(FLANK, &mut rng));
    let tract = prefixed(3, 4);
    locus.start0 = FLANK as u64;
    locus.end = (FLANK + tract.len()) as u64;
    let window = [left.as_slice(), &tract, &right].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    let seq = [&left[FLANK - 105..], &b"CCGCTG".repeat(8)[..46]].concat();
    let pos0 = i64::try_from(FLANK - 105)?;
    let mut r = read(&seq, pos0, 0x63, (pos0, 109));
    r.cigar_ops = vec![109 << 4, 42 << 4 | 4];
    r.trail_soft_clip = 42;
    r.end0 = pos0 + 109;
    let c = genotype_locus(&locus, &ref_ctx, &[r], &GenotypeConfig::default(), None);
    assert_eq!(c.read_counts.flanking_partial, 1, "{:?}", c.read_counts);
    Ok(())
}

const ADAPTER: &[u8] = b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCACATCACGATCTCGTATGCCGTCTTCTGCTTG";

/// (locus, reference, left flank, reference window).
type Window = (LocusSpec, LocusRefContext, Vec<u8>, Vec<u8>);

/// The `TBC1D7` locus between random flanks.
fn tbc1d7_window() -> Result<Window, Box<dyn Error>> {
    let mut locus = tbc1d7()?;
    let mut rng = RngStream::new(1, "OPT_IN_FLANK");
    let (left, right) = (random_seq(FLANK, &mut rng), random_seq(FLANK, &mut rng));
    let tract = prefixed(3, 4);
    locus.start0 = FLANK as u64;
    locus.end = (FLANK + tract.len()) as u64;
    let window = [left.as_slice(), &tract, &right].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    Ok((locus, ref_ctx, left, window))
}

/// A forward 151 bp read: 105 bp of 5' flank, `tail` aligned past it, then soft-clipped adapter.
fn adapter_read(left: &[u8], tail: &[u8]) -> Result<RawReadRecord, Box<dyn Error>> {
    let seq = [&left[FLANK - 105..], tail, &ADAPTER[..46 - tail.len()]].concat();
    let pos0 = i64::try_from(FLANK - 105)?;
    let aligned = u32::try_from(105 + tail.len())?;
    let mut r = read(&seq, pos0, 0x63, (pos0, i32::try_from(aligned)?));
    r.cigar_ops = vec![aligned << 4, (151 - aligned) << 4 | 4];
    r.trail_soft_clip = 151 - aligned;
    r.end0 = pos0 + i64::from(aligned);
    Ok(r)
}

/// Insert ending 0-3 bp into the repeat, then a real Illumina adapter: a tail under
/// `partial_min_tail_bp` counts no more than its adapter-free twin (none: no repeat base to
/// pass `NoReads` on). A 20 bp undecodable tail stays the locus's own read, a bare lower bound.
#[test]
fn adapter_read_through_counts_like_its_twin() -> TestResult {
    let (locus, ref_ctx, left, _) = tbc1d7_window()?;
    let mut rng = RngStream::new(2, "OPT_IN_JUNK");
    let tract = prefixed(3, 4);
    let cfg = GenotypeConfig::default();
    for into in 0..=3 {
        let r = adapter_read(&left, &tract[..into])?;
        let c = genotype_locus(&locus, &ref_ctx, &[r], &cfg, None);
        assert_eq!(
            c.read_counts.flanking_partial, 0,
            "{into}: {:?}",
            c.read_counts
        );
    }
    let r = adapter_read(&left, &random_seq(20, &mut rng))?;
    let c = genotype_locus(&locus, &ref_ctx, &[r], &cfg, None);
    assert_eq!(c.read_counts.flanking_partial, 1, "{:?}", c.read_counts);
    Ok(())
}

/// A bare partial (overhang 0) never beats its mate's decoded tail: the pair keeps the mate's
/// units, though the bare read's undecodable tail is longer.
#[test]
fn bare_partial_yields_to_a_decoded_mate() -> TestResult {
    let (locus, ref_ctx, left, window) = tbc1d7_window()?;
    let mut rng = RngStream::new(2, "OPT_IN_JUNK");
    let mut cfg = GenotypeConfig::default();
    cfg.short_model.read_evidence.enabled = true;
    let r1 = adapter_read(&left, &random_seq(30, &mut rng))?;
    // Its 24 bp decoded tail is shorter than the bare read's 30 bp: overhang alone would pick R1.
    let tail = &prefixed(3, 4)[..24];
    let seq = [&left[FLANK - 127..], tail].concat();
    let pos0 = i64::try_from(FLANK - 127)?;
    let mut r2 = read(&seq, pos0, 0x93, (r1.pos0, -151));
    r2.cigar_ops = vec![127 << 4, 24 << 4 | 4];
    r2.trail_soft_clip = 24;
    r2.end0 = pos0 + 127;
    // Enclosing reads of the reference allele get the locus called, so its evidence is reported.
    let enclosing: Vec<RawReadRecord> = (0..4)
        .map(|i| {
            let p0 = FLANK - 60 - 5 * i;
            let mut r = read(
                &window[p0..p0 + 151],
                i64::try_from(p0).unwrap_or(0),
                0x0,
                (-1, 0),
            );
            r.qname = format!("enc{i}").into_bytes();
            r
        })
        .collect();
    let units = |pair: &[&RawReadRecord]| -> Vec<u32> {
        let reads: Vec<RawReadRecord> = pair
            .iter()
            .map(|&r| r.clone())
            .chain(enclosing.clone())
            .collect();
        let c = genotype_locus(&locus, &ref_ctx, &reads, &cfg, None);
        let ev = c.read_evidence.unwrap_or_default();
        ev.iter()
            .filter(|e| e.kind == EvidenceKind::Flanking)
            .map(|e| e.units)
            .collect()
    };
    let alone = units(&[&r2]);
    assert!(alone.first().is_some_and(|&u| u > 0), "{alone:?}");
    assert_eq!(units(&[&r1, &r2]), alone);
    Ok(())
}
