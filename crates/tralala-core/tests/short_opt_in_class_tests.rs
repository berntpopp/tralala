//! Opt-in (`"weight": 0`) pack classes stay callable from reads that show them (ws-17; the gate
//! itself: `genotype::opt_in` unit tests).
//!
//! Fixture: the tralala-sim `OPDM_TBC1D7` pack (sim 0076526) with its curated `CCGCYG` prefix
//! chain and the weight-0 class `pure_ccg` (empty prefix, pure `(CCG)n`).

use std::error::Error;
use std::path::PathBuf;

use tralala_core::catalog::{LocusSpec, load_pack_json};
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

/// A forward read anchored by 105 bp of 5' flank whose insert ends 0-3 bp into the repeat, then
/// reads on into a real Illumina adapter: its tail is too short to decode and the adapter tail
/// decodes as no repeat, yet it stays the locus's own flank-anchored read (a bare lower bound).
#[test]
fn adapter_read_through_read_still_counts() -> TestResult {
    let mut locus = tbc1d7()?;
    let mut rng = RngStream::new(1, "OPT_IN_FLANK");
    let (left, right) = (random_seq(FLANK, &mut rng), random_seq(FLANK, &mut rng));
    let tract = prefixed(3, 4);
    locus.start0 = FLANK as u64;
    locus.end = (FLANK + tract.len()) as u64;
    let window = [left.as_slice(), &tract, &right].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    let adapter = b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCACATCACGATCTCGTATG";
    for into in 0..=3 {
        let seq = [&left[FLANK - 105..], &tract[..into], &adapter[..46 - into]].concat();
        let pos0 = i64::try_from(FLANK - 105)?;
        let aligned = u32::try_from(105 + into)?;
        let mut r = read(&seq, pos0, 0x63, (pos0, 105 + i32::try_from(into)?));
        r.cigar_ops = vec![aligned << 4, (151 - aligned) << 4 | 4];
        r.trail_soft_clip = 151 - aligned;
        r.end0 = pos0 + i64::from(aligned);
        let c = genotype_locus(&locus, &ref_ctx, &[r], &GenotypeConfig::default(), None);
        assert_eq!(
            c.read_counts.flanking_partial, 1,
            "{into}: {:?}",
            c.read_counts
        );
    }
    Ok(())
}
