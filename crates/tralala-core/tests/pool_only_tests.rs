//! `POOL_ONLY` must flag a pool-sized allele only when its locus lacks the anchored `IRR`s a
//! long allele places there: a true anchored `CGG` 30/300 expansion is never flagged, whether at
//! 33x, at 6000x (thinned to `max_short_templates`) or with 30 % in-repeat capture.

use std::error::Error;

use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::genotype::{
    GenotypeConfig, GlobalIrrPool, LocusCall, LocusRefContext, RawReadRecord, genotype_locus,
};
use tralala_core::rng::RngStream;
use tralala_core::seq::canonical_motif;

type TestResult = Result<(), Box<dyn Error>>;

const FLANK: usize = 1_500;
const READ: usize = 150;

struct Sim {
    depth: u64,
    insert: (u64, u64),
    keep_irr: f64,
}

fn random_seq(len: usize, rng: &mut RngStream) -> Vec<u8> {
    (0..len)
        .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
        .collect()
}

fn read(qname: &str, seq: &[u8], pos0: Option<i64>, flag: u16) -> RawReadRecord {
    let len = i64::try_from(seq.len()).unwrap_or(0);
    let mut r = RawReadRecord {
        qname: qname.as_bytes().to_vec(),
        seq: seq.to_vec(),
        qual: vec![35; seq.len()],
        ref_id: 0,
        pos0: pos0.unwrap_or(-1),
        end0: pos0.map_or(-1, |p| p + len),
        mapq: 60,
        flag,
        cigar_ops: vec![u32::try_from(seq.len()).unwrap_or(0) << 4],
        ..RawReadRecord::default()
    };
    if pos0.is_none() {
        (r.ref_id, r.mapq, r.flag) = (-1, 0, flag | 0x4);
        r.cigar_ops.clear();
    }
    r
}

/// Reference position of haplotype offset `h` (`None` inside the repeat `[rs, re)`); a read is
/// placed by its first base outside the repeat, a pure one is unmapped.
fn place(h: usize, len: usize, (rs, re, ref_end): (usize, usize, usize)) -> Option<i64> {
    let to = |x: usize| i64::try_from(x).ok();
    if h < rs {
        to(h)
    } else if h >= re {
        to(ref_end + h - re)
    } else if h + len > re {
        to(ref_end.saturating_sub(re - h))
    } else {
        None
    }
}

/// Uniform-start FR pairs over one haplotype; both-pure pairs are counted as unplaced pool pairs.
fn tile(
    hap: &[u8],
    rep: (usize, usize),
    sim: &Sim,
    rng: &mut RngStream,
) -> (Vec<RawReadRecord>, u32) {
    let (mut reads, mut pool) = (Vec::new(), 0);
    // Per haplotype depth / 2, two reads per template.
    let n = (sim.depth * u64::try_from(hap.len()).unwrap_or(0)).div_euclid(4 * 150);
    let span = (rep.0, rep.1, FLANK + 90);
    for i in 0..n {
        let ins =
            usize::try_from(sim.insert.0 + rng.below(sim.insert.1 - sim.insert.0)).unwrap_or(400);
        let start =
            usize::try_from(rng.below(u64::try_from(hap.len() - ins).unwrap_or(1))).unwrap_or(0);
        let (pa, pb) = (
            place(start, READ, span),
            place(start + ins - READ, READ, span),
        );
        if (pa.is_none() || pb.is_none()) && rng.unit_f64() > sim.keep_irr {
            continue;
        }
        if pa.is_none() && pb.is_none() {
            pool += 1;
            continue;
        }
        let q = format!("t{}_{i}", rep.1);
        let (p1, p2) = (pa.or(pb), pb.or(pa));
        let mut r1 = read(&q, &hap[start..start + READ], pa, 0x61);
        let mut r2 = read(&q, &hap[start + ins - READ..start + ins], pb, 0x91);
        (r1.next_pos0, r2.next_pos0) = (p2.unwrap_or(-1), p1.unwrap_or(-1));
        if pa.is_some() && pb.is_some() {
            r1.tlen = i32::try_from(r2.end0 - r1.pos0).unwrap_or(0);
            r2.tlen = -r1.tlen;
        }
        (r1.pos0, r2.pos0) = (p1.unwrap_or(-1), p2.unwrap_or(-1));
        for (r, mate_unmapped) in [(&mut r1, pb.is_none()), (&mut r2, pa.is_none())] {
            if r.is_unmapped() {
                (r.ref_id, r.end0) = (0, r.pos0 + 1);
            }
            if mate_unmapped {
                r.flag |= 0x8;
            }
        }
        reads.extend([r1, r2]);
    }
    (reads, pool)
}

fn call_cgg_30_300(sim: &Sim, cfg: &GenotypeConfig) -> Result<LocusCall, Box<dyn Error>> {
    let mut rng = RngStream::new(11, "POOL_ONLY_TRUE_EXP");
    let (left, right) = (random_seq(FLANK, &mut rng), random_seq(FLANK, &mut rng));
    let cat = format!(
        "chr1\t{FLANK}\t{}\tID=FMR1;MOTIFS=CGG;STRUC=(CGG)n\n",
        FLANK + 90
    );
    let locus = parse_trgt_catalog(&cat)?.remove(0);
    let ref_hap = [left.as_slice(), &b"CGG".repeat(30), &right].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &ref_hap)?;
    let exp_hap = [left.as_slice(), &b"CGG".repeat(300), &right].concat();
    let (mut reads, _) = tile(&ref_hap, (FLANK, FLANK + 90), sim, &mut rng);
    let (exp_reads, pooled) = tile(&exp_hap, (FLANK, FLANK + 900), sim, &mut rng);
    reads.extend(exp_reads);
    let mut pool = GlobalIrrPool::default();
    pool.counts_by_motif.insert(canonical_motif(b"CGG"), pooled);
    pool.capture_efficiency = sim.keep_irr;
    Ok(genotype_locus(&locus, &ref_ctx, &reads, cfg, Some(&pool)))
}

fn assert_long_and_not_pool_only(sim: &Sim) -> TestResult {
    let call = call_cgg_30_300(sim, &GenotypeConfig::default())?;
    let max_bp = call.alleles.iter().map(|a| a.allele_bp).max().unwrap_or(0);
    assert!(
        max_bp > 500,
        "expansion not called: {max_bp} bp {:?}",
        call.read_counts
    );
    assert!(
        !call.str_flags.iter().any(|f| f == "POOL_ONLY"),
        "true anchored expansion flagged POOL_ONLY: {max_bp} bp {:?}",
        call.read_counts
    );
    Ok(())
}

#[test]
fn true_expansion_at_33x_is_not_pool_only() -> TestResult {
    assert_long_and_not_pool_only(&Sim {
        depth: 33,
        insert: (380, 460),
        keep_irr: 1.0,
    })
}

#[test]
fn thinned_true_expansion_at_6000x_is_not_pool_only() -> TestResult {
    assert_long_and_not_pool_only(&Sim {
        depth: 6_000,
        insert: (380, 460),
        keep_irr: 1.0,
    })
}

#[test]
fn low_capture_true_expansion_is_not_pool_only() -> TestResult {
    assert_long_and_not_pool_only(&Sim {
        depth: 33,
        insert: (450, 550),
        keep_irr: 0.3,
    })
}

/// `in_repeat_depth`: `gc_bins` scales the expected pure pairs by the unit's `GC`-bin `eta` (a
/// low `eta` sizes a longer allele from the same pooled pairs); `off` is the default call.
#[test]
fn in_repeat_depth_gc_bins_scales_pool_sized_allele() -> TestResult {
    use tralala_core::genotype::in_repeat_depth::InRepeatDepthMode;
    let sim = Sim {
        depth: 33,
        insert: (380, 460),
        keep_irr: 1.0,
    };
    let longest = |c: &LocusCall| c.alleles.iter().map(|a| a.allele_bp).max().unwrap_or(0);
    let base = call_cgg_30_300(&sim, &GenotypeConfig::default())?;
    let mut cfg = GenotypeConfig::default();
    cfg.short_model.sink_gate.in_repeat_depth.eta_per_bin = [0.5; 4];
    assert_eq!(
        call_cgg_30_300(&sim, &cfg)?,
        base,
        "off ignores eta_per_bin"
    );
    cfg.short_model.sink_gate.in_repeat_depth.mode = InRepeatDepthMode::GcBins;
    let half = call_cgg_30_300(&sim, &cfg)?;
    assert!(
        4 * longest(&half) > 5 * longest(&base),
        "{} vs {}",
        longest(&half),
        longest(&base)
    );
    Ok(())
}
