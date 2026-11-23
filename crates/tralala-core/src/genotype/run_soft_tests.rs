//! ws-46c end to end: `(TG)14` before a periodic flank run `(AG)13`, single 150 bp reads. A hom
//! flank SNV that turns the run's first unit into the motif reads `(TG)15(AG)12`: a read ending
//! inside the run fits 15 exactly and 14 with one substitution, so only reads past the run tell.

use std::collections::BTreeMap;

use crate::catalog::parse_trgt_catalog;
use crate::genotype::GenotypeConfig;
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::short::{AllocatedIrrEvidence, genotype_short_locus};
use crate::genotype::types::{LocusJob, LocusRefContext, RawReadRecord};
use crate::rng::RngStream;

type TestResult = Result<(), Box<dyn std::error::Error>>;

const FLANK: usize = 400;
const READ: usize = 150;

fn random(rng: &mut RngStream, n: usize) -> Vec<u8> {
    (0..n)
        .map(|_| b"ACT"[usize::try_from(rng.below(3)).unwrap_or(0)])
        .collect()
}

/// Unpaired forward 150 bp reads of `hap` ending at each of `ends`.
fn reads(hap: &[u8], ends: &[usize]) -> Vec<RawReadRecord> {
    ends.iter()
        .enumerate()
        .map(|(i, &e)| RawReadRecord {
            qname: format!("r{i}").into_bytes(),
            seq: hap.get(e - READ..e).unwrap_or_default().to_vec(),
            qual: vec![37; READ],
            pos0: i64::try_from(e - READ).unwrap_or(0),
            end0: i64::try_from(e).unwrap_or(0),
            mapq: 60,
            flag: 0,
            cigar_ops: vec![u32::try_from(READ).unwrap_or(150) << 4],
            ..RawReadRecord::default()
        })
        .collect()
}

/// The called counts of a sample carrying `units` of `TG` then `run` of `AG` (the flank run's
/// reference is 13), read by `in_run` reads ending inside the run and `past` reads past it;
/// `mirror`: every sequence reversed, the run in the left flank (`(GA)n(GT)n`).
fn call(
    mirror: bool,
    units: usize,
    run: usize,
    (in_run, past): (usize, usize),
) -> Result<Vec<u32>, Box<dyn std::error::Error>> {
    let mut rng = RngStream::new(46, "WS46C_RUN_SOFT");
    let (left, tail) = (random(&mut rng, FLANK), random(&mut rng, FLANK));
    let mut window = [&left[..], &b"TG".repeat(14), &b"AG".repeat(13), &tail].concat();
    let mut hap = [&left[..], &b"TG".repeat(units), &b"AG".repeat(run), &tail].concat();
    let (w, motif) = (window.len(), if mirror { "GT" } else { "TG" });
    let start = if mirror { w - FLANK - 28 } else { FLANK };
    let bed = format!(
        "chr1\t{start}\t{}\tID=T;MOTIFS={motif};STRUC=({motif})n\n",
        start + 28
    );
    let locus = parse_trgt_catalog(&bed)?.remove(0);
    let run_start = FLANK + 2 * units;
    let run_end = run_start + 2 * run;
    let ends: Vec<usize> = (0..in_run)
        .map(|i| run_end - 1 - i % 10)
        .chain((0..past).map(|i| run_end + 40 + 7 * i))
        .map(|e| if mirror { w - e + READ } else { e })
        .collect();
    if mirror {
        window.reverse();
        hap.reverse();
    }
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    let reads = reads(&hap, &ends);
    let cfg = GenotypeConfig::default();
    let profile = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &cfg);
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
    let alloc = AllocatedIrrEvidence {
        extra_counts: BTreeMap::new(),
        capture_efficiency: 1.0,
    };
    let c = genotype_short_locus(&job, &profile, &alloc, None);
    Ok(c.alleles.iter().map(|a| a.repcn).collect())
}

/// tgedge2 right-flank rows: most reads end inside the run and count 15 hard (false het 14/15);
/// the few that see past it read 14 + the SNV and decide.
#[test]
fn reads_ending_in_the_run_leave_the_count_to_reads_past_it() -> TestResult {
    for mirror in [false, true] {
        assert_eq!(call(mirror, 15, 12, (16, 4))?, [14, 14], "mirror {mirror}");
    }
    Ok(())
}

/// A real one-unit expansion beside the run keeps its evidence: `(TG)15(AG)13` reads in the run
/// fit 15, and the reads past the run agree.
#[test]
fn a_real_extra_unit_beside_the_run_still_calls_15() -> TestResult {
    for mirror in [false, true] {
        assert_eq!(call(mirror, 15, 13, (16, 4))?, [15, 15], "mirror {mirror}");
        assert_eq!(call(mirror, 14, 13, (16, 4))?, [14, 14], "mirror {mirror}");
    }
    Ok(())
}
