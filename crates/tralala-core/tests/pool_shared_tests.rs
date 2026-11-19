//! `POOL_SHARED` (ws-8b): two pure `GAA` loci whose long alleles both rest on the one `GAA`
//! pool split it arbitrarily, so both are flagged and each long-allele `REPCI` runs from the
//! locus's own reads to the whole pool. One expanded locus beside an enclosed one is no such
//! case: no flag, and the expanded locus takes the whole pool.

use std::error::Error;

use tralala_core::catalog::{LocusSpec, parse_trgt_catalog};
use tralala_core::genotype::{
    GenotypeConfig, GlobalIrrPool, LocusCall, LocusHarvestInput, LocusRefContext, RawReadRecord,
    genotype_batch_with_irr_deconv,
};
use tralala_core::rng::RngStream;
use tralala_core::seq::canonical_motif;
use tralala_core::vcf::write_vcf;

type TestResult = Result<(), Box<dyn Error>>;

const FLANK: usize = 1_500;
const READ: usize = 150;
const REF_UNITS: usize = 20;
const FLAG: &str = "POOL_SHARED";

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

/// Reference position of haplotype offset `h` (`None` inside the repeat `[FLANK, re)`).
fn place(h: usize, len: usize, re: usize) -> Option<i64> {
    let ref_end = FLANK + 3 * REF_UNITS;
    let to = |x: usize| i64::try_from(x).ok();
    if h < FLANK {
        to(h)
    } else if h >= re {
        to(ref_end + h - re)
    } else if h + len > re {
        to(ref_end.saturating_sub(re - h))
    } else {
        None
    }
}

/// 33x uniform FR pairs (inserts 380-460) over one haplotype; both-pure pairs go to the pool,
/// or with `local` are mapped at the repeat start (the locus's own local pure pairs).
fn tile(
    hap: &[u8],
    (units, local): (usize, bool),
    tag: &str,
    rng: &mut RngStream,
) -> (Vec<RawReadRecord>, u32) {
    let (mut reads, mut pool) = (Vec::new(), 0);
    let re = FLANK + 3 * units;
    for i in 0..(33 * hap.len()).div_euclid(600) {
        let ins = 380 + usize::try_from(rng.below(80)).unwrap_or(0);
        let start =
            usize::try_from(rng.below(u64::try_from(hap.len() - ins).unwrap_or(1))).unwrap_or(0);
        let (pa, pb) = (place(start, READ, re), place(start + ins - READ, READ, re));
        let at = i64::try_from(FLANK).ok();
        let (pa, pb) = match (pa, pb) {
            (None, None) if local => (at, at),
            (None, None) => {
                pool += 1;
                continue;
            }
            placed => placed,
        };
        let q = format!("{tag}{units}_{i}");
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

struct Locus {
    spec: LocusSpec,
    ref_ctx: LocusRefContext,
    reads: Vec<RawReadRecord>,
}

/// A `GAA` locus with alleles `units` (reference 20); returns it and its pure pairs.
fn locus(
    id: &str,
    (units, local): ([usize; 2], bool),
    seed: u64,
) -> Result<(Locus, u32), Box<dyn Error>> {
    let mut rng = RngStream::new(seed, "POOL_SHARED");
    let (left, right) = (random_seq(FLANK, &mut rng), random_seq(FLANK, &mut rng));
    let end = FLANK + 3 * REF_UNITS;
    let cat = format!("chr1\t{FLANK}\t{end}\tID={id};MOTIFS=GAA;STRUC=(GAA)n\n");
    let spec = parse_trgt_catalog(&cat)?.remove(0);
    let hap = |n: usize| [left.as_slice(), &b"GAA".repeat(n), &right].concat();
    let ref_ctx = LocusRefContext::from_window(&spec, 0, &hap(REF_UNITS))?;
    let (mut reads, mut pool) = (Vec::new(), 0);
    for u in units {
        let (r, p) = tile(&hap(u), (u, local), id, &mut rng);
        reads.extend(r);
        pool += p;
    }
    Ok((
        Locus {
            spec,
            ref_ctx,
            reads,
        },
        pool,
    ))
}

fn call_pair(a: [usize; 2], b: [usize; 2]) -> Result<(Vec<LocusCall>, u32), Box<dyn Error>> {
    call_pair_local((a, false), b, &GenotypeConfig::default())
}

/// `a.1`: locus A's pure pairs are mapped at A (local), not pooled.
fn call_pair_local(
    a: ([usize; 2], bool),
    b: [usize; 2],
    cfg: &GenotypeConfig,
) -> Result<(Vec<LocusCall>, u32), Box<dyn Error>> {
    let (la, pa) = locus("A", a, 3)?;
    let (lb, pb) = locus("B", (b, false), 5)?;
    let mut pool = GlobalIrrPool::default();
    pool.counts_by_motif
        .insert(canonical_motif(b"GAA"), pa + pb);
    pool.capture_efficiency = 1.0;
    let inputs: Vec<LocusHarvestInput<'_>> = [&la, &lb]
        .iter()
        .map(|l| LocusHarvestInput {
            locus: &l.spec,
            ref_ctx: &l.ref_ctx,
            reads: &l.reads,
        })
        .collect();
    let calls = genotype_batch_with_irr_deconv(&inputs, cfg, &pool);
    Ok((calls, pa + pb))
}

fn flagged(c: &LocusCall) -> bool {
    c.str_flags.iter().any(|f| f == FLAG)
}

/// Converse (sim multi3 ml1-4 / ml9-12): the enclosed locus pins its alleles, so no flag on
/// either and the expanded locus takes every pooled pair.
#[test]
fn expanded_beside_enclosed_takes_the_whole_pool_unflagged() -> TestResult {
    let (calls, pool) = call_pair([20, 300], [19, 25])?;
    assert!(!flagged(&calls[0]) && !flagged(&calls[1]), "{calls:?}");
    assert_eq!(
        calls[1].read_counts.paired_irr, 0,
        "{:?}",
        calls[1].read_counts
    );
    // ponytail: evidence counts a pair or so more than the pool (local pairs); none go to B.
    assert!(
        calls[0].read_counts.paired_irr >= pool,
        "{:?}",
        calls[0].read_counts
    );
    Ok(())
}

/// Two pool-sized `GAA` expansions: both flagged, each long-allele `REPCI` holds its truth.
#[test]
fn two_pool_sized_expansions_are_flagged_with_honest_cis() -> TestResult {
    let (calls, _) = call_pair([20, 300], [20, 250])?;
    for (c, truth) in calls.iter().zip([300, 250]) {
        let long = c.alleles.iter().max_by_key(|a| a.allele_bp);
        let ci = long.map(|a| (a.ci_lo, a.ci_hi));
        assert!(flagged(c), "{} {ci:?} {:?}", c.locus_id, c.read_counts);
        assert!(
            ci.is_some_and(|(lo, hi)| lo <= truth && truth <= hi),
            "{} truth {truth} CI {ci:?}",
            c.locus_id
        );
    }
    Ok(())
}

/// Sim multi3 edge: a 102-unit (306 bp) allele is past the read length but spanned by pairs,
/// so it is pinned and the expanded locus beside it is not flagged.
#[test]
fn spanned_supra_read_allele_pins_its_locus() -> TestResult {
    let (calls, _) = call_pair([20, 300], [19, 102])?;
    let seen: Vec<_> = calls.iter().map(|c| (&c.alleles, &c.str_flags)).collect();
    assert!(!flagged(&calls[0]) && !flagged(&calls[1]), "{seen:?}");
    Ok(())
}

/// Review 1: A's pure pairs map back to A, so its own-read bound keeps them and its long
/// allele's `ci_lo` stays near its length, not near the read length.
#[test]
fn own_local_pairs_hold_the_lower_bound() -> TestResult {
    let cfg = GenotypeConfig::default();
    let (calls, _) = call_pair_local(([20, 300], true), [20, 250], &cfg)?;
    let long = calls[0].alleles.iter().max_by_key(|a| a.allele_bp);
    let lo = long.map_or(0, |a| a.ci_lo);
    let a = &calls[0];
    assert!(
        lo > 150,
        "A ci_lo {lo}: {:?} {:?}",
        a.alleles,
        a.read_counts
    );
    Ok(())
}

/// Review 2: both alleles of a biallelic expansion past the read length are widened past
/// their flag-off `REPCI`, and hold their truth.
#[test]
fn every_supra_read_allele_is_widened() -> TestResult {
    let on = GenotypeConfig::default();
    let mut off = on;
    off.short_model.sink_gate.pool_shared.enabled = false;
    let (calls, _) = call_pair_local(([200, 300], false), [20, 250], &on)?;
    let (base, _) = call_pair_local(([200, 300], false), [20, 250], &off)?;
    let a = &calls[0];
    assert!(flagged(a), "{:?}", a.alleles);
    let pairs = a.alleles.iter().zip(&base[0].alleles).zip([200, 300]);
    for ((allele, was), truth) in pairs {
        let ci = (allele.ci_lo, allele.ci_hi);
        let wider = ci.1 - ci.0 > was.ci_hi - was.ci_lo;
        assert!(
            wider && ci.0 <= truth && truth <= ci.1,
            "truth {truth} {ci:?} was {was:?}"
        );
    }
    Ok(())
}

/// Review 3: the library `VCF` writer declares `PoolShared` exactly when a call carries it.
#[test]
fn library_vcf_declares_pool_shared_when_used() -> TestResult {
    for (b, want) in [([20, 250], true), ([19, 25], false)] {
        let (calls, _) = call_pair([20, 300], b)?;
        let mut out = Vec::new();
        write_vcf(&mut out, "S", &[("chr1".to_owned(), 10_000)], &calls)?;
        let vcf = String::from_utf8(out)?;
        let used = vcf
            .lines()
            .any(|l| !l.starts_with('#') && l.contains("PoolShared"));
        assert_eq!(used, want, "{b:?}");
        assert_eq!(vcf.contains("##FILTER=<ID=PoolShared,"), want, "{b:?}");
    }
    Ok(())
}
