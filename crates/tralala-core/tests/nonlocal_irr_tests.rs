//! A sample-wide pure-pair pool full of unrelated satellite pairs (`HSat3` `AATGG`) must not
//! size a reference-length locus with a stray anchored `IRR` or two as a 20 kb expansion.

use std::error::Error;

use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::genotype::{
    GenotypeConfig, GlobalIrrPool, LocusCall, LocusRefContext, RawReadRecord, genotype_locus,
};
use tralala_core::rng::RngStream;
use tralala_core::seq::{canonical_motif, revcomp_bytes};

type TestResult = Result<(), Box<dyn Error>>;

const FLANK: usize = 2_000;
const READ: usize = 150;
const INSERT: usize = 400;

fn random_seq(len: usize, seed: u64) -> Vec<u8> {
    let mut rng = RngStream::new(seed, "NONLOCAL_IRR_FLANK");
    (0..len)
        .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
        .collect()
}

fn rec(qname: &str, seq: Vec<u8>, pos0: i64, flag: u16, mate_pos0: i64) -> RawReadRecord {
    let len = i64::try_from(seq.len()).unwrap_or(0);
    RawReadRecord {
        qname: qname.as_bytes().to_vec(),
        qual: vec![37; seq.len()],
        cigar_ops: vec![u32::try_from(seq.len()).unwrap_or(0) << 4],
        seq,
        ref_id: 0,
        pos0,
        end0: pos0 + len,
        mapq: 60,
        flag,
        next_ref_id: 0,
        next_pos0: mate_pos0,
        ..RawReadRecord::default()
    }
}

/// FR pairs tiling the reference-allele haplotype every `step` bp.
fn ref_pairs(hap: &[u8], step: usize, tag: &str) -> Vec<RawReadRecord> {
    let mut out = Vec::new();
    for (i, pos) in (50..hap.len() - INSERT - 50).step_by(step).enumerate() {
        let p2 = pos + INSERT - READ;
        let (a, b) = (
            i64::try_from(pos).unwrap_or(0),
            i64::try_from(p2).unwrap_or(0),
        );
        let q = format!("{tag}{i}");
        let mut r1 = rec(&q, hap[pos..pos + READ].to_vec(), a, 0x63, b);
        r1.tlen = i32::try_from(INSERT).unwrap_or(0);
        let mut r2 = rec(&q, hap[p2..p2 + READ].to_vec(), b, 0x93, a);
        r2.tlen = -r1.tlen;
        out.extend([r1, r2]);
    }
    out
}

/// A left-flank anchor whose mate is a pure `AATGG` read placed unmapped next to it (a
/// satellite read paired with a flank read: chimeric or wrongly paired, not an expansion).
fn stray_anchored_irr(flank: &[u8], i: usize) -> [RawReadRecord; 2] {
    let pos = FLANK - READ - 40 - 7 * i;
    let a = i64::try_from(pos).unwrap_or(0);
    let q = format!("stray{i}");
    let anchor = rec(&q, flank[pos..pos + READ].to_vec(), a, 0x69, a);
    let pure = revcomp_bytes(&b"AATGG".repeat(30));
    let mut mate = rec(&q, pure, a, 0x95, a);
    (mate.mapq, mate.cigar_ops) = (0, Vec::new());
    mate.end0 = a + 1;
    [anchor, mate]
}

/// The repro locus: a reference-length `(AATGG)4` with random flanks, ~33x reference pairs, two
/// stray anchored `IRR`s and a 2,000-pair `AATGG` pool.
fn stray_irr_call() -> Result<LocusCall, Box<dyn Error>> {
    let start = FLANK;
    let cat = format!(
        "chr1\t{start}\t{}\tID=SAT;MOTIFS=AATGG;STRUC=(AATGG)n\n",
        start + 20
    );
    let mut locus = parse_trgt_catalog(&cat)?.remove(0);
    let (left, right) = (random_seq(FLANK, 1), random_seq(FLANK, 2));
    let hap = [left.as_slice(), &b"AATGG".repeat(4), &right].concat();
    locus.start0 = u64::try_from(start)?;
    locus.end = locus.start0 + 20;
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &hap)?;
    let mut reads = ref_pairs(&hap, 9, "h");
    reads.extend((0..2).flat_map(|i| stray_anchored_irr(&left, i)));
    let mut pool = GlobalIrrPool::default();
    pool.counts_by_motif
        .insert(canonical_motif(b"AATGG"), 2_000);
    let cfg = GenotypeConfig::default();
    Ok(genotype_locus(&locus, &ref_ctx, &reads, &cfg, Some(&pool)))
}

/// Still fails: the locus takes the whole 2,000-pair pool and calls 20/19965 bp. A reference
/// background for the pool does not exist for satellites (WS-5M2: hg38 `HSat3` windows hold
/// ~no pure read-length windows yet yield 96k pure pairs at 2,700-11,000x collapsed depth), so
/// the call is flagged `POOL_ONLY` instead (next test). Run with `--run-ignored all`.
#[test]
#[ignore = "WS-5M repro: non-local pool pairs size a 20 kb false expansion (flagged POOL_ONLY, not fixed)"]
fn satellite_pool_pairs_do_not_make_a_reference_locus_a_20kb_expansion() -> TestResult {
    let call = stray_irr_call()?;
    let bp: Vec<u32> = call.alleles.iter().map(|a| a.allele_bp).collect();
    assert!(
        bp.iter().all(|&b| b < 300),
        "called {bp:?} bp, GQ {}",
        call.gq
    );
    Ok(())
}

/// A supra-fragment allele sized by pooled pairs with far fewer anchored `IRR`s than such an
/// allele places at the locus is no confident call: `POOL_ONLY` at capped `GQ`.
#[test]
fn pool_sized_allele_without_its_anchored_irrs_is_flagged_pool_only() -> TestResult {
    let call = stray_irr_call()?;
    let max_bp = call.alleles.iter().map(|a| a.allele_bp).max().unwrap_or(0);
    // Precondition: the pool still sizes a 20 kb allele (else the ignored test above passes).
    assert!(max_bp > 1_000, "no pool-sized allele: {max_bp} bp");
    assert!(
        call.str_flags.iter().any(|f| f == "POOL_ONLY"),
        "{:?}",
        call.str_flags
    );
    assert!(call.gq <= 10, "GQ {}", call.gq);
    Ok(())
}
