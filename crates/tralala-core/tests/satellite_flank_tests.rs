//! A reference-length locus embedded in a degenerate satellite of its own motif (`HSat3`
//! `AATGG`, WS-5M2): mates placed by the aligner in the satellite flank read as pure in-repeat
//! reads, so they must not make anchored `IRR`s, claim the motif pool, or size an expansion.

use std::error::Error;

use tralala_core::catalog::{LocusSpec, parse_trgt_catalog};
use tralala_core::genotype::{
    GenotypeConfig, GlobalIrrPool, LocusCall, LocusRefContext, RawReadRecord, genotype_locus,
};
use tralala_core::rng::RngStream;
use tralala_core::seq::canonical_motif;

type TestResult = Result<(), Box<dyn Error>>;

const FLANK: usize = 2_000;
const SAT: usize = 700;
const GAP: usize = 30;
const READ: usize = 150;
const INSERT: usize = 400;

fn random_seq(len: usize, rng: &mut RngStream) -> Vec<u8> {
    (0..len)
        .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
        .collect()
}

/// `AATGG` units with one base in `one_in` substituted (`4`: degenerate, its best read window
/// below 0.92 pure, as at the `HSat3` locus' 0.87; `200`: near-pure).
fn satellite(len: usize, one_in: u64, rng: &mut RngStream) -> Vec<u8> {
    let mut s: Vec<u8> = b"AATGG".iter().copied().cycle().take(len).collect();
    for b in &mut s {
        if rng.below(one_in) == 0 {
            *b = b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)];
        }
    }
    s
}

fn rec(qname: &str, seq: &[u8], pos0: i64, flag: u16, mate_pos0: i64) -> RawReadRecord {
    let len = i64::try_from(seq.len()).unwrap_or(0);
    RawReadRecord {
        qname: qname.as_bytes().to_vec(),
        qual: vec![37; seq.len()],
        cigar_ops: vec![u32::try_from(seq.len()).unwrap_or(0) << 4],
        seq: seq.to_vec(),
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

/// FR pairs tiling the reference-allele haplotype every `step` bp, all placed at `MAPQ` 60.
fn ref_pairs(hap: &[u8], step: usize) -> Vec<RawReadRecord> {
    let mut out = Vec::new();
    for (i, pos) in (50..hap.len() - INSERT - 50).step_by(step).enumerate() {
        let p2 = pos + INSERT - READ;
        let (a, b) = (
            i64::try_from(pos).unwrap_or(0),
            i64::try_from(p2).unwrap_or(0),
        );
        let q = format!("h{i}");
        let mut r1 = rec(&q, &hap[pos..pos + READ], a, 0x63, b);
        r1.tlen = i32::try_from(INSERT).unwrap_or(0);
        let mut r2 = rec(&q, &hap[p2..p2 + READ], b, 0x93, a);
        r2.tlen = -r1.tlen;
        out.extend([r1, r2]);
    }
    out
}

/// Low-`MAPQ` satellite reads from other copies, parked over the locus window.
fn parked_satellite_reads(rng: &mut RngStream, n: usize) -> Vec<RawReadRecord> {
    (0..n)
        .map(|i| {
            let pos = i64::try_from(FLANK - 400 + 9 * i).unwrap_or(0);
            let mut r = rec(&format!("p{i}"), &satellite(READ, 4, rng), pos, 0x1, pos);
            r.mapq = 3;
            r
        })
        .collect()
}

fn satellite_locus(one_in: u64) -> Result<(LocusSpec, LocusRefContext, Vec<u8>), Box<dyn Error>> {
    let mut rng = RngStream::new(7, "SATELLITE_FLANK");
    // A unique 30 bp junction each side, as at the HSat3 locus (`..GGACTCGAGAGG..`).
    let (far_l, sat_l, gap_l) = (
        random_seq(FLANK - SAT - GAP, &mut rng),
        satellite(SAT, one_in, &mut rng),
        random_seq(GAP, &mut rng),
    );
    let left = [far_l, sat_l, gap_l].concat();
    let right = [
        random_seq(GAP, &mut rng),
        satellite(SAT, one_in, &mut rng),
        random_seq(FLANK - SAT - GAP, &mut rng),
    ]
    .concat();
    let hap = [left.as_slice(), &b"AATGG".repeat(4), &right].concat();
    let cat = format!(
        "chr1\t{FLANK}\t{}\tID=SAT;MOTIFS=AATGG;STRUC=(AATGG)n\n",
        FLANK + 20
    );
    let locus = parse_trgt_catalog(&cat)?.remove(0);
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &hap)?;
    Ok((locus, ref_ctx, hap))
}

fn call_with_pool(
    reads: &[RawReadRecord],
    (cfg, one_in): (&GenotypeConfig, u64),
) -> Result<LocusCall, Box<dyn Error>> {
    let (locus, ref_ctx, _) = satellite_locus(one_in)?;
    let mut pool = GlobalIrrPool::default();
    pool.counts_by_motif
        .insert(canonical_motif(b"AATGG"), 2_000);
    Ok(genotype_locus(&locus, &ref_ctx, reads, cfg, Some(&pool)))
}

#[test]
fn satellite_flank_mates_do_not_make_a_reference_locus_an_expansion() -> TestResult {
    let (_, _, hap) = satellite_locus(4)?;
    let mut reads = ref_pairs(&hap, 9);
    reads.extend(parked_satellite_reads(&mut RngStream::new(8, "PARKED"), 60));
    let call = call_with_pool(&reads, (&GenotypeConfig::default(), 4))?;
    let repcn: Vec<u32> = call.alleles.iter().map(|a| a.repcn).collect();
    assert_eq!(repcn, vec![4, 4], "GQ {}", call.gq);
    assert!(!call.str_flags.iter().any(|f| f == "SATELLITE_FLANK"));
    Ok(())
}

#[test]
fn satellite_gate_off_restores_the_legacy_pool_claim() -> TestResult {
    let (_, _, hap) = satellite_locus(4)?;
    let reads = ref_pairs(&hap, 9);
    let mut cfg = GenotypeConfig::default();
    cfg.short_model.sink_gate.satellite_flank.enabled = false;
    // The satellite's own mates fit the flank where they are aligned: no anchored IRRs (ws-10a).
    let call = call_with_pool(&reads, (&cfg, 4))?;
    let max_bp = call.alleles.iter().map(|a| a.allele_bp).max().unwrap_or(0);
    assert!(max_bp < 100, "flank-placed mates size nothing: {max_bp} bp");
    cfg.short_model.irr_robust.flank_mate_err_ratio = 0.0;
    let call = call_with_pool(&reads, (&cfg, 4))?;
    let max_bp = call.alleles.iter().map(|a| a.allele_bp).max().unwrap_or(0);
    assert!(max_bp > 1_000, "legacy model claims the pool: {max_bp} bp");
    Ok(())
}

/// A near-pure flank (one base in 200 substituted) leaves no read purer than it by the margin:
/// every `IRR` is dropped, so the call is flagged rather than passed at reference length.
#[test]
fn irr_blind_satellite_locus_is_always_flagged() -> TestResult {
    let (_, _, hap) = satellite_locus(200)?;
    let call = call_with_pool(&ref_pairs(&hap, 9), (&GenotypeConfig::default(), 200))?;
    assert!(
        call.str_flags.iter().any(|f| f == "SATELLITE_FLANK"),
        "{:?}",
        call.str_flags
    );
    assert!(call.gq <= 10, "GQ {}", call.gq);
    Ok(())
}

/// FASTQ-baited input has no locus contig (every read unplaced), so the read gate is off; the
/// call at a satellite locus must still be flagged (here the legacy pool claim sizes it).
#[test]
fn satellite_locus_without_a_contig_is_still_flagged() -> TestResult {
    let (_, _, hap) = satellite_locus(4)?;
    let mut reads = ref_pairs(&hap, 9);
    for r in &mut reads {
        (r.ref_id, r.pos0, r.end0, r.next_ref_id, r.next_pos0, r.mapq) = (-1, -1, -1, -1, -1, 0);
        r.flag |= 0x4 | 0x8;
        r.cigar_ops.clear();
    }
    let call = call_with_pool(&reads, (&GenotypeConfig::default(), 4))?;
    assert!(
        call.str_flags.iter().any(|f| f == "SATELLITE_FLANK"),
        "{:?} {:?}",
        call.str_flags,
        call.alleles
    );
    Ok(())
}
