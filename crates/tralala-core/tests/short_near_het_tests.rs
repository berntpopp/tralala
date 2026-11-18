//! Balanced near-equal hets must not collapse into a homozygote with a stutter tail (R47 v1, no
//! stutter: with the PCR-free slip prior at `2e-3`, SCA3 34/36 was called 36/36 and HOXA13-I
//! 14/15 15/15). Half the reads on each allele is far likelier a het than 0.002/unit stutter.
//! WS-3E: over 100 seeds neither prior (`5e-4`, `2e-3`) collapses this fixture; at 1:2 coverage
//! the collapses (9 vs 12 of 100) all had one or no enclosing read (<= 17%) on the short allele.

use tralala_core::catalog::LocusSpec;
use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::genotype::{
    GenotypeConfig, GlobalIrrPool, HeldLocusInput, LocusHarvestInput, LocusRefContext,
    RawReadRecord, ReadBag, genotype_batch_with_irr_deconv, genotype_locus,
};
use tralala_core::rng::RngStream;

type TestResult = Result<(), Box<dyn std::error::Error>>;

const FLANK: usize = 2_000;
const READ_LEN: usize = 150;
const REF_UNITS: usize = 20;

fn random_seq(len: usize, rng: &mut RngStream) -> Vec<u8> {
    (0..len)
        .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
        .collect()
}

/// `seq` with each base miscalled at 0.5% (Q25-like reads), so allele lengths blur by errors too.
fn with_errors(seq: &[u8], rng: &mut RngStream) -> Vec<u8> {
    seq.iter()
        .map(|&b| {
            if rng.below(200) == 0 {
                b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)]
            } else {
                b
            }
        })
        .collect()
}

fn read(seq: &[u8], pos0: i64, flag: u16, mate: (i64, i32)) -> RawReadRecord {
    let len = u32::try_from(seq.len()).unwrap_or(150);
    RawReadRecord {
        seq: seq.to_vec(),
        qual: vec![30; seq.len()],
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

/// Pairs every 1-40 bp (~15x per haplotype, insert 380-459 bp) over `flank + repeat + flank`;
/// reads starting inside the repeat are placed at the repeat start, as an aligner would.
fn tile(
    hap: &[u8],
    rep_bp: usize,
    (ref_rep_bp, tag): (usize, &str),
    rng: &mut RngStream,
) -> Vec<RawReadRecord> {
    let rep = (FLANK, FLANK + rep_bp);
    let to_ref = |h: usize| {
        let r = if h < rep.0 {
            h
        } else if h >= rep.1 {
            h - rep.1 + FLANK + ref_rep_bp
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
        let s1 = with_errors(&hap[h..h + READ_LEN], rng);
        let s2 = with_errors(&hap[r2s..r2s + READ_LEN], rng);
        let mut a = read(&s1, p1, 0x1 | 0x2 | 0x20 | 0x40, (p2, tlen));
        let mut b = read(&s2, p2, 0x1 | 0x2 | 0x10 | 0x80, (p1, -tlen));
        a.qname = format!("{tag}_{h}").into_bytes();
        b.qname.clone_from(&a.qname);
        out.extend([a, b]);
        h += 1 + usize::try_from(rng.below(40)).unwrap_or(0);
    }
    out
}

type Fixture = (LocusSpec, LocusRefContext, Vec<RawReadRecord>);

/// A het of `units` (`unit_seq(i)`: the `i`-th unit) under a `motif` catalog, with its reads.
fn fixture(
    motif: &str,
    unit_seq: &dyn Fn(usize) -> Vec<u8>,
    units: (usize, usize),
    seed: u64,
) -> Result<Fixture, Box<dyn std::error::Error>> {
    let allele = |n: usize| (0..n).flat_map(unit_seq).collect::<Vec<u8>>();
    let ref_rep = allele(REF_UNITS);
    let end = FLANK + ref_rep.len();
    let bed = format!("chr8\t{FLANK}\t{end}\tID=NH;MOTIFS={motif};STRUC=({motif})n\n");
    let mut locus = parse_trgt_catalog(&bed)?.remove(0);
    let mut rng = RngStream::new(seed, "NEAR_HET_FLANK");
    let (left, right) = (random_seq(FLANK, &mut rng), random_seq(FLANK, &mut rng));
    locus.start0 = FLANK as u64;
    locus.end = end as u64;
    let window = [left.as_slice(), &ref_rep, &right].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    let mut rr = RngStream::new(seed, "NEAR_HET_READS");
    let mut reads = Vec::new();
    for (n, tag) in [(units.0, "h1"), (units.1, "h2")] {
        let a = allele(n);
        let hap = [left.as_slice(), &a, &right].concat();
        reads.extend(tile(&hap, a.len(), (ref_rep.len(), tag), &mut rr));
    }
    Ok((locus, ref_ctx, reads))
}

/// Calls a het of `units` (`unit_seq(i)`: the `i`-th unit) under a `motif` catalog.
fn call(
    motif: &str,
    unit_seq: &dyn Fn(usize) -> Vec<u8>,
    units: (usize, usize),
    seed: u64,
) -> Result<Vec<u32>, Box<dyn std::error::Error>> {
    let (locus, ref_ctx, reads) = fixture(motif, unit_seq, units, seed)?;
    let c = genotype_locus(&locus, &ref_ctx, &reads, &GenotypeConfig::default(), None);
    let mut got: Vec<u32> = c.alleles.iter().map(|a| a.repcn).collect();
    got.sort_unstable();
    Ok(got)
}

fn misses(motif: &str, unit_seq: &dyn Fn(usize) -> Vec<u8>, units: (usize, usize)) -> TestResult {
    let want = vec![u32::try_from(units.0)?, u32::try_from(units.1)?];
    let mut bad = Vec::new();
    for seed in 1_u64..=10 {
        let got = call(motif, unit_seq, units, seed)?;
        if got != want {
            bad.push(format!("seed {seed}: {got:?}"));
        }
    }
    assert!(bad.is_empty(), "{motif} {units:?}: {bad:?}");
    Ok(())
}

#[test]
fn balanced_cag_34_36_het_stays_het() -> TestResult {
    misses("CAG", &|_| b"CAG".to_vec(), (34, 36))
}

/// HOXA13-I style `(NGC)n`: an alanine tract with mixed first bases.
#[test]
fn balanced_ngc_14_15_het_stays_het() -> TestResult {
    const CODONS: [&[u8]; 8] = [
        b"GGC", b"AGC", b"CGC", b"CGC", b"TGC", b"AGC", b"CGC", b"TGC",
    ];
    misses("NGC", &|i| CODONS[i % CODONS.len()].to_vec(), (14, 15))
}

/// Reads held in a [`ReadBag`] until genotyping call exactly as the plain reads do (#56).
#[test]
fn held_reads_call_like_plain_reads() -> TestResult {
    let (locus, ref_ctx, reads) = fixture("CAG", &|_| b"CAG".to_vec(), (34, 36), 3)?;
    let (cfg, pool) = (GenotypeConfig::default(), GlobalIrrPool::default());
    let plain = LocusHarvestInput {
        locus: &locus,
        ref_ctx: &ref_ctx,
        reads: &reads,
    };
    let bag = ReadBag::from(reads.clone());
    let held = HeldLocusInput {
        locus: &locus,
        ref_ctx: &ref_ctx,
        reads: &bag,
    };
    let want = genotype_batch_with_irr_deconv(&[plain], &cfg, &pool);
    let got = genotype_batch_with_irr_deconv(&[held], &cfg, &pool);
    assert_eq!(format!("{got:?}"), format!("{want:?}"));
    assert_eq!(want[0].alleles.len(), 2);
    Ok(())
}
