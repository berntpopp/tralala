//! Mosaic convention (WS-3F): `GT` is the majority genotype; an expanded minority allele held by
//! a small share of the molecules goes to `INFO/MOSAIC_REPCN` / `MOSAIC_FRAC`, not into `GT`.

use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::genotype::{
    GenotypeConfig, LocusCall, LocusRefContext, RawReadRecord, genotype_locus,
};
use tralala_core::rng::RngStream;
use tralala_core::vcf::{write_json_report, write_vcf};

type TestResult = Result<(), Box<dyn std::error::Error>>;

const FLANK: usize = 2_000;
const READ_LEN: usize = 150;
const REF_UNITS: usize = 19;
const UNIT: &[u8] = b"CAG";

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

/// Error-free pairs (1–10 bp steps, insert 380–459 bp, ~55x per copy) over one haplotype of
/// `units`, each kept with probability `keep_per_mille / 1000`; reads starting inside the repeat
/// are placed at the repeat start, as an aligner would.
fn tile(
    flanks: (&[u8], &[u8]),
    (units, keep_per_mille): (usize, u64),
    tag: &str,
    rng: &mut RngStream,
) -> Vec<RawReadRecord> {
    let hap = [flanks.0, &UNIT.repeat(units), flanks.1].concat();
    let rep = (FLANK, FLANK + UNIT.len() * units);
    let to_ref = |h: usize| {
        let r = if h < rep.0 {
            h
        } else if h >= rep.1 {
            h - rep.1 + FLANK + UNIT.len() * REF_UNITS
        } else {
            rep.0
        };
        i64::try_from(r).unwrap_or(0)
    };
    let mut out = Vec::new();
    let mut h = 200_usize;
    while h + 460 < hap.len() - 200 {
        let ins = 380 + usize::try_from(rng.below(80)).unwrap_or(0);
        let keep = rng.below(1_000) < keep_per_mille;
        let r2s = h + ins - READ_LEN;
        let (p1, p2) = (to_ref(h), to_ref(r2s));
        let tlen = i32::try_from(p2 + 150 - p1).unwrap_or(400);
        let mut a = read(&hap[h..h + READ_LEN], p1, 0x63, (p2, tlen));
        let mut b = read(&hap[r2s..r2s + READ_LEN], p2, 0x93, (p1, -tlen));
        a.qname = format!("{tag}_{h}").into_bytes();
        b.qname.clone_from(&a.qname);
        if keep {
            out.extend([a, b]);
        }
        h += 1 + usize::try_from(rng.below(10)).unwrap_or(0);
    }
    out
}

/// Calls a sample of copy 1 at `units.0` and copy 2 at `units.1`, a `per_mille` share of whose
/// molecules carry `units.2` instead.
fn call(
    units: (usize, usize, usize),
    per_mille: u64,
    seed: u64,
) -> Result<LocusCall, Box<dyn std::error::Error>> {
    let end = FLANK + UNIT.len() * REF_UNITS;
    let bed = format!("chr19\t{FLANK}\t{end}\tID=MOS;MOTIFS=CAG;STRUC=(CAG)n\n");
    let mut locus = parse_trgt_catalog(&bed)?.remove(0);
    let mut rng = RngStream::new(seed, "tralala-caller/1\0");
    let (left, right) = (random_seq(FLANK, &mut rng), random_seq(FLANK, &mut rng));
    locus.start0 = FLANK as u64;
    locus.end = end as u64;
    let window = [left.as_slice(), &UNIT.repeat(REF_UNITS), &right].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    let mut rr = RngStream::new(seed, "MOSAIC_READS");
    let fl = (left.as_slice(), right.as_slice());
    let mut reads = tile(fl, (units.0, 1_000), "c1", &mut rr);
    reads.extend(tile(fl, (units.1, 1_000 - per_mille), "c2", &mut rr));
    reads.extend(tile(fl, (units.2, per_mille), "c2m", &mut rr));
    Ok(genotype_locus(
        &locus,
        &ref_ctx,
        &reads,
        &GenotypeConfig::default(),
        None,
    ))
}

fn repcns(c: &LocusCall) -> Vec<u32> {
    c.alleles.iter().map(|a| a.repcn).collect()
}

#[test]
fn ten_percent_mosaic_expansion_is_majority_hom_plus_mosaic_info() -> TestResult {
    for seed in [1_u64, 2, 3] {
        // 10 % of the molecules: a fifth of copy 2 carries the 34-unit expansion.
        let c = call((19, 19, 34), 200, seed)?;
        assert_eq!(repcns(&c), [19, 19], "seed {seed}: GT is the majority");
        assert_eq!(
            c.mosaic_repcn.len(),
            1,
            "seed {seed}: one minority component"
        );
        assert!(
            c.mosaic_repcn[0].abs_diff(34) <= 1,
            "seed {seed}: {:?}",
            c.mosaic_repcn
        );
        assert!(
            (0.03..=0.2).contains(&c.mosaic_frac[0]),
            "seed {seed}: {:?}",
            c.mosaic_frac
        );
        let mut json = Vec::new();
        write_json_report(&mut json, "S", std::slice::from_ref(&c))?;
        let json = String::from_utf8(json)?;
        assert!(json.contains("\"mosaic_repcn\"") && json.contains("\"mosaic_frac\""));
        let mut buf = Vec::new();
        write_vcf(&mut buf, "S", &[("chr19".to_owned(), 10_000)], &[c])?;
        let vcf = String::from_utf8(buf)?;
        assert!(vcf.contains("##INFO=<ID=MOSAIC_REPCN,Number=.,Type=Integer"));
        assert!(vcf.contains("##INFO=<ID=MOSAIC_FRAC,Number=.,Type=Float"));
        assert!(vcf.contains(";MOSAIC_REPCN=3"), "{vcf}");
        assert!(vcf.contains(";MOSAIC_FRAC=0."), "{vcf}");
    }
    Ok(())
}

#[test]
fn balanced_expanded_het_stays_het_without_mosaic() -> TestResult {
    for seed in [1_u64, 2, 3] {
        let c = call((19, 34, 34), 0, seed)?;
        assert_eq!(repcns(&c), [19, 34], "seed {seed}");
        assert!(
            c.mosaic_repcn.is_empty() && c.mosaic_frac.is_empty(),
            "seed {seed}"
        );
    }
    Ok(())
}

#[test]
fn pure_homozygote_has_no_mosaic() -> TestResult {
    for seed in [1_u64, 2, 3] {
        let c = call((19, 19, 19), 0, seed)?;
        assert_eq!(repcns(&c), [19, 19], "seed {seed}");
        assert!(c.mosaic_repcn.is_empty(), "seed {seed}");
    }
    Ok(())
}
