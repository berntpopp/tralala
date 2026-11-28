//! #89: at a locus whose pack declares a paralog with an identical repeat and flanks (GOLGA8A /
//! GOLGA8B), reads that map equally well to both copies (`MAPQ` 0) cannot say which copy a short
//! allele is on. Beside an expansion shown by in-repeat reads, they must not form a confident
//! short allele: the expansion is reported, the other allele left unresolved (`GT` `./1`).

use tralala_core::catalog::{GenomicInterval, parse_trgt_catalog};
use tralala_core::genotype::{
    GenotypeConfig, LocusCall, LocusRefContext, RawReadRecord, genotype_locus,
};
use tralala_core::rng::RngStream;
use tralala_core::vcf::write_vcf;

type TestResult<T = ()> = Result<T, Box<dyn std::error::Error>>;

const FLANK: usize = 2_000;
const READ_LEN: usize = 150;
const REF_UNITS: usize = 10;

fn random_seq(len: usize, rng: &mut RngStream) -> Vec<u8> {
    (0..len)
        .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
        .collect()
}

fn read(seq: &[u8], pos0: i64, flag: u16, mapq: u8) -> RawReadRecord {
    let len = u32::try_from(seq.len()).unwrap_or(150);
    RawReadRecord {
        seq: seq.to_vec(),
        qual: vec![37; seq.len()],
        ref_id: 0,
        pos0,
        end0: pos0 + i64::from(len),
        mapq,
        flag,
        next_ref_id: 0,
        cigar_ops: vec![len << 4],
        ..RawReadRecord::default()
    }
}

/// Read pairs tiled over a haplotype of `units` CTTT, every read at `mapq`.
fn tile(flanks: (&[u8], &[u8]), units: usize, mapq: u8, rng: &mut RngStream) -> Vec<RawReadRecord> {
    let hap = [flanks.0, &b"CTTT".repeat(units), flanks.1].concat();
    let rep = (FLANK, FLANK + 4 * units);
    let to_ref = |h: usize| {
        let r = if h < rep.0 {
            h
        } else if h >= rep.1 {
            h - rep.1 + FLANK + 4 * REF_UNITS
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
        let mut a = read(&hap[h..h + READ_LEN], p1, 0x1 | 0x20 | 0x40, mapq);
        let mut b = read(&hap[r2s..r2s + READ_LEN], p2, 0x1 | 0x10 | 0x80, mapq);
        (a.next_pos0, b.next_pos0) = (p2, p1);
        a.qname = format!("h{units}_{h}").into_bytes();
        b.qname.clone_from(&a.qname);
        out.extend([a, b]);
        h += 1 + usize::try_from(rng.below(40)).unwrap_or(0);
    }
    out
}

/// The call of haplotypes `units` (reads at `mapq`), at a locus with or without a paralog.
fn call(units: [usize; 2], mapq: u8, paralog: bool) -> TestResult<LocusCall> {
    let end = FLANK + 4 * REF_UNITS;
    let bed = format!("chr15\t{FLANK}\t{end}\tID=GOLGA;MOTIFS=CTTT;STRUC=(CTTT)n\n");
    let mut locus = parse_trgt_catalog(&bed)?.remove(0);
    if paralog {
        locus.paralogs.push(GenomicInterval {
            chrom: "chr15".to_owned(),
            start0: 150_000,
            end: 150_040,
            note: None,
        });
    }
    let mut rng = RngStream::new(89, "PARALOG_TIE");
    let (left, right) = (random_seq(FLANK, &mut rng), random_seq(FLANK, &mut rng));
    let window = [left.as_slice(), &b"CTTT".repeat(REF_UNITS), &right].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    let mut rr = RngStream::new(89, "PARALOG_TIE_READS");
    let mut reads = tile((&left, &right), units[0], mapq, &mut rr);
    reads.extend(tile((&left, &right), units[1], mapq, &mut rr));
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

fn gt(c: &LocusCall) -> TestResult<String> {
    let mut buf = Vec::new();
    write_vcf(
        &mut buf,
        "S",
        &[("chr15".to_owned(), 1_000_000)],
        std::slice::from_ref(c),
    )?;
    let out = String::from_utf8(buf)?;
    let row = out.lines().find(|l| !l.starts_with('#')).unwrap_or("");
    let sample = row.rsplit('\t').next().unwrap_or("");
    Ok(sample.split(':').next().unwrap_or("").to_owned())
}

#[test]
fn paralog_tied_reads_form_no_short_allele_beside_an_expansion() -> TestResult {
    let c = call([REF_UNITS, 80], 0, true)?;
    let r = repcns(&c);
    assert_eq!((c.ploidy, r.len()), (2, 1), "{r:?}");
    assert!(r[0] >= 30, "expansion lost: {r:?}");
    assert_eq!(gt(&c)?, "./1");
    assert!(
        c.str_flags.iter().any(|f| f == "PARALOG_UNRESOLVED"),
        "{:?}",
        c.str_flags
    );
    Ok(())
}

#[test]
fn unique_reads_no_paralog_or_a_short_hom_keep_both_alleles() -> TestResult {
    for (units, mapq, paralog) in [([REF_UNITS, 80], 60, true), ([REF_UNITS, 80], 0, false)] {
        let c = call(units, mapq, paralog)?;
        let r = repcns(&c);
        assert_eq!(r.first(), Some(&10), "{mapq} {paralog}: {r:?}");
        assert!(
            r.get(1).is_some_and(|&l| l >= 30),
            "{mapq} {paralog}: {r:?}"
        );
    }
    let hom = call([REF_UNITS, REF_UNITS], 0, true)?;
    assert_eq!(repcns(&hom), vec![10, 10]);
    assert_eq!(gt(&hom)?, "0/0");
    Ok(())
}
