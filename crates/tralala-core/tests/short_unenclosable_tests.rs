//! #84: a short-read allele longer than a read can enclose (allele bp plus both
//! `enclosing_min_anchor_bp` anchors past the read length) at a locus no read encloses, and that
//! no partial read pins (through its counted repeat into the next segment), is sized only from
//! partials and pairs: its exact size is not a `PASS` (sim exome `RCPS_EIF4A3`, 18-20 bp units,
//! truth 10/10 called 8/8 `GQ` 16 `PASS` on 0 enclosing reads). A compound `DM2_CNBP` allele
//! whose short counted CCTG run partials read through into TCTG/TG stays `PASS`.

use std::path::PathBuf;

use tralala_core::catalog::{LocusSpec, load_pack_json, parse_trgt_catalog};
use tralala_core::genotype::pass_gq::{PassGqParams, UNENCLOSABLE_FLAG};
use tralala_core::genotype::{
    GenotypeConfig, LocusCall, LocusRefContext, RawReadRecord, genotype_locus,
};
use tralala_core::rng::RngStream;
use tralala_core::vcf::write_vcf_filtered;

type TestResult = Result<(), Box<dyn std::error::Error>>;
type Res<T> = Result<T, Box<dyn std::error::Error>>;

const FLANK: usize = 2_000;
const READ_LEN: usize = 150;
const UNIT: &[u8] = b"GCAGTCTAGCATCAGTACGT";

fn random_seq(len: usize, rng: &mut RngStream) -> Vec<u8> {
    (0..len)
        .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
        .collect()
}

fn i64_of(x: usize) -> i64 {
    i64::try_from(x).unwrap_or(0)
}

/// A read at haplotype `x` over a `tract` bp allele (reference tract `ref_len` bp): one starting
/// inside the tract and ending past it is soft-clipped onto the right flank, as an aligner
/// places it; one inside the tract sits at its start.
fn place(hap: &[u8], x: usize, (tract, ref_len): (usize, usize), flag: u16) -> RawReadRecord {
    let ref_right = i64_of(FLANK + ref_len);
    let len = u32::try_from(READ_LEN).unwrap_or(150);
    let mut r = RawReadRecord {
        seq: hap[x..x + READ_LEN].to_vec(),
        qual: vec![37; READ_LEN],
        pos0: i64_of(x),
        mapq: 60,
        flag,
        cigar_ops: vec![len << 4],
        ..RawReadRecord::default()
    };
    let clip = (FLANK + tract).saturating_sub(x);
    if x >= FLANK + tract {
        r.pos0 = i64_of(x - tract - FLANK) + ref_right;
    } else if x >= FLANK && clip < READ_LEN {
        let c = u32::try_from(clip).unwrap_or(0);
        let m = len - c;
        (r.pos0, r.cigar_ops) = (ref_right, vec![(c << 4) | 4, m << 4]);
    } else if x >= FLANK {
        r.pos0 = i64_of(FLANK);
    }
    r.end0 = r.pos0 + i64::from(len);
    r
}

/// Error-free 500 bp pairs (1-4 bp steps; mates never overlap on the reference) over flank +
/// `tract` + flank.
fn tile(
    flanks: (&[u8], &[u8]),
    (tract, ref_len): (&[u8], usize),
    tag: &str,
    rng: &mut RngStream,
) -> Vec<RawReadRecord> {
    let hap = [flanks.0, tract, flanks.1].concat();
    let lens = (tract.len(), ref_len);
    let (mut out, mut pos) = (Vec::new(), 1_200_usize);
    while pos + 1_200 < hap.len() {
        let mut r1 = place(&hap, pos, lens, 0x63);
        let mut r2 = place(&hap, pos + 500 - READ_LEN, lens, 0x93);
        let tlen = i32::try_from(r2.end0 - r1.pos0).unwrap_or(500);
        (r1.next_pos0, r1.tlen, r2.next_pos0, r2.tlen) = (r2.pos0, tlen, r1.pos0, -tlen);
        r1.qname = format!("{tag}_{pos}").into_bytes();
        r2.qname.clone_from(&r1.qname);
        out.extend([r1, r2]);
        pos += 1 + usize::try_from(rng.below(4)).unwrap_or(0);
    }
    out
}

/// The call and its `VCF` `FILTER` for a diploid sample of `haps` at `locus` placed on random
/// flanks with reference tract `ref_body`.
fn call(mut locus: LocusSpec, ref_body: &[u8], haps: [&[u8]; 2]) -> Res<(LocusCall, String)> {
    let mut rng = RngStream::new(84, "tralala-caller/1\0");
    let (left, right) = (random_seq(FLANK, &mut rng), random_seq(FLANK, &mut rng));
    (locus.start0, locus.end) = (FLANK as u64, (FLANK + ref_body.len()) as u64);
    let window = [left.as_slice(), ref_body, &right].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    let mut reads = Vec::new();
    for (i, h) in haps.iter().enumerate() {
        reads.extend(tile(
            (&left, &right),
            (h, ref_body.len()),
            &format!("h{i}"),
            &mut rng,
        ));
    }
    let mut cfg = GenotypeConfig::default();
    cfg.short_model.gc_dropout.tract_efficiency_enabled = false;
    let c = genotype_locus(&locus, &ref_ctx, &reads, &cfg, None);
    let mut buf = Vec::new();
    let contigs = [("chr1".to_owned(), 250_000_000)];
    let calls = std::slice::from_ref(&c);
    write_vcf_filtered(&mut buf, ("S", &[]), &contigs, calls, PassGqParams::DEFAULT)?;
    let vcf = String::from_utf8(buf)?;
    let row = vcf.lines().find(|l| !l.starts_with('#')).unwrap_or("");
    let filter = row.split('\t').nth(6).unwrap_or("").to_owned();
    Ok((c, filter))
}

/// A hom `units`/`units` sample of the pure 20 bp `UNIT` (3 reference units).
fn pure(units: usize) -> Res<(LocusCall, String)> {
    let motif = std::str::from_utf8(UNIT)?;
    let line = format!("chr1\t0\t60\tID=T;MOTIFS={motif};STRUC=({motif})n\n");
    let locus = parse_trgt_catalog(&line)?.remove(0);
    let hap = UNIT.repeat(units);
    call(locus, &UNIT.repeat(3), [&hap, &hap])
}

fn pack(name: &str) -> Res<LocusSpec> {
    let p = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../packs");
    let json = std::fs::read_to_string(p.join(name).join("pack.json"))?;
    Ok(load_pack_json(&json, "hg38")?)
}

fn flagged(c: &LocusCall) -> bool {
    c.str_flags.iter().any(|f| f == UNENCLOSABLE_FLAG)
}

#[test]
fn unenclosable_allele_without_enclosing_reads_is_not_an_exact_pass() -> TestResult {
    let (c, filter) = pure(10)?;
    let why = format!("{:?} {:?} GQ {}", c.read_counts, c.alleles, c.gq);
    assert_eq!(c.read_counts.enclosing, 0, "{why}");
    assert!(c.alleles.iter().any(|a| a.allele_bp >= 200), "{why}");
    assert_ne!(filter, "PASS", "{why}");
    assert!(flagged(&c), "{why} {:?}", c.str_flags);
    Ok(())
}

#[test]
fn enclosable_allele_with_enclosing_reads_stays_an_exact_pass() -> TestResult {
    let (c, filter) = pure(3)?;
    assert!(c.read_counts.enclosing > 0, "{:?}", c.read_counts);
    let units: Vec<u32> = c.alleles.iter().map(|a| a.repcn).collect();
    assert_eq!(
        (units, filter.as_str()),
        (vec![3, 3], "PASS"),
        "GQ {}",
        c.gq
    );
    assert!(c.gq >= 15 && !flagged(&c), "GQ {} {:?}", c.gq, c.str_flags);
    Ok(())
}

/// `RCPS_EIF4A3` `(B A | B (A)n | A)`: every unit is counted, so no partial reads past the count.
#[test]
fn eif4a3_ten_units_without_enclosing_reads_is_not_an_exact_pass() -> TestResult {
    let (a, b) = (
        b"CCTCGCTGTGCCGCTGCCGA".as_slice(),
        b"CCTCGCTGCCGCTGCCGA".as_slice(),
    );
    let allele = |n: usize| [b, a, b, &a.repeat(n), a].concat();
    let (c, filter) = call(pack("RCPS_EIF4A3")?, &allele(3), [&allele(6), &allele(6)])?;
    let why = format!(
        "{:?} {:?} GQ {} {:?}",
        c.read_counts, c.alleles, c.gq, c.str_flags
    );
    assert_eq!(c.read_counts.enclosing, 0, "{why}");
    assert_ne!(filter, "PASS", "{why}");
    assert!(flagged(&c), "{why}");
    Ok(())
}

/// `DM2_CNBP` `(CAGG)n | (CAGA)10 | (CA)18`, counted CAGG only: 18/26 is 144/180 bp, past what a
/// read encloses, but partials read the whole CAGG run into the CAGA run and pin it.
#[test]
fn dm2_compound_allele_pinned_by_partials_stays_pass() -> TestResult {
    let allele = |n: usize| [b"CAGG".repeat(n), b"CAGA".repeat(10), b"CA".repeat(18)].concat();
    let (c, filter) = call(pack("DM2_CNBP")?, &allele(20), [&allele(18), &allele(26)])?;
    let why = format!(
        "{:?} {:?} GQ {} {:?}",
        c.read_counts, c.alleles, c.gq, c.str_flags
    );
    assert_eq!(c.read_counts.enclosing, 0, "{why}");
    let units: Vec<u32> = c.alleles.iter().map(|a| a.repcn).collect();
    assert_eq!((units, filter.as_str()), (vec![18, 26], "PASS"), "{why}");
    assert!(!flagged(&c), "{why}");
    Ok(())
}
