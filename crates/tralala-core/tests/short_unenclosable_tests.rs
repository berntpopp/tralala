//! #84: a short-read allele longer than a read can enclose (allele bp plus both
//! `enclosing_min_anchor_bp` anchors past the read length) at a locus no read encloses is sized
//! only from partials and pairs: its exact size is not a `PASS` (sim exome `RCPS_EIF4A3`, 20 bp
//! units, truth 10/10 called 8/8 `GQ` 16 `PASS` on 0 enclosing reads).

use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::genotype::pass_gq::PassGqParams;
use tralala_core::genotype::{
    GenotypeConfig, LocusCall, LocusRefContext, RawReadRecord, genotype_locus,
};
use tralala_core::rng::RngStream;
use tralala_core::vcf::write_vcf_filtered;

type TestResult = Result<(), Box<dyn std::error::Error>>;

const FLANK: usize = 2_000;
const READ_LEN: usize = 150;
const REF_UNITS: usize = 3;
const UNIT: &[u8] = b"GCAGTCTAGCATCAGTACGT";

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

/// A read at haplotype `x`: one starting inside the repeat and ending past it is soft-clipped
/// onto the right flank, as an aligner places it; one inside the repeat sits at its start.
fn place(hap: &[u8], x: usize, rep_len: usize, (flag, tag): (u16, &str)) -> RawReadRecord {
    let ref_right = i64::try_from(FLANK + UNIT.len() * REF_UNITS).unwrap_or(0);
    let mut r = read(
        &hap[x..x + READ_LEN],
        i64::try_from(x).unwrap_or(0),
        flag,
        (0, 0),
    );
    let clip = (FLANK + rep_len).saturating_sub(x);
    if x >= FLANK + rep_len {
        r.pos0 =
            i64::try_from(x - rep_len).unwrap_or(0) - i64::try_from(FLANK).unwrap_or(0) + ref_right;
    } else if x >= FLANK && clip < READ_LEN {
        let (c, m) = (
            u32::try_from(clip).unwrap_or(0),
            u32::try_from(READ_LEN - clip).unwrap_or(0),
        );
        (r.pos0, r.cigar_ops) = (ref_right, vec![(c << 4) | 4, m << 4]);
    } else if x >= FLANK {
        r.pos0 = i64::try_from(FLANK).unwrap_or(0);
    }
    r.end0 = r.pos0 + i64::try_from(READ_LEN).unwrap_or(0);
    r.qname = tag.as_bytes().to_vec();
    r
}

/// Error-free 500 bp pairs (1-4 bp steps; mates never overlap on the reference) over one
/// haplotype of `units` units.
fn tile(
    flanks: (&[u8], &[u8]),
    units: usize,
    tag: &str,
    rng: &mut RngStream,
) -> Vec<RawReadRecord> {
    let rep_len = UNIT.len() * units;
    let hap = [flanks.0, &UNIT.repeat(units), flanks.1].concat();
    let (mut out, mut pos) = (Vec::new(), 1_200_usize);
    while pos + 1_200 < hap.len() {
        let name = format!("{tag}_{pos}");
        let mut r1 = place(&hap, pos, rep_len, (0x63, &name));
        let mut r2 = place(&hap, pos + 500 - READ_LEN, rep_len, (0x93, &name));
        let tlen = i32::try_from(r2.end0 - r1.pos0).unwrap_or(400);
        (r1.next_pos0, r1.tlen, r2.next_pos0, r2.tlen) = (r2.pos0, tlen, r1.pos0, -tlen);
        out.extend([r1, r2]);
        pos += 1 + usize::try_from(rng.below(4)).unwrap_or(0);
    }
    out
}

/// The call and its `VCF` `FILTER` for a hom `units`/`units` sample.
fn call(units: usize) -> Result<(LocusCall, String), Box<dyn std::error::Error>> {
    let motif = std::str::from_utf8(UNIT)?;
    let end = FLANK + UNIT.len() * REF_UNITS;
    let line = format!("chr1\t{FLANK}\t{end}\tID=T;MOTIFS={motif};STRUC=({motif})n\n");
    let locus = parse_trgt_catalog(&line)?.remove(0);
    let mut rng = RngStream::new(84, "tralala-caller/1\0");
    let (left, right) = (random_seq(FLANK, &mut rng), random_seq(FLANK, &mut rng));
    let window = [left.as_slice(), &UNIT.repeat(REF_UNITS), &right].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    let mut reads = tile((&left, &right), units, "h0", &mut rng);
    reads.extend(tile((&left, &right), units, "h1", &mut rng));
    let c = genotype_locus(&locus, &ref_ctx, &reads, &GenotypeConfig::default(), None);
    let mut buf = Vec::new();
    let contigs = [("chr1".to_owned(), 250_000_000)];
    let calls = std::slice::from_ref(&c);
    write_vcf_filtered(&mut buf, ("S", &[]), &contigs, calls, PassGqParams::DEFAULT)?;
    let vcf = String::from_utf8(buf)?;
    let row = vcf.lines().find(|l| !l.starts_with('#')).unwrap_or("");
    let filter = row.split('\t').nth(6).unwrap_or("").to_owned();
    Ok((c, filter))
}

#[test]
fn unenclosable_allele_without_enclosing_reads_is_not_an_exact_pass() -> TestResult {
    let (c, filter) = call(10)?;
    assert_eq!(
        c.read_counts.enclosing, 0,
        "{:?} {:?} GQ {} {filter}",
        c.read_counts, c.alleles, c.gq
    );
    assert!(
        c.alleles.iter().any(|a| a.allele_bp >= 200),
        "{:?}",
        c.alleles
    );
    assert_ne!(filter, "PASS", "GQ {} {:?}", c.gq, c.alleles);
    Ok(())
}

#[test]
fn enclosable_allele_with_enclosing_reads_stays_an_exact_pass() -> TestResult {
    let (c, filter) = call(3)?;
    assert!(c.read_counts.enclosing > 0, "{:?}", c.read_counts);
    let units: Vec<u32> = c.alleles.iter().map(|a| a.repcn).collect();
    assert_eq!(
        (units, filter.as_str()),
        (vec![3, 3], "PASS"),
        "GQ {}",
        c.gq
    );
    assert!(c.gq >= 15, "GQ {}", c.gq);
    Ok(())
}
