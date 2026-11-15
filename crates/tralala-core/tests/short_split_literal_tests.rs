//! Catalogue loci split at a long interior literal (ARX `(BGC)n<84 bp>(BGC)n`).
//!
//! The whole locus is longer than a read, so no read encloses it and the call sat on the
//! partial-read lower bound (reseq2 ARX 159/168 bp called 132/132). Each tract fits a read with
//! the literal as its flank, so the caller genotypes the tracts and sums them.

use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::genotype::{GenotypeConfig, LocusRefContext, RawReadRecord, genotype_locus};
use tralala_core::rng::RngStream;

type TestResult = Result<(), Box<dyn std::error::Error>>;

const FLANK: usize = 2_000;
const READ_LEN: usize = 150;
const LITERAL: &[u8] =
    b"CCCTGCGCCGTCCGGCCGTTCCCCGGGCCGCGCGGTTGGCGGTGGCGGCGGAGGGGCCTCCCCGCGTGGACCCGCCGTGGCCGT";
/// Reference body: 12 GCC + literal + 16 GCC.
const REF_BODY_BP: usize = 36 + 84 + 48;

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

/// Error-free read pairs (1–40 bp steps, insert 380–459 bp) over one haplotype; reads starting
/// inside the repeat are placed at the repeat start, as an aligner would.
fn tile(flanks: (&[u8], &[u8]), body: &[u8], tag: &str, rng: &mut RngStream) -> Vec<RawReadRecord> {
    let hap = [flanks.0, body, flanks.1].concat();
    let rep = (FLANK, FLANK + body.len());
    let to_ref = |h: usize| {
        let r = if h < rep.0 {
            h
        } else if h >= rep.1 {
            h - rep.1 + FLANK + REF_BODY_BP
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
        let mut a = read(
            &hap[h..h + READ_LEN],
            p1,
            0x1 | 0x2 | 0x20 | 0x40,
            (p2, tlen),
        );
        let mut b = read(
            &hap[r2s..r2s + READ_LEN],
            p2,
            0x1 | 0x2 | 0x10 | 0x80,
            (p1, -tlen),
        );
        a.qname = format!("{tag}_{h}").into_bytes();
        b.qname.clone_from(&a.qname);
        out.extend([a, b]);
        h += 1 + usize::try_from(rng.below(40)).unwrap_or(0);
    }
    out
}

fn body(a: usize, b: usize) -> Vec<u8> {
    [b"GCC".repeat(a).as_slice(), LITERAL, &b"GCC".repeat(b)].concat()
}

#[test]
fn long_interior_literal_splits_the_locus_into_enclosable_tracts() -> TestResult {
    let end = FLANK + REF_BODY_BP;
    let bed = format!(
        "chrX\t{FLANK}\t{end}\tID=SPLIT;MOTIFS=GCC;STRUC=(GCC)n{}(GCC)n\n",
        String::from_utf8_lossy(LITERAL)
    );
    let locus = parse_trgt_catalog(&bed)?.remove(0);
    let mut misses = Vec::new();
    for seed in [3_u64, 17, 41] {
        let mut rng = RngStream::new(seed, "SPLIT_FLANK");
        let (left, right) = (random_seq(FLANK, &mut rng), random_seq(FLANK, &mut rng));
        let window = [left.as_slice(), &body(12, 16), &right].concat();
        let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
        let mut rr = RngStream::new(seed, "SPLIT_READS");
        // Alleles 12+13 (159 bp) and 12+16 (168 bp), as reseq2 ARX.
        let mut reads = tile((&left, &right), &body(12, 13), "h1", &mut rr);
        reads.extend(tile((&left, &right), &body(12, 16), "h2", &mut rr));
        let c = genotype_locus(&locus, &ref_ctx, &reads, &GenotypeConfig::default(), None);
        let mut bp: Vec<u32> = c.alleles.iter().map(|a| a.allele_bp).collect();
        bp.sort_unstable();
        if bp != [159, 168] {
            misses.push(format!("seed {seed}: {bp:?}"));
        }
    }
    assert!(misses.is_empty(), "split misses: {misses:?}");
    Ok(())
}

/// Both tracts het (12+16 on one haplotype, 14+13 on the other): short reads do not phase the
/// tracts across the literal, so the sorted pairing (25/30) is a guess. The call must say so:
/// GQ capped, low support, and each REPCI covering the true totals 27 and 28.
#[test]
fn het_het_tracts_are_flagged_unphased() -> TestResult {
    let end = FLANK + REF_BODY_BP;
    let bed = format!(
        "chrX\t{FLANK}\t{end}\tID=SPLIT;MOTIFS=GCC;STRUC=(GCC)n{}(GCC)n\n",
        String::from_utf8_lossy(LITERAL)
    );
    let locus = parse_trgt_catalog(&bed)?.remove(0);
    let mut rng = RngStream::new(5, "SPLIT_FLANK");
    let (left, right) = (random_seq(FLANK, &mut rng), random_seq(FLANK, &mut rng));
    let window = [left.as_slice(), &body(12, 16), &right].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    let mut rr = RngStream::new(5, "SPLIT_READS");
    let mut reads = tile((&left, &right), &body(12, 16), "h1", &mut rr);
    reads.extend(tile((&left, &right), &body(14, 13), "h2", &mut rr));
    let c = genotype_locus(&locus, &ref_ctx, &reads, &GenotypeConfig::default(), None);
    assert!(
        c.gq <= 3 && c.low_support,
        "gq {} low_support {}",
        c.gq,
        c.low_support
    );
    for a in &c.alleles {
        assert!(
            a.ci_lo <= 27 && a.ci_hi >= 28,
            "REPCI {}-{}",
            a.ci_lo,
            a.ci_hi
        );
    }
    Ok(())
}
