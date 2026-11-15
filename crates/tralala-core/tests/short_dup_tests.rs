//! markdup flags genuine in-repeat templates (bwa parks them on one tract, so their coordinates
//! cannot identify PCR copies): a `0x400` template keeps its in-repeat classes but not its
//! flank-anchored ones, decided by the classifier itself (interrupted repeats included).

use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::genotype::{
    EvidenceCounts, GenotypeConfig, LocusRefContext, RawReadRecord, genotype_locus,
};
use tralala_core::rng::RngStream;

type TestResult = Result<(), Box<dyn std::error::Error>>;

const FLANK: usize = 2_000;
/// FMR1-like interrupted unit: one `AGG` per `CGG`, ~0.83 `CGG` purity (pure-pair minimum 0.85).
const UNIT: &[u8] = b"CGGAGG";

fn read(seq: &[u8], pos0: usize, flag: u16, mate_pos0: usize) -> RawReadRecord {
    let pos = i64::try_from(pos0).unwrap_or(0);
    RawReadRecord {
        qual: vec![37; seq.len()],
        seq: seq.to_vec(),
        pos0: pos,
        end0: pos + i64::try_from(seq.len()).unwrap_or(0),
        mapq: if flag & 0x4 == 0 { 60 } else { 0 },
        flag,
        next_pos0: i64::try_from(mate_pos0).unwrap_or(0),
        cigar_ops: if flag & 0x4 == 0 {
            vec![150 << 4]
        } else {
            Vec::new()
        },
        ..RawReadRecord::default()
    }
}

/// Anchored `IRR` pairs (left-flank anchor + interrupted in-repeat mate placed beside it) and
/// flanking-partial pairs (read entering the expansion, flank mate), all flagged `dup`.
fn templates(left: &[u8], dup: u16) -> Vec<RawReadRecord> {
    let irr = UNIT.repeat(25);
    let mut out = Vec::new();
    for i in 0..8_usize {
        let a = FLANK - 400 + 10 * i;
        let qn = format!("airr_{i}").into_bytes();
        out.push(RawReadRecord {
            qname: qn.clone(),
            ..read(&left[a..a + 150], a, 0x1 | 0x8 | 0x40 | dup, a)
        });
        out.push(RawReadRecord {
            qname: qn,
            ..read(&irr, a, 0x1 | 0x4 | 0x80 | dup, a)
        });
        let p = FLANK - 60 + 3 * i;
        let part = [&left[p..FLANK], &irr[..150 - (FLANK - p)]].concat();
        let m = FLANK - 600 + 10 * i;
        let qn = format!("part_{i}").into_bytes();
        out.push(RawReadRecord {
            qname: qn.clone(),
            ..read(&part, p, 0x1 | 0x20 | 0x40 | dup, m)
        });
        out.push(RawReadRecord {
            qname: qn,
            ..read(&left[m..m + 150], m, 0x1 | 0x10 | 0x80 | dup, p)
        });
    }
    out
}

fn counts(dup: u16) -> Result<EvidenceCounts, Box<dyn std::error::Error>> {
    let locus =
        parse_trgt_catalog("chr1\t2000\t2030\tID=FMR1_LIKE;MOTIFS=CGG;STRUC=(CGG)n\n")?.remove(0);
    let mut rng = RngStream::new(77, "DUP_FLANK");
    let flank = |rng: &mut RngStream| -> Vec<u8> {
        (0..FLANK)
            .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
            .collect()
    };
    let (left, right) = (flank(&mut rng), flank(&mut rng));
    let window = [&left[..], &UNIT.repeat(5), &right[..]].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    let reads = templates(&left, dup);
    Ok(genotype_locus(&locus, &ref_ctx, &reads, &GenotypeConfig::default(), None).read_counts)
}

#[test]
fn duplicate_interrupted_anchored_irr_counts_but_duplicate_partial_does_not() -> TestResult {
    let (base, dup) = (counts(0)?, counts(0x400)?);
    assert!(
        base.anchored_irr > 0 && base.flanking_partial > 0,
        "baseline {base:?}"
    );
    assert_eq!(dup.anchored_irr, base.anchored_irr, "dup {dup:?}");
    assert_eq!(
        (dup.flanking_partial, dup.spanning_pairs, dup.enclosing),
        (0, 0, 0)
    );
    Ok(())
}
