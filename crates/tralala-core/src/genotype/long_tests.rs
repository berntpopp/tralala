//! Unit tests for long-read thinning and flank anchoring.

use super::*;
use crate::genotype::params::ShortModelParams;

#[test]
fn stride_keep_retains_exactly_cap_deterministically() {
    let pick = |total: usize, cap: usize| -> Vec<usize> {
        (0..total).filter(|&i| stride_keep(i, total, cap)).collect()
    };
    assert_eq!(pick(1_200, 500).len(), 500);
    assert_eq!(pick(1_200, 500), pick(1_200, 500));
    assert_eq!(pick(7, 3), vec![2, 4, 6]);
    assert_eq!(pick(10, 0).len(), 10);
    assert_eq!(pick(10, 20).len(), 10);
}

#[test]
fn thin_long_reads_keeps_whole_qname_groups() {
    let rec = |q: &str| RawReadRecord {
        qname: q.as_bytes().to_vec(),
        ..RawReadRecord::default()
    };
    let reads: Vec<_> = ["a", "a", "b", "c", "c", "d"].map(rec).into();
    assert!(thin_long_reads(&reads, 0).is_none());
    assert!(thin_long_reads(&reads, 4).is_none());
    let Some((kept, ratio)) = thin_long_reads(&reads, 2) else {
        unreachable!("4 qnames > cap 2");
    };
    let names: Vec<&[u8]> = kept.iter().map(|r| r.qname.as_slice()).collect();
    assert_eq!(names, vec![b"b".as_slice(), b"d"]);
    assert!((ratio - 0.5).abs() < 1e-12);
}

fn rand_bases(n: usize, label: &str) -> Vec<u8> {
    let mut rng = crate::rng::RngStream::new(17, label);
    (0..n)
        .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
        .collect()
}

/// Issue #17: a copy of the left flank probe 14 kb upstream (paralogous Alu poly-A) must not
/// become the left anchor when the true flank is missed inside the projected window.
#[test]
fn overflow_anchor_ignores_paralogous_flank_far_upstream() -> Result<(), crate::error::CoreError> {
    let mut locus = crate::catalog::parse_trgt_catalog(
        "chr9\t3000\t3024\tID=FRDA_T;MOTIFS=GAA;STRUC=(GAA)n\n",
    )?
    .remove(0);
    let (lf, rf) = (rand_bases(3_000, "L"), rand_bases(3_000, "R"));
    (locus.start0, locus.end) = (3_000, 3_024);
    let win = [lf.as_slice(), &b"GAA".repeat(8), &rf].concat();
    let ref_ctx = crate::genotype::LocusRefContext::from_window(&locus, 0, &win)?;
    // Read: junk | left-probe copy | 14 kb middle | flank with a corrupted probe | repeat | flank.
    // A junk middle is a paralog (no anchor); a GAA middle is a real overflowing expansion.
    let mut near_flank = lf[1_800..].to_vec();
    near_flank[1_136..].copy_from_slice(&rand_bases(64, "X"));
    for (middle, far_ok) in [
        (rand_bases(14_000, "J"), false),
        (b"GAA".repeat(4_667), true),
    ] {
        let seq = [
            rand_bases(7_000, "U").as_slice(),
            &lf[2_936..],
            &middle[..14_000],
            &near_flank,
            &b"GAA".repeat(8),
            &rf[..1_200],
        ]
        .concat();
        let read = RawReadRecord {
            qual: vec![30; seq.len()],
            pos0: 1_800,
            end0: 4_224,
            mapq: 60,
            cigar_ops: vec![(21_064 << 4) | 4, 2_424 << 4],
            seq,
            ..RawReadRecord::default()
        };
        let hit = locate_read_anchors(&read, &locus, &ref_ctx, &ShortModelParams::default());
        assert_eq!(hit.left_end == Some(7_064), far_ok, "{:?}", hit.left_end);
    }
    Ok(())
}

#[test]
fn size_gq_caps_long_read_gq_by_allele_ci_width() {
    // L6, fit on iter-003 ONT wgs rows (n=500): wrong share by widest allele 95% CI (units)
    // 0: .03, 1-5: ~.07, 6: .53, >=7: ~.85. GQ = phred(wrong share), not the BIC margin (99).
    assert_eq!(size_gq([0, 0]), 15);
    assert_eq!(size_gq([0, 3]), 11);
    assert_eq!(size_gq([6]), 3);
    assert_eq!(size_gq([0, 40]), 1);
    assert_eq!(size_gq([]), 15);
}
