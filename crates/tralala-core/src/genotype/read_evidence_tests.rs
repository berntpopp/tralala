//! Unit tests of the per-read evidence export (ws-22a).

use super::*;
use crate::automaton::decompose_slice;
use crate::catalog::parse_trgt_catalog;

fn ev(kind: EvidenceKind, units: u32) -> ReadEvidence {
    read_evidence(
        (kind, units),
        (100, 5),
        false,
        vec![(0, units * 3)],
        &ReadEvidenceParams::DEFAULT,
    )
}

fn allele(repcn: u32, ci: (u32, u32)) -> CalledAllele {
    CalledAllele {
        repcn,
        ci_lo: ci.0,
        ci_hi: ci.1,
        allele_bp: repcn * 3,
        motif_counts: vec![repcn],
        branch_id: "default".to_owned(),
        alt_seq: None,
        class_resolved: true,
        purity: None,
        somatic_sd: None,
        cpg_meth: None,
        spread: None,
        km_sized: false,
    }
}

#[test]
fn censored_reads_join_the_shortest_allele_reaching_them() {
    let p = ReadEvidenceParams::DEFAULT;
    let het = [allele(12, (11, 13)), allele(1498, (1490, 1505))];
    let got = [205, 1300, 10, 14, 1600].map(|u| censored_allele(&het, u, &p));
    assert_eq!(got, [Some(1), Some(1), Some(0), Some(0), Some(1)]);
    let hom = [allele(999, (990, 1001)), allele(999, (990, 1001))];
    assert_eq!(censored_allele(&hom, 400, &p), Some(0));
    assert_eq!(censored_allele(&hom, 1200, &p), Some(0));
    assert_eq!(censored_allele(&[], 5, &p), None);
}

#[test]
fn flanks_cap_and_runs_merge() {
    let e = ev(EvidenceKind::Spanning, 4);
    assert_eq!((e.flank_l, e.flank_r), (60, 5));
    let mut out = Vec::new();
    for (l, bp) in [(0, 3), (0, 3), (-1, 0), (-1, 2), (1, 5), (1, 5)] {
        push_run(&mut out, l, bp);
    }
    assert_eq!(out, vec![(0, 6), (-1, 2), (1, 10)]);
}

#[test]
fn finish_sorts_and_strides_each_kind() {
    let p = ReadEvidenceParams {
        max_per_kind: 2,
        ..ReadEvidenceParams::DEFAULT
    };
    let mut v: Vec<ReadEvidence> = (0..6)
        .rev()
        .map(|u| ev(EvidenceKind::Flanking, u))
        .collect();
    v.push(ev(EvidenceKind::Spanning, 9));
    let got: Vec<(EvidenceKind, u32)> = finish(v, &p).iter().map(|e| (e.kind, e.units)).collect();
    assert_eq!(
        got,
        vec![
            (EvidenceKind::Spanning, 9),
            (EvidenceKind::Flanking, 2),
            (EvidenceKind::Flanking, 5)
        ]
    );
}

#[test]
fn cap_counts_per_allele_and_kind() {
    let p = ReadEvidenceParams::DEFAULT;
    let read = |allele: u32, units: u32| ReadEvidence {
        allele: Some(allele),
        ..ev(EvidenceKind::Spanning, units)
    };
    let mut v: Vec<ReadEvidence> = (0..300).map(|i| read(0, 20 + i % 3)).collect();
    v.extend((0..4).map(|i| read(1, 400 + i)));
    let kept = finish(v, &p);
    let n = |a: u32| kept.iter().filter(|e| e.allele == Some(a)).count();
    assert_eq!((n(0), n(1)), (64, 4));
}

#[test]
fn failed_redecode_is_one_non_motif_segment() -> Result<(), String> {
    let locus = parse_trgt_catalog("chr1\t1000\t1030\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n")
        .map_err(|e| e.to_string())?
        .remove(0);
    let tract = b"CAG".repeat(10);
    let mut dec = decompose_slice(&locus, &tract, None, false, &mut DecompScratch::new());
    for idx in [usize::MAX, 7] {
        dec.branch_idx = idx;
        let segs = tract_segs(
            &locus,
            (&dec, &[]),
            (&tract, None),
            false,
            &mut DecompScratch::new(),
        );
        assert_eq!(segs, vec![(-1, 30)]);
    }
    Ok(())
}

/// A minus-strand pack locus `(CGG)n(CTG)n` (reference `(CAG)n(CCG)n`, motifs `[CCG, CAG]`): a
/// reverse read's segments come out in reference order with strand `-`.
#[test]
fn flipped_two_segment_locus_reports_reference_order_and_minus_strand() -> Result<(), String> {
    let bed = "chr1\t1000\t1045\tID=F;MOTIFS=CGG,CTG;STRUC=(CGG)n(CTG)n\n";
    let mut locus = parse_trgt_catalog(bed)
        .map_err(|e| e.to_string())?
        .remove(0);
    locus.orientation_flip = true;
    locus.motifs_ref_oriented = vec![b"CCG".to_vec(), b"CAG".to_vec()];
    let tract = [b"CAG".repeat(10), b"CCG".repeat(5)].concat();
    let flank = b"ACGTTGCA".repeat(4);
    let seq = [flank.as_slice(), &tract, &flank].concat();
    let (le, rs) = (flank.len(), flank.len() + tract.len());
    let hit = ReadAnchorHit {
        qual_plus: vec![30; seq.len()],
        seq_plus: seq,
        left_end: Some(le),
        right_start: Some(rs),
        left_anchor_bp: le,
        right_anchor_bp: le,
        reverse: true,
        ambiguous_end: false,
    };
    let mut scratch = DecompScratch::new();
    let dec = decompose_slice(&locus, &tract, None, false, &mut scratch);
    let p = ReadEvidenceParams {
        enabled: true,
        ..ReadEvidenceParams::DEFAULT
    };
    let kind = (EvidenceKind::Spanning, dec.repcn, &dec, &[][..]);
    let e = of_tract(
        kind,
        (&hit, (le, rs), (true, true)),
        &locus,
        &p,
        &mut scratch,
    )
    .ok_or("no evidence")?;
    assert_eq!(
        (e.segs, e.strand),
        (vec![(1, 30), (0, 15)], Strand::Reverse)
    );
    assert_eq!((e.flank_l, e.flank_r), (32, 32));
    Ok(())
}
