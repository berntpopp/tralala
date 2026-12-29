use super::recurring;

/// A key in two molecules recurs; one molecule's PCR copies or a unique key do not.
#[test]
fn cuts_recur_only_across_molecules() {
    let keys = [
        ("ins", &b"m1"[..]),
        ("ins", b"m2"),
        ("pcr", b"m3"),
        ("pcr", b"m3"),
        ("junk", b"m4"),
    ];
    assert_eq!(recurring(&keys, 2), [true, true, false, false, false]);
}

/// Enclosing and partial counts of one 150 bp read on a `(GCR)10` locus that ends (`left`:
/// starts) in the 5 bases of the flank next to the repeat, after (before) `junk`, its 30
/// bases at that end at `end_q`; `piece` sets those 5 flank bases, else they are random.
fn classes(junk: &[u8], end_q: u8, piece: Option<&[u8]>, left: bool) -> Option<(usize, usize)> {
    use crate::automaton::DecompScratch;
    use crate::catalog::parse_trgt_catalog;
    use crate::genotype::calibrate::SampleProfile;
    use crate::genotype::fragment::reconcile_and_classify_short;
    use crate::genotype::types::{GenotypeConfig, LocusRefContext, RawReadRecord};
    use crate::rng::RngStream;
    let bed = "chr14\t200\t230\tID=O;MOTIFS=GCR;STRUC=(GCR)n\n";
    let locus = parse_trgt_catalog(bed).ok()?.remove(0);
    let mut rng = RngStream::new(5, "WS2K_SHORT_ANCHOR");
    let mut rnd = |n: usize| -> Vec<u8> {
        (0..n)
            .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
            .collect()
    };
    let (mut lf, mut rf) = (rnd(200), rnd(200));
    if let Some(x) = piece {
        if left {
            lf[195..].copy_from_slice(x);
        } else {
            rf[..5].copy_from_slice(x);
        }
    }
    let rep = b"GCG".repeat(10);
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &[&lf[..], &rep, &rf].concat()).ok()?;
    let lead = 150 - 30 - junk.len() - 5;
    let (seq, pos0) = if left {
        (
            [&lf[195..], junk, &rep, &rf[..lead]].concat(),
            195 - junk.len(),
        )
    } else {
        (
            [&lf[200 - lead..], &rep, junk, &rf[..5]].concat(),
            200 - lead,
        )
    };
    let mut qual = vec![37; 150];
    let tail = if left { 0..30 } else { 120..150 };
    qual[tail].fill(end_q);
    let pos0 = i64::try_from(pos0).ok()?;
    let read = RawReadRecord {
        qname: b"r".to_vec(),
        seq,
        qual,
        pos0,
        end0: pos0 + 150,
        mapq: 60,
        cigar_ops: vec![150 << 4],
        ..RawReadRecord::default()
    };
    let cfg = GenotypeConfig::default();
    let prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &cfg);
    let reads = [read];
    let mut scratch = DecompScratch::default();
    let f = reconcile_and_classify_short(&reads, &locus, &ref_ctx, &prof, &mut scratch);
    Some((f.enclosing.len(), f.flanking_partials.len()))
}

/// OPMD prime3 harsh: a 5 bp flank match at the end of a Q3 tail is no anchor, the read only
/// bounds the allele from below. A clean random 5 bp piece at Q37 anchors; a clean `GGGGC`
/// after the `GCG` tract does not: the repeat explains it too (the sequence decides, not Q).
/// Mirrored at the left end.
#[test]
fn weak_short_anchor_makes_a_partial() {
    for left in [false, true] {
        let side = if left { "left" } else { "right" };
        assert_eq!(
            classes(b"", 37, None, left),
            Some((1, 0)),
            "{side}: clean 5 bp anchor"
        );
        let junk = classes(b"CATCGCCC", 3, None, left);
        assert_eq!(junk, Some((0, 1)), "{side}: Q3 junk and 5 bp match");
        let gggg = if left { b"CGGGG" } else { b"GGGGC" };
        let repeat_like = classes(b"", 37, Some(gggg), left);
        assert_eq!(repeat_like, Some((0, 1)), "{side}: clean repeat-like piece");
    }
}

/// Partials of one 150 bp read on `SCA17 (CAG)n CAACAGCAA (CAG)n` whose 50 anchor bases sit
/// in the 5' (`left`) or 3' flank and whose `tail` runs into the repeat.
fn sca17_partials(tail: &[u8], left: bool) -> Vec<super::FlankingPartialFrag> {
    use crate::automaton::DecompScratch;
    use crate::catalog::parse_trgt_catalog;
    use crate::genotype::calibrate::SampleProfile;
    use crate::genotype::fragment::reconcile_and_classify_short;
    use crate::genotype::types::{GenotypeConfig, LocusRefContext, RawReadRecord};
    use crate::rng::RngStream;
    let bed = "chr6\t200\t269\tID=SCA17;MOTIFS=CAG;STRUC=(CAG)nCAACAGCAA(CAG)n\n";
    let Some(locus) = parse_trgt_catalog(bed).ok().and_then(|mut v| v.pop()) else {
        return Vec::new();
    };
    let mut rng = RngStream::new(7, "WS6J_SCA17_TAIL");
    let mut rnd = |n: usize| -> Vec<u8> {
        (0..n)
            .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
            .collect()
    };
    let (lf, rf) = (rnd(200), rnd(200));
    let rep = [b"CAG".repeat(10), b"CAACAGCAA".to_vec(), b"CAG".repeat(10)].concat();
    let Ok(ref_ctx) = LocusRefContext::from_window(&locus, 0, &[&lf[..], &rep, &rf].concat())
    else {
        return Vec::new();
    };
    let (seq, pos0) = if left {
        ([&lf[150..], &tail[..100]].concat(), 150)
    } else {
        ([&tail[tail.len() - 100..], &rf[..50]].concat(), 269 - 100)
    };
    let read = RawReadRecord {
        qname: b"r".to_vec(),
        seq,
        qual: vec![37; 150],
        pos0,
        end0: pos0 + 150,
        mapq: 60,
        cigar_ops: vec![150 << 4],
        ..RawReadRecord::default()
    };
    let cfg = GenotypeConfig::default();
    let prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &cfg);
    let mut scratch = DecompScratch::default();
    reconcile_and_classify_short(&[read], &locus, &ref_ctx, &prof, &mut scratch).flanking_partials
}

/// Snap, then clear: a 3' pure-`CAG` tail is snapped to the last tract; a 5' tail whose
/// literal has a 1-base error (`CAACTGCAA`) keeps the strict exact-literal check, so its
/// per-segment vote is cleared, yet it still votes in the 1-D model (`min_units`), with the
/// literal flags taken from the snapped counts before the clear and `units` from the
/// un-snapped decomposition.
#[test]
fn sca17_tails_snap_then_clear() {
    let three = sca17_partials(&b"CAG".repeat(40), false);
    assert_eq!(three.len(), 1, "{three:?}");
    let n = three[0].min_units;
    assert_eq!(three[0].segments, [0, 0, n], "{three:?}");
    assert!(!three[0].closes_count && !three[0].crosses_literal);
    assert_eq!(three[0].units.len(), n as usize, "{three:?}");

    let lit = |l: &[u8]| [b"CAG".repeat(12), l.to_vec(), b"CAG".repeat(30)].concat();
    let exact = sca17_partials(&lit(b"CAACAGCAA"), true);
    assert_eq!(exact.len(), 1, "{exact:?}");
    assert_eq!(exact[0].segments.first(), Some(&12), "{exact:?}");
    assert!(exact[0].crosses_literal, "{exact:?}");

    let typo = sca17_partials(&lit(b"CAACTGCAA"), true);
    assert_eq!(typo.len(), 1, "{typo:?}");
    assert!(typo[0].segments.is_empty(), "{typo:?}");
    assert!(typo[0].min_units >= 30, "{typo:?}");
    assert!(typo[0].crosses_literal && !typo[0].closes_count, "{typo:?}");
    assert!(!typo[0].units.is_empty(), "{typo:?}");
}

/// One 150 bp read on `(GCC)n` + an 82 bp literal that holds the 5' flank's last 7 bases
/// 45 bp before its end (`DBQD2_XYLT1` `tail`, ws-16): the read starts at that copy, so
/// those 7 bases are the literal's, not a short 5' anchor of a 0-unit enclosing allele.
#[test]
fn a_short_flank_piece_inside_a_literal_is_no_anchor() {
    use crate::automaton::DecompScratch;
    use crate::catalog::parse_trgt_catalog;
    use crate::genotype::calibrate::SampleProfile;
    use crate::genotype::fragment::reconcile_and_classify_short;
    use crate::genotype::types::{GenotypeConfig, LocusRefContext, RawReadRecord};
    use crate::rng::RngStream;
    let mut rng = RngStream::new(16, "WS16_LITERAL_ANCHOR");
    let mut rnd = |n: usize| -> Vec<u8> {
        (0..n)
            .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
            .collect()
    };
    let (lf, rf) = (rnd(200), rnd(200));
    let lit = [&rnd(30)[..], &lf[193..], &rnd(45)].concat();
    let lit_s = String::from_utf8_lossy(&lit);
    let bed = format!("chr1\t200\t312\tID=X;MOTIFS=GCC;STRUC=(GCC)n{lit_s}\n");
    let locus = parse_trgt_catalog(&bed).expect("catalog").remove(0);
    let window = [&lf[..], &b"GCC".repeat(10), &lit, &rf].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window).expect("window");
    let read = RawReadRecord {
        qname: b"r".to_vec(),
        seq: [&lit[30..], &rf[..98]].concat(),
        qual: vec![37; 150],
        pos0: 260,
        end0: 410,
        mapq: 60,
        cigar_ops: vec![150 << 4],
        ..RawReadRecord::default()
    };
    let cfg = GenotypeConfig::default();
    let prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &cfg);
    let mut scratch = DecompScratch::default();
    let f = reconcile_and_classify_short(&[read], &locus, &ref_ctx, &prof, &mut scratch);
    assert!(f.enclosing.is_empty(), "{:?}", f.enclosing.len());
}
