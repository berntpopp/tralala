//! #111: short reads whose flanks do not truly match their locus.

use super::locate_read_anchors;
use crate::automaton::{DecompScratch, decompose_slice};
use crate::catalog::{LocusSpec, parse_trgt_catalog};
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::fragment::reconcile_and_classify_short;
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::{LocusRefContext, RawReadRecord};
use crate::rng::RngStream;

fn rand_dna(n: usize, label: &str) -> Vec<u8> {
    let mut rng = RngStream::new(0x111, label);
    (0..n)
        .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
        .collect()
}

/// The `(unit)n` locus over `[start0, start0 + tract)` of a reference window at 0.
fn locus_over(
    reference: &[u8],
    (start0, tract): (usize, usize),
    unit: &str,
) -> Result<(LocusSpec, LocusRefContext), String> {
    let end = start0 + tract;
    let bed = format!("chr9\t{start0}\t{end}\tID=S;MOTIFS={unit};STRUC=({unit})n\n");
    let locus = parse_trgt_catalog(&bed)
        .map_err(|e| e.to_string())?
        .remove(0);
    let ctx = LocusRefContext::from_window(&locus, 0, reference).map_err(|e| e.to_string())?;
    Ok((locus, ctx))
}

/// The 150 bp read of `hap` at `h`, aligned gap-free there (`150M`, `MAPQ` 60), with a base
/// substituted at each of `errs` (read offsets).
fn gap_free_read(hap: &[u8], h: usize, errs: &[usize]) -> RawReadRecord {
    let mut seq = hap[h..h + 150].to_vec();
    for &i in errs {
        seq[i] = if seq[i] == b'G' { b'C' } else { b'G' };
    }
    let pos0 = i64::try_from(h).unwrap_or(0);
    RawReadRecord {
        qname: format!("q{h}").into_bytes(),
        seq,
        qual: vec![37; 150],
        pos0,
        end0: pos0 + 150,
        mapq: 60,
        cigar_ops: vec![150 << 4],
        ..RawReadRecord::default()
    }
}

/// `(offset, repcn)` of every gap-free 150 bp read of `hap` that anchors both flanks of `locus`.
fn enclosed(
    hap: &[u8],
    (locus, ctx): (&LocusSpec, &LocusRefContext),
    errs: &dyn Fn(usize) -> Vec<usize>,
) -> Vec<(usize, u32)> {
    let (p, mut scratch) = (ShortModelParams::default(), DecompScratch::default());
    let mut out = Vec::new();
    for h in 0..=hap.len() - 150 {
        let hit = locate_read_anchors(&gap_free_read(hap, h, &errs(h)), locus, ctx, &p);
        if let (Some(le), Some(rs)) = (hit.left_end, hit.right_start)
            && le <= rs
        {
            let cn = decompose_slice(locus, &hit.seq_plus[le..rs], None, false, &mut scratch);
            out.push((h, cn.repcn));
        }
    }
    out
}

/// D (HG002 `chr10:29833662` `(TA)13` before a `TA`-rich flank of period 22): a reference read
/// ending under a probe's length into that flank fit the 64 bp probe 22 bp early, inside the
/// tract, and counted 2. With 1-2 sequencing errors the shifted reference fit it at 20 bp too
/// (a tie off the alignment's junction: kept); with 3 (an untrusted alignment) it was kept as
/// it was. Errors sit far into the left flank. Every enclosing read counts 13.
#[test]
fn a_periodic_flank_probe_inside_the_tract_never_encloses_short() -> Result<(), String> {
    let near_left = b"GTCATTAGTGTATGTGTGTTTG";
    let period = b"TGTATATATATGTGTATATATA";
    let near_right = [period.repeat(4), b"TGCATCCAGT".to_vec()].concat();
    let left = [
        rand_dna(300 - near_left.len(), "D_left"),
        near_left.to_vec(),
    ]
    .concat();
    let right = [
        near_right.clone(),
        rand_dna(300 - near_right.len(), "D_right"),
    ]
    .concat();
    let reference = [&left[..], &b"TA".repeat(13), &right[..]].concat();
    let (locus, ctx) = locus_over(&reference, (300, 26), "TA")?;
    for n_err in 1..=3 {
        // Errors 30-50 bp before the tract, inside the read.
        let errs = |h: usize| {
            (0..n_err)
                .map(|k| 250 + 10 * k)
                .filter_map(|x: usize| x.checked_sub(h))
                .filter(|&i| i < 150)
                .collect::<Vec<_>>()
        };
        let got = enclosed(&reference, (&locus, &ctx), &errs);
        let bad: Vec<_> = got.iter().filter(|g| g.1 != 13).collect();
        assert!(
            !got.is_empty() && bad.is_empty(),
            "{n_err} errors: (offset, repcn) off 13: {bad:?}"
        );
    }
    Ok(())
}

/// HG002 `chr4:181403849` `(AG)9` with a 95%-identical copy `(AG)5` a few hundred bp upstream: mates the
/// aligner placed on that copy (`MAPQ` 60, 151M) merged and anchored this locus's flanks with
/// 3 errors each, enclosing 5 units; and a copy mate merged with a locus mate 470 bp away by a
/// sequence overlap the copy fakes. Reads placed clear of the tract enclose nothing here, and
/// mates whose alignments are further apart than the tract allows do not merge.
#[test]
fn reads_aligned_on_a_nearby_copy_enclose_nothing() -> Result<(), String> {
    let (l, r) = (rand_dna(70, "C_l"), rand_dna(70, "C_r"));
    let diverge = |s: &[u8], at: &[usize]| {
        let mut v = s.to_vec();
        for &i in at {
            v[i] = if v[i] == b'A' { b'C' } else { b'A' };
        }
        v
    };
    let (cl, cr) = (diverge(&l, &[8, 30, 52]), diverge(&r, &[15, 40, 61]));
    let copy = [&cl[..], &b"AG".repeat(5), &cr[..]].concat();
    let gap = rand_dna(60, "C_gap");
    let head = [rand_dna(150, "C_head"), copy.clone(), gap].concat();
    let tract0 = head.len() + l.len();
    let reference = [
        &head[..],
        &l,
        &b"AG".repeat(9),
        &r,
        &rand_dna(400, "C_tail"),
    ]
    .concat();
    let (locus, ctx) = locus_over(&reference, (tract0, 18), "AG")?;
    let cfg = crate::genotype::GenotypeConfig::default();
    let prof = SampleProfile::calibrate(&[], &locus, &ctx, 2, &cfg);
    let mut scratch = DecompScratch::default();
    // One sequencing error at each fragment end: no exact reference read of the copy.
    let pair = |a: usize, b: usize| {
        let (mut r1, mut r2) = (
            gap_free_read(&reference, a, &[2]),
            gap_free_read(&reference, b, &[147]),
        );
        (r1.flag, r2.flag) = (0x63, 0x93);
        (r1.next_pos0, r2.next_pos0) = (r2.pos0, r1.pos0);
        r2.qname.clone_from(&r1.qname);
        [r1, r2]
    };
    let copy0 = 150;
    // Both mates on the copy, overlapping by 100 bp.
    for a in copy0 - 10..copy0 + 5 {
        let f = reconcile_and_classify_short(&pair(a, a + 50), &locus, &ctx, &prof, &mut scratch);
        let units: Vec<u32> = f.enclosing.iter().map(|e| e.best_decomp.repcn).collect();
        assert!(units.iter().all(|&u| u == 9), "copy pair at {a}: {units:?}");
    }
    // A copy mate and a locus mate whose sequences overlap through the copy's right flank.
    let locus_mate = tract0 + 18 - 6;
    let [r1, mut r2] = pair(copy0 + 20, locus_mate);
    // Two sequencing errors: no longer a reference read, whose alignment must overlap exactly.
    r2.seq[100] = if r2.seq[100] == b'G' { b'C' } else { b'G' };
    r2.seq[120] = if r2.seq[120] == b'G' { b'C' } else { b'G' };
    let ok = super::refine::mates_overlap_as_aligned(
        (&r1, &r2),
        40,
        (&ctx, &locus, &prof.short_model, None),
    );
    assert!(!ok, "mates 300+ bp apart merged");
    Ok(())
}

/// #16d: an unconfirmed 5–9 bp self-match must not override a coordinate-confirmed 12–63 bp
/// 1-error terminal anchor.
#[test]
fn unconfirmed_short_self_match_does_not_override_coord_confirmed_anchor() -> Result<(), String> {
    // 25 bp left flank whose prefix (first 6 bp) equals its suffix (last 6 bp).
    let tail6 = b"GCTACG";
    let near_left = [tail6.as_slice(), b"TTAGCAACCGTAG", tail6.as_slice()].concat(); // 25 bp
    let left = [rand_dna(300 - near_left.len(), "S16D_L"), near_left.clone()].concat();
    let right = rand_dna(300, "S16D_R");
    let reference = [&left[..], &b"CAG".repeat(30), &right[..]].concat();
    let (locus, _ctx) = locus_over(&reference, (300, 90), "CAG")?;
    // Read starts 25 bp before the tract (coord-confirmed k=25), with 1 sequencing error at offset 10.
    let mut seq = reference[275..275 + 150].to_vec();
    seq[10] = if seq[10] == b'A' { b'T' } else { b'A' };
    let rec = RawReadRecord {
        qname: b"q".to_vec(),
        seq,
        qual: vec![37; 150],
        pos0: 275,
        end0: 425,
        mapq: 60,
        cigar_ops: vec![150 << 4],
        ..RawReadRecord::default()
    };
    let p = ShortModelParams::default();
    let memo = super::FlankRepeatMemo::default();
    let got = super::short_terminal_anchor(&rec.seq, &left, &rec, (&locus, &p, &memo, None), true);
    assert_eq!(
        got,
        Some((25, 25)),
        "coord-confirmed 25 bp 1-error anchor dropped"
    );
    Ok(())
}

/// #10f: right-side `place_boundary` must not abort with `None` before `find(piece)` when
/// `b < span`.
#[test]
fn right_side_far_reprobe_does_not_abort_when_b_less_than_span() -> Result<(), String> {
    let piece = rand_dna(40, "S10F_P");
    let reference = [
        rand_dna(200, "S10F_L"),
        b"CAG".repeat(10),
        piece.clone(),
        rand_dna(200, "S10F_R"),
    ]
    .concat();
    let (locus, _ctx) = locus_over(&reference, (200, 30), "CAG")?;
    let p = ShortModelParams::default();
    let memo = super::FlankRepeatMemo::default();
    // `seq` has 10 bp of repeat then `piece` then 40 bp of right flank; `b = 50 < span = 70`.
    let seq = [b"CAG".repeat(4), piece.clone(), rand_dna(40, "S10F_T")].concat();
    let edge = super::overflow::RefEdge {
        shift: 40,
        separated: true,
    };
    let got = super::overflow::place_boundary(
        &seq,
        (50, 0),
        (edge, &piece, &[]),
        true,
        (0.15, (&locus, &p, &memo, None)),
    );
    assert_eq!(got, Some(12), "find(piece) must locate piece at offset 12");
    Ok(())
}

/// Rescued / unmapped reverse-complement mates must reverse `qual_plus` alongside `seq_plus` so
/// 5'/3' base quality orientation stays aligned with the `+`-strand bases.
#[test]
fn locate_oriented_reverses_qual_with_rc_seq_for_rescued_rc_mate() -> Result<(), String> {
    let left = rand_dna(150, "RCQ_L");
    let right = rand_dna(150, "RCQ_R");
    let reference = [&left[..], &b"CAG".repeat(12), &right[..]].concat();
    let (locus, ctx) = locus_over(&reference, (150, 36), "CAG")?;
    let plus_seq = reference[150 - 50..150 + 36 + 50].to_vec(); // 136 bp enclosing
    let rc_seq = crate::seq::revcomp_bytes(&plus_seq);
    // Asymmetric per-base qualities: high at raw 5' end, low at raw 3' end, unique per position.
    let raw_qual: Vec<u8> = (0..rc_seq.len())
        .map(|i| u8::try_from(40 - (i % 30)).unwrap_or(10))
        .collect();
    let expected_qual: Vec<u8> = raw_qual.iter().rev().copied().collect();
    let rec = RawReadRecord {
        qname: b"rc_mate".to_vec(),
        seq: rc_seq,
        qual: raw_qual,
        flag: 0x4, // unmapped / FASTQ mate
        pos0: -1,
        end0: -1,
        ..RawReadRecord::default()
    };
    let hit = locate_read_anchors(&rec, &locus, &ctx, &ShortModelParams::default());
    assert_eq!(
        hit.seq_plus, plus_seq,
        "RC mate must be oriented to + strand"
    );
    assert_eq!(
        hit.qual_plus, expected_qual,
        "qual_plus must be reversed alongside rc_seq to preserve 5'/3' quality orientation"
    );
    assert_eq!((hit.left_end, hit.right_start), (Some(50), Some(86)));
    assert!(hit.reverse, "oriented RC mate must mark hit.reverse=true");
    Ok(())
}
