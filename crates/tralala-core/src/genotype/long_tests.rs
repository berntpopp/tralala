//! Unit tests for long-read thinning and flank anchoring.

use super::*;
use crate::automaton::DecompositionResult;
use crate::genotype::fragment_anchor::locate_read_anchors;
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::{AssayMode, RawReadRecord};
use crate::num::stride_keep;

/// Model params as a long-read sample sees them (long-read low-quality gate).
fn long_params() -> ShortModelParams {
    ShortModelParams::default().for_read_tech(true)
}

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
        let hit = locate_read_anchors(&read, &locus, &ref_ctx, &long_params());
        assert_eq!(hit.left_end == Some(7_064), far_ok, "{:?}", hit.left_end);
    }
    Ok(())
}

/// A 45 bp deletion 30 bp into the flank (FXN Alu on the expanded haplotype) fails the adjacent
/// 64 bp probe, so 800-unit reads were left one-sided and dropped. Far probes must anchor them,
/// with the boundary at the repeat edge (not probe - offset), on either side.
/// Sequel II FMR1 reads alike: their indels shift the CGG phase, so the #17 gap guard needs the
/// grammar purity.
#[test]
fn flank_deletion_next_to_an_overflowing_repeat_still_anchors() -> Result<(), String> {
    let mut locus =
        crate::catalog::parse_trgt_catalog("chr9\t3000\t3024\tID=FRDA_T;MOTIFS=GAA;STRUC=(GAA)n\n")
            .map_err(|e| e.to_string())?
            .remove(0);
    let (lf, rf) = (rand_bases(3_000, "L"), rand_bases(3_000, "R"));
    (locus.start0, locus.end) = (3_000, 3_024);
    let win = [lf.as_slice(), &b"GAA".repeat(8), &rf].concat();
    let ref_ctx = crate::genotype::LocusRefContext::from_window(&locus, 0, &win)
        .map_err(|e| e.to_string())?;
    // A 1 bp deletion every 40 bp (indel-dense read) defeats fixed-phase motif purity in the gap.
    let rep: Vec<u8> = b"GAA"
        .repeat(800)
        .into_iter()
        .enumerate()
        .filter(|(i, _)| i % 40 != 39)
        .map(|(_, b)| b)
        .collect();
    let rf_del = [&rf[..30], &rf[75..2_000]].concat();
    let lf_del = [&lf[1_000..2_925], &lf[2_970..]].concat();
    // Right overflow: aligned on the left flank and 24 bp of repeat, the rest soft-clipped.
    let right = [&lf[1_500..], rep.as_slice(), &rf_del].concat();
    let r_clip = u32::try_from(right.len() - 1_524).map_err(|e| e.to_string())?;
    // Left overflow: aligned on 24 bp of repeat and the right flank, the rest soft-clipped.
    let left = [lf_del.as_slice(), &rep, &rf[..1_500]].concat();
    let l_clip = u32::try_from(left.len() - 1_524).map_err(|e| e.to_string())?;
    let cases = [
        (
            right,
            1_500,
            3_024,
            vec![1_524 << 4, (r_clip << 4) | 4],
            (1_500, 3_840),
        ),
        (
            left,
            3_000,
            4_524,
            vec![(l_clip << 4) | 4, 1_524 << 4],
            (1_955, 4_295),
        ),
    ];
    for (seq, pos0, end0, cigar_ops, want) in cases {
        let read = RawReadRecord {
            qual: vec![30; seq.len()],
            pos0,
            end0,
            mapq: 60,
            cigar_ops,
            seq,
            ..RawReadRecord::default()
        };
        let hit = locate_read_anchors(&read, &locus, &ref_ctx, &long_params());
        let (Some(le), Some(rs)) = (hit.left_end, hit.right_start) else {
            return Err(format!(
                "one-sided {:?}/{:?}, want {want:?}",
                hit.left_end, hit.right_start
            ));
        };
        if le.abs_diff(want.0) > 2 || rs.abs_diff(want.1) > 2 {
            return Err(format!("anchors ({le}, {rs}), want {want:?}"));
        }
    }
    Ok(())
}

/// GAA locus at 3000..3024 over random flanks; the right flank is `rf`.
fn gaa_locus_ctx(rf: &[u8]) -> Result<(LocusSpec, crate::genotype::LocusRefContext), String> {
    let mut locus =
        crate::catalog::parse_trgt_catalog("chr9\t3000\t3024\tID=FRDA_T;MOTIFS=GAA;STRUC=(GAA)n\n")
            .map_err(|e| e.to_string())?
            .remove(0);
    (locus.start0, locus.end) = (3_000, 3_024);
    let win = [rand_bases(3_000, "L").as_slice(), &b"GAA".repeat(8), rf].concat();
    let ctx = crate::genotype::LocusRefContext::from_window(&locus, 0, &win)
        .map_err(|e| e.to_string())?;
    Ok((locus, ctx))
}

/// Right-overflow read: 1500 bp left flank, `rep`, then `rf_read`; aligned on 1524 bp.
fn right_overflow_read(rep: &[u8], rf_read: &[u8]) -> Result<RawReadRecord, String> {
    let seq = [&rand_bases(3_000, "L")[1_500..], rep, rf_read].concat();
    let clip = u32::try_from(seq.len() - 1_524).map_err(|e| e.to_string())?;
    Ok(RawReadRecord {
        qual: vec![30; seq.len()],
        pos0: 1_500,
        end0: 3_024,
        mapq: 60,
        cigar_ops: vec![1_524 << 4, (clip << 4) | 4],
        seq,
        ..RawReadRecord::default()
    })
}

/// A repeat-like stretch in the flank (review of 3d59a4e): the edge scan from a far probe stops
/// at it. Next to the repeat (20 bp unique, then (GAA)10) the reference piece places the boundary
/// exactly; at 40 bp with a deletion in the unique part the read still holds that unique flank,
/// so it must stay one-sided instead of gaining the ~55 bp up to the stretch.
#[test]
fn repeat_like_flank_stretch_does_not_inflate_a_far_probe_boundary() -> Result<(), String> {
    let rep = b"GAA".repeat(800);
    let tail = rand_bases(3_000, "R");
    for (uniq, del, want) in [(20, 52..62, Some(3_900)), (40, 5..20, None)] {
        let rf = [&tail[..uniq], &b"GAA".repeat(10), &tail[uniq..]].concat();
        let (locus, ref_ctx) = gaa_locus_ctx(&rf)?;
        let read = right_overflow_read(&rep, &[&rf[..del.start], &rf[del.end..2_000]].concat())?;
        let hit = locate_read_anchors(&read, &locus, &ref_ctx, &long_params());
        let ok = match (hit.right_start, want) {
            (Some(rs), Some(w)) => rs.abs_diff(w) <= 2,
            (got, None) => got.is_none_or(|rs| rs.abs_diff(3_900) <= 2),
            (None, Some(_)) => false,
        };
        if !ok {
            return Err(format!(
                "unique {uniq}: right_start {:?}, want {want:?}",
                hit.right_start
            ));
        }
    }
    Ok(())
}

/// Second review of 05436e0: the reference flank holds a degenerate GAA-like stretch (purity
/// ~0.7, so the reference edge stays at the repeat, unshifted) but the sample has clean (GAA)10
/// there plus a 4 bp deletion in the 20 bp before it. The read's edge scan stops at the (GAA)10;
/// the unique flank it then still holds on the repeat side must reject that (~+15 units).
#[test]
fn cleaner_flank_stretch_in_the_read_does_not_inflate_a_shifted_boundary() -> Result<(), String> {
    let tail = rand_bases(3_000, "R");
    let rf = [&tail[..20], b"GAAGAGGAAGTAGAAGCAGAAGGAAGAAGT", &tail[20..]].concat();
    let (locus, ref_ctx) = gaa_locus_ctx(&rf)?;
    let rf_read = [&tail[..16], &b"GAA".repeat(10), &tail[20..1_970]].concat();
    let read = right_overflow_read(&b"GAA".repeat(800), &rf_read)?;
    let hit = locate_read_anchors(&read, &locus, &ref_ctx, &long_params());
    match hit.right_start {
        Some(rs) if rs.abs_diff(3_900) > 2 => Err(format!("right_start {rs}, want 3900 or none")),
        _ => Ok(()),
    }
}

/// FRA7A ZNF713: the flank 192 bp out is GCG-like, so that far probe matches inside the repeat of
/// a read that ends in the repeat and made it a false spanning read. A repeat-like probe is no
/// flank evidence: the read stays one-sided.
#[test]
fn repeat_like_far_probe_does_not_anchor_a_read_ending_in_the_repeat() -> Result<(), String> {
    let tail = rand_bases(3_000, "R");
    // GAA with an extra G every third unit: no 30 bp window passes the purity floor, but a 64 bp
    // probe is within the long-read error tolerance of pure GAA.
    let rf = [&tail[..150], &b"GAAGAAGAAG".repeat(25), &tail[150..]].concat();
    let (locus, ref_ctx) = gaa_locus_ctx(&rf)?;
    // Sequencing errors mimicking the probe's extra G's deep in the repeat draw its best match there.
    let noisy = [
        b"GAA".repeat(300),
        b"GAAGAAGAAG".repeat(3),
        b"GAA".repeat(400),
    ]
    .concat();
    let read = right_overflow_read(&noisy, b"")?;
    let hit = locate_read_anchors(&read, &locus, &ref_ctx, &long_params());
    match hit.right_start {
        Some(rs) => Err(format!(
            "false far anchor at {rs} in a read ending in the repeat"
        )),
        None => Ok(()),
    }
}

/// Mirror of the ZNF713 case on the left: a repeat-like stretch 150 bp into the left flank, and a
/// read anchored on the right that starts inside the repeat, gets no far left anchor.
#[test]
fn repeat_like_far_probe_does_not_anchor_a_read_starting_in_the_repeat() -> Result<(), String> {
    let mut locus =
        crate::catalog::parse_trgt_catalog("chr9\t3000\t3024\tID=FRDA_T;MOTIFS=GAA;STRUC=(GAA)n\n")
            .map_err(|e| e.to_string())?
            .remove(0);
    (locus.start0, locus.end) = (3_000, 3_024);
    let l = rand_bases(3_000, "L");
    let lf = [&l[..2_600], &b"GAAGAAGAAG".repeat(25), &l[2_850..]].concat();
    let rf = rand_bases(3_000, "R");
    let win = [lf.as_slice(), &b"GAA".repeat(8), &rf].concat();
    let ref_ctx = crate::genotype::LocusRefContext::from_window(&locus, 0, &win)
        .map_err(|e| e.to_string())?;
    let noisy = [
        b"GAA".repeat(400),
        b"GAAGAAGAAG".repeat(3),
        b"GAA".repeat(300),
    ]
    .concat();
    let seq = [noisy.as_slice(), &rf[..1_500]].concat();
    let clip = u32::try_from(seq.len() - 1_524).map_err(|e| e.to_string())?;
    let read = RawReadRecord {
        qual: vec![30; seq.len()],
        pos0: 3_000,
        end0: 4_524,
        mapq: 60,
        cigar_ops: vec![(clip << 4) | 4, 1_524 << 4],
        seq,
        ..RawReadRecord::default()
    };
    let hit = locate_read_anchors(&read, &locus, &ref_ctx, &long_params());
    match (hit.left_end, hit.right_start) {
        (None, Some(_)) => Ok(()),
        got => Err(format!("want right anchor only, got {got:?}")),
    }
}

/// The far-flank reprobe is long-read only: a 250 bp read with the right flank deletion anchors
/// exactly as with the reprobe disabled.
#[test]
fn short_read_is_not_reprobed() -> Result<(), String> {
    let rf = rand_bases(3_000, "R");
    let (locus, ref_ctx) = gaa_locus_ctx(&rf)?;
    let lf = rand_bases(3_000, "L");
    let seq = [&lf[2_930..], &b"GAA".repeat(10), &rf[..30], &rf[75..195]].concat();
    let read = RawReadRecord {
        qual: vec![30; seq.len()],
        pos0: 2_930,
        end0: 3_180,
        mapq: 60,
        cigar_ops: vec![250 << 4],
        seq,
        ..RawReadRecord::default()
    };
    let off = ShortModelParams {
        flank_reprobe_offsets_bp: [10_000, 10_001, 10_002],
        ..long_params()
    };
    let got = locate_read_anchors(&read, &locus, &ref_ctx, &long_params());
    let want = locate_read_anchors(&read, &locus, &ref_ctx, &off);
    if got == want {
        Ok(())
    } else {
        Err(format!("reprobed short read: {got:?} vs {want:?}"))
    }
}

/// FXN: the left flank ends in 16 A's, so the reference edge shifts 16 bp into it. A 25 bp
/// deletion 30 bp out must still anchor on the far probe: the unique-12-mer guard has to look
/// from the shift-corrected boundary, not the raw edge that still holds the poly-A (either side).
#[test]
fn poly_a_flank_next_to_the_repeat_does_not_block_the_far_probe() -> Result<(), String> {
    let mut locus =
        crate::catalog::parse_trgt_catalog("chr9\t3000\t3024\tID=FRDA_T;MOTIFS=GAA;STRUC=(GAA)n\n")
            .map_err(|e| e.to_string())?
            .remove(0);
    (locus.start0, locus.end) = (3_000, 3_024);
    let lf = [&rand_bases(3_000, "L")[..2_984], &[b'A'; 16]].concat();
    let rf = [&[b'A'; 16][..], &rand_bases(3_000, "R")[16..]].concat();
    let win = [lf.as_slice(), &b"GAA".repeat(8), &rf].concat();
    let ref_ctx = crate::genotype::LocusRefContext::from_window(&locus, 0, &win)
        .map_err(|e| e.to_string())?;
    let rep = b"GAA".repeat(800);
    let left = [&lf[1_000..2_945], &lf[2_970..], &rep, &rf[..1_500]].concat();
    let l_clip = u32::try_from(left.len() - 1_524).map_err(|e| e.to_string())?;
    let right = [&lf[1_500..], &rep, &rf[..30], &rf[55..2_000]].concat();
    let r_clip = u32::try_from(right.len() - 1_524).map_err(|e| e.to_string())?;
    let cases = [
        (
            left,
            3_000,
            4_524,
            vec![(l_clip << 4) | 4, 1_524 << 4],
            (1_975, 4_375),
        ),
        (
            right,
            1_500,
            3_024,
            vec![1_524 << 4, (r_clip << 4) | 4],
            (1_500, 3_900),
        ),
    ];
    for (seq, pos0, end0, cigar_ops, want) in cases {
        let read = RawReadRecord {
            qual: vec![30; seq.len()],
            pos0,
            end0,
            mapq: 60,
            cigar_ops,
            seq,
            ..RawReadRecord::default()
        };
        let hit = locate_read_anchors(&read, &locus, &ref_ctx, &long_params());
        match (hit.left_end, hit.right_start) {
            (Some(le), Some(rs)) if le.abs_diff(want.0) <= 2 && rs.abs_diff(want.1) <= 2 => {}
            got => return Err(format!("anchors {got:?}, want {want:?}")),
        }
    }
    Ok(())
}

/// C9orf72 left: the flank next to the repeat is CCCCG-like with a stretch ~43 bp out (separated
/// reference edge); a 25 bp deletion 30 bp out takes the piece's outer end and the read edge stops
/// inside the remaining 30 bp. The whole reference piece no longer matches, but its repeat-side
/// 30 bp does and ends at the boundary.
#[test]
fn flank_deletion_inside_a_separated_stretch_piece_still_anchors() -> Result<(), String> {
    let mut locus = crate::catalog::parse_trgt_catalog(
        "chr9\t3000\t3018\tID=C9_T;MOTIFS=GGCCCC;STRUC=(GGCCCC)n\n",
    )
    .map_err(|e| e.to_string())?
    .remove(0);
    (locus.start0, locus.end) = (3_000, 3_018);
    let tail = b"GCACCGCAACCGCAGCCCCGCCCCGGGCCCGCCCCCGGGCCCGCCCCGACCACGCCCC";
    let lf = [
        &rand_bases(3_000, "L")[..3_000 - tail.len()],
        tail.as_slice(),
    ]
    .concat();
    let rf = rand_bases(3_000, "R");
    let win = [lf.as_slice(), &b"GGCCCC".repeat(3), &rf].concat();
    let ref_ctx = crate::genotype::LocusRefContext::from_window(&locus, 0, &win)
        .map_err(|e| e.to_string())?;
    let rep = b"GGCCCC".repeat(400);
    let seq = [&lf[1_000..2_945], &lf[2_970..], &rep, &rf[..1_500]].concat();
    let clip = u32::try_from(seq.len() - 1_518).map_err(|e| e.to_string())?;
    let read = RawReadRecord {
        qual: vec![30; seq.len()],
        pos0: 3_000,
        end0: 4_518,
        mapq: 60,
        cigar_ops: vec![(clip << 4) | 4, 1_518 << 4],
        seq,
        ..RawReadRecord::default()
    };
    let hit = locate_read_anchors(&read, &locus, &ref_ctx, &long_params());
    match hit.left_end {
        Some(le) if le.abs_diff(1_975) <= 2 => Ok(()),
        got => Err(format!("left_end {got:?}, want 1975")),
    }
}

#[test]
fn long_germline_size_is_centred_between_one_unit_slips() {
    // A candidate-dependent sd added a -ln sd(c) pull of ~kappa^2 * c units (ONT -0.96 at 1667:
    // reads centred on 1667 were called 1666). Past ~500 units nearly every read slips one unit,
    // 65 % of them up (HG002 Revio fit): HiFi 3x1666 + 10x1668 averages 1667.5 and is 1667.
    let p = ShortModelParams::default();
    let ont = [[1666; 9].as_slice(), &[1667; 3], &[1668; 7]].concat();
    let (best, (lo, hi)) = debiased_germline_units_and_ci(&ont, 0.0, (TechMode::Ont, &p));
    assert_eq!(best, 1667);
    assert!(lo <= 1667 && hi >= 1667);
    let hifi = [[1666; 3].as_slice(), &[1668; 10]].concat();
    let (best, _) = debiased_germline_units_and_ci(&hifi, 0.0, (TechMode::HiFi, &p));
    assert_eq!(best, 1667);
    let short = [8, 9, 9, 9, 9, 9, 9];
    assert_eq!(
        debiased_germline_units_and_ci(&short, 0.0, (TechMode::Ont, &p)).0,
        9
    );
    // A short clean het-like split stays at its mean: slips are rare at 10 units.
    let split = [9, 9, 9, 10, 10, 10, 10];
    assert_eq!(
        debiased_germline_units_and_ci(&split, 0.0, (TechMode::HiFi, &p)).0,
        10
    );
}

#[test]
fn gross_outliers_do_not_make_a_germline_cluster_somatic() {
    let p = &ShortModelParams::default();
    let germ = [[367, 535].as_slice(), &[1666; 4], &[1668; 6]].concat();
    assert!(estimate_somatic_sd(&germ, (TechMode::Ont, p)) < 1.0);
    // A broad mosaic keeps its spread: 1500..=1800 in steps of 20.
    let broad: Vec<u32> = (0..16).map(|i| 1_500 + 20 * i).collect();
    assert!(estimate_somatic_sd(&broad, (TechMode::Ont, p)) > 2.8);
    // Review probe: a majority sharing one count (MAD 0) must not zero a real somatic tail.
    let tail: Vec<u32> = (0..9).map(|i| 205 + 8 * i).collect();
    let mosaic = [[200; 11].as_slice(), &tail].concat();
    assert!(estimate_somatic_sd(&mosaic, (TechMode::HiFi, p)) > 2.8);
}

fn unit_obs(units: &[u32]) -> Vec<SpanningLongObs> {
    let dec = |u: u32| DecompositionResult {
        branch_idx: 0,
        branch_id: "default".to_owned(),
        repcn: u,
        allele_bp: u * 3,
        segment_counts: Vec::new(),
        motif_counts: vec![u],
        unit_chain: Vec::new(),
        purity: 1.0,
        ln_likelihood: 0.0,
        detected_variants: Vec::new(),
    };
    let obs = |(read_idx, &u): (usize, &u32)| SpanningLongObs {
        ev: None,
        read_idx,
        repeat_seq: Vec::new(),
        repeat_qual: Vec::new(),
        decomp: dec(u),
        unit_spans: Vec::new(),
        hp: None,
        cpg_meth: None,
        snv_calls: Vec::new(),
        flank_span_bp: None,
    };
    units.iter().enumerate().map(obs).collect()
}

/// Phases HiFi reads of a `(CGG)n` locus on `assay`; `Some((short, long))` cluster sizes.
pub(super) fn split_sizes(
    units: &[u32],
    assay: AssayMode,
) -> Result<Option<(usize, usize)>, String> {
    let locus =
        crate::catalog::parse_trgt_catalog("chr1\t3000\t3018\tID=T;MOTIFS=CGG;STRUC=(CGG)n\n")
            .map_err(|e| e.to_string())?
            .remove(0);
    let obs = unit_obs(units);
    let mode = (TechMode::HiFi, assay);
    let p = ShortModelParams::default();
    let phase = phase_diploid_spanning(&obs, &locus, crate::catalog::Karyotype::Xx, mode, &p);
    Ok(supported_split(&obs, &phase, (mode, &p)).map(|(a, b)| {
        let (lo, hi) = if a[0].decomp.repcn < b[0].decomp.repcn {
            (a, b)
        } else {
            (b, a)
        };
        (lo.len(), hi.len())
    }))
}

fn amplicon_split(units: &[u32]) -> Result<Option<(usize, usize)>, String> {
    split_sizes(units, AssayMode::Amplicon)
}

#[test]
fn amplicon_minority_long_allele_forms_an_allele() -> Result<(), String> {
    // PCR length bias: 17 of 499 reads (3.4 %) span the 1200-unit allele; the soft 0.05/0.95 EM
    // starts let the 482 short reads own the minority's weighted median and it collapsed (6/6).
    let units = [
        [5; 2].as_slice(),
        &[6; 476],
        &[7; 4],
        &[1199; 5],
        &[1200; 2],
        &[1201; 10],
    ]
    .concat();
    assert_eq!(amplicon_split(&units)?, Some((482, 17)));
    // Four clean reads of a distinct allele are enough on an amplicon (FXN x1.6 2666/2668).
    let units = [
        [8; 7].as_slice(),
        &[9; 479],
        &[10; 7],
        &[2666; 2],
        &[2668; 2],
    ]
    .concat();
    assert_eq!(amplicon_split(&units)?, Some((493, 4)));
    Ok(())
}

#[test]
fn amplicon_stutter_tail_and_duplicate_chimeras_stay_homozygous() -> Result<(), String> {
    // A +2/+3 stutter tail is not an allele (too close to the major one).
    let stutter = [
        [18; 4].as_slice(),
        &[19; 40],
        &[20; 400],
        &[21; 40],
        &[22; 12],
        &[23; 5],
    ];
    assert_eq!(amplicon_split(&stutter.concat())?, None);
    // Two or three duplicate PCR chimeras share one exact length (review probes: false hets 20/85).
    for (n_major, n_dup) in [(217, 3), (218, 2)] {
        let units = [
            vec![19; 40],
            vec![20; n_major],
            vec![21; 40],
            vec![85; n_dup],
        ]
        .concat();
        assert_eq!(amplicon_split(&units)?, None, "{n_dup} chimeras");
    }
    Ok(())
}

#[test]
fn broad_one_sided_mosaic_minority_is_an_allele() -> Result<(), String> {
    // Review probe: 475 reads at 30 plus 25 spread over 200-800 was folded into 30/30.
    let spread: Vec<u32> = (0..25).map(|i| 200 + 25 * i).collect();
    let units = [[30; 475].as_slice(), &spread].concat();
    assert_eq!(split_sizes(&units, AssayMode::Cas9)?, Some((475, 25)));
    assert_eq!(split_sizes(&units, AssayMode::Wgs)?, Some((475, 25)));
    Ok(())
}

#[test]
fn two_broad_expanded_reads_at_30x_are_an_allele() -> Result<(), String> {
    // Review probe: one expanded read is called, two (400, 600) gave 30/30.
    let units = [[30; 28].as_slice(), &[400, 600]].concat();
    assert_eq!(split_sizes(&units, AssayMode::Wgs)?, Some((28, 2)));
    Ok(())
}

#[test]
fn real_four_read_amplicon_alleles_of_1_to_3_kb_form() -> Result<(), String> {
    // Review probes: 4 of 497 reads at 200, 409 and 1000 units (0.8 %) are alleles.
    for u in [200, 409, 1_000] {
        let units = [[9; 493].as_slice(), &[u; 4]].concat();
        assert_eq!(amplicon_split(&units)?, Some((493, 4)), "{u} units");
    }
    Ok(())
}

#[test]
fn two_read_close_stutter_is_not_an_allele() -> Result<(), String> {
    // Review probes: 2 reads at +3 units (stutter) were hets at 60x and 120x.
    for n in [58, 118] {
        let units = [vec![30; n], vec![33; 2]].concat();
        assert_eq!(split_sizes(&units, AssayMode::Wgs)?, None, "{n} + 2");
    }
    Ok(())
}

#[test]
fn mad_cap_stops_at_a_fifth_of_the_cluster() {
    // 2 of 12 past the cap (ZNF713) stay germline; 3 of 12 (25 %) keep the observed spread.
    let p = &ShortModelParams::default();
    let three = [[300, 367, 535].as_slice(), &[1666; 4], &[1668; 5]].concat();
    assert!(estimate_somatic_sd(&three, (TechMode::Ont, p)) > 2.8);
    // Reads within the cap times the tech sd are not past it (tbciiont 7x4 + ONT-noise 5 + a
    // CCGCCG prefix pair misread as body 10: the 5 kept sd 1.9 and the 10 pulled 4 to 5).
    let tbc = [4, 4, 4, 4, 4, 4, 4, 5, 10];
    let sd = estimate_somatic_sd(&tbc, (TechMode::Ont, p));
    assert!(sd < 1.0, "{sd}");
    assert_eq!(
        debiased_germline_units_and_ci(&tbc, sd, (TechMode::Ont, p)).0,
        4
    );
}

/// The kept/total ratio scales `flank_depth`, which calibration took from on-target reads only.
#[test]
fn distinct_ratio_counts_on_target_records_only() {
    let rec = |name: &[u8], off_target| RawReadRecord {
        qname: name.to_vec(),
        off_target,
        ..RawReadRecord::default()
    };
    let reads = [
        rec(b"a", false),
        rec(b"a", false),
        rec(b"b", false),
        rec(b"c", true),
        rec(b"d", true),
    ];
    let (kept, ratio) = distinct_long_records(&reads).unwrap_or_default();
    assert_eq!(kept.len(), 4);
    assert!((ratio - 2.0 / 3.0).abs() < 1e-12, "{ratio}");
}

/// ws-18 (ONT C9): a spanning read holding only ~100 bp of left flank overflows the projected
/// window by > 5 kb. One noisy kilobase at the window edge (low-quality ONT stretch) failed the
/// `> 5 kb` gap's end-piece prefilter although the whole gap is repeat, so it became censored.
#[test]
fn noisy_end_piece_of_a_long_overflow_gap_still_anchors() -> Result<(), String> {
    let rf = rand_bases(3_000, "R");
    let (locus, ref_ctx) = gaa_locus_ctx(&rf)?;
    let junk = rand_bases(3_000, "J");
    // Indel-dense (fails motif purity, passes grammar), and 600 bp junk in the gap's last
    // kilobase junk: that piece fails the grammar, the whole gap passes.
    let rep: Vec<u8> = (0..2_460_usize)
        .flat_map(|u| match u {
            1_650..1_850 => junk[3 * (u % 900)..3 * (u % 900) + 3].to_vec(),
            _ => b"GAA".to_vec(),
        })
        .enumerate()
        .filter_map(|(i, b)| (i % 40 != 39).then_some(b))
        .collect();
    let seq = [&rand_bases(3_000, "L")[2_900..], &rep, &rf[..1_500]].concat();
    // Aligned from 10 bp before the locus (as minimap2 does on C9), the rest soft-clipped.
    let clip = u32::try_from(seq.len() - 1_534).map_err(|e| e.to_string())?;
    let read = RawReadRecord {
        qual: vec![30; seq.len()],
        pos0: 2_990,
        end0: 4_524,
        mapq: 60,
        cigar_ops: vec![(clip << 4) | 4, 1_534 << 4],
        seq,
        ..RawReadRecord::default()
    };
    let hit = locate_read_anchors(&read, &locus, &ref_ctx, &long_params());
    match (hit.left_end, hit.right_start) {
        (Some(le), Some(rs)) if le.abs_diff(100) <= 2 && rs.abs_diff(7_296) <= 2 => Ok(()),
        got => Err(format!("anchors {got:?}, want (100, 7296)")),
    }
}

#[test]
fn medoid_fallback_scales_allele_bp_when_repcn_differs() {
    assert_eq!(scaled_medoid_bp(9, 27, 9, 3), 27);
    assert_eq!(scaled_medoid_bp(9, 27, 10, 3), 30);
    assert_eq!(scaled_medoid_bp(19, 69, 20, 3), 72);
    assert_eq!(scaled_medoid_bp(11, 33, 10, 3), 30);
    assert_eq!(scaled_medoid_bp(20, 50, 5, 4), 20);
}
