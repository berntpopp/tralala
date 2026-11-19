use super::{irr_mate_end_llrs, partial_far_weight, weighted_irr_mass};
use crate::catalog::parse_trgt_catalog;
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::fragment::AnchoredIrrFrag;
use crate::genotype::types::{GenotypeConfig, LocusRefContext, RawReadRecord};
use crate::seq::revcomp_bytes;

/// hg38 `FXS_FMR1` flanks (chrX:147911850-147912050 and 147912110-147912310), GC-rich.
const FMR1_LEFT: &[u8] = b"GGAGGGAACAGCGTTGATCACGTGACGTGGTTTCAGTGTTTACACCCGCAGCGGGCCGGGGGTTCGGCCTCAGTCAGGCGCTCAGCTCCGTTTCGG\
TTTCACTTCCGGTGGAGGGCCGCCTCTGAGCGGGCGGCGGGCCGACGGCGAGCGCGGGCGGCGGCGGTGACGGAGGCGCCGCTGCCAGGGGGCGTGCGGCAGCG";
const FMR1_RIGHT: &[u8] = b"CTGGGCCTCGAGCGCCCGCAGCCCACCTCTCGGGGGCGGGCTCCCGGCGCTAGCAGGGCTGAAGAGAAGATGGAGGAGCTGGTGGTGGAAGTGCGGG\
GCTCCAATGGCGCTTTCTACAAGGTACTTGGCTCTAGGGCAGGCCCCATCTTCGCCCTTCCTTCCCTCCCTTTTCTTCTTGGTGTCGGCGGGAGGCAGGCCCG";

/// 200 bp pseudo-random flanks (`LCG`) around `(CGG)20`, the locus at 200..260.
fn random_window() -> Vec<u8> {
    let mut x = 0x9e37_79b9_7f4a_7c15_u64;
    let mut rnd = |n: usize| -> Vec<u8> {
        (0..n)
            .map(|_| {
                x = x
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1_442_695_040_888_963_407);
                b"ACGT"[usize::try_from(x >> 62).unwrap_or(0)]
            })
            .collect()
    };
    let left = rnd(200);
    [left, b"CGG".repeat(20), rnd(200)].concat()
}

/// Insert masses for allele lengths `lens` of an anchored `IRR` whose in-repeat mate is `seq`
/// (`side`: anchored left, BAM strand, purity), its anchored mate 168 bp from the junction.
fn masses(window: &[u8], seq: &[u8], side: (bool, Option<bool>, f64), lens: &[usize]) -> Vec<f64> {
    let Ok(mut loci) = parse_trgt_catalog("chrX\t200\t260\tID=T;MOTIFS=CGG;STRUC=(CGG)n\n") else {
        return Vec::new();
    };
    let locus = loci.remove(0);
    let Ok(ref_ctx) = LocusRefContext::from_window(&locus, 0, window) else {
        return Vec::new();
    };
    let prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &GenotypeConfig::default());
    let read = RawReadRecord {
        seq: seq.to_vec(),
        qual: vec![37; seq.len()],
        ..RawReadRecord::default()
    };
    let irr = AnchoredIrrFrag {
        anchor_dist_bp: 168,
        irr_repeat_bp: 0,
        anchored_left: side.0,
        read_len: u32::try_from(seq.len()).unwrap_or(0),
        end_llrs: irr_mate_end_llrs(&read, side, (&locus, &ref_ctx), &prof.short_model),
        anchor_mapq: 60,
        canonical_motif: b"CCG".to_vec(),
        unique_anchor: true,
        irr_seq: Vec::new(),
        kmer_branches: Vec::new(),
    };
    lens.iter()
        .map(|&l| weighted_irr_mass(&irr, l, (true, true, 0), &prof))
        .collect()
}

/// `m[1] / m[0]` of two masses (`0` when the helper failed).
fn ratio(m: &[f64]) -> f64 {
    m.first().zip(m.get(1)).map_or(0.0, |(a, b)| b / a)
}

/// 1.0x plateau (WS-2B): a 151 bp in-repeat mate opening with 3 bp of left flank then 148 bp
/// of CGG fits a 150 bp allele, but a 141 bp one would put 7 bp of right flank at its end.
/// The 3 bp piece used to be invisible (rate flat to 4x within the 9 bp slack).
#[test]
fn a_short_flank_piece_bounds_an_in_repeat_mate() {
    let w = random_window();
    let seq = [&w[197..200], &b"CGG".repeat(50)[..148]].concat();
    let m = masses(&w, &seq, (true, Some(true), 1.0), &[141, 150]);
    assert!(ratio(&m) > 100.0, "141 / 150: {m:?}");
}

/// Right-anchored path: 148 bp CGG then 3 bp of right flank; its near end is the right one.
#[test]
fn a_right_anchored_mate_reads_its_near_piece_at_the_right_end() {
    let w = random_window();
    let seq = [&b"CGG".repeat(50)[2..150], &w[260..263]].concat();
    let m = masses(&w, &seq, (false, Some(true), 1.0), &[141, 150]);
    assert!(ratio(&m) > 100.0, "141 / 150: {m:?}");
}

/// Unknown strand averages both: the reverse-complemented plateau read keeps its evidence for
/// 150 over 141, while claiming the wrong strand loses the flank piece (150 scores far lower).
#[test]
fn an_unknown_strand_averages_both_strands() {
    let w = random_window();
    let seq = revcomp_bytes(&[&w[197..200], &b"CGG".repeat(50)[..148]].concat());
    let unknown = masses(&w, &seq, (true, None, 1.0), &[141, 150]);
    let wrong = masses(&w, &seq, (true, Some(true), 1.0), &[141, 150]);
    assert!(ratio(&unknown) > 50.0, "unknown 141 / 150: {unknown:?}");
    let at_150 = |m: &[f64]| m.get(1).copied().unwrap_or(0.0);
    assert!(
        at_150(&unknown) > 100.0 * at_150(&wrong),
        "{unknown:?} vs {wrong:?}"
    );
}

/// A pure in-repeat mate shows no flank: its placements grow with the allele.
#[test]
fn a_pure_in_repeat_mate_grows_with_the_allele() {
    let w = random_window();
    let seq = b"CGG".repeat(60)[1..152].to_vec();
    let m = masses(&w, &seq, (true, Some(true), 1.0), &[150, 400]);
    assert!(ratio(&m) > 3.0, "150 / 400: {m:?}");
}

/// FMR1-like `(CGG)9AGG` mates between the real GC-rich flanks (review of 64eeba6): comparing
/// each base with the one a period away flagged both the base before an AGG and the AGG
/// itself (+7 nats per interruption), so some phases favoured a ~read-length allele 1000x
/// (phase 27: `r(150) / r(200)` 2e-4). Against the phase consensus no AGG position may do so.
/// Compared within one unit phase (`ph mod 3`): since WS-6C the unit phase itself fixes which
/// flank bases a 150 bp allele makes the read overhang, which is real evidence; so is an AGG
/// among those overhanging bases (phase 27: 4x the others of its unit phase, not 1000x).
#[test]
fn interruptions_inside_a_mate_are_not_flank_evidence() {
    let w = [FMR1_LEFT, &b"CGG".repeat(20), FMR1_RIGHT].concat();
    let unit = [b"CGG".repeat(9), b"AGG".to_vec()].concat().repeat(7);
    let purity = 1.0 - 1.0 / 30.0;
    for unit_phase in 0..3 {
        let ratios: Vec<f64> = (unit_phase..30)
            .step_by(3)
            .map(|ph| {
                ratio(&masses(
                    &w,
                    &unit[ph..ph + 151],
                    (true, Some(true), purity),
                    &[150, 200],
                ))
            })
            .collect();
        let (lo, hi) = ratios
            .iter()
            .fold((f64::MAX, 0.0_f64), |(l, h), &r| (l.min(r), h.max(r)));
        assert!(
            lo > 1.0 && hi < 8.0 * lo,
            "r(200) / r(150) over AGG positions, unit phase {unit_phase}: {lo} .. {hi}"
        );
    }
}

/// hg38 `HD_HTT` flanks (chr4:3074676-3074876 and 3074966-3075166).
const HTT_LEFT: &[u8] = b"GGGGGCTGCCGGGACGGGTCCAAGATGGACGGCCGCTCAGGTTCTGCTTTTACCTGCGGCCCAGAGCCCCATTCATTGCCCC\
GGTGCTGAGCGGCGCCGCGAGTCGGCCCGAGGCCTCCGGGGACTGCCGTGCCGGGCGGGAGACCGCCATGGCGACCCTGGAAAAGCTGATGAAGGCCTTCGAGTCCCTCAAGTCCTTC";
const HTT_RIGHT: &[u8] = b"CCTCCTCAGCTTCCTCAGCCGCCGCCGCAGGCACAGCCGCTGCTGCCTCAGCCGCAGCCGCCCCCGCCGCCGCCCCCGCCGCCACC\
CGGCCCGGCTGTGGCTGAGGAGCCGCTGCACCGACCGTGAGTTTGGGCCCGCTGCAGCTCCCTGTCCCGGCGGGTCCCAGGCTACGGCGGGGATGGCGGTAACCCTGCAGCCTG";
const HTT: &str = "chr4\t200\t290\tID=HD_HTT;MOTIFS=CAG,CCG;STRUC=(CAG)nCAACAGCCGCCA(CCG)n\n";

/// Anchored `IRR` rates of mate `seq` (`side`: anchored left, BAM strand, purity) on the
/// first active branch of `catalog` over `window`.
fn branch_rates(
    catalog: &str,
    window: &[u8],
    seq: &[u8],
    side: (bool, Option<bool>, f64),
    lens: &[u32],
) -> Vec<f64> {
    calibrated_branch_rates(catalog, window, seq, side, (lens, None))
}

/// [`branch_rates`] with the branch's unit length set as `branch_calib` fits it from enclosing
/// reads (`Some(unit)`: `unit` bp, no intercept).
fn calibrated_branch_rates(
    catalog: &str,
    window: &[u8],
    seq: &[u8],
    side: (bool, Option<bool>, f64),
    (lens, unit): (&[u32], Option<u32>),
) -> Vec<f64> {
    use crate::genotype::fragment::ClassifiedFragments;
    use crate::genotype::short_grid::select_active_branches;
    use crate::genotype::short_rates::anchored_irr_point_rate;
    let Ok(mut loci) = parse_trgt_catalog(catalog) else {
        return Vec::new();
    };
    let locus = loci.remove(0);
    let Ok(ref_ctx) = LocusRefContext::from_window(&locus, 0, window) else {
        return Vec::new();
    };
    let prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &GenotypeConfig::default());
    let p = &prof.short_model;
    let branches = select_active_branches(&locus, &ClassifiedFragments::default(), p);
    let (Some(mut branch), Some(cm)) = (branches.first().cloned(), locus.canonical_motifs.first())
    else {
        return Vec::new();
    };
    if let Some(u) = unit {
        (branch.unit_bp, branch.bp_offset) = (u, 0);
    }
    let branch = &branch;
    let read = RawReadRecord {
        seq: seq.to_vec(),
        qual: vec![37; seq.len()],
        ..RawReadRecord::default()
    };
    let irr = AnchoredIrrFrag {
        anchor_dist_bp: 168,
        irr_repeat_bp: crate::num::f64_to_u32_clamped(
            (side.2 * crate::num::usize_to_f64(seq.len())).floor(),
        ),
        anchored_left: side.0,
        read_len: u32::try_from(seq.len()).unwrap_or(0),
        end_llrs: irr_mate_end_llrs(&read, side, (&locus, &ref_ctx), p),
        anchor_mapq: 60,
        canonical_motif: cm.clone(),
        unique_anchor: true,
        irr_seq: seq.to_vec(),
        kmer_branches: Vec::new(),
    };
    let mut fr = ClassifiedFragments::default();
    fr.anchored_irrs.push(irr);
    crate::genotype::short_grid::mark_kmer_branches(&mut fr, &branches, p);
    let Some(irr) = fr.anchored_irrs.pop() else {
        return Vec::new();
    };
    lens.iter()
        .map(|&l| {
            anchored_irr_point_rate(
                &irr,
                (l.div_euclid(branch.unit_bp.max(1)), l),
                branch,
                &prof,
            )
        })
        .collect()
}

/// HTT reseq2 0.9x (WS-2D): a right-anchored mate opening with 2 bp of left flank ends in the
/// `CAACAGCCGCCA` literal, 19 bp short of the right flank. Its `CCACC` end matched the right
/// flank's `CCTCC` better than the read's `CAG` phases (+5 nats), so a 144 bp allele beat the
/// true 168 bp one. That end is next to the literal, not a `CAG` segment: it is not weighed.
#[test]
fn body_sequence_at_a_mate_end_is_not_flank_evidence() {
    let lit: &[u8] = b"CAACAGCCGCCA";
    let w = [
        HTT_LEFT,
        &b"CAG".repeat(19),
        lit,
        &b"CCG".repeat(7),
        HTT_RIGHT,
    ]
    .concat();
    let allele = [&b"CAG".repeat(45), lit, &b"CCG".repeat(7)].concat();
    let seq = [&HTT_LEFT[198..], &allele[..149]].concat();
    let r = branch_rates(HTT, &w, &seq, (false, Some(true), 0.91), &[144, 168]);
    assert!(ratio(&r) > 1.0, "168 / 144: {r:?}");
}

/// hg38 `FRDA_FXN` flanks (chr9:69037086-69037286 and 69037304-69037504): poly-A, `A`-rich.
const FXN_LEFT: &[u8] = b"ACTTTGGGATTGGTTGCCAGTGCTTAAAAGTTAGGACTTAGAAAATGGATTTCCTGGCAGGACGCGGTGGCTCATGCCCATAAT\
CTCAGCACTTTGGGAGGCCTAGGAAGGTGGATCACCTGAGGTCCGGAGTTCAAGACTAACCTGGCCAACATGGTGAAACCCAGTATCTACTAAAAAATACAAAAAAAAAAAAAAAA";
const FXN_RIGHT: &[u8] = b"AATAAAGAAAAGTTAGCCGGGCGTGGTGTCGCGCGCCTGTAATCCCAGCTACTCCAGAGGCTGCGGCAGGAGAATCGCTTGAGCCCGG\
GAGGCAGAGGTTGCATTAAGCCAAGATCGCCCAATGCACTCCGGCCTGGGCGACAGAGCAAGACTCCGTCTCAAAAAATAATAATAATAAATAAAAATAAAAAATAAAATGG";

/// FRDA deepedge 19/48 (WS-7F): a right-anchored pure `GAA` mate ends in 8 bp of the `A`-rich
/// right flank (purity 148/151). The TRGT `(GAA)n(GAAGGA)n` puts `GAAGGA` at the right junction,
/// so that end was not weighed: its purity window allowed 3 bp and the 8 bp piece could not
/// fit 144 bp, only a 156 bp allele (90x more mass). A one-tract branch (`GAA` fit by
/// `branch_calib`) weighs both ends: the piece fits either allele alike.
#[test]
fn a_one_tract_mate_is_weighed_next_to_an_empty_second_segment() {
    let cat = "chr9\t200\t218\tID=FRDA;MOTIFS=GAA,GAAGGA;STRUC=(GAA)n(GAAGGA)n\n";
    let w = [FXN_LEFT, &b"GAA".repeat(6), FXN_RIGHT].concat();
    let seq = [&b"GAA".repeat(48)[1..], &FXN_RIGHT[..8]].concat();
    let side = (false, Some(true), 148.0 / 151.0);
    let r = calibrated_branch_rates(cat, &w, &seq, side, (&[156, 144], Some(3)));
    assert!(ratio(&r) > 0.5, "144 / 156: {r:?}");
}

/// Per junction: an end is weighed only next to a repeat segment of the mate's motif family
/// (rotation, strand, period, or an interruption unit such as FMR1's `AGG`).
#[test]
fn ends_are_weighed_next_to_their_own_motif_only() {
    use super::{edge_units, end_weighted};
    use crate::seq::canonical_motif;
    let edges = |line: &str| {
        parse_trgt_catalog(line)
            .ok()
            .and_then(|l| {
                l.first()
                    .and_then(|x| x.branches.first())
                    .map(|b| edge_units(&b.segments))
            })
            .unwrap_or_default()
    };
    let cag = canonical_motif(b"CAG");
    let [l, r] = edges(HTT);
    assert!(end_weighted(&l, &cag) && !end_weighted(&r, &cag));
    let [l, r] = edges("chr3\t200\t290\tID=DM2;MOTIFS=CAGG,CAGA,CA;STRUC=(CAGG)n(CAGA)n(CA)n\n");
    let (cagg, ca) = (canonical_motif(b"CAGG"), canonical_motif(b"CA"));
    assert!(end_weighted(&l, &cagg) && !end_weighted(&r, &cagg));
    assert!(end_weighted(&r, &ca) && !end_weighted(&l, &ca));
    let fmr1 = [b"CGG".to_vec(), b"AGG".to_vec()];
    assert!(end_weighted(&fmr1, &canonical_motif(b"CCG")));
}

/// A partial's tail of 105 bp: an allele holding it weighs 1, one 1 bp short takes `llr[1]`, one
/// past the kept far-flank bases or with a ratio below the floor takes the floor.
#[test]
fn partial_far_weight_is_one_inside_ratio_at_the_end_and_floored() {
    let far = [0.0, 2.0, -40.0];
    let floor = 0.05;
    assert!((partial_far_weight(&far, (105, 105), floor) - 1.0).abs() < 1e-12);
    assert!((partial_far_weight(&far, (105, 120), floor) - 1.0).abs() < 1e-12);
    assert!((partial_far_weight(&far, (105, 104), floor) - 2.0_f64.exp()).abs() < 1e-9);
    assert!((partial_far_weight(&far, (105, 103), floor) - floor).abs() < 1e-12);
    assert!((partial_far_weight(&far, (105, 90), floor) - floor).abs() < 1e-12);
    // Not capped above: two bases reading THAP11's flank (+7.5) keep their full weight.
    let thap = partial_far_weight(&[0.0, -1.9, 7.5], (116, 114), floor);
    assert!((thap - 7.5_f64.exp()).abs() < 1e-6, "{thap}");
}

/// FRDA: a right-anchored partial opens with 13 bp of its poly-A left flank (no anchor there)
/// before `(GAA)34`. The default range must reach the true placement (13 flank bases): cut at 12,
/// it took the floor while a 3 bp shifted placement fit the poly-A at +13 (19/34 called 19/35).
#[test]
fn default_far_flank_range_reaches_a_low_complexity_flank() {
    let p = crate::genotype::params::ShortModelParams::default();
    let left = [b"CTGACCTTCGG".as_slice(), &[b'A'; 21]].concat();
    let right = b"GTTGGCAGCTTCAGACCTCGG".to_vec();
    let tail = [&[b'A'; 13][..], &b"GAA".repeat(34)].concat();
    let qual = vec![37; tail.len()];
    let ends = super::end_flank_llrs(
        (&tail, &qual),
        (&left, &right),
        (3, p.partial_far_flank_max_bp),
        (Some(true), 1.0),
        &p,
    );
    let pre = ends.first().map(|e| e.0.clone()).unwrap_or_default();
    assert!(pre.len() > 13, "kept {}", pre.len());
    assert!(
        pre[13] >= pre[10],
        "true {} vs shifted {}",
        pre[13],
        pre[10]
    );
}

/// WS-2M: an overhang reading the flank's last 90 bases, less `del` and plus `ins` random
/// bases `at` bases from the junction, on either side: `(gap-free, gap-aware)` ratio at its
/// true placement.
fn flank_indel_llrs((del, ins): (usize, usize), at: usize, at_start: bool) -> (f64, f64) {
    let p = crate::genotype::params::ShortModelParams::default();
    let mut rng = crate::rng::RngStream::new(7, "WS2M_UNIT");
    let mut random = |n: usize| -> Vec<u8> {
        (0..n)
            .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
            .collect()
    };
    let flank = random(120);
    let inserted = random(ins);
    // The flank read toward the repeat (junction last).
    let toward: Vec<u8> = if at_start {
        flank.clone()
    } else {
        flank.iter().rev().copied().collect()
    };
    let cut = toward.len() - at;
    let over = [&toward[30..cut - del], &inserted, &toward[cut..]].concat();
    let tail = if at_start {
        [&over[..], &b"CAG".repeat(15)].concat()
    } else {
        let rev: Vec<u8> = over.iter().rev().copied().collect();
        [&b"CAG".repeat(15)[..], &rev].concat()
    };
    let qual = vec![37; tail.len()];
    let sc = super::EndScorer::new((&tail, &qual), (3, 1.0), &p);
    let mut far = super::side_llrs(&sc, &flank, (at_start, over.len()));
    let gap_free = far[over.len()];
    super::gap::add_flank_indels(&sc, &flank, (at_start, &mut far), &p);
    (gap_free, far[over.len()])
}

#[test]
fn a_flank_deletion_keeps_the_true_placement_but_not_at_the_junction() {
    for at_start in [true, false] {
        let (gap_free, gapped) = flank_indel_llrs((12, 0), 30, at_start);
        assert!(
            gap_free < 0.0 && gapped > 50.0,
            "{at_start}: {gap_free} -> {gapped}"
        );
        // Two bases from the junction the deletion is another allele length: not rescued.
        let (gap_free, gapped) = flank_indel_llrs((12, 0), 2, at_start);
        assert!(gapped < 0.0, "{at_start}: {gap_free} -> {gapped}");
    }
}

/// The insertion branch: up to `far_flank_max_indel_bp` (15) inserted bases are rescued, one
/// more is not.
#[test]
fn a_flank_insertion_is_rescued_up_to_the_indel_cap() {
    for at_start in [true, false] {
        let (gap_free, gapped) = flank_indel_llrs((0, 15), 30, at_start);
        assert!(
            gap_free < 0.0 && gapped > 50.0,
            "{at_start}: {gap_free} -> {gapped}"
        );
        let (gap_free, gapped) = flank_indel_llrs((0, 16), 30, at_start);
        assert!(gapped < 0.0, "{at_start}: {gap_free} -> {gapped}");
    }
}

/// hg38 `FTDALS1_C9orf72` flanks (chr9:27573329-27573528 and 27573547-27573746): the left one
/// ends in `CGCCCC`, one mismatch from the `GGCCCC` unit.
const C9_LEFT: &[u8] = b"AAATGCGTCGAGCTCTGAGGAGAGCCCCCGCTTCTACCCGCGCCTCTTCCCGGCAGCCGAACCCCAAACAGCCACCCGCCAGGATGC\
CGCCTCCTCACTCACCCACTCGCCACCGCCTGCGCCTCCGCCGCCGCGGGCGCAGGCACCGCAACCGCAGCCCCGCCCCGGGCCCGCCCCCGGGCCCGCCCCGACCACGCCCC";
const C9_RIGHT: &[u8] = b"TAGCGCGCGACTCCTGAGTTCCAGAGCTTGCTACAGGCTGCGGTTGTTTCCCTCCTTGTTTTCTTCTGGTTAATCTTTATCAGGTCTTT\
TCTTGTTCACCCTCAGCGAGTACTGTGAGAGCAAGTAGTGGGGAGAGAGGGTGGGAAAAACAAAAACACACACCTCCTAAACCCACACCTGCTCTTGCTAGACCCCGCCCC";

const C9: &str = "chr9\t200\t218\tID=C9;MOTIFS=GGCCCC;STRUC=(GGCCCC)n\n";

/// [`masses`] at the C9orf72 locus (`(GGCCCC)3` in the reference), anchored mate 168 bp away.
fn c9_masses(seq: &[u8], side: (bool, Option<bool>, f64), lens: &[usize]) -> Vec<f64> {
    let w = [C9_LEFT, &b"GGCCCC".repeat(3), C9_RIGHT].concat();
    let Ok(mut loci) = parse_trgt_catalog(C9) else {
        return Vec::new();
    };
    let locus = loci.remove(0);
    let Ok(ref_ctx) = LocusRefContext::from_window(&locus, 0, &w) else {
        return Vec::new();
    };
    let prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 6, &GenotypeConfig::default());
    let read = RawReadRecord {
        seq: seq.to_vec(),
        qual: vec![37; seq.len()],
        ..RawReadRecord::default()
    };
    let irr = AnchoredIrrFrag {
        anchor_dist_bp: 168,
        irr_repeat_bp: 0,
        anchored_left: side.0,
        read_len: u32::try_from(seq.len()).unwrap_or(0),
        end_llrs: irr_mate_end_llrs(&read, side, (&locus, &ref_ctx), &prof.short_model),
        anchor_mapq: 60,
        canonical_motif: b"CCCCGG".to_vec(),
        unique_anchor: true,
        irr_seq: Vec::new(),
        kmer_branches: Vec::new(),
    };
    lens.iter()
        .map(|&l| weighted_irr_mass(&irr, l, (true, true, 0), &prof))
        .collect()
}

/// C9orf72 `13/25` (WS-6C): 151 bp in-repeat mates of a 25-unit (150 bp) allele next to the
/// left flank's `CGCCCC`. Only one in six bp shifts of an in-repeat mate keeps the read's unit
/// phase, so a mate pinned in phase to the flank (`C` + 25 units, or `CGCCCC` + 24 units + `G`)
/// fits 25 units about as well as 26; phase-blind interior placements made 26 up to ~7x likelier.
#[test]
fn an_in_phase_c9_mate_fits_25_units_as_well_as_26() {
    let rep = b"GGCCCC".repeat(30);
    let flank_unit = [&b"CGCCCC"[..], &rep[..145]].concat();
    let one_flank_base = [&b"C"[..], &rep[..150]].concat();
    for seq in [flank_unit, one_flank_base] {
        let m = c9_masses(&seq, (true, Some(true), 1.0), &[150, 156]);
        assert!(ratio(&m) < 2.5, "26 / 25: {m:?}");
        assert!(ratio(&m) > 0.4, "26 / 25: {m:?}");
    }
}

/// The same in-phase fit on every strand path: right-anchored (25 units + the right flank's
/// `T`), the BAM holding the reverse complement (`Some(false)`), and an unmapped mate of unknown
/// strand (`None`). The wrong strand's consensus is no rotation of the unit; it used to count
/// phase-blind at weight 1/2, so an unknown-strand mate favoured 26 about 4x.
#[test]
fn an_in_phase_c9_mate_fits_25_as_26_on_every_strand_path() {
    let rep = b"GGCCCC".repeat(30);
    let left = [&b"C"[..], &rep[..150]].concat();
    let right = [&rep[..150], &b"T"[..]].concat();
    let cases = [
        (left.clone(), (true, Some(true))),
        (revcomp_bytes(&left), (true, Some(false))),
        (revcomp_bytes(&left), (true, None)),
        (right.clone(), (false, Some(true))),
        (revcomp_bytes(&right), (false, Some(false))),
        (revcomp_bytes(&right), (false, None)),
    ];
    for (seq, (anchored_left, strand)) in cases {
        let m = c9_masses(&seq, (anchored_left, strand, 1.0), &[150, 156]);
        let r = ratio(&m);
        assert!(
            r < 2.5 && r > 0.4,
            "{anchored_left} {strand:?} 26 / 25: {m:?}"
        );
    }
}

/// Loose cross-phase bound: over the six unit phases of a pure 151 bp mate, `26 / 25` varies
/// less than 20x, so no single bp shift of a read decides between adjacent alleles.
#[test]
fn c9_unit_phases_agree_within_20x() {
    let w = [C9_LEFT, &b"GGCCCC".repeat(3), C9_RIGHT].concat();
    let rep = b"GGCCCC".repeat(30);
    for strand in [Some(true), None] {
        let r: Vec<f64> = (0..6)
            .map(|s| {
                ratio(&branch_rates(
                    C9,
                    &w,
                    &rep[s..s + 151],
                    (true, strand, 1.0),
                    &[150, 156],
                ))
            })
            .collect();
        let (lo, hi) = r
            .iter()
            .fold((f64::MAX, 0.0_f64), |(a, b), &x| (a.min(x), b.max(x)));
        assert!(
            lo > 0.0 && hi < 20.0 * lo,
            "{strand:?} 26 / 25 per phase: {r:?}"
        );
    }
}

/// WS-6A: a mate opening with 3 bp of left flank then 148 bp of `CGG` fits a 147 bp allele but
/// not a 144 bp one. At 144 bp it can still come from a +1-unit stutter template, so it keeps
/// stutter-weighted placement mass there (it was ~1e-7 of the 147 bp rate); 147 bp still wins.
#[test]
fn an_in_repeat_mate_one_unit_long_is_placed_through_stutter() {
    let w = random_window();
    let seq = [&w[197..200], &b"CGG".repeat(50)[..148]].concat();
    let cat = "chrX\t200\t260\tID=T;MOTIFS=CGG;STRUC=(CGG)n\n";
    let r = branch_rates(cat, &w, &seq, (true, Some(true), 0.91), &[144, 147]);
    let at = |i: usize| r.get(i).copied().unwrap_or(0.0);
    assert!(at(0) > 1e-3 * at(1), "144 bp vs 147 bp: {r:?}");
    assert!(at(1) > 3.0 * at(0), "147 bp must still win: {r:?}");
}

/// `RCPS_EIF4A3`-like mixed-unit locus: units `C` (20 bp, primary), `B` (18 bp) and `A` (20 bp),
/// reference `BABAAAA` (136 bp) between [`random_window`]'s flanks.
const EIF_A: &[u8] = b"CCTCGCTGTGCCGCTGCCGA";

fn eif_masses(seq: &[u8], lens: &[usize]) -> Vec<f64> {
    let (b, w) = (&b"CCTCGCTGCCGCTGCCGA"[..], random_window());
    let rep = [b, EIF_A, b, &EIF_A.repeat(4)].concat();
    let window = [&w[..200], &rep, &w[260..]].concat();
    let cat = "chr17\t200\t336\tID=E;MOTIFS=CCTCGCTGCGCCGCTGCCGA,CCTCGCTGCCGCTGCCGA,\
CCTCGCTGTGCCGCTGCCGA;STRUC=(CCTCGCTGCGCCGCTGCCGA)n(CCTCGCTGCCGCTGCCGA)n(CCTCGCTGTGCCGCTGCCGA)n\n";
    let Ok(mut loci) = parse_trgt_catalog(cat) else {
        return Vec::new();
    };
    let locus = loci.remove(0);
    let Ok(ref_ctx) = LocusRefContext::from_window(&locus, 0, &window) else {
        return Vec::new();
    };
    let prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &GenotypeConfig::default());
    let read = RawReadRecord {
        seq: seq.to_vec(),
        qual: vec![37; seq.len()],
        ..RawReadRecord::default()
    };
    let side = (false, Some(true), 1.0);
    let irr = AnchoredIrrFrag {
        anchor_dist_bp: 168,
        irr_repeat_bp: 0,
        anchored_left: false,
        read_len: u32::try_from(seq.len()).unwrap_or(0),
        end_llrs: irr_mate_end_llrs(&read, side, (&locus, &ref_ctx), &prof.short_model),
        anchor_mapq: 60,
        canonical_motif: b"CCGCTGCCGACCTCGCTGTG".to_vec(),
        unique_anchor: true,
        irr_seq: Vec::new(),
        kmer_branches: Vec::new(),
    };
    lens.iter()
        .map(|&l| weighted_irr_mass(&irr, l, (true, true, 0), &prof))
        .collect()
}

/// EIF4A3 10/16 was called 10/22 with a point CI: on a mixed-unit locus an allele's length is
/// no multiple of the primary unit, so unit-phased placement let a mate's flank-like far end
/// count at one bp residue mod 20 only, spiking the rate at whichever grid length hit it. The
/// mate is placed phase-blind there: its rate moves smoothly bp by bp (phased: 1e-6 dips and
/// 2x steps).
#[test]
fn a_mixed_unit_mate_has_no_single_in_phase_length() {
    let w = random_window();
    let seq = [&w[197..200], &EIF_A.repeat(8)[..148]].concat();
    let lens: Vec<usize> = (160..=200).collect();
    let m = eif_masses(&seq, &lens);
    assert_eq!(m.len(), lens.len());
    for p in m.windows(2) {
        assert!(p[1] < 1.2 * p[0] && p[0] < 1.2 * p[1], "{m:?}");
    }
}

/// A unit-k-mer in-repeat mate carries the locus's first motif as its label whatever its units
/// (`best_irr_motif_purity_with_kmers`). On `RCPS_EIF4A3` that is the pathogenic `C` unit, so the
/// reference `B`/`A` branch scored every reference-like mate at the motif-mismatch floor and only
/// a `C` expansion explained them (capture exome: 134 of 206 called carriers). A branch whose
/// units cover the mate's bases places it.
#[test]
fn a_kmer_labelled_mate_of_the_branch_units_is_placed() {
    let (b, w) = (&b"CCTCGCTGCCGCTGCCGA"[..], random_window());
    let rep = [b, EIF_A, b, &EIF_A.repeat(4)].concat();
    let window = [&w[..200], &rep, &w[260..]].concat();
    let cat = "chr17\t200\t336\tID=E;MOTIFS=CCTCGCTGCGCCGCTGCCGA,CCTCGCTGCCGCTGCCGA,\
CCTCGCTGTGCCGCTGCCGA;STRUC=(CCTCGCTGCCGCTGCCGA)n(CCTCGCTGTGCCGCTGCCGA)n\n";
    let seq = [&rep[..], &EIF_A.repeat(2)].concat()[..151].to_vec();
    let r = branch_rates(cat, &window, &seq, (true, Some(true), 1.0), &[176, 196]);
    assert_eq!(r.len(), 2, "{r:?}");
    assert!(
        r.iter().all(|&x| x > 1e-6),
        "B/A mate on the B/A branch: {r:?}"
    );
}

/// ws-13d: a `C` mate of `RCPS_EIF4A3` is ~0.9 covered by the `B`/`A` reference branch's
/// 12-mers, above `pair_irr_min_purity_kmers`, so the reference branch absorbed a real `C`
/// expansion's mates (sim: 1 of 3 carriers flagged). Only branches near the mate's best
/// coverage place it: the `B`/`A` mate on the reference branch, the `C` mate not.
#[test]
fn only_the_best_covering_branch_places_a_kmer_mate() -> Result<(), String> {
    use crate::genotype::fragment::ClassifiedFragments;
    use crate::genotype::short_grid::{mark_kmer_branches, select_active_branches};
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../packs/RCPS_EIF4A3/pack.json"
    );
    let json = std::fs::read_to_string(path).map_err(|e| e.to_string())?;
    let locus = crate::catalog::load_pack_json(&json, "hg38").map_err(|e| e.to_string())?;
    let p = GenotypeConfig::default().short_model;
    let branches = select_active_branches(&locus, &ClassifiedFragments::default(), &p);
    let reference = branches
        .first()
        .map(|b| b.branch_id.clone())
        .ok_or("no branch")?;
    let b = &b"CCTCGCTGCCGCTGCCGA"[..];
    let ab = [b, EIF_A, b, &EIF_A.repeat(6)].concat()[..151].to_vec();
    let c = b"CCTCGCTGCGCCGCTGCCGA".repeat(8)[..151].to_vec();
    let mut fr = ClassifiedFragments::default();
    for seq in [ab, c] {
        fr.anchored_irrs.push(AnchoredIrrFrag {
            anchor_dist_bp: 168,
            irr_repeat_bp: 151,
            anchored_left: true,
            read_len: 151,
            end_llrs: Vec::new(),
            anchor_mapq: 60,
            canonical_motif: locus.canonical_motifs.first().cloned().unwrap_or_default(),
            unique_anchor: true,
            irr_seq: seq,
            kmer_branches: Vec::new(),
        });
    }
    mark_kmer_branches(&mut fr, &branches, &p);
    let placed: Vec<bool> = (fr.anchored_irrs.iter())
        .map(|a| a.kmer_branches.contains(&reference))
        .collect();
    assert_eq!(placed, [true, false], "B/A mate, C mate on {reference}");
    Ok(())
}
