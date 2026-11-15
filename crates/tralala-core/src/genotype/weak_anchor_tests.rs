use super::{irr_mate_end_llrs, weighted_irr_mass};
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
        read_len: u32::try_from(seq.len()).unwrap_or(0),
        end_llrs: irr_mate_end_llrs(&read, side, (&locus, &ref_ctx), &prof.short_model),
        anchor_mapq: 60,
        canonical_motif: b"CCG".to_vec(),
    };
    lens.iter()
        .map(|&l| weighted_irr_mass(&irr, l, &prof))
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
/// (phase 27: `r(150) / r(200)` 2e-4). Against the phase consensus no phase may do so.
#[test]
fn interruptions_inside_a_mate_are_not_flank_evidence() {
    let w = [FMR1_LEFT, &b"CGG".repeat(20), FMR1_RIGHT].concat();
    let unit = [b"CGG".repeat(9), b"AGG".to_vec()].concat().repeat(7);
    let purity = 1.0 - 1.0 / 30.0;
    let ratios: Vec<f64> = (0..30)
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
        lo > 1.0 && hi < 4.0 * lo,
        "r(200) / r(150) over phases: {lo} .. {hi}"
    );
}

/// Rates of an anchored `IRR` (`seq`, anchored left) on the first branch of `catalog`'s locus
/// at `lens`, its single-segment flag, and the pre-WS-2B purity-window rates.
fn scoped_rates(catalog: &str, seq: &[u8], lens: &[u32]) -> (bool, Vec<f64>, Vec<f64>) {
    use crate::genotype::fragment::ClassifiedFragments;
    use crate::genotype::short_grid::select_active_branches;
    use crate::genotype::short_rates::anchored_irr_point_rate;
    let Ok(mut loci) = parse_trgt_catalog(catalog) else {
        return (false, Vec::new(), Vec::new());
    };
    let locus = loci.remove(0);
    let w = random_window();
    let Ok(ref_ctx) = LocusRefContext::from_window(&locus, 0, &w) else {
        return (false, Vec::new(), Vec::new());
    };
    let prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &GenotypeConfig::default());
    let p = &prof.short_model;
    let branches = select_active_branches(&locus, &ClassifiedFragments::default(), p);
    let Some(branch) = branches.first() else {
        return (false, Vec::new(), Vec::new());
    };
    let read = RawReadRecord {
        seq: seq.to_vec(),
        qual: vec![37; seq.len()],
        ..RawReadRecord::default()
    };
    let irr = AnchoredIrrFrag {
        anchor_dist_bp: 168,
        irr_repeat_bp: 148,
        read_len: u32::try_from(seq.len()).unwrap_or(0),
        end_llrs: irr_mate_end_llrs(&read, (true, Some(true), 1.0), (&locus, &ref_ctx), p),
        anchor_mapq: 60,
        canonical_motif: crate::seq::canonical_motif(&branch.unit_seqs[0]),
    };
    let window = |l: u32| {
        let pad = p.min_anchor_bp - 1;
        let (lo, reach) = (168 + 148, 168 + l as usize + pad);
        let hi = reach.max(if reach >= lo { lo + pad } else { 0 });
        2.0 * prof.rho * prof.gc_ratio * prof.insert_mass_range(lo, hi)
    };
    let rates = lens
        .iter()
        .map(|&l| anchored_irr_point_rate(&irr, l, branch, &prof))
        .collect();
    (
        branch.single_segment,
        rates,
        lens.iter().map(|&l| window(l)).collect(),
    )
}

/// WS-2D scope: HTT- and DM2-like (multi-segment, literal) loci keep the purity-window
/// placement exactly; a single-motif locus uses the weak-anchor weights (the 3 bp flank piece
/// makes 141 bp far less likely than 150, where the window scores them alike).
#[test]
fn weak_anchor_weights_apply_to_single_segment_loci_only() {
    let w = random_window();
    let seq = [&w[197..200], &b"CGG".repeat(50)[..148]].concat();
    let lens = [141, 150, 400];
    for catalog in [
        "chrX\t200\t260\tID=H;MOTIFS=CGG,CCG;STRUC=(CGG)nCAACAGCCGCCA(CCG)n\n",
        "chrX\t200\t260\tID=D;MOTIFS=CGG,CAGA,CA;STRUC=(CGG)n(CAGA)n(CA)n\n",
    ] {
        let (single, rates, window) = scoped_rates(catalog, &seq, &lens);
        assert!(!single && !rates.is_empty(), "{catalog}");
        assert_eq!(rates, window, "{catalog}");
    }
    let (single, rates, window) = scoped_rates(
        "chrX\t200\t260\tID=T;MOTIFS=CGG;STRUC=(CGG)n\n",
        &seq,
        &lens,
    );
    assert!(single);
    assert!(rates[1] > 100.0 * rates[0], "141 / 150: {rates:?}");
    assert!(window[1] < 1.5 * window[0], "window 141 / 150: {window:?}");
}
