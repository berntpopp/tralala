use crate::automaton::DecompScratch;
use crate::catalog::parse_trgt_catalog;
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::fragment::reconcile_and_classify_short;
use crate::genotype::types::{GenotypeConfig, LocusRefContext, RawReadRecord};
use crate::rng::RngStream;

/// A random flank ending in `(GGA)10` next to `(GCA)n`, a 39-unit allele no read encloses, and
/// spanning pairs whose repeat-side read holds 12..=18 bp of that flank in its soft clip (the
/// periodic piece anchors nowhere; where it does, the read encloses). The flank explains those
/// bases better than the repeat by more than `spanning_far_trim_min_llr`: the bound must be
/// 117 bp, not 117 + the clipped flank (TCF4 v3 132 bp, 25/44).
#[test]
fn clipped_near_motif_flank_is_not_counted_as_spanning_repeat() -> Result<(), String> {
    let mut specs = parse_trgt_catalog("chr18\t200\t230\tID=X;MOTIFS=GCA;STRUC=(GCA)n\n")
        .map_err(|e| e.to_string())?;
    let locus = specs.remove(0);
    let mut rng = RngStream::new(0x3D, "WS3G_CLIP_FLANK");
    let mut rand = |n: usize| -> Vec<u8> {
        (0..n)
            .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
            .collect()
    };
    let left = [rand(170), b"GGA".repeat(10)].concat();
    let right = [b"T".to_vec(), rand(299)].concat();
    let window = [&left[..], &b"GCA".repeat(10), &right[..]].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window).map_err(|e| e.to_string())?;
    let hap = [&left[..], &b"GCA".repeat(39), &right[..]].concat();
    let prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &GenotypeConfig::default());
    let mut scratch = DecompScratch::default();
    let mate = |seq: Vec<u8>, (pos0, flag): (i64, u16), (cigar_ops, lead): (Vec<u32>, u32)| {
        RawReadRecord {
            qname: b"p".to_vec(),
            qual: vec![37; seq.len()],
            end0: pos0 + 150,
            mapq: 60,
            seq,
            pos0,
            flag,
            cigar_ops,
            lead_soft_clip: lead,
            ..RawReadRecord::default()
        }
    };
    let (mut bad, mut spanning) = (Vec::new(), 0);
    for clip_flank in 12..=18_usize {
        let h = 200 - clip_flank;
        let clip = u32::try_from(clip_flank + 117).map_err(|e| e.to_string())?;
        let reads = [
            mate(hap[30..180].to_vec(), (30, 0x63), (vec![150 << 4], 0)),
            mate(
                hap[h..h + 151].to_vec(),
                (230, 0x93),
                (vec![(clip << 4) | 4, (151 - clip) << 4], clip),
            ),
        ];
        let f = reconcile_and_classify_short(&reads, &locus, &ref_ctx, &prof, &mut scratch);
        let got: Vec<u32> = f.spanning_pairs.iter().map(|s| s.min_repeat_bp).collect();
        spanning += got.len();
        if got.iter().any(|&bp| bp != 117) {
            bad.push((clip_flank, got));
        }
    }
    if spanning < 4 {
        Err(format!("only {spanning} spanning pairs"))
    } else if bad.is_empty() {
        Ok(())
    } else {
        Err(format!(
            "(clipped flank bp, spanning min_repeat_bp): {bad:?}"
        ))
    }
}

/// `HG002` `chr14:96768742` `(CCTT)5` (truth 20,20) sits in a degenerate `CT`-rich stretch whose
/// flanks look alike. Read pair `2:1171:7600:15655` lies wholly right of the tract; its forward
/// mate (`39M112S`) matches the reference for 39 bp, then reads 112 bp of low-quality junk.
/// A left-flank-like piece anchored it, so the 126 bp after it counted as repeat overhang: no
/// unit decomposes there, yet the raw overhang kept a 120 bp bound (called 20,132).
#[test]
fn an_overhang_with_no_repeat_units_bounds_nothing() -> Result<(), String> {
    let bed = "chr14\t96768742\t96768762\tID=RW_neg_chr14_96768742;MOTIFS=CCTT;STRUC=(CCTT)n\n";
    let locus = parse_trgt_catalog(bed)
        .map_err(|e| e.to_string())?
        .remove(0);
    let ref_ctx = LocusRefContext::from_window(&locus, 96_768_342, CHR14_WINDOW.as_bytes())
        .map_err(|e| e.to_string())?;
    let prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &GenotypeConfig::default());
    let read =
        |(seq, qual): (&str, &str), (pos0, end0, flag): (i64, i64, u16), cigar| RawReadRecord {
            qname: b"A00744:46:HV3C3DSXX:2:1171:7600:15655".to_vec(),
            seq: seq.as_bytes().to_vec(),
            qual: qual.bytes().map(|b| b - 33).collect(),
            pos0,
            end0,
            mapq: 60,
            flag,
            trail_soft_clip: if flag == 163 { 112 } else { 0 },
            cigar_ops: cigar,
            ..RawReadRecord::default()
        };
    let mut fwd = read(
        CHR14_FWD,
        (96_768_777, 96_768_816, 163),
        vec![39 << 4, (112 << 4) | 4],
    );
    let cigar = vec![76 << 4, (20 << 4) | 2, 55 << 4, (1 << 4) | 2, 20 << 4];
    let mut rev = read(CHR14_REV, (96_768_849, 96_769_021, 83), cigar);
    (fwd.next_pos0, rev.next_pos0) = (rev.pos0, fwd.pos0);
    let mut scratch = DecompScratch::default();
    let f = reconcile_and_classify_short(&[fwd, rev], &locus, &ref_ctx, &prof, &mut scratch);
    let bounds: Vec<u32> = f.spanning_pairs.iter().map(|s| s.min_repeat_bp).collect();
    if bounds.iter().all(|&bp| bp <= 20) {
        Ok(())
    } else {
        Err(format!("spanning min_repeat_bp {bounds:?}"))
    }
}

/// `hg38` `chr14:96768343-96769162`.
const CHR14_WINDOW: &str = concat!(
    "CCCACAGAGGGCACACCAGGAAGGCACACTACAGTTGCAAGAACGAACGGGAAAACAGAGGAAGTGAGGTCAGCTGAAGGGAGATAAAGGGCAGAGCCTC",
    "CACAAGCCAGCCTATGAGTGCCCCTCTCCCCTTGCTCTCCTTCCCTTCCTCCTCCCTCCCTTCCTCCCTCCTTCTTTCCTTCCTTCCCAGCCTTGCTTCC",
    "CTCCCTTCCATCCGTCCTTTCTTCCATCCCTCCCTCCCTCCCTTCCTCCCTACATCCTTCCTCTCTCTCCCTCCCTCCCTTCCATCCTTCCTCCCTCTCT",
    "CCCTTCCATCCTTCCTCCCTCCCTTCTTCCTCCTTCCCTTCCTTCTTCCTTCCTTCCTTCCCTTCCTCCTTCCCTTCTTTCCTTCCATCCTTCCTCCTTC",
    "CCTTCCTTCCTTCCTTCCTTCATCCTTCCCTCCCTCCCTGCCTTCCATCCTTCCTCCTTCCTTCCTCCCTCCCTTCCTTCTTTCCTTCCTCCCTCCCTCC",
    "CTCGCTTGCTTCCTCTCTCCCTCCCTTCCTTCCTATCTTCATTCCTTCCTTCCTCCCTCCCTCCTTCCTTCTTTCTTCCTTCCTTCCCTCCTTCTTTCTT",
    "TCTTTCCTTCCTTCTTCCCTTCCTTCCTCCCTCCCTCACTCCCTCCTTCCTTCTTTCCTTTCTTCCTCCCTCCCTCACTCCCTCCTTCTTTCTTTCCTTC",
    "CTTCCTCCCTCCCTCACTCCCTCCTTCCTTCTTTCCTTCCTCCTCCCTTCCTCCCTCCTTCCTTCTTTCCTTACCTCCTTCCTTCTTCCCTCCCCTCTCC",
    "CTTCCTTCCTTCCTTCCTTC",
);

/// The pair's forward mate (`39M112S`) and its `Phred+33` qualities.
const CHR14_FWD: (&str, &str) = (
    "CCCTGCCTTCCATCCTTCCTCCTTCCTTCCTCCCTCCCTACCTAAATACCTACCAACCGCACACCCACGCGAGCGTAATCACTCCCACCCGTGCATCAGATAGTAAGGAGGTGCGGACGACCGGCCGCGCTGGGGCGGGGGTCGGGGCGGG",
    "FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF::,:F,,:,,,,,,,,,,,F,F:F,F:F:F,,::F,,,,,,,,,,,:,,,,,,,,,,,,,,,,,,:,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,:,,,,,,::,,",
);

/// Review of 1a1e125: an `HTT`-like `CAG` allele of 80 units (240 bp, between read and fragment
/// length) and a spanning pair whose repeat-side read holds 101 bp of it with a substitution every
/// 11 bp and one deleted base. The noisy overhang is still repeat: it bounds the allele.
#[test]
fn a_noisy_cag_overhang_still_bounds_the_allele() -> Result<(), String> {
    let locus = parse_trgt_catalog("chr4\t200\t230\tID=HTT;MOTIFS=CAG;STRUC=(CAG)n\n")
        .map_err(|e| e.to_string())?
        .remove(0);
    let mut rng = RngStream::new(0x47, "WS10A_NOISY_CAG");
    let mut rand = |n: usize| -> Vec<u8> {
        (0..n)
            .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
            .collect()
    };
    let (left, right) = (rand(200), rand(600));
    let window = [&left[..], &b"CAG".repeat(10), &right[..]].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window).map_err(|e| e.to_string())?;
    let prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &GenotypeConfig::default());
    let mut noisy = b"CAG".repeat(34);
    for i in (5..noisy.len()).step_by(11) {
        noisy[i] = if noisy[i] == b'A' { b'T' } else { b'A' };
    }
    noisy.remove(50);
    let mate = |seq: Vec<u8>, pos0: i64, flag: u16| RawReadRecord {
        qname: b"p".to_vec(),
        qual: vec![30; seq.len()],
        end0: pos0 + 151,
        mapq: 60,
        cigar_ops: vec![151 << 4],
        seq,
        pos0,
        flag,
        ..RawReadRecord::default()
    };
    let (p1, p2) = (150, 330);
    let mut r1 = mate([&left[150..], &noisy[..101]].concat(), p1, 0x63);
    let mut r2 = mate(right[100..251].to_vec(), p2, 0x93);
    (r1.next_pos0, r2.next_pos0) = (p2, p1);
    let mut scratch = DecompScratch::default();
    let f = reconcile_and_classify_short(&[r1, r2], &locus, &ref_ctx, &prof, &mut scratch);
    let got: Vec<u32> = f.spanning_pairs.iter().map(|s| s.min_repeat_bp).collect();
    if got.len() == 1 && got[0] >= 60 {
        Ok(())
    } else {
        Err(format!("spanning min_repeat_bp {got:?}"))
    }
}

/// The pair's reverse mate (`76M20D55M1D20M`).
const CHR14_REV: (&str, &str) = (
    "GCTTCCTCTCTCCCTCCCTTCCTTCCTATCTTCATTCCTTCCTTCCTCCCTCCCTCCTTCCTTCTTTCTTCCTTCCTTCCTTCCTTCTTCCCTTCCTTCCTCCCTCCCTCACTCCCTCCTTCCTTCTTTCCTTCCTCCTCCCTTCCTCCCT",
    "FFFFFF,F,F,FFF,:FFFFFF:F:FFFFF,FF:,FFF:FFFFFFFFF:FFF::::F,F:F:FF,FFF::FFFFFF:FF::FFF:,FFF,:F:FFFFFFF:FFFFFFFFF:FFFFFFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFF",
);
