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
