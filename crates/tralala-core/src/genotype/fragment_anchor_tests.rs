use super::locate_read_anchors;
use crate::automaton::{DecompScratch, decompose_slice};
use crate::catalog::parse_trgt_catalog;
use crate::genotype::types::{LocusRefContext, RawReadRecord};

/// hg38 `FRDA_FXN` flanks (chr9:69037086-69037286 and 69037304-69037504): a poly-A run abuts GAA.
const LEFT: &[u8] = b"ACTTTGGGATTGGTTGCCAGTGCTTAAAAGTTAGGACTTAGAAAATGGATTTCCTGGCAGGACGCGGTGGCTCATGCCCATAATCTCAGCACTTTGGGAG\
GCCTAGGAAGGTGGATCACCTGAGGTCCGGAGTTCAAGACTAACCTGGCCAACATGGTGAAACCCAGTATCTACTAAAAAATACAAAAAAAAAAAAAAAA";
const RIGHT: &[u8] = b"AATAAAGAAAAGTTAGCCGGGCGTGGTGTCGCGCGCCTGTAATCCCAGCTACTCCAGAGGCTGCGGCAGGAGAATCGCTTGAGCCCGGGAGGCAGAGGTT\
GCATTAAGCCAAGATCGCCCAATGCACTCCGGCCTGGGCGACAGAGCAAGACTCCGTCTCAAAAAATAATAATAATAAATAAAAATAAAAAATAAAATGG";

/// Error-free 150 bp reads tiled at every offset over `units` GAA: each enclosing read's repeat
/// slice must count `units`. Short terminal anchors used to absorb a GAA into the poly-A flank
/// (one mismatch tolerated, -1 unit) and 20 bp boundary probes clipped at the 40 bp window edge
/// shifted into the flank (+1 unit).
#[test]
fn enclosing_slices_keep_the_flank_boundary_next_to_a_homopolymer() -> Result<(), String> {
    let mut specs = parse_trgt_catalog("chr9\t200\t218\tID=FXN;MOTIFS=GAA;STRUC=(GAA)n\n")
        .map_err(|e| e.to_string())?;
    let locus = specs.remove(0);
    let window = [LEFT, &b"GAA".repeat(6), RIGHT].concat();
    let ctx = LocusRefContext::from_window(&locus, 0, &window).map_err(|e| e.to_string())?;
    let mut scratch = DecompScratch::default();
    let mut bad = Vec::new();
    for units in [6_usize, 8, 19] {
        let hap = [LEFT, &b"GAA".repeat(units), RIGHT].concat();
        for h in 0..=hap.len() - 150 {
            let pos0 = i64::try_from(h.min(200)).map_err(|e| e.to_string())?;
            let rec = RawReadRecord {
                seq: hap[h..h + 150].to_vec(),
                qual: vec![37; 150],
                pos0,
                end0: pos0 + 150,
                mapq: 60,
                cigar_ops: vec![150 << 4],
                ..RawReadRecord::default()
            };
            let hit = locate_read_anchors(&rec, &locus, &ctx);
            if let (Some(le), Some(rs)) = (hit.left_end, hit.right_start)
                && le <= rs
            {
                let cn =
                    decompose_slice(&locus, &hit.seq_plus[le..rs], None, false, &mut scratch).repcn;
                if usize::try_from(cn).ok() != Some(units) {
                    bad.push((units, h, cn));
                }
            }
        }
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!("miscounted (units, offset, repcn): {bad:?}"))
    }
}
