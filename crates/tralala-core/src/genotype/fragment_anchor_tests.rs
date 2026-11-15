use super::locate_read_anchors;
use crate::automaton::{DecompScratch, decompose_slice};
use crate::catalog::parse_trgt_catalog;
use crate::genotype::params::ShortModelParams;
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
            let hit = locate_read_anchors(&rec, &locus, &ctx, &ShortModelParams::default());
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

/// hg38 `FXS_FMR1` flanks (chrX:147911850-147912050 and 147912110-147912310), GC-rich.
const FMR1_LEFT: &[u8] = b"GGAGGGAACAGCGTTGATCACGTGACGTGGTTTCAGTGTTTACACCCGCAGCGGGCCGGGGGTTCGGCCTCAGTCAGGCGCTCAGCTCCGTTTCGG\
TTTCACTTCCGGTGGAGGGCCGCCTCTGAGCGGGCGGCGGGCCGACGGCGAGCGCGGGCGGCGGCGGTGACGGAGGCGCCGCTGCCAGGGGGCGTGCGGCAGCG";
const FMR1_RIGHT: &[u8] = b"CTGGGCCTCGAGCGCCCGCAGCCCACCTCTCGGGGGCGGGCTCCCGGCGCTAGCAGGGCTGAAGAGAAGATGGAGGAGCTGGTGGTGGAAGTGCGGG\
GCTCCAATGGCGCTTTCTACAAGGTACTTGGCTCTAGGGCAGGCCCCATCTTCGCCCTTCCTTCCCTCCCTTTTCTTCTTGGTGTCGGCGGGAGGCAGGCCCG";

/// Sim reseq2 read (`FXS_FMR1.c2.1:300`): a 16 bp exact flank seed, then 3 errors in the last
/// 10 GC-rich flank bases. It used to fall through to an in-repeat read, whose placement
/// window grows with allele length and pushed the 44-unit allele to 50.
#[test]
fn exact_flank_seed_anchors_a_read_with_errors_next_to_the_junction() -> Result<(), String> {
    let mut specs =
        parse_trgt_catalog("chrX\t200\t260\tID=FMR1;MOTIFS=CGG,AGG;STRUC=(CGG)n(AGG)n\n")
            .map_err(|e| e.to_string())?;
    let locus = specs.remove(0);
    let window = [FMR1_LEFT, &b"CGG".repeat(20), FMR1_RIGHT].concat();
    let ctx = LocusRefContext::from_window(&locus, 0, &window).map_err(|e| e.to_string())?;
    let seq = b"CCGCTGCCAGGGGGCGAGCGGCGGCTCGGCGGAGGCGGCGGCGGCGGCGGCGGAGGCGGCGGCGTCGGCGGCGGCGGCGGCGGAGGCGG\
CGGAGGCGGCGGCGGCGGCGGCGGCCGTGGCGGCGGCGGCGGCGGAGGCGGCGGCGGCGGCG"
        .to_vec();
    let rec = RawReadRecord {
        qual: vec![37; seq.len()],
        pos0: 202,
        end0: 262,
        mapq: 28,
        cigar_ops: vec![(54 << 4) | 4, 60 << 4, (37 << 4) | 4],
        seq,
        ..RawReadRecord::default()
    };
    let hit = locate_read_anchors(&rec, &locus, &ctx, &ShortModelParams::default());
    if hit.left_end == Some(26) {
        Ok(())
    } else {
        Err(format!("left_end {:?}, want Some(26)", hit.left_end))
    }
}

/// A read starting inside the 16 bp poly-A flank whose mapping does not confirm the coordinates
/// (soft-clipped elsewhere): a 9 bp all-A rescue anchor fits at any offset, so it must not anchor.
/// Before, the junction landed early and the slice gained up to 7 A's (FRDA reseq2 19 → 21).
#[test]
fn homopolymer_rescue_anchor_does_not_place_the_junction() -> Result<(), String> {
    let mut specs = parse_trgt_catalog("chr9\t200\t218\tID=FXN;MOTIFS=GAA;STRUC=(GAA)n\n")
        .map_err(|e| e.to_string())?;
    let locus = specs.remove(0);
    let window = [LEFT, &b"GAA".repeat(6), RIGHT].concat();
    let ctx = LocusRefContext::from_window(&locus, 0, &window).map_err(|e| e.to_string())?;
    let mut scratch = DecompScratch::default();
    let hap = [LEFT, &b"GAA".repeat(19), RIGHT].concat();
    let mut bad = Vec::new();
    for a_run in 10..=15 {
        let h = 200 - a_run;
        let rec = RawReadRecord {
            seq: hap[h..h + 150].to_vec(),
            qual: vec![37; 150],
            pos0: 5_000,
            end0: 5_150,
            mapq: 60,
            cigar_ops: vec![150 << 4],
            ..RawReadRecord::default()
        };
        let hit = locate_read_anchors(&rec, &locus, &ctx, &ShortModelParams::default());
        if let (Some(le), Some(rs)) = (hit.left_end, hit.right_start)
            && le <= rs
        {
            let cn = decompose_slice(&locus, &hit.seq_plus[le..rs], None, false, &mut scratch);
            if cn.repcn != 19 || le != a_run {
                bad.push((a_run, le, cn.repcn));
            }
        }
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!("misplaced (a_run, left_end, repcn): {bad:?}"))
    }
}

/// hg38 `SCA7_ATXN7` flanks (chr3:63912485-63912685 and 63912715-63912915); the right flank
/// opens with near-periodic `CCGCCGCCTCCG`.
const SCA7_LEFT: &[u8] = b"CCACCCGGTCCGCGGGCCGCGCACGCCGCCGGAACTCCCTGGCGCCTCCTTAAAAAACGGCCCCCGCGCGACTCTTTCCCCCTTTTTTTTG\
TTACATTGTAGGAGCGGAAAGAATGTCGGAGCGGGCCGCGGATGACGTCAGGGGGGAGCCGCGCCGCGCGGCGGCGGCGGCGGGCGGAGCAGCGGCCGCGGCCGCCCGG";
const SCA7_RIGHT: &[u8] = b"CCGCCGCCTCCGCAGCCCCAGCGGCAGCAGCACCCGCCACCGCCGCCACGGCGCACACGGCCGGAGGACGGCGGGCCCGGCGCCGCCTCCACC\
TCGGCCGCCGCAATGGCGACGGTCGGGGAGCGCAGGCCTCTGCCCAGTCCTGAAGTGATGCTGGGACAGTCGTGGAATCTGTGGGTTGAGGCTTCCAAACTTCCTGG";

/// Reads ending 10-20 bp into SCA7's near-periodic right flank, soft-clipped so the mapping
/// cannot confirm coordinates: the exact flank match is unique, so it anchors and the slice is
/// 28 CAG. Before, the flank was decomposed as CAG units (partials said >= 31; 28 called 35).
#[test]
fn unique_exact_match_anchors_a_near_periodic_flank() -> Result<(), String> {
    let mut specs = parse_trgt_catalog("chr3\t200\t230\tID=SCA7;MOTIFS=CAG;STRUC=(CAG)n\n")
        .map_err(|e| e.to_string())?;
    let locus = specs.remove(0);
    let window = [SCA7_LEFT, &b"CAG".repeat(10), SCA7_RIGHT].concat();
    let ctx = LocusRefContext::from_window(&locus, 0, &window).map_err(|e| e.to_string())?;
    let mut scratch = DecompScratch::default();
    let hap = [SCA7_LEFT, &b"CAG".repeat(28), SCA7_RIGHT].concat();
    let mut bad = Vec::new();
    for r_flank in 10..=20 {
        let end = 200 + 84 + r_flank;
        let rec = RawReadRecord {
            seq: hap[end - 150..end].to_vec(),
            qual: vec![37; 150],
            pos0: i64::try_from(end - 150).map_err(|e| e.to_string())?,
            end0: 260,
            mapq: 60,
            cigar_ops: vec![(110 << 4), (40 << 4) | 4],
            ..RawReadRecord::default()
        };
        let hit = locate_read_anchors(&rec, &locus, &ctx, &ShortModelParams::default());
        let cn = match (hit.left_end, hit.right_start) {
            (Some(le), Some(rs)) if le <= rs => {
                decompose_slice(&locus, &hit.seq_plus[le..rs], None, false, &mut scratch).repcn
            }
            _ => 0,
        };
        if cn != 28 {
            bad.push((r_flank, hit.right_start, cn));
        }
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!("(right flank bp, right_start, repcn): {bad:?}"))
    }
}

/// hg38 `SCA37_DAB1` flanks (chr1:57366843-57367043 and 57367118-57367318); the right flank opens
/// `AAATAAAT`, which a read ending inside `(AAAAT)n` also shows (`..AAAAT AAAT`).
const DAB1_LEFT: &[u8] = b"TCCATGCTGTTCTGAATATCTCTTAGCAAAGCTGGAAAGAATGAAGCCCAGGAATGTAAACTGACTATATAAATCACACAAGGCCAGGCA\
CAGTGGCTCACACCTATAATCCCGACACTTTGGGAGGCAGAGGCAGGTGGACCACTTTAGCCCAGGAGTTCGAGACCAGCCTGGGCAACACAGTGAGACCCTGTCTCCAC";
const DAB1_RIGHT: &[u8] = b"AAATAAATTAGCCAGGCATGGTGCCATACATCTGTAATCCTAGTTACCTGGGAGGCTGACTTGGGAGGACCACTTCAGCCAGGGAGGCTGAGG\
CTGCAGTAAGCTGTGATGGCACTACTGCACTTCAGCCTGGGTAAAAGAGCATGACCCTGTCTCAAAAAAAACAAAAAAAAGTCACACAAAATGGTACTCTGAAAAAA";

/// Real twin reads (ERR1341796) at SCA37 7/17 were called 6/7: reads ending 4 bp into the
/// repeat-like right flank took an 8 bp rescue anchor 4 bp early and counted 6 units.
#[test]
fn rescue_anchor_rejects_a_flank_piece_that_also_fits_the_repeat() -> Result<(), String> {
    let mut specs =
        parse_trgt_catalog("chr1\t200\t275\tID=SCA37;MOTIFS=AAAAT,GAAAT;STRUC=(AAAAT)n(GAAAT)n\n")
            .map_err(|e| e.to_string())?;
    let locus = specs.remove(0);
    let window = [DAB1_LEFT, &b"AAAAT".repeat(15), DAB1_RIGHT].concat();
    let ctx = LocusRefContext::from_window(&locus, 0, &window).map_err(|e| e.to_string())?;
    let mut scratch = DecompScratch::default();
    let hap = [DAB1_LEFT, &b"AAAAT".repeat(7), DAB1_RIGHT].concat();
    let mut bad = Vec::new();
    for r_flank in 0..=12 {
        let end = 200 + 35 + r_flank;
        let rec = RawReadRecord {
            seq: hap[end - 150..end].to_vec(),
            qual: vec![37; 150],
            pos0: i64::try_from(end - 150).map_err(|e| e.to_string())?,
            end0: i64::try_from(end).map_err(|e| e.to_string())? + 40,
            mapq: 60,
            cigar_ops: vec![150 << 4],
            ..RawReadRecord::default()
        };
        let hit = locate_read_anchors(&rec, &locus, &ctx, &ShortModelParams::default());
        if let (Some(le), Some(rs)) = (hit.left_end, hit.right_start)
            && le <= rs
        {
            let cn = decompose_slice(&locus, &hit.seq_plus[le..rs], None, false, &mut scratch);
            if cn.repcn != 7 {
                bad.push((r_flank, rs - le, cn.repcn));
            }
        }
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!("(right flank bp, slice bp, repcn): {bad:?}"))
    }
}
