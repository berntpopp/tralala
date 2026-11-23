use super::{
    FlankRepeatMemo, is_locus_repeat_substring, locate_read_anchors, locate_read_anchors_memo,
};
use crate::automaton::{DecompScratch, decompose_slice};
use crate::catalog::parse_trgt_catalog;
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::{LocusRefContext, RawReadRecord};
use crate::seq::revcomp_bytes;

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

/// The same poly-A rescue confirmed only by position: it anchors on the locus contig, but a
/// mate mapped on another contig at those coordinates confirms nothing.
#[test]
fn coordinate_confirmed_rescue_requires_the_locus_contig() -> Result<(), String> {
    let locus = parse_trgt_catalog("chr9\t200\t218\tID=FXN;MOTIFS=GAA;STRUC=(GAA)n\n")
        .map_err(|e| e.to_string())?
        .remove(0);
    let window = [LEFT, &b"GAA".repeat(6), RIGHT].concat();
    let ctx = LocusRefContext::from_window(&locus, 0, &window).map_err(|e| e.to_string())?;
    let (p, memo) = (ShortModelParams::default(), FlankRepeatMemo::default());
    let hap = [LEFT, &b"GAA".repeat(19), RIGHT].concat();
    for a_run in 10..=15_usize {
        let h = 200 - a_run;
        let pos0 = i64::try_from(h).map_err(|e| e.to_string())?;
        let rec = RawReadRecord {
            ref_id: 1,
            seq: hap[h..h + 150].to_vec(),
            qual: vec![37; 150],
            pos0,
            end0: pos0 + 150,
            mapq: 60,
            cigar_ops: vec![150 << 4],
            ..RawReadRecord::default()
        };
        let left =
            |contig| locate_read_anchors_memo(&rec, &ctx, (&locus, &p, &memo, contig)).left_end;
        assert_eq!(left(Some(1)), Some(a_run), "a_run {a_run}");
        assert_ne!(left(Some(0)), Some(a_run), "a_run {a_run}");
    }
    Ok(())
}

/// Reads holding 30 bp of a periodic flank (AC / TG runs at the repeat) and no far flank go
/// through the 20 bp boundary rescue, trusted only when the mapping agrees within 30 bp: on the
/// locus contig they anchor, on another contig at the same coordinates they do not.
#[test]
fn boundary_rescue_coordinates_require_the_locus_contig() -> Result<(), String> {
    let locus = parse_trgt_catalog("chr1\t200\t260\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n")
        .map_err(|e| e.to_string())?
        .remove(0);
    let bg = |n: usize| -> Vec<u8> { (0..n).map(|i| b"ACGT"[(i * 7 + (i >> 2)) % 4]).collect() };
    let (lf, rf) = (
        [bg(170), b"AC".repeat(15)].concat(),
        [b"TG".repeat(15), bg(170)].concat(),
    );
    let window = [lf.as_slice(), &b"CAG".repeat(20), &rf].concat();
    let ctx = LocusRefContext::from_window(&locus, 0, &window).map_err(|e| e.to_string())?;
    let (p, memo) = (ShortModelParams::default(), FlankRepeatMemo::default());
    let mk = |seq: Vec<u8>, pos0: i64| RawReadRecord {
        ref_id: 1,
        qual: vec![37; seq.len()],
        end0: pos0 + 150,
        cigar_ops: vec![150 << 4],
        seq,
        pos0,
        mapq: 60,
        ..RawReadRecord::default()
    };
    let left = mk([b"AC".repeat(15), b"CAG".repeat(40)].concat(), 170);
    let right = mk([b"CAG".repeat(40), b"TG".repeat(15)].concat(), 140);
    let hit = |r: &RawReadRecord, c| locate_read_anchors_memo(r, &ctx, (&locus, &p, &memo, c));
    assert!(hit(&left, Some(1)).left_end.is_some());
    assert_eq!(hit(&left, Some(0)).left_end, None);
    assert!(hit(&right, Some(1)).right_start.is_some());
    assert_eq!(hit(&right, Some(0)).right_start, None);
    Ok(())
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

/// A 151 bp read enclosing a 135 bp allele has 16 flank bases to share: an 8 + 8 split has no
/// 10 bp anchor on either side, so the read fell through to an in-repeat read that pushed the
/// allele up (OPDM reseq2 0.9x: 45 units called 54). Two exact short anchors place it.
#[test]
fn two_short_exact_anchors_enclose_a_near_read_length_allele() -> Result<(), String> {
    let mut specs = parse_trgt_catalog("chr1\t200\t230\tID=X;MOTIFS=CAG;STRUC=(CAG)n\n")
        .map_err(|e| e.to_string())?;
    let locus = specs.remove(0);
    let window = [DAB1_LEFT, &b"CAG".repeat(10), DAB1_RIGHT].concat();
    let ctx = LocusRefContext::from_window(&locus, 0, &window).map_err(|e| e.to_string())?;
    let mut scratch = DecompScratch::default();
    let hap = [DAB1_LEFT, &b"CAG".repeat(45), DAB1_RIGHT].concat();
    let mut bad = Vec::new();
    for l_flank in 5..=11 {
        let h: usize = 200 - l_flank;
        let pos0 = i64::try_from(h).map_err(|e| e.to_string())?;
        let rec = RawReadRecord {
            seq: hap[h..h + 151].to_vec(),
            qual: vec![37; 151],
            pos0,
            end0: pos0 + 151,
            mapq: 60,
            cigar_ops: vec![151 << 4],
            ..RawReadRecord::default()
        };
        let hit = locate_read_anchors(&rec, &locus, &ctx, &ShortModelParams::default());
        let cn = match (hit.left_end, hit.right_start) {
            (Some(le), Some(rs)) if le <= rs => {
                decompose_slice(&locus, &hit.seq_plus[le..rs], None, false, &mut scratch).repcn
            }
            _ => 0,
        };
        if cn != 45 {
            bad.push((l_flank, hit.left_end, hit.right_start, cn));
        }
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!(
            "(left flank bp, left_end, right_start, repcn): {bad:?}"
        ))
    }
}

/// Negative controls for the two-short-pieces rescue: pure CAG reads, a read with an 8 bp flank
/// piece at one end only, and one with both pieces where the left piece recurs inside the read
/// (it cannot mark a unique junction) must all stay unanchored.
#[test]
fn short_pieces_do_not_anchor_in_repeat_reads() -> Result<(), String> {
    let mut specs = parse_trgt_catalog("chr1\t200\t230\tID=X;MOTIFS=CAG;STRUC=(CAG)n\n")
        .map_err(|e| e.to_string())?;
    let locus = specs.remove(0);
    let window = [DAB1_LEFT, &b"CAG".repeat(10), DAB1_RIGHT].concat();
    let ctx = LocusRefContext::from_window(&locus, 0, &window).map_err(|e| e.to_string())?;
    let rep = b"CAG".repeat(60);
    let (l8, r8) = (&DAB1_LEFT[DAB1_LEFT.len() - 8..], &DAB1_RIGHT[..8]);
    let mut seqs: Vec<Vec<u8>> = (0..3).map(|o| rep[o..o + 151].to_vec()).collect();
    seqs.push([l8, &rep[..143]].concat());
    seqs.push([&rep[..143], r8].concat());
    seqs.push([l8, &rep[..60], l8, &rep[..67], r8].concat());
    let mut bad = Vec::new();
    for (i, seq) in seqs.into_iter().enumerate() {
        let rec = RawReadRecord {
            qual: vec![37; seq.len()],
            seq,
            flag: 0x4,
            pos0: -1,
            end0: -1,
            ..RawReadRecord::default()
        };
        let hit = locate_read_anchors(&rec, &locus, &ctx, &ShortModelParams::default());
        if hit.left_end.is_some() || hit.right_start.is_some() {
            bad.push((i, hit.left_end, hit.right_start));
        }
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!("(read, left_end, right_start): {bad:?}"))
    }
}

/// Reads tiled over `hap` with sparse errors, either strand, mapped or unplaced (#42 parity).
fn parity_reads(hap: &[u8]) -> Vec<RawReadRecord> {
    let mut state = 0x9e37_79b9_u32;
    let mut out = Vec::new();
    for len in [60_usize, 150] {
        for h in (0..=hap.len() - len).step_by(5) {
            state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            let mut seq = hap[h..h + len].to_vec();
            if state.is_multiple_of(3) {
                seq[usize::try_from(state >> 8).unwrap_or(0) % len] = b'T';
            }
            if state.is_multiple_of(4) {
                seq = revcomp_bytes(&seq);
            }
            let pos0 = if state.is_multiple_of(5) {
                9_000
            } else {
                i64::try_from(h).unwrap_or(0)
            };
            out.push(RawReadRecord {
                qual: vec![if state.is_multiple_of(7) { 12 } else { 37 }; len],
                pos0,
                end0: pos0 + i64::try_from(len).unwrap_or(0),
                mapq: 60,
                flag: if state.is_multiple_of(6) { 0x4 } else { 0 },
                cigar_ops: vec![u32::try_from(len).unwrap_or(0) << 4],
                seq,
                ..RawReadRecord::default()
            });
        }
    }
    out
}

/// Anchors reads over `lf + unit^n + rf` with one shared memo and with a fresh one per read;
/// returns how many flank slots the shared memo filled, each checked against its slice.
fn memo_parity(
    bed: &str,
    (lf, rf): (&[u8], &[u8]),
    unit: &[u8],
    n: usize,
) -> Result<usize, String> {
    let p = ShortModelParams::default();
    let locus = parse_trgt_catalog(bed)
        .map_err(|e| e.to_string())?
        .remove(0);
    let window = [lf, &unit.repeat(n), rf].concat();
    let ctx = LocusRefContext::from_window(&locus, 0, &window).map_err(|e| e.to_string())?;
    let memo = FlankRepeatMemo::default();
    for units in [2, n, 3 * n] {
        for rec in parity_reads(&[lf, &unit.repeat(units), rf].concat()) {
            let fresh = locate_read_anchors(&rec, &locus, &ctx, &p);
            if locate_read_anchors_memo(&rec, &ctx, (&locus, &p, &memo, None)) != fresh {
                return Err(format!("{bed}: memo anchors differ for {rec:?}"));
            }
        }
    }
    let (left, right) = ctx.flanks(&locus);
    let mut filled = 0;
    for k in 1..memo.0[0].len().min(left.len()).min(right.len()) {
        for (row, slice) in [&right[..k], &left[left.len() - k..]]
            .into_iter()
            .enumerate()
        {
            if let Some(&v) = memo.0[row][k].get() {
                filled += 1;
                if v != is_locus_repeat_substring(slice, (&locus, &p)) {
                    return Err(format!("{bed}: slot ({row}, {k}) holds the wrong flag"));
                }
            }
        }
    }
    Ok(filled)
}

/// #42: one `FlankRepeatMemo` shared by every read of a locus anchors exactly like a fresh one
/// per read, and every filled flank slot holds the direct check of its flank slice.
#[test]
fn shared_flank_memo_matches_fresh_anchoring() -> Result<(), String> {
    let filled = memo_parity(
        "chr9\t200\t218\tID=FXN;MOTIFS=GAA;STRUC=(GAA)n\n",
        (LEFT, RIGHT),
        b"GAA",
        6,
    )? + memo_parity(
        "chrX\t200\t260\tID=FMR1;MOTIFS=CGG,AGG;STRUC=(CGG)n(AGG)n\n",
        (FMR1_LEFT, FMR1_RIGHT),
        b"CGG",
        20,
    )? + memo_parity(
        "chr3\t200\t230\tID=SCA7;MOTIFS=CAG;STRUC=(CAG)n\n",
        (SCA7_LEFT, SCA7_RIGHT),
        b"CAG",
        10,
    )? + memo_parity(
        "chr1\t200\t275\tID=SCA37;MOTIFS=AAAAT,GAAAT;STRUC=(AAAAT)n(GAAAT)n\n",
        (DAB1_LEFT, DAB1_RIGHT),
        b"AAAAT",
        15,
    )?;
    if filled > 0 {
        Ok(())
    } else {
        Err("no memo slot was used".to_owned())
    }
}

/// A random flank ending in `(GGA)n` next to `(GCA)n`: reads holding 7..=16 bp of that periodic
/// flank, mapped elsewhere, must not place the junction a GGA early. A 9 bp exact piece fits
/// one unit early when the read holds 12 bp, and the GGA became a mismatched GCA (+1 unit;
/// TCF4 reseq2 40 called 41).
#[test]
fn near_motif_periodic_flank_is_not_absorbed_as_a_repeat_unit() -> Result<(), String> {
    let mut rng = crate::rng::RngStream::new(0x3C, "WS3C_NEAR_MOTIF_FLANK");
    let mut rand = |n: usize| -> Vec<u8> {
        (0..n)
            .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
            .collect()
    };
    let left = [rand(170), b"GGA".repeat(10)].concat();
    let right = [b"T".to_vec(), rand(199)].concat();
    let mut specs = parse_trgt_catalog("chr1\t200\t230\tID=X;MOTIFS=GCA;STRUC=(GCA)n\n")
        .map_err(|e| e.to_string())?;
    let locus = specs.remove(0);
    let window = [&left[..], &b"GCA".repeat(10), &right[..]].concat();
    let ctx = LocusRefContext::from_window(&locus, 0, &window).map_err(|e| e.to_string())?;
    let mut scratch = DecompScratch::default();
    let hap = [&left[..], &b"GCA".repeat(40), &right[..]].concat();
    let mut bad = Vec::new();
    for l_flank in 7..=16 {
        let h = 200 - l_flank;
        let rec = RawReadRecord {
            seq: hap[h..h + 151].to_vec(),
            qual: vec![37; 151],
            pos0: 5_000,
            end0: 5_151,
            mapq: 60,
            cigar_ops: vec![151 << 4],
            ..RawReadRecord::default()
        };
        let hit = locate_read_anchors(&rec, &locus, &ctx, &ShortModelParams::default());
        if let (Some(le), Some(rs)) = (hit.left_end, hit.right_start)
            && le <= rs
        {
            let cn = decompose_slice(&locus, &hit.seq_plus[le..rs], None, false, &mut scratch);
            if cn.repcn != 40 || le != l_flank {
                bad.push((l_flank, le, cn.repcn));
            }
        }
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!(
            "misplaced (left flank bp, left_end, repcn): {bad:?}"
        ))
    }
}

/// A `(GA)10` locus whose flanks start with a 20 bp piece two mismatches off the repeat (`AAAGAA`
/// interruptions), random beyond. A read that starts or ends inside the repeat fits that 20 bp
/// boundary probe on repeat bases just as well as on the flank: the probe then marks no junction,
/// else the read encloses a far-short allele (a false het on real 30x Illumina).
#[test]
fn boundary_probe_does_not_anchor_on_repeat_bases_that_fit_it_as_well() -> Result<(), String> {
    let mut specs = parse_trgt_catalog("chr1\t200\t220\tID=X;MOTIFS=GA;STRUC=(GA)n\n")
        .map_err(|e| e.to_string())?;
    let locus = specs.remove(0);
    let mut rng = crate::rng::RngStream::new(7, "tralala-caller/1\0");
    let mut rnd = |n: usize| -> Vec<u8> {
        (0..n)
            .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
            .collect()
    };
    let left = [rnd(180), b"AGAGAGAGAGAGAGAAAGAA".to_vec()].concat();
    let right = [b"AAGAAAGAGAGAGAGAGAGA".to_vec(), rnd(180)].concat();
    let hap = [&left[..], &b"GA".repeat(10), &right].concat();
    let ctx = LocusRefContext::from_window(&locus, 0, &hap).map_err(|e| e.to_string())?;
    let mut scratch = DecompScratch::default();
    let mut bad = Vec::new();
    for h in 0..=hap.len() - 150 {
        let pos0 = i64::try_from(h).map_err(|e| e.to_string())?;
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
        // A read holding >= 20 bp of both flanks spans the repeat and must keep both anchors.
        if (90..=180).contains(&h) && (hit.left_end.is_none() || hit.right_start.is_none()) {
            bad.push((h, 0, 0));
        }
        if let (Some(le), Some(rs)) = (hit.left_end, hit.right_start)
            && le <= rs
        {
            let cn = decompose_slice(&locus, &hit.seq_plus[le..rs], None, false, &mut scratch);
            if cn.repcn != 10 {
                bad.push((h, rs - le, cn.repcn));
            }
        }
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!("(offset, slice bp, repcn): {bad:?}"))
    }
}

/// `hamming_within` is `hamming_mismatches` capped: equal within `max`, `None` past it, on
/// near-identical pairs of unequal length with `N`, lowercase and odd bytes.
#[test]
fn hamming_within_matches_full_count_under_cap() {
    use super::{hamming_mismatches, hamming_within};
    let mut rng = crate::rng::RngStream::new(7, "tralala-caller/1\0hamming");
    let alphabet = b"ACGTNacgtX";
    let mut pick = |bound: u64| usize::try_from(rng.below(bound)).unwrap_or(0);
    for _ in 0..2_000 {
        let len = pick(40);
        let a: Vec<u8> = (0..len).map(|_| alphabet[pick(10)]).collect();
        let mut b: Vec<u8> = a.clone();
        for x in &mut b {
            if pick(6) == 0 {
                *x = alphabet[pick(10)];
            }
        }
        b.truncate(len - usize::from(len % 3 == 1));
        let full = hamming_mismatches(&a, &b);
        for max in 0..6 {
            let capped = hamming_within(&a, &b, max);
            assert_eq!(capped, (full <= max).then_some(full), "{a:?} {b:?} {max}");
        }
    }
}

/// hg38 `chr17:16258069` `(AG)16` flanks (chr17:16257870-16258069 and 16258102-16258301): the right
/// flank is `AAAG(AG)9AAAG(AG)6AAAG(AG)8`, an AG run with sparse `AAAG` interruptions.
const AG17_LEFT: &[u8] = b"GCCTGGCCAACATGGTGAAACCCCATCTCTACTAAAAATACAAATTAACTGGGTGTTGTGGCGGGCACCTGTAATCCCAGCTACTTGGGAGGTTGAGGTG\
GGAGAATCGCTTGAACCTGGGAGGCTGAGGTTGCAGTGAGTTGAGATAGCGCCACTGCACTCCAGCCTGGGCCACAGGAGCAAAACTTTGTCAGAAAGAA";
const AG17_RIGHT: &[u8] = b"AAAGAGAGAGAGAGAGAGAGAGAAAGAGAGAGAGAGAAAGAGAGAGAGAGAGAGAGAAAACTCGGAAGTAGACTTTTTTTTTCTTTTTTTTTTTTTTAGA\
TGGAGTCTTGCTCTGTCGCCCAGGCTGGAGTGCAGTGGCGTGATCTTGGCTCACTGCAACCTCTGCCTCCCAGGTTCAAGCAATTCTTCTGCCTCTGCCT";

/// `HG002` `RW_pos_chr17_16258069` (GIAB and HiFi 17,17): a read ending ~50 bp into that right
/// flank cannot hold the full 64 bp right probe at the junction, but the probe fits with a few
/// edits at the tract start, so 5 of 14 enclosing reads counted 0 units and the call was 0/17
/// at `PASS`. A probe placed with edits on read bases the motif tiles as well is not a junction;
/// a read holding >= 20 bp of each flank still encloses (sim catdense: reference-length reads
/// left as partials ran their lower bound on through the AG-like flank, called 16/17 at `PASS`).
#[test]
fn a_flank_probe_placed_on_lookalike_repeat_bases_is_no_junction() -> Result<(), String> {
    let mut specs = parse_trgt_catalog("chr17\t200\t232\tID=AG;MOTIFS=AG;STRUC=(AG)n\n")
        .map_err(|e| e.to_string())?;
    let locus = specs.remove(0);
    let window = [AG17_LEFT, &b"AG".repeat(16), AG17_RIGHT].concat();
    let ctx = LocusRefContext::from_window(&locus, 0, &window).map_err(|e| e.to_string())?;
    let mut scratch = DecompScratch::default();
    let mut bad = Vec::new();
    for units in [16_usize, 17] {
        let hap = [AG17_LEFT, &b"AG".repeat(units), AG17_RIGHT].concat();
        for h in 0..=hap.len() - 151 {
            let pos0 = i64::try_from(h).map_err(|e| e.to_string())?;
            let rec = RawReadRecord {
                seq: hap[h..h + 151].to_vec(),
                qual: vec![37; 151],
                pos0,
                end0: pos0 + 151,
                mapq: 60,
                cigar_ops: vec![151 << 4],
                ..RawReadRecord::default()
            };
            let hit = locate_read_anchors(&rec, &locus, &ctx, &ShortModelParams::default());
            let cn = match (hit.left_end, hit.right_start) {
                (Some(le), Some(rs)) if le <= rs => {
                    let c =
                        decompose_slice(&locus, &hit.seq_plus[le..rs], None, false, &mut scratch);
                    usize::try_from(c.repcn).ok()
                }
                _ => None,
            };
            // ponytail: 17 units, a read holding 61-62 bp of left flank still counts 18 (its left
            // probe slides one unit into the AG tract with edits the tract does not tile); and a
            // read with < 24 bp of right flank stays a partial, as on main.
            let both_flanks = h + 24 <= 200 && h + 151 >= 200 + 2 * units + 24;
            let wrong = |c: usize| {
                if units == 16 {
                    c != 16
                } else {
                    c.abs_diff(17) > 1
                }
            };
            if cn.is_some_and(wrong) || (both_flanks && cn.is_none()) {
                bad.push((units, h, cn));
            }
        }
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!("(units, offset, repcn): {bad:?}"))
    }
}
