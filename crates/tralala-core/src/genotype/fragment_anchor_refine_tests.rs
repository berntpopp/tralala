use super::super::locate_read_anchors;
use crate::automaton::{DecompScratch, decompose_slice};
use crate::catalog::parse_trgt_catalog;
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::{LocusRefContext, RawReadRecord};
use crate::rng::RngStream;

/// Repeat units counted between the anchors of every error-free 150 bp read over `units` of
/// `unit` after `left_tail` (each read placed `off` bp from its true position: a mate rescued
/// off-target, whose coordinates cannot place a periodic flank), with an enclosing slice. `snp`:
/// `(bp before the junction, base)` of a sample variant in the left flank, absent from the reference.
fn enclosed_counts(
    left_tail: &[u8],
    (unit, units): (&[u8], usize),
    (off, snp): (i64, Option<(usize, u8)>),
    p: &ShortModelParams,
) -> Vec<(usize, u32)> {
    let mut rng = RngStream::new(0x31, "WS3L_JUNCTION");
    let mut rand = |n: usize| -> Vec<u8> {
        (0..n)
            .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
            .collect()
    };
    let left = [rand(200 - left_tail.len()), left_tail.to_vec()].concat();
    let right = [b"T".to_vec(), rand(199)].concat();
    let bed =
        "chr9\t200\t230\tID=J;MOTIFS=X;STRUC=(X)n\n".replace('X', &String::from_utf8_lossy(unit));
    let Ok(mut specs) = parse_trgt_catalog(&bed) else {
        return Vec::new();
    };
    let locus = specs.remove(0);
    let window = [&left[..], &unit.repeat(10), &right[..]].concat();
    let Ok(ctx) = LocusRefContext::from_window(&locus, 0, &window) else {
        return Vec::new();
    };
    let mut hap_left = left.clone();
    if let Some((bp, base)) = snp {
        let at = hap_left.len() - bp;
        hap_left[at] = base;
    }
    let hap = [&hap_left[..], &unit.repeat(units), &right[..]].concat();
    let mut scratch = DecompScratch::default();
    let mut out = Vec::new();
    for h in 0..=hap.len() - 150 {
        let pos0 = i64::try_from(h).unwrap_or(0) + off;
        let rec = RawReadRecord {
            seq: hap[h..h + 150].to_vec(),
            qual: vec![37; 150],
            pos0,
            end0: pos0 + 150,
            mapq: 60,
            cigar_ops: vec![150 << 4],
            ..RawReadRecord::default()
        };
        let hit = locate_read_anchors(&rec, &locus, &ctx, p);
        if let (Some(le), Some(rs)) = (hit.left_end, hit.right_start)
            && le <= rs
        {
            let cn = decompose_slice(&locus, &hit.seq_plus[le..rs], None, false, &mut scratch);
            out.push((h, cn.repcn));
        }
    }
    out
}

/// TCF4 `(GAG)n` before `(CAG)n`: a read holding < 20 bp of that flank must not reach a 20 bp
/// probe by reading the first `CAG`s as `GAG` with mismatches (39 units counted 37-38).
#[test]
fn near_motif_flank_anchor_does_not_swallow_units() {
    let near = b"GAGGAGGAGGAGGAGAAGGAGGAGGAGGAGGAGGAG";
    let got = enclosed_counts(near, (b"CAG", 39), (0, None), &ShortModelParams::default());
    let bad: Vec<_> = got.iter().filter(|g| g.1 != 39).collect();
    assert!(
        !got.is_empty() && bad.is_empty(),
        "(offset, repcn) off 39: {bad:?}"
    );
}

/// FRDA poly-A before `(GAA)n`, read rescued off-target: 34 units, never 33.
#[test]
fn poly_a_flank_anchor_off_target_does_not_swallow_units() {
    let near = [b"TAC".as_slice(), &[b'A'; 18]].concat();
    let got = enclosed_counts(
        &near,
        (b"GAA", 34),
        (50_000_000, None),
        &ShortModelParams::default(),
    );
    let bad: Vec<_> = got.iter().filter(|g| g.1 != 34).collect();
    assert!(bad.is_empty(), "(offset, repcn) off 34: {bad:?}");
}

/// A sample SNP 3-6 bp before the junction in a 27 bp poly-A (`(GAA)20`): at the true junction
/// the moved `CAA`/`GAA..` bases fit the unit with one error as well as the flank does, so the
/// refinement may only move a read's count onto the truth (review probe: reads counted 20
/// moved to 21-22).
#[test]
fn flank_snp_next_to_poly_a_does_not_move_the_junction() {
    let near = [b"TAC".as_slice(), &[b'A'; 27]].concat();
    let on = ShortModelParams::default();
    // ws-41: the reference check may also drop a read the SNP leaves ambiguous; reads pair by offset.
    let off = ShortModelParams {
        junction_refine_max_units: 0,
        junction_ref_check: false,
        ..on
    };
    for snp in [(3, b'C'), (6, b'G'), (4, b'T'), (5, b'C')] {
        let at = (50_000_000, Some(snp));
        let base = enclosed_counts(&near, (b"GAA", 20), at, &off);
        let got = enclosed_counts(&near, (b"GAA", 20), at, &on);
        let moved: Vec<_> = (got.iter())
            .filter_map(|g| base.iter().find(|b| b.0 == g.0).map(|b| (g, b)))
            .filter(|(g, b)| g != b && g.1 != 20)
            .collect();
        let exact = base.iter().filter(|b| b.1 == 20).count();
        assert!(
            exact > 20 && moved.is_empty(),
            "snp {snp:?}: (new, old) {moved:?}"
        );
    }
}

/// Repeat counts of every error-free 150 bp read of the reference haplotype `left · tract ·
/// right` (random outer flanks around the given near ones) that anchors both flanks.
fn reference_read_counts(
    near_left: &[u8],
    tract: &[u8],
    near_right: &[u8],
    unit: &[u8],
) -> Vec<(usize, u32)> {
    let mut rng = RngStream::new(0x41, "WS41_REF_SHIFT");
    let mut rand = |n: usize| -> Vec<u8> {
        (0..n)
            .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
            .collect()
    };
    let left = [rand(300 - near_left.len()), near_left.to_vec()].concat();
    let right = [near_right.to_vec(), rand(300 - near_right.len())].concat();
    let bed = format!(
        "chr9\t300\t{}\tID=S;MOTIFS={u};STRUC=({u})n\n",
        300 + tract.len(),
        u = String::from_utf8_lossy(unit)
    );
    let Ok(mut specs) = parse_trgt_catalog(&bed) else {
        return Vec::new();
    };
    let locus = specs.remove(0);
    let hap = [&left[..], tract, &right[..]].concat();
    let Ok(ctx) = LocusRefContext::from_window(&locus, 0, &hap) else {
        return Vec::new();
    };
    let (p, mut scratch, mut out) = (
        ShortModelParams::default(),
        DecompScratch::default(),
        Vec::new(),
    );
    for h in 0..=hap.len() - 150 {
        let pos0 = i64::try_from(h).unwrap_or(0);
        let rec = RawReadRecord {
            seq: hap[h..h + 150].to_vec(),
            qual: vec![37; 150],
            pos0,
            end0: pos0 + 150,
            mapq: 60,
            cigar_ops: vec![150 << 4],
            ..RawReadRecord::default()
        };
        let hit = locate_read_anchors(&rec, &locus, &ctx, &p);
        if let (Some(le), Some(rs)) = (hit.left_end, hit.right_start)
            && le <= rs
        {
            let cn = decompose_slice(&locus, &hit.seq_plus[le..rs], None, false, &mut scratch);
            out.push((h, cn.repcn));
        }
    }
    out
}

/// catdense `chr3:186015070` `(TTCC)10` before a `TTCC`-like flank: a read ending 24 bp into
/// that flank fit the 64 bp probe 39 bp early, inside the tract, with errors, and counted 0
/// units (called 0,40). Every reference read that anchors both flanks counts 10.
#[test]
fn periodic_flank_probe_inside_the_tract_moves_to_the_reference_junction() {
    let left = b"GTGGGGAGTTACATAACCCTCCTCAAGTGGGCAGCATCTATGTACTTTATTTGAAATTCTTCTCCATGGAAGATCCTTCT";
    let right = b"TCCCTCCCTCTTTCCTTCCTTCTTTCCTTCCTTCCTTCCTCCCTCCTTCCTTCCTTCCTTCCTTCCATCATTTATGTCAA";
    let got = reference_read_counts(left, &b"TTCC".repeat(10), right, b"TTCC");
    let bad: Vec<_> = got.iter().filter(|g| g.1 != 10).collect();
    assert!(
        !got.is_empty() && bad.is_empty(),
        "(offset, repcn) off 10: {bad:?}"
    );
}

/// catdense `chr2:57104707` `(AT)22ACAC` before `(AC)6TT`: a read ending under 14 bp into the
/// flank places `ACAC..` at the first `AC` and counts 22, which the reference reads as well
/// (called 44,48 at `PASS`). Such a read does not enclose: every enclosing read counts 24.
#[test]
fn periodic_flank_piece_the_reference_also_explains_does_not_enclose() {
    let tract = [b"AT".repeat(22), b"ACAC".to_vec()].concat();
    let got = reference_read_counts(
        b"AAGCATGTGTGTGTGT",
        &tract,
        b"ACACACACACACTTAATATATTAATATATAAAGG",
        b"AT",
    );
    let bad: Vec<_> = got.iter().filter(|g| g.1 != 24).collect();
    assert!(
        !got.is_empty() && bad.is_empty(),
        "(offset, repcn) off 24: {bad:?}"
    );
}

/// hg38 600 bp from `chr20:36858011`: `X(AC)20 X(AC)13 X`, `X` a 44 bp flank copy (at 258, 340, 410).
const CHR20_COPIES: &str = concat!(
    "GCCCCCAGCATGCCTTAGCCTAGAGCCTGGCCCATGACAGGATTCCTCTCACCAAATGTGTCTCAGCCTAGACACGCTAG",
    "TTAACAACCAAAAGCTCACTGCTCTGGTCACACTGCAGAAAGAACAGGCCCAGAGTTAGACAAACCTGGGTTGGAATCCT",
    "GGCTATGTAATTTAGAGCCTCCATTTACTGATCTGTAAAATGGCAAGTGGGGATGGATTAGGTGCTTCCTCCAGGCCCTT",
    "CTGAGCTGACATCTAGACTGGCTGCACTTCACTCACATCTAGAATCACCAAGGAGGGAAAACACACACACACACACACAC",
    "ACACACACACACACACACACTGGCTGCACTTCACTCACATCTAGAATCACCAAGGAGGGAAAACACACACACACACACAC",
    "ACACACACACTGGCTGCACTTCACTCACATCTAGAATCACCAAGGAGGGAAAACACACACACACACACACACACACACAC",
    "ACACACACACACACACACACACACACACACACGGCAGGGAAGGTGATCACACCTTTCCGTTCTCCCTGGGGCAGCTACTG",
    "ATGTATTAACATTCTAAAACTAAGGAAATCCACCCTCCTG",
);

/// catdense `chr20:36858311` `X(AC)20 X(AC)13 X..` (hg38 600 bp from 36858011), a 45 bp `X`
/// before each tract: a read the aligner placed cleanly over the second copy anchors `X` and the
/// next `X` and counted 13-14 (called 28,40). Anchors its own alignment places a copy away are no
/// anchors.
#[test]
fn tandem_copy_read_placed_by_its_alignment_does_not_enclose() {
    let hap = CHR20_COPIES.as_bytes();
    let bed = "chr20\t36858311\t36858351\tID=T;MOTIFS=AC;STRUC=(AC)n\n";
    let Ok(mut specs) = parse_trgt_catalog(bed) else {
        panic!("catalog");
    };
    let locus = specs.remove(0);
    let Ok(ctx) = LocusRefContext::from_window(&locus, 36_858_011, hap) else {
        panic!("window");
    };
    let p = ShortModelParams::default();
    let mut scratch = DecompScratch::default();
    let mut bad = Vec::new();
    for h in 0..=hap.len() - 150 {
        let pos0 = 36_858_011 + i64::try_from(h).unwrap_or(0);
        let rec = RawReadRecord {
            seq: hap[h..h + 150].to_vec(),
            qual: vec![37; 150],
            pos0,
            end0: pos0 + 150,
            mapq: 60,
            cigar_ops: vec![150 << 4],
            ..RawReadRecord::default()
        };
        let hit = locate_read_anchors(&rec, &locus, &ctx, &p);
        if let (Some(le), Some(rs)) = (hit.left_end, hit.right_start)
            && le <= rs
        {
            let cn = decompose_slice(&locus, &hit.seq_plus[le..rs], None, false, &mut scratch);
            // Reads from the tract start on: the copy readers (offset 239 reads one flank base
            // as tract and counts 19 on main too, a separate one-base junction slip).
            if h >= 300 && cn.repcn != 20 {
                bad.push((h, cn.repcn));
            }
        }
    }
    assert!(bad.is_empty(), "(offset, repcn) off 20: {bad:?}");
}

/// hg38 600 bp from `chr1:27489100`: `Y(AC)18 X(AC)21 XGT(AC)14 X`, `X` a 60 bp flank copy whose
/// last 2 bp read `AC` before the second tract and `GT` before the third.
const CHR1_COPIES: &str = concat!(
    "TAAAACTTTCCCTCTCAGAGGCTCTAGGATTCCTGGAGAACCAAGAGGACCCCAGCTCACCCCATCATGGTCTGGGTAGC",
    "ACCCACGTCCTCCTTGGAACAGCCCCTTTAGACAACTCTCCTCCTTACTCTGCAGACTATCCTGTACGCGCGCACACACA",
    "CACACACACACACACACACACACACACACAGTGTCCTCCTCAATTTAGCAGGCCGGGGCCTCAACGAGCACCTCAATTAC",
    "TTCATGGTACACACACACACACACACACACACACACACACACACACACACAGTGTCCTCCTCAATTTAGCAGGCCGGGGC",
    "CTCAACGAGCACCTCAATTACTTCATGGTACGTACACACACACACACACACACACACACACAGTGTCCTCCTCAATTTAG",
    "CAGGCCGGGGCCTCAACGAGCACCTCAATTACTTCATGGTCCAGAGATGGAAACTGAGGCTCAGCCTGGGGAAGAACTTG",
    "TCCAAGATCTCAGACAACAGCTGGGACCCAACTCCTGTACATACATCTGCCGACGAAACCCTCGTTTTACACAGGGGGTA",
    "AACTAAGGCCTAGAGAGGAAAGTGACTTGCTCAAGATCAC",
);

/// catdense `chr1:27489453` `(AC)14` over [`CHR1_COPIES`], truth 14/14: a read over the
/// `(AC)21` copy anchors this locus's flanks 2 bp short of the copy's junction (18 bp boundary
/// anchors) and counted 19 (called 14/19). Its own alignment puts it on the copy by the 49-60
/// reference bases past each junction, not by the 18 bp anchor: no anchor.
#[test]
fn tandem_copy_read_with_short_anchors_does_not_enclose() {
    let hap = CHR1_COPIES.as_bytes();
    let bed = "chr1\t27489453\t27489481\tID=T;MOTIFS=AC;STRUC=(AC)n\n";
    let Ok(mut specs) = parse_trgt_catalog(bed) else {
        panic!("catalog");
    };
    let locus = specs.remove(0);
    let Ok(ctx) = LocusRefContext::from_window(&locus, 27_489_100, hap) else {
        panic!("window");
    };
    let p = ShortModelParams::default();
    let mut scratch = DecompScratch::default();
    let mut bad = Vec::new();
    for h in 0..=hap.len() - 151 {
        let rec = mate_read(hap, h, 0, h);
        let rec = RawReadRecord {
            pos0: rec.pos0 + 27_489_100,
            end0: rec.end0 + 27_489_101,
            seq: hap[h..h + 151].to_vec(),
            qual: vec![37; 151],
            cigar_ops: vec![151 << 4],
            ..rec
        };
        let hit = locate_read_anchors(&rec, &locus, &ctx, &p);
        if let (Some(le), Some(rs)) = (hit.left_end, hit.right_start)
            && le <= rs
        {
            let cn = decompose_slice(&locus, &hit.seq_plus[le..rs], None, false, &mut scratch);
            if cn.repcn != 14 {
                bad.push((h, cn.repcn));
            }
        }
    }
    assert!(bad.is_empty(), "(offset, repcn) off 14: {bad:?}");
}

/// The call at a real-data fixture locus (`window`, then `read` rows: flag, pos, `MAPQ`,
/// `CIGAR`, seq, qual, qname, mate pos, `TLEN`), as allele bp.
fn fixture_call(fixture: &str, bed: &str) -> Result<Vec<u32>, String> {
    let rows: Vec<Vec<&str>> = (fixture.lines())
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').collect())
        .collect();
    let win = rows.first().ok_or("window")?;
    let locus = (parse_trgt_catalog(bed).map_err(|e| e.to_string())?).remove(0);
    let start: u64 = win[1].parse().map_err(|e| format!("{e}"))?;
    let ref_ctx = LocusRefContext::from_window(&locus, start, win[2].as_bytes())
        .map_err(|e| e.to_string())?;
    let mut reads = Vec::new();
    for r in &rows[1..] {
        let mut rec = crate::genotype::fragment::tests::fixture_read(r, r[7].as_bytes())?;
        rec.next_pos0 = r[8].parse().map_err(|e| format!("{e}"))?;
        rec.tlen = r[9].parse().map_err(|e| format!("{e}"))?;
        reads.push(rec);
    }
    let cfg = crate::genotype::GenotypeConfig::default();
    let call = crate::genotype::genotype_locus(&locus, &ref_ctx, &reads, &cfg, None);
    Ok(call.alleles.iter().map(|a| a.allele_bp).collect())
}

/// `HG002` `chr8:135946766` `(GA)15`, truth 6,30: reads of the short allele run `GA` on into a
/// `GA`-rich right flank, which the reference shifted into the tract explains better. Their own
/// alignments (clipped) do not place the junction there, so no read moves: 6,30, not 26,30.
#[test]
fn a_real_short_allele_beside_a_lookalike_flank_keeps_its_reads() -> Result<(), String> {
    let fixture =
        include_str!("../../tests/fixtures/real/hg002_chr8_135946766_ga_short_allele.tsv");
    let bed = "chr8\t135946766\t135946796\tID=RW_pos_chr8_135946766;MOTIFS=GA;STRUC=(GA)n\n";
    assert_eq!(fixture_call(fixture, bed)?, [6, 30]);
    Ok(())
}

/// A read whose anchor was dropped as ambiguous (`(AT)22ACAC` before `(AC)6TT`, ending under
/// 14 bp into the flank) sizes nothing: as a partial from its other end it would bound the
/// allele from its whole run, which past a repeat-like flank is a phantom (`HG002`
/// `chr9:79169259` 36,120, `chr8:116752787` 48,136 before the alignment gate).
#[test]
fn a_dropped_ambiguous_anchor_makes_no_partial() -> Result<(), String> {
    use crate::genotype::calibrate::SampleProfile;
    use crate::genotype::fragment::reconcile_and_classify_short;
    let mut rng = RngStream::new(0x41, "WS41_REF_SHIFT");
    let mut rand = |n: usize| -> Vec<u8> {
        (0..n)
            .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
            .collect()
    };
    let tract = [b"AT".repeat(22), b"ACAC".to_vec()].concat();
    let near_right = b"ACACACACACACTTAATATATTAATATATAAAGG";
    let hap = [
        &rand(300)[..],
        &tract,
        near_right,
        &rand(300 - near_right.len()),
    ]
    .concat();
    let bed = "chr9\t300\t348\tID=S;MOTIFS=AT;STRUC=(AT)n\n";
    let locus = parse_trgt_catalog(bed)
        .map_err(|e| e.to_string())?
        .remove(0);
    let ctx = LocusRefContext::from_window(&locus, 0, &hap).map_err(|e| e.to_string())?;
    let (p, cfg) = (
        ShortModelParams::default(),
        crate::genotype::GenotypeConfig::default(),
    );
    let prof = SampleProfile::calibrate(&[], &locus, &ctx, 2, &cfg);
    let (mut scratch, mut dropped) = (DecompScratch::default(), 0);
    for h in 0..=hap.len() - 150 {
        let pos0 = i64::try_from(h).unwrap_or(0);
        let rec = RawReadRecord {
            qname: b"r".to_vec(),
            seq: hap[h..h + 150].to_vec(),
            qual: vec![37; 150],
            pos0,
            end0: pos0 + 150,
            mapq: 60,
            cigar_ops: vec![150 << 4],
            ..RawReadRecord::default()
        };
        if !locate_read_anchors(&rec, &locus, &ctx, &p).ambiguous_end {
            continue;
        }
        dropped += 1;
        let f = reconcile_and_classify_short(&[rec], &locus, &ctx, &prof, &mut scratch);
        assert!(
            f.flanking_partials.is_empty() && f.enclosing.is_empty(),
            "offset {h}"
        );
    }
    assert!(dropped > 0, "no ambiguous anchor on this shape");
    Ok(())
}

/// The `chr20:36858311` locus over [`CHR20_COPIES`] and a gap-free reference read of it at `h..h + n`.
fn chr20_read(
    h: usize,
    n: usize,
) -> Option<(crate::catalog::LocusSpec, LocusRefContext, RawReadRecord)> {
    let hap = CHR20_COPIES.as_bytes();
    let bed = "chr20\t36858311\t36858351\tID=T;MOTIFS=AC;STRUC=(AC)n\n";
    let locus = parse_trgt_catalog(bed).ok()?.remove(0);
    let ctx = LocusRefContext::from_window(&locus, 36_858_011, hap).ok()?;
    let pos0 = 36_858_011 + i64::try_from(h).ok()?;
    let n_u32 = u32::try_from(n).ok()?;
    let rec = RawReadRecord {
        seq: hap[h..h + n].to_vec(),
        qual: vec![37; n],
        pos0,
        end0: pos0 + i64::from(n_u32),
        mapq: 60,
        cigar_ops: vec![n_u32 << 4],
        ..RawReadRecord::default()
    };
    Some((locus, ctx, rec))
}

/// A copy read anchored 25 bp into the second `X` and 12 bp into the third (`X(AC)13 X`): only
/// the 25 bp side names the copy, but the read is the copy's either way. Dropping one anchor
/// left a right-anchored partial of the copy's run (review of 8a6559f): both go, as ambiguous.
#[test]
fn a_tandem_copy_read_loses_both_anchors() -> Result<(), String> {
    let (locus, ctx, rec) = chr20_read(359, 63).ok_or("fixture")?;
    let p = ShortModelParams::default();
    let memo = super::super::FlankRepeatMemo::default();
    let state = (Some(25), Some(51), 25, 12);
    let got = super::coord_check((&rec.seq, &rec), state, &ctx, (&locus, &p, &memo, None));
    assert_eq!(got, (None, None, super::AMBIGUOUS_BP, super::AMBIGUOUS_BP));
    Ok(())
}

/// A reference pair whose forward mate ends in a 4 bp soft clip still merges: the clipped bases
/// overlap the mate in sequence, so the aligned overlap counts them too (review of 8a6559f).
#[test]
fn a_soft_clipped_reference_pair_merges() -> Result<(), String> {
    let (locus, ctx, mut r1) = chr20_read(100, 151).ok_or("fixture")?;
    let (_, _, mut r2) = chr20_read(199, 151).ok_or("fixture")?;
    r1.cigar_ops = vec![147 << 4, (4 << 4) | 4];
    (r1.end0, r1.trail_soft_clip, r1.flag) = (r1.end0 - 4, 4, 0x63);
    r2.flag = 0x93;
    let p = ShortModelParams::default();
    assert!(super::mates_overlap_as_aligned(
        (&r1, &r2),
        52,
        (&ctx, &locus, &p, None)
    ));
    Ok(())
}

/// catdense v1 `rw2k` `(TCT)n` 66 bp beside a tandem copy (`X(TCT)22 X(TCT)40 X`): a read over the
/// copy loses both anchors as ambiguous ([`super::coord_check`]) and is then no anchor at all, so
/// with its flank-placed mate it read as an anchored `IRR` (r4: 24 stray `IRR`s, a 6,66 false het).
/// A dropped copy read sizes nothing: no `IRR` of any kind, with a flank mate, a pure in-tract
/// mate or none (coordinator, r4 sim).
#[test]
fn a_dropped_copy_read_is_no_irr() -> Result<(), String> {
    use crate::genotype::calibrate::SampleProfile;
    use crate::genotype::fragment::reconcile_and_classify_short;
    let mut rng = RngStream::new(0x41, "WS41_TCT_COPY");
    let mut rand = |n: usize| -> Vec<u8> {
        (0..n)
            .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
            .collect()
    };
    let (x, left, right) = (rand(44), rand(400), rand(700));
    let hap = [
        &left[..],
        &x,
        &b"TCT".repeat(22),
        &x,
        &b"TCT".repeat(40),
        &x,
        &right,
    ]
    .concat();
    let bed = "chr1\t444\t510\tID=T;MOTIFS=TCT;STRUC=(TCT)n\n";
    let locus = parse_trgt_catalog(bed)
        .map_err(|e| e.to_string())?
        .remove(0);
    let ctx = LocusRefContext::from_window(&locus, 0, &hap).map_err(|e| e.to_string())?;
    let (p, cfg) = (
        ShortModelParams::default(),
        crate::genotype::GenotypeConfig::default(),
    );
    let mut prof = SampleProfile::calibrate(&[], &locus, &ctx, 2, &cfg);
    // Off, so only the dropped anchors keep the copy read out (an exact synthetic copy read is
    // flank-placed; the sim's error-bearing ones passed that gate).
    prof.short_model.irr_robust.flank_mate_err_ratio = 0.0;
    // (and the copies' `TCT` read as a satellite flank, which pools no paired `IRR` at all)
    prof.short_model.sink_gate.satellite_flank.enabled = false;
    let read = |h: usize, flag: u16, mate: usize| mate_read(&hap, h, flag, mate);
    let mut scratch = DecompScratch::default();
    let mut no_irr = |reads: &[RawReadRecord]| {
        let f = reconcile_and_classify_short(reads, &locus, &ctx, &prof, &mut scratch);
        f.anchored_irrs.is_empty() && f.local_paired_irrs.is_empty()
    };
    let mut dropped = 0;
    for h in 520..640 {
        let (r1, mut r2) = (read(h, 0x63, h + 250), read(h + 250, 0x93, h));
        r2.qname.clone_from(&r1.qname);
        if !locate_read_anchors(&r1, &locus, &ctx, &p).ambiguous_end {
            continue;
        }
        dropped += 1;
        // A pure in-tract mate (the 66 bp tract padded with TCT) and the copy read single-end.
        let mut pure = r2.clone();
        // (same strand as `r1`, so the pair cannot merge by sequence and reaches the pure-pair test)
        (pure.seq, pure.pos0, pure.end0, pure.flag) = (b"TCT".repeat(50), 444, 594, 0xA3);
        let single = RawReadRecord {
            flag: 0,
            ..r1.clone()
        };
        assert!(no_irr(&[r1.clone(), r2]), "flank mate, offset {h}");
        assert!(no_irr(&[r1, pure]), "pure mate, offset {h}");
        assert!(no_irr(&[single]), "single end, offset {h}");
    }
    assert!(dropped > 0, "no dropped copy read on this shape");
    Ok(())
}

/// The gap-free 150 bp read of `hap` at `h` (`flag`), its mate at `mate`.
fn mate_read(hap: &[u8], h: usize, flag: u16, mate: usize) -> RawReadRecord {
    let pos0 = i64::try_from(h).unwrap_or(0);
    RawReadRecord {
        qname: format!("q{h}").into_bytes(),
        seq: hap[h..h + 150].to_vec(),
        qual: vec![37; 150],
        pos0,
        end0: pos0 + 150,
        mapq: 60,
        flag,
        next_pos0: i64::try_from(mate).unwrap_or(0),
        cigar_ops: vec![150 << 4],
        ..RawReadRecord::default()
    }
}

/// tgedge2 `chr2:121921177` `(TG)14` before `(AG)13`, a hom sample SNV `A>T` at the first flank
/// base: the read is `(TG)15(AG)12`. The 20 bp window after a junction one unit late reads
/// `(AG)10` exactly, but the flank past it does not (the read's `AG` run ends a unit early):
/// the probe's junction keeps its one error, and the count stays 14 (it moved to 15, het 14/15);
/// a junction placed a unit late moves back.
#[test]
fn periodic_flank_past_the_window_keeps_a_flank_snv_junction() {
    let tail = b"GCTGACATCCCAATTGGATCACAATCTTCTGAAGCAAGGCCTTTG";
    let left = b"GCAATTCGTGTTTTAGTATCAATT";
    let flank = [b"AG".repeat(13), tail.to_vec()].concat();
    let geom = (2, 2, 5);
    for keep in [26, 45] {
        let read = [
            &left[..],
            &b"TG".repeat(15),
            &b"AG".repeat(12),
            &tail[..keep],
        ]
        .concat();
        let rs = left.len() + 28;
        assert_eq!(
            super::refine_right_junction(&read, rs, &flank, geom),
            rs,
            "tail {keep}"
        );
        // A boundary probe placed a unit late, on `(AG)10` exactly, moves back.
        let late = super::refine_right_junction(&read, rs + 2, &flank, geom);
        assert_eq!(late, rs, "late, tail {keep}");
        // Mirrored: `(CT)13` before `(CA)n`, the SNV `T>A` on the flank's last base.
        let rev = |s: &[u8]| s.iter().rev().copied().collect::<Vec<u8>>();
        let (read_l, flank_l) = (rev(&read), rev(&flank));
        let le = read_l.len() - rs;
        assert_eq!(
            super::refine_left_junction(&read_l, le, &flank_l, geom),
            le,
            "tail {keep}"
        );
        let early = super::refine_left_junction(&read_l, le - 2, &flank_l, geom);
        assert_eq!(early, le, "early, tail {keep}");
    }
}

/// Subtelomeric VNTR with short flank (`flank.len() < max_units * unit`): `refine_left_junction`
/// and `refine_right_junction` must clamp `lo` by `le.saturating_sub(flank.len())` instead of
/// underflowing `&flank[flank.len() - (le - j)..]`.
#[test]
fn refine_junctions_do_not_panic_on_short_flank() {
    let unit = b"ACGTTGCATGACCTAGGTCAG"; // 21 bp VNTR unit
    let flank = b"GGTACCTAAC"; // 10 bp < max_units (2) * 21 = 42 bp
    // Exact 10 bp flank + 2 units: initial `le = 31` sits 1 unit late (`le - j = 21 > flank.len()`),
    // so `fl == 0 && rep == 0` enters `probe_fit(10, 0)` where unclamped `lo` panics on underflow.
    let seq = [flank.as_slice(), unit.as_slice(), unit.as_slice()].concat();
    let le = flank.len() + unit.len();
    let got_l = super::refine_left_junction(&seq, le, flank, (unit.len(), 2, 5));
    assert_eq!(got_l, le);
    let rev_seq: Vec<u8> = seq.iter().rev().copied().collect();
    let rev_flank: Vec<u8> = flank.iter().rev().copied().collect();
    let rs = rev_seq.len() - le;
    let got_r = super::refine_right_junction(&rev_seq, rs, &rev_flank, (unit.len(), 2, 5));
    assert_eq!(got_r, rs);
}
