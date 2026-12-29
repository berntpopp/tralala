//! `fragment.rs` unit tests.

use super::{
    ClassifyEnv, left_side_anchor, reconcile_and_classify_short_capped, right_side_anchor,
};
use crate::automaton::DecompScratch;
use crate::catalog::parse_trgt_catalog;
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::edge_chance::EdgeChance;
use crate::genotype::fragment_anchor::FlankRepeatMemo;
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::GenotypeConfig;
use crate::genotype::types::{LocusRefContext, RawReadRecord};
use crate::rng::RngStream;

/// A mate beside the locus window but on another `ref_id` is no positional side anchor.
#[test]
fn positional_side_anchor_requires_the_locus_contig() -> Result<(), String> {
    let locus = parse_trgt_catalog("chr1\t600\t660\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n")
        .map_err(|e| e.to_string())?
        .remove(0);
    let hap = [b"ACGT".repeat(150), b"CAG".repeat(20), b"TTGA".repeat(150)].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &hap).map_err(|e| e.to_string())?;
    let p = ShortModelParams::default();
    let env = |contig| ClassifyEnv {
        locus: &locus,
        ref_ctx: &ref_ctx,
        max_ins: 1_000,
        p,
        memo: FlankRepeatMemo::default(),
        edge: EdgeChance::new(&locus, &ref_ctx, &p),
        contig,
        sat: super::super::satellite::SatelliteGate::new((&locus, &ref_ctx), None, 1_000, &p),
        unique: super::super::unique_anchor::UniqueFlank::new(&locus, 20, 0.85),
        fixed_ends: false,
        pure_pad_bp: [9, 9],
    };
    let hit = env(None).anchor(&RawReadRecord::default());
    let mate = |ref_id, pos0, flag| RawReadRecord {
        ref_id,
        pos0,
        end0: pos0 + 150,
        flag,
        ..RawReadRecord::default()
    };
    let (fwd, rev) = (mate(1, 400, 0x41), mate(1, 700, 0x91));
    assert!(left_side_anchor(&fwd, &hit, &env(Some(0))).is_none());
    assert!(right_side_anchor(&rev, &hit, &env(Some(0))).is_none());
    // Same contig, or contig unknown (FASTQ-baited): the positional fallback still anchors.
    assert!(left_side_anchor(&fwd, &hit, &env(Some(1))).is_some());
    assert!(right_side_anchor(&rev, &hit, &env(None)).is_some());
    Ok(())
}

fn rec(q: &str, seq: &[u8], (pos0, flag, mapq, ref_id): (i64, u16, u8, i32)) -> RawReadRecord {
    RawReadRecord {
        qname: q.as_bytes().to_vec(),
        seq: seq.to_vec(),
        qual: vec![35; seq.len()],
        ref_id,
        pos0,
        end0: pos0 + i64::try_from(seq.len()).unwrap_or(0),
        mapq,
        flag,
        cigar_ops: vec![u32::try_from(seq.len()).unwrap_or(0) << 4],
        ..RawReadRecord::default()
    }
}

/// Ultra-deep: far-flank background pairs (no evidence, skipped anyway) must not count toward
/// `max_short_templates`, or striding drops anchored `IRR`s (FRAXE/C9 300x kept ~52 %).
#[test]
fn distant_background_does_not_thin_anchored_irrs() -> Result<(), String> {
    let locus = parse_trgt_catalog("chr1\t3000\t3060\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n")
        .map_err(|e| e.to_string())?
        .remove(0);
    let mut rng = RngStream::new(0x7E, "WS7R_THIN");
    let mut rand = |n: usize| -> Vec<u8> {
        (0..n)
            .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
            .collect()
    };
    let (lf, rf) = (rand(3000), rand(3000));
    let window = [&lf[..], &b"CAG".repeat(20), &rf[..]].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window).map_err(|e| e.to_string())?;
    let mut prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &GenotypeConfig::default());
    prof.short_model.max_short_templates = 50;
    let mut reads = Vec::new();
    for h in (0..2_000_usize).step_by(10) {
        let (q, p) = (format!("bg{h:05}"), i64::try_from(h).unwrap_or(0));
        reads.push(rec(&q, &window[h..h + 150], (p, 0x63, 60, 0)));
        reads.push(rec(&q, &window[h + 250..h + 400], (p + 250, 0x93, 60, 0)));
    }
    let pure = b"CAG".repeat(50);
    for i in 0..10_usize {
        let (q, h) = (format!("irr{i:02}"), 2_700 + i * 10);
        let p = i64::try_from(h).unwrap_or(0);
        reads.push(rec(&q, &window[h..h + 150], (p, 0x61, 60, 0)));
        reads.push(rec(&q, &pure, (9_000, 0x91, 3, 1)));
    }
    // Enclosing reads fix the locus contig, which the background test needs.
    for i in 0..5_usize {
        let (q, h) = (format!("enc{i}"), 2_930 + i);
        let p = i64::try_from(h).unwrap_or(0);
        reads.push(rec(&q, &window[h..h + 150], (p, 0x63, 60, 0)));
        reads.push(rec(&q, &window[h + 300..h + 450], (p + 300, 0x93, 60, 0)));
    }
    let mut scratch = DecompScratch::default();
    let (f, ratio) =
        reconcile_and_classify_short_capped(&reads, &locus, &ref_ctx, &prof, &mut scratch);
    assert_eq!(f.anchored_irrs.len(), 10);
    assert!((ratio - 1.0).abs() < 1e-12, "thin ratio {ratio}");
    Ok(())
}

/// HG002/CHM `chr3:164482171` (`AGAT`)14 whose right flank (`AGGAGAGAGATATATAAG` + `AGAT`n) is
/// repeat-like: a read ending in the tract had its right flank placed at the left junction, a
/// 0-unit enclosing read (four of nine; called 0,56 for truth 52,56). It only bounds from below.
#[test]
fn repeat_like_far_flank_piece_makes_no_contraction() -> Result<(), String> {
    let locus = parse_trgt_catalog("chr1\t3000\t3056\tID=T;MOTIFS=AGAT;STRUC=(AGAT)n\n")
        .map_err(|e| e.to_string())?
        .remove(0);
    let mut rng = RngStream::new(0x7F, "WS7P_CONTRACT");
    let mut rand = |n: usize| -> Vec<u8> {
        (0..n)
            .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
            .collect()
    };
    let (lf, tail) = (rand(3000), rand(3000));
    let rf = [&b"AGGAGAGAGATATATAAG"[..], &b"AGAT".repeat(13), &tail[..]].concat();
    let window = [&lf[..], &b"AGAT".repeat(14), &rf[..]].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window).map_err(|e| e.to_string())?;
    let prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &GenotypeConfig::default());
    let mut reads = Vec::new();
    for i in 0..6_usize {
        let (q, h) = (format!("t{i}"), 2_910 - i * 3);
        let p = i64::try_from(h).unwrap_or(0);
        reads.push(rec(&q, &window[h..h + 151], (p, 0x63, 60, 0)));
        reads.push(rec(&q, &window[h + 300..h + 451], (p + 300, 0x93, 60, 0)));
    }
    for i in 0..4_usize {
        let (q, h) = (format!("e{i}"), 2_960 + i * 2);
        let p = i64::try_from(h).unwrap_or(0);
        reads.push(rec(&q, &window[h..h + 151], (p, 0x63, 60, 0)));
        reads.push(rec(&q, &window[h + 300..h + 451], (p + 300, 0x93, 60, 0)));
    }
    let mut scratch = DecompScratch::default();
    let (f, _) = reconcile_and_classify_short_capped(&reads, &locus, &ref_ctx, &prof, &mut scratch);
    let units: Vec<u32> = f.enclosing.iter().map(|e| e.best_decomp.repcn).collect();
    assert!(units.iter().all(|&u| u >= 13), "{units:?}");
    assert!(units.len() >= 2, "true enclosing reads kept: {units:?}");
    Ok(())
}

/// syn `L362` (`TA`)14 with a `TA`-like right flank (`AATATATATATATAAAT`...): reads of a real
/// (`TA`)6 allele place that flank a unit off, so the junction bases mismatch it in phase. They
/// stay enclosing at 6; only an anchor unlike the flank in every phase slid (ws-7p review).
#[test]
fn phase_shifted_repeat_like_flank_keeps_a_real_contraction() -> Result<(), String> {
    let locus = parse_trgt_catalog("chr1\t3000\t3028\tID=T;MOTIFS=TA;STRUC=(TA)n\n")
        .map_err(|e| e.to_string())?
        .remove(0);
    let mut rng = RngStream::new(0x80, "WS7P_PHASE");
    let mut rand = |n: usize| -> Vec<u8> {
        (0..n)
            .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
            .collect()
    };
    let (lf, tail) = (rand(3000), rand(3000));
    let rf = [&b"AATATATATATATAAATATATATATATAAATATATATAT"[..], &tail[..]].concat();
    let window = [&lf[..], &b"TA".repeat(14), &rf[..]].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window).map_err(|e| e.to_string())?;
    let prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &GenotypeConfig::default());
    let hap = [&lf[..], &b"TA".repeat(6), &rf[..]].concat();
    let mut reads = Vec::new();
    for i in 0..8_usize {
        let (q, h) = (format!("s{i}"), 2_900 + i * 7);
        let p = i64::try_from(h).unwrap_or(0);
        reads.push(rec(&q, &hap[h..h + 151], (p, 0x63, 60, 0)));
        reads.push(rec(&q, &hap[h + 300..h + 451], (p + 284, 0x93, 60, 0)));
    }
    let mut scratch = DecompScratch::default();
    let (f, _) = reconcile_and_classify_short_capped(&reads, &locus, &ref_ctx, &prof, &mut scratch);
    let units: Vec<u32> = f.enclosing.iter().map(|e| e.best_decomp.repcn).collect();
    assert!(units.iter().filter(|&&u| u == 6).count() >= 6, "{units:?}");
    Ok(())
}

/// `FMR1` multi2 ml2 (truth 19/43, called 21/43 GQ 35): reads of the 19-unit allele
/// `(CGG)3 AGG (CGG)10 AGG (CGG)4` fit `two_AGG` best, a class that holds no fewer than 21
/// units. That class must not set the bar the other branches' read fit is measured against.
#[test]
fn a_class_below_its_count_floor_sets_no_fit_bar() -> Result<(), String> {
    // The sim's `FMR1` pack: in the repo's, topology dedup merges `two_AGG` into a fixed class.
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/fmr1_two_agg_pack.json"
    );
    let json = std::fs::read_to_string(path).map_err(|e| e.to_string())?;
    let locus = crate::catalog::load_pack_json(&json, "hg38").map_err(|e| e.to_string())?;
    let read = [
        b"CGG".repeat(3),
        b"AGG".to_vec(),
        b"CGG".repeat(10),
        b"AGG".to_vec(),
        b"CGG".repeat(4),
    ]
    .concat();
    let mut scratch = DecompScratch::new();
    let (best, decomps) =
        crate::automaton::decompose_slice_with_branches(&locus, &read, None, false, &mut scratch);
    let floor = |b: usize| locus.branches[b].count_floor();
    let is_two = |b: &crate::catalog::types::ClassBranch| {
        b.id == "two_AGG" || b.merged_ids.iter().any(|m| m == "two_AGG")
    };
    let ids: Vec<&str> = locus.branches.iter().map(|b| b.id.as_str()).collect();
    let two = locus
        .branches
        .iter()
        .position(is_two)
        .ok_or(format!("{ids:?}"))?;
    let (c2, ln2) = decomps[two].ok_or("no two_AGG fit")?;
    assert!(
        c2 < floor(two),
        "two_AGG holds {c2} >= {} {:?}",
        floor(two),
        locus.branches[two]
    );
    let feasible = decomps
        .iter()
        .enumerate()
        .filter_map(|(b, d)| d.filter(|&(c, _)| b == 0 || c >= floor(b)).map(|d| d.1))
        .fold(f64::NEG_INFINITY, f64::max);
    let norm = super::super::short_rates::feasible_fit_norm(&locus, &best, &decomps);
    assert!(
        ln2 > feasible,
        "two_AGG {ln2} is not the better fit ({feasible})"
    );
    assert!(
        (norm - feasible).abs() < 1e-9,
        "norm {norm}, feasible {feasible}"
    );
    Ok(())
}

/// A real read from a fixture `read` line (flag, 0-based pos, `MAPQ`, `CIGAR`, seq, qual).
pub(crate) fn fixture_read(f: &[&str], qname: &[u8]) -> Result<RawReadRecord, String> {
    let num = |i: usize| f.get(i).ok_or(format!("field {i}: {f:?}"));
    let (mut ops, mut ref_len, mut clips, mut n) = (Vec::new(), 0_i64, [0_u32; 2], 0_u32);
    for c in num(4)?.bytes() {
        if c.is_ascii_digit() {
            n = n * 10 + u32::from(c - b'0');
            continue;
        }
        let code = b"MIDNS".iter().position(|&o| o == c).ok_or("cigar op")?;
        ref_len += if matches!(c, b'M' | b'D' | b'N') {
            i64::from(n)
        } else {
            0
        };
        if c == b'S' {
            clips[usize::from(!ops.is_empty())] = n;
        }
        ops.push((n << 4) | u32::try_from(code).map_err(|e| e.to_string())?);
        n = 0;
    }
    let pos0: i64 = num(2)?.parse().map_err(|e| format!("{e}"))?;
    Ok(RawReadRecord {
        qname: qname.to_vec(),
        flag: num(1)?.parse().map_err(|e| format!("{e}"))?,
        pos0,
        end0: pos0 + ref_len,
        mapq: num(3)?.parse().map_err(|e| format!("{e}"))?,
        cigar_ops: ops,
        lead_soft_clip: clips[0],
        trail_soft_clip: clips[1],
        seq: num(5)?.as_bytes().to_vec(),
        qual: num(6)?.bytes().map(|b| b - 33).collect(),
        ..RawReadRecord::default()
    })
}

/// `HG002` `chr19:6777234` `(ATCC)13` (truth 44,48, called 44,188 on 15 anchored `IRR`s). Both
/// mates of each such pair align (`MAPQ` 60) in a degenerate `CATC` satellite 0.5-0.9 kb left of
/// the tract, at a normal insert: that stretch matched the `ATCC`-like mate, not this tract.
#[test]
fn an_irr_mate_aligned_in_a_flank_is_not_the_locus_irr() -> Result<(), String> {
    let bed = "chr19\t6777234\t6777286\tID=RW_pos_chr19_6777234;MOTIFS=ATCC;STRUC=(ATCC)n\n";
    let locus = parse_trgt_catalog(bed)
        .map_err(|e| e.to_string())?
        .remove(0);
    let fixture = include_str!("../../tests/fixtures/real/hg002_chr19_6777234_irr_pair.tsv");
    let rows: Vec<Vec<&str>> = (fixture.lines())
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').collect())
        .collect();
    let win = rows.iter().find(|r| r[0] == "window").ok_or("no window")?;
    let start: u64 = win[1].parse().map_err(|e| format!("{e}"))?;
    let ref_ctx = LocusRefContext::from_window(&locus, start, win[2].as_bytes())
        .map_err(|e| e.to_string())?;
    let mut reads = (rows.iter().filter(|r| r[0] == "read"))
        .map(|r| fixture_read(r, b"A00744:46:HV3C3DSXX:2:2232:9462:30874"))
        .collect::<Result<Vec<_>, _>>()?;
    let (p0, p1) = (reads[0].pos0, reads[1].pos0);
    (reads[0].next_pos0, reads[1].next_pos0) = (p1, p0);
    let prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &GenotypeConfig::default());
    let mut scratch = DecompScratch::default();
    let mut classify = |reads: &[RawReadRecord], ref_ctx: &LocusRefContext| {
        let (f, _) =
            reconcile_and_classify_short_capped(reads, &locus, ref_ctx, &prof, &mut scratch);
        f.anchored_irrs.len()
    };
    assert_eq!(
        classify(&reads, &ref_ctx),
        0,
        "the satellite's own mate is an IRR"
    );
    // A pure mate rescued there (an expansion's) mismatches the satellite: it stays an IRR.
    reads[0].seq = b"CCAT".repeat(38)[..151].to_vec();
    assert_eq!(
        classify(&reads, &ref_ctx),
        1,
        "a pure rescued mate is no IRR"
    );
    // Review of 1a1e125: the satellite a pure `CCAT` stretch where the mate aligns, the mate pure
    // with one inserted base 15 bp from its end (`135M1I15M`, one edit). Its phase-window purity
    // charges the indel ~15 bp, so purity against the alignment's one edit dropped it.
    let off = usize::try_from(reads[0].pos0 - i64::try_from(start).map_err(|e| e.to_string())?)
        .map_err(|e| e.to_string())?;
    let mut window = win[2].as_bytes().to_vec();
    window[off..off + 152].copy_from_slice(&b"CCAT".repeat(38));
    let ref_pure =
        LocusRefContext::from_window(&locus, start, &window).map_err(|e| e.to_string())?;
    reads[0].seq = [&window[off..off + 135], b"G", &window[off + 135..off + 150]].concat();
    reads[0].qual = vec![37; 151];
    reads[0].cigar_ops = vec![135 << 4, (1 << 4) | 1, 15 << 4];
    reads[0].end0 = reads[0].pos0 + 150;
    assert_eq!(
        classify(&reads, &ref_pure),
        1,
        "a pure mate with one indel is no IRR"
    );
    Ok(())
}

/// catdense `chr20:36858311` `X(AC)20 X(AC)13 X` (hg38 1 kb from 36857811): mates of a 348 bp
/// reference fragment over the copies overlapped by sequence one copy short and merged into a
/// 266 bp read that enclosed 14 units (called 28,40). Mates aligned cleanly to the reference merge
/// only as their alignments overlap; every enclosing read here counts 20.
#[test]
fn tandem_copy_mates_merge_only_as_aligned() -> Result<(), String> {
    let win = concat!(
        "TGCCTGGAGGAACGGATAAGGGATCGGCAATGACTGGGACACACTAACACTCACTGTGCACTCCATCTGCGTCCTCACAT",
        "TGAAAAGGGTCCTCACGGCCCTGGGCGGGCGTGCTTGTCCCCCATGTTACAGAAGGAACAATCTCACACACATGCACACA",
        "CAAACATCCTCCACTAACCCCCACCTCCCCCAGGCTCCGGGCCCCCAGCATGCCTTAGCCTAGAGCCTGGCCCATGACAG",
        "GATTCCTCTCACCAAATGTGTCTCAGCCTAGACACGCTAGTTAACAACCAAAAGCTCACTGCTCTGGTCACACTGCAGAA",
        "AGAACAGGCCCAGAGTTAGACAAACCTGGGTTGGAATCCTGGCTATGTAATTTAGAGCCTCCATTTACTGATCTGTAAAA",
        "TGGCAAGTGGGGATGGATTAGGTGCTTCCTCCAGGCCCTTCTGAGCTGACATCTAGACTGGCTGCACTTCACTCACATCT",
        "AGAATCACCAAGGAGGGAAAACACACACACACACACACACACACACACACACACACACACTGGCTGCACTTCACTCACAT",
        "CTAGAATCACCAAGGAGGGAAAACACACACACACACACACACACACACACTGGCTGCACTTCACTCACATCTAGAATCAC",
        "CAAGGAGGGAAAACACACACACACACACACACACACACACACACACACACACACACACACACACACACACACGGCAGGGA",
        "AGGTGATCACACCTTTCCGTTCTCCCTGGGGCAGCTACTGATGTATTAACATTCTAAAACTAAGGAAATCCACCCTCCTG",
        "CATTCTCCCAGTTCCTCCAAGAATGAAGACACAGACATCCTGTCTGCCTATTGGCTATGAATAATAACAATTCCTCAGGC",
        "GACTTGGGTTCACTGCTTGCAAAATGTTTTCTTGTCTATTCACACTTCCCTGATTCCTGATGACCATCGTATGAGGTTGT",
        "CCAGGCAGGTTCCATCACCTTTACTTATTTTTTTTTGAGA",
    )
    .as_bytes();
    let bed = "chr20\t36858311\t36858351\tID=T;MOTIFS=AC;STRUC=(AC)n\n";
    let locus = parse_trgt_catalog(bed)
        .map_err(|e| e.to_string())?
        .remove(0);
    let start = 36_857_811_i64;
    let ref_ctx =
        LocusRefContext::from_window(&locus, 36_857_811, win).map_err(|e| e.to_string())?;
    let prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &GenotypeConfig::default());
    let mut reads = Vec::new();
    for (i, (h, ins)) in [(349_usize, 348_usize), (368, 341), (300, 360), (330, 350)]
        .into_iter()
        .enumerate()
    {
        let q = format!("t{i}");
        let (p, m) = (start + i64::try_from(h).unwrap_or(0), h + ins - 151);
        reads.push(rec(&q, &win[h..h + 151], (p, 0x63, 60, 0)));
        let pm = start + i64::try_from(m).unwrap_or(0);
        reads.push(rec(&q, &win[m..m + 151], (pm, 0x93, 60, 0)));
    }
    let mut scratch = DecompScratch::default();
    let (f, _) = reconcile_and_classify_short_capped(&reads, &locus, &ref_ctx, &prof, &mut scratch);
    let units: Vec<u32> = f.enclosing.iter().map(|e| e.best_decomp.repcn).collect();
    assert!(units.iter().all(|&u| u == 20), "{units:?}");
    Ok(())
}

/// #7b: unmapped FASTQ/rescued single-end reads and unmapped merged pairs must receive
/// `unmapped_mapq` (40) instead of raw `0` (`5000x` FRD background penalty).
#[test]
fn unmapped_single_end_and_merged_pair_use_unmapped_mapq() -> Result<(), String> {
    let mut rng = RngStream::new(7, "UNMAPPED_MAPQ");
    let mut rand = |n: usize| -> Vec<u8> {
        (0..n)
            .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
            .collect()
    };
    let (lf, rf) = (rand(300), rand(300));
    let win = [&lf[..], &b"CAG".repeat(15), &rf[..]].concat();
    let bed = "chr1\t300\t345\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n";
    let locus = parse_trgt_catalog(bed)
        .map_err(|e| e.to_string())?
        .remove(0);
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &win).map_err(|e| e.to_string())?;
    let prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &GenotypeConfig::default());
    let want_mq = prof.short_model.unmapped_mapq;
    let unmapped = |q: &[u8], seq: &[u8], flag: u16| RawReadRecord {
        qname: q.to_vec(),
        seq: seq.to_vec(),
        qual: vec![37; seq.len()],
        ref_id: -1,
        pos0: -1,
        end0: -1,
        next_ref_id: -1,
        next_pos0: -1,
        mapq: 0,
        flag: 0x4 | flag,
        ..RawReadRecord::default()
    };
    // Unmapped single-end enclosing read + unmapped single-end partial read + unmapped merged pair.
    let reads = [
        unmapped(b"se_encl", &win[250..400], 0),
        unmapped(b"se_part", &win[240..330], 0),
        unmapped(b"mp", &win[240..360], 0x1 | 0x8 | 0x40),
        unmapped(b"mp", &win[290..410], 0x1 | 0x8 | 0x10 | 0x80),
    ];
    let mut scratch = DecompScratch::default();
    let (f, _) = reconcile_and_classify_short_capped(&reads, &locus, &ref_ctx, &prof, &mut scratch);
    assert_eq!(f.enclosing.len(), 2, "se + merged enclosing");
    assert_eq!(f.flanking_partials.len(), 1, "se partial");
    assert!(
        f.enclosing.iter().all(|e| e.mapq == want_mq),
        "enclosing mapqs: {:?}",
        f.enclosing.iter().map(|e| e.mapq).collect::<Vec<_>>()
    );
    assert_eq!(f.flanking_partials[0].mapq, want_mq);
    Ok(())
}

/// #10f: cross-contig merged mates must not mix `pos0`/`end0` from two different contigs.
#[test]
fn cross_contig_merged_pair_does_not_mix_coordinates() -> Result<(), String> {
    let mut rng = RngStream::new(11, "CROSS_CONTIG");
    let mut rand = |n: usize| -> Vec<u8> {
        (0..n)
            .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
            .collect()
    };
    let (lf, rf) = (rand(300), rand(300));
    let win = [&lf[..], &b"CAG".repeat(15), &rf[..]].concat();
    let bed = "chr1\t300\t345\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n";
    let locus = parse_trgt_catalog(bed)
        .map_err(|e| e.to_string())?
        .remove(0);
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &win).map_err(|e| e.to_string())?;
    let prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &GenotypeConfig::default());
    // Mate 1 mapped on locus contig 0; Mate 2 mapped on a different contig (ref_id = 5) at 900_000.
    let mut r1 = rec("xc", &win[240..360], (240, 0x1 | 0x40, 60, 0));
    let mut r2 = rec("xc", &win[290..410], (900_000, 0x1 | 0x10 | 0x80, 60, 0));
    (r1.ref_id, r2.ref_id) = (0, 5);
    assert_eq!(super::merged_pair_coords(&r1, &r2), (-1, -1, -1, 0x4));
    let env = ClassifyEnv::new((&locus, &ref_ctx), &prof, Some(0));
    let mut scratch = DecompScratch::default();
    let mut sink = super::ClassifySink::default();
    assert!(
        super::try_merged_pair((&r1, &r2), &env, &mut scratch, &mut sink),
        "merged={:?}",
        super::merge_overlapping_mates(&r1, &r2).map(|m| m.overlap_bounds)
    );
    assert_eq!(sink.frags.enclosing.len(), 1);
    assert_eq!(sink.frags.enclosing[0].best_decomp.repcn, 15);
    Ok(())
}
