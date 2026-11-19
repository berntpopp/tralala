//! Design-B fixtures T1-T7 (issue #53): the realigner's best count is the truth.

use super::{
    Band, LN_INS, ShadowProfile, best_count, count_profile, edge_is_flank, proposed_move,
    shadow_profile, step_row,
};
use crate::genotype::fragment_anchor::ReadAnchorHit;
use crate::rng::RngStream;
use crate::seq::revcomp_bytes;

const K: usize = 64;

/// Every cell scored: the exact semi-global DP.
const UNBANDED: Band = Band {
    shift: 0,
    tail_shift: None,
    half: usize::MAX >> 2,
};

fn rng(label: &str) -> RngStream {
    RngStream::new(53, &format!("tralala-caller/1\0{label}"))
}

fn random_dna(r: &mut RngStream, n: usize) -> Vec<u8> {
    (0..n)
        .map(|_| b"ACGT"[usize::from(r.below(4) == 1) + usize::from(r.below(4) >= 2) * 2])
        .collect()
}

/// Read bases with deterministic 0.5 % substitutions (Q30 everywhere).
fn with_errors(r: &mut RngStream, seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .map(|&b| {
            if r.below(200) == 0 {
                if b == b'A' { b'C' } else { b'A' }
            } else {
                b
            }
        })
        .collect()
}

struct Locus {
    left: Vec<u8>,
    right: Vec<u8>,
    unit: Vec<u8>,
}

impl Locus {
    fn new(label: &str, left_tail: &[u8], unit: &[u8]) -> Self {
        let mut r = rng(label);
        let mut left = random_dna(&mut r, 200 - left_tail.len());
        left.extend_from_slice(left_tail);
        Self {
            left,
            right: random_dna(&mut r, 200),
            unit: unit.to_vec(),
        }
    }

    fn haplotype(&self, repeat: &[u8]) -> Vec<u8> {
        [&self.left[..], repeat, &self.right[..]].concat()
    }

    fn profile(&self, read: &[u8]) -> Vec<f64> {
        self.profile_q(read, &vec![30; read.len()])
    }

    fn profile_q(&self, read: &[u8], qual: &[u8]) -> Vec<f64> {
        let tpl = (
            &self.left[self.left.len() - K..],
            &self.unit[..],
            &self.right[..K],
        );
        let max_units = read.len().div_ceil(self.unit.len()) + 1;
        count_profile(
            (read, qual),
            tpl,
            (0, max_units),
            (UNBANDED, f64::NEG_INFINITY),
        )
    }

    /// The shadow path: anchors at the true junctions (`None` drops one), banded, read-wide windows.
    fn shadow_best(&self, read: &[u8], anchors: (Option<usize>, Option<usize>)) -> Option<usize> {
        let hit = ReadAnchorHit {
            seq_plus: read.to_vec(),
            qual_plus: vec![30; read.len()],
            left_end: anchors.0,
            right_start: anchors.1,
            left_anchor_bp: 20,
            right_anchor_bp: 20,
        };
        let sp = shadow_profile(
            &hit,
            (&self.left, &self.right),
            &self.unit,
            (3, 8, f64::NEG_INFINITY),
        )?;
        best_count(&sp.profile).map(|b| b + sp.lo_n)
    }
}

/// A 150 bp read starting `left_bp` before the repeat.
fn read_at(hap: &[u8], repeat_start: usize, left_bp: usize) -> Vec<u8> {
    let s = repeat_start - left_bp;
    hap[s..(s + 150).min(hap.len())].to_vec()
}

#[test]
fn t1_tcf4_period3_flank_piece_lengths() {
    let loc = Locus::new("t1", b"GGAGGAGGAGGA", b"GCA");
    let hap = loc.haplotype(&b"GCA".repeat(25));
    for piece in [9, 11, 12, 13] {
        let read = read_at(&hap, 200, piece);
        assert_eq!(best_count(&loc.profile(&read)), Some(25), "piece {piece}");
    }
}

#[test]
fn t2_gag_soft_clip_is_flank() {
    let loc = Locus::new("t2", &b"GAG".repeat(6), b"CAG");
    for n in [12, 20, 30] {
        let hap = loc.haplotype(&b"CAG".repeat(n));
        let read = read_at(&hap, 200, 25);
        assert_eq!(best_count(&loc.profile(&read)), Some(n), "n {n}");
    }
}

#[test]
fn t3_near_repeat_flank_end_is_a_lower_bound() {
    // Right flank is CAA x 7 (one mismatch per CAG unit), then unique; the read never reaches L.
    let mut loc = Locus::new("t3", b"", b"CAG");
    loc.right.splice(0..0, b"CAA".repeat(7));
    let n = 60;
    let hap = loc.haplotype(&b"CAG".repeat(n));
    let read = hap[200 + 3 * n - 130..200 + 3 * n + 20].to_vec();
    let prof = loc.profile(&read);
    let best = prof.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let k = best_count(&prof).unwrap_or(0);
    assert!(
        k <= 44,
        "lower bound {k} must not exceed the units in the read"
    );
    assert!(
        (prof[prof.len() - 1] - best).abs() < 1e-9,
        "profile must stay flat above k"
    );
    assert!(prof[k - 1] < best - 1.0, "k - 1 units must be rejected");
}

#[test]
fn t4_frda_poly_a_both_strands() {
    let loc = Locus::new("t4", &b"A".repeat(12), b"GAA");
    // Minus-strand view of the same locus: TTC repeat, poly-T now on the right.
    let rc_loc = Locus {
        left: revcomp_bytes(&loc.right),
        right: revcomp_bytes(&loc.left),
        unit: b"TTC".to_vec(),
    };
    for k in [8, 19, 33, 34] {
        let hap = loc.haplotype(&b"GAA".repeat(k));
        let lb = (150 - 3 * k).saturating_sub(20).clamp(15, 40);
        let read = read_at(&hap, 200, lb);
        assert_eq!(best_count(&loc.profile(&read)), Some(k), "fwd k {k}");
        let mate = revcomp_bytes(&read);
        assert_eq!(best_count(&rc_loc.profile(&mate)), Some(k), "rc k {k}");
        // The off-target mate arrives reverse-complemented; the oriented read is its rc.
        assert_eq!(
            best_count(&loc.profile(&revcomp_bytes(&mate))),
            Some(k),
            "rc k {k}"
        );
    }
}

#[test]
fn t5_snp_in_poly_a_single_and_shared() {
    let k = 20;
    for d in 1..=6 {
        let mut loc = Locus::new("t5", &b"A".repeat(12), b"GAA");
        let snp = loc.left.len() - d;
        let mut hap = loc.haplotype(&b"GAA".repeat(k));
        hap[snp] = b'G';
        // (a) single read with the SNP against the reference flank.
        assert_eq!(
            best_count(&loc.profile(&read_at(&hap, 200, 25))),
            Some(k),
            "single d {d}"
        );
        // (b) shared SNP: every read of a 10-read set (errors drawn per read) still calls k.
        let mut r = rng(&format!("t5/{d}"));
        for _ in 0..10 {
            let lb = 20 + usize::try_from(r.below(20)).unwrap_or(0);
            let read = with_errors(&mut r, &read_at(&hap, 200, lb));
            assert_eq!(best_count(&loc.profile(&read)), Some(k), "shared d {d}");
        }
        loc.left[snp] = b'G';
        assert_eq!(
            best_count(&loc.profile(&read_at(&hap, 200, 25))),
            Some(k),
            "patched d {d}"
        );
    }
}

#[test]
fn t6_interruption_inside_repeat_counts_as_repeat() {
    let loc = Locus::new("t6", b"", b"CAG");
    let rep = [b"CAG".repeat(10), b"CAA".to_vec(), b"CAG".repeat(9)].concat();
    let read = read_at(&loc.haplotype(&rep), 200, 30);
    assert_eq!(best_count(&loc.profile(&read)), Some(20));
}

#[test]
fn t7_thread_and_order_invariance() {
    let loc = Locus::new("t7", &b"A".repeat(12), b"GAA");
    let hap = loc.haplotype(&b"GAA".repeat(19));
    let mut r = rng("t7");
    let reads: Vec<Vec<u8>> = (0..16)
        .map(|i| with_errors(&mut r, &read_at(&hap, 200, 10 + i * 3)))
        .collect();
    let serial: Vec<Vec<u64>> = reads
        .iter()
        .map(|x| loc.profile(x).iter().map(|v| v.to_bits()).collect())
        .collect();
    let threaded: Vec<Vec<u64>> = std::thread::scope(|s| {
        let hs: Vec<_> = reads
            .iter()
            .rev()
            .map(|x| {
                s.spawn(|| {
                    loc.profile(x)
                        .iter()
                        .map(|v| v.to_bits())
                        .collect::<Vec<u64>>()
                })
            })
            .collect();
        hs.into_iter()
            .rev()
            .map(|h| h.join().unwrap_or_default())
            .collect()
    });
    assert_eq!(serial, threaded);
}

/// Brute force: one full DP over the literal template `L · U^n · R` per count.
fn full_dp(loc: &Locus, read: &[u8], qual: &[u8], n: usize) -> f64 {
    let tpl = [
        &loc.left[loc.left.len() - K..],
        &loc.unit.repeat(n)[..],
        &loc.right[..K],
    ]
    .concat();
    let emis: Vec<_> = qual
        .iter()
        .map(|&q| crate::automaton::qual_emission_ln(q))
        .collect();
    let m = read.len();
    let mut row: Vec<f64> = (0..=m)
        .map(|j| LN_INS * f64::from(u32::try_from(j).unwrap_or(0)))
        .collect();
    let (mut cur, mut best) = (Vec::new(), row[m]);
    for &b in &tpl {
        step_row(&row, &mut cur, b, (read, &emis), (0, m));
        std::mem::swap(&mut row, &mut cur);
        best = best.max(row[m]);
    }
    best
}

#[test]
fn t8_tail_decomposition_matches_full_dp_per_count() {
    let loc = Locus::new("t8", &b"A".repeat(12), b"GAA");
    let hap = loc.haplotype(&b"GAA".repeat(19));
    let mut r = rng("t8");
    let mut reads: Vec<(Vec<u8>, Vec<u8>)> = [0, 7, 30, 60]
        .iter()
        .map(|&lb| (with_errors(&mut r, &read_at(&hap, 200, lb)), vec![30; 150]))
        .collect();
    // Starts inside R (the start-inside path), and one read with varied qualities.
    reads.push((hap[262..312].to_vec(), vec![30; 50]));
    let varied: Vec<u8> = (0..150)
        .map(|_| 2 + u8::try_from(r.below(39)).unwrap_or(0))
        .collect();
    reads.push((with_errors(&mut r, &read_at(&hap, 200, 20)), varied));
    for (i, (read, qual)) in reads.iter().enumerate() {
        for (n, &got) in loc.profile_q(read, qual).iter().enumerate() {
            let want = full_dp(&loc, read, qual, n);
            assert!((got - want).abs() < 1e-9, "read {i} n {n}: {got} vs {want}");
        }
    }
}

#[test]
fn t10_wide_flanks_on_near_repeat_sides() {
    // 60-100 bp of GAA-like flank on both sides: a 64 bp window scores the overhang as repeat.
    let mut loc = Locus::new(
        "t10",
        &[b"GAAGAAGCA".repeat(12), b"A".repeat(12)].concat(),
        b"GAA",
    );
    loc.right.splice(0..0, b"GCAGAAGAA".repeat(12));
    let k = 10;
    let hap = loc.haplotype(&b"GAA".repeat(k));
    for lb in [60, 80, 100] {
        for rb in [60, 80, 100] {
            let read = hap[200 - lb..200 + 3 * k + rb].to_vec();
            let got = loc.shadow_best(&read, (Some(lb), Some(lb + 3 * k)));
            assert_eq!(got, Some(k), "lb {lb} rb {rb}");
        }
    }
}

#[test]
fn t11_banded_shadow_path_matches_truth() {
    let loc = Locus::new("t4", &b"A".repeat(12), b"GAA");
    for k in [8, 19, 33, 34] {
        let hap = loc.haplotype(&b"GAA".repeat(k));
        let lb = (150 - 3 * k).saturating_sub(20).clamp(15, 40);
        let read = read_at(&hap, 200, lb);
        assert_eq!(
            loc.shadow_best(&read, (Some(lb), Some(lb + 3 * k))),
            Some(k),
            "both k {k}"
        );
        // Right anchor only: scored reversed, unbanded in count up to the censoring point.
        assert_eq!(
            loc.shadow_best(&read, (None, Some(lb + 3 * k))),
            Some(k),
            "right k {k}"
        );
    }
}

/// Stage 2 (`on`): T1/T2/T4 reads whose short anchor's junction the cascade put one unit off get
/// the true count back; correctly placed control reads (random flank and near-repeat) keep theirs.
#[test]
fn t12_on_moves_a_misplaced_short_junction_to_the_truth() -> Result<(), Box<dyn std::error::Error>>
{
    let cases: [(&str, Vec<u8>, &[u8]); 4] = [
        ("t1", b"GGA".repeat(4), b"GCA"),
        ("t2", b"GAG".repeat(6), b"CAG"),
        ("t4", b"A".repeat(12), b"GAA"),
        ("ctl", b"T".to_vec(), b"GCA"),
    ];
    let p = crate::genotype::ShortModelParams {
        flank_realign: super::FlankRealignParams {
            mode: super::FlankRealignMode::On,
            ..super::FlankRealignParams::default()
        },
        ..crate::genotype::ShortModelParams::default()
    };
    for (label, tail, unit) in cases {
        let loc = Locus::new(label, &tail, unit);
        let (k, u) = (20, unit.len());
        let m = String::from_utf8_lossy(unit);
        let bed = format!(
            "chrT\t200\t{}\tID={label};MOTIFS={m};STRUC=({m})n\n",
            200 + u * k
        );
        let locus = crate::catalog::parse_trgt_catalog(&bed)?.remove(0);
        let hap = loc.haplotype(&unit.repeat(k));
        let ref_ctx = crate::genotype::LocusRefContext::from_window(&locus, 0, &hap)?;
        let read = read_at(&hap, 200, 30);
        let (le, rs) = (30, 30 + u * k);
        for shift in [-1_isize, 0, 1] {
            let le_hard = usize::try_from(isize::try_from(le)? - shift * isize::try_from(u)?)?;
            let mut hit = ReadAnchorHit {
                seq_plus: read.clone(),
                qual_plus: vec![30; read.len()],
                left_end: Some(le_hard),
                right_start: Some(rs),
                left_anchor_bp: le_hard.min(12),
                right_anchor_bp: 64,
            };
            super::realign_hit(&mut hit, (&locus, &p), &ref_ctx, 64, &Default::default());
            assert_eq!(hit.left_end, Some(le), "{label} shift {shift}");
            // Mirror: long left anchor, short right anchor one unit off.
            let rs_hard = usize::try_from(isize::try_from(rs)? + shift * isize::try_from(u)?)?;
            let mut hit = ReadAnchorHit {
                seq_plus: read.clone(),
                qual_plus: vec![30; read.len()],
                left_end: Some(le),
                right_start: Some(rs_hard),
                left_anchor_bp: 64,
                right_anchor_bp: (read.len() - rs_hard).min(12),
            };
            super::realign_hit(&mut hit, (&locus, &p), &ref_ctx, 64, &Default::default());
            assert_eq!(hit.right_start, Some(rs), "{label} right shift {shift}");
        }
    }
    Ok(())
}

/// ATXN3 (hg38 chr14:92071010-92071052): `(CTG)n` ending in impure units, then `TCTGAAAC`. A
/// pure-`CTG` tiling prefers one unit fewer for some short-anchor reads, so `on` must leave the
/// correctly placed junctions of an expanded allele where they are (reference-consistency guard).
#[test]
fn t13_on_keeps_atxn3_impure_tail_count() -> Result<(), Box<dyn std::error::Error>> {
    const TAIL: &[u8] = b"TTGCTGCTTTTGCTGCTG";
    let mut r = rng("atxn3");
    let left = [
        random_dna(&mut r, 170),
        b"ATGGATGTGAACTCTGTCCTGATAGGTCCCC".to_vec(),
    ]
    .concat();
    let right = [
        b"TCTGAAACATTCAAAAGTGAAGTATATTTA".to_vec(),
        random_dna(&mut r, 170),
    ]
    .concat();
    let tract = |n: usize| [b"CTG".repeat(n - 6), TAIL.to_vec()].concat();
    let (s, e) = (left.len(), left.len() + 42);
    let bed = format!("chr14\t{s}\t{e}\tID=ATXN3;MOTIFS=CTG;STRUC=(CTG)n\n");
    let locus = crate::catalog::parse_trgt_catalog(&bed)?.remove(0);
    let window = [&left[..], &tract(14), &right].concat();
    let ref_ctx = crate::genotype::LocusRefContext::from_window(&locus, 0, &window)?;
    let p = crate::genotype::ShortModelParams {
        flank_realign: super::FlankRealignParams {
            mode: super::FlankRealignMode::On,
            ..super::FlankRealignParams::default()
        },
        ..crate::genotype::ShortModelParams::default()
    };
    let hap = [&left[..], &tract(34), &right].concat();
    let mut moved = Vec::new();
    for lb in (6..=42).step_by(3) {
        let read = read_at(&hap, left.len(), lb);
        let (le, rs) = (lb, lb + 102);
        let mut hit = ReadAnchorHit {
            seq_plus: read.clone(),
            qual_plus: vec![37; read.len()],
            left_end: Some(le),
            right_start: Some(rs),
            left_anchor_bp: lb,
            right_anchor_bp: read.len() - rs,
        };
        super::realign_hit(&mut hit, (&locus, &p), &ref_ctx, 64, &Default::default());
        if (hit.left_end, hit.right_start) != (Some(le), Some(rs)) {
            moved.push((lb, hit.left_end, hit.right_start));
        }
    }
    assert!(moved.is_empty(), "moved: {moved:?}");
    Ok(())
}

/// Fail-safe guard: a reference read that cannot be cut (a 10 bp right flank, shorter than the
/// guard's anchor) blocks moves, and a guard anchor too long to be gated is a config error.
#[test]
fn t14_guard_fails_safe() -> Result<(), Box<dyn std::error::Error>> {
    let mut r = rng("t14");
    let (left, right) = (random_dna(&mut r, 200), random_dna(&mut r, 10));
    let bed = "chrT\t200\t260\tID=T14;MOTIFS=GCA;STRUC=(GCA)n\n";
    let locus = crate::catalog::parse_trgt_catalog(bed)?.remove(0);
    let window = [&left[..], &b"GCA".repeat(20), &right].concat();
    let ref_ctx = crate::genotype::LocusRefContext::from_window(&locus, 0, &window)?;
    let mut p = crate::genotype::ShortModelParams::default();
    for left_short in [false, true] {
        assert!(super::ref_read_moves(
            (&locus, &p),
            &ref_ctx,
            64,
            left_short
        ));
    }
    assert!(p.validate().is_ok());
    p.flank_realign.guard_anchor_bp = 60;
    assert!(p.validate().is_err());
    p.flank_realign.guard_anchor_bp = 20;
    p.flank_realign.mismatch_floor_ln = f64::NAN;
    assert!(p.validate().is_err());
    p.flank_realign.mismatch_floor_ln = -4.6;
    p.flank_realign.edge_flank_rate = 1.0;
    assert!(p.validate().is_err());
    Ok(())
}

/// `on` defaults, one locus `L · ref_tract · R`: the realigned hard junctions `(le, rs)` of `read`.
fn on_realigned(
    (label, unit, ref_units): (&str, &[u8], usize),
    (left, right): (&[u8], &[u8]),
    read: &[u8],
    hard: (usize, usize, usize, usize),
) -> Result<(Option<usize>, Option<usize>), Box<dyn std::error::Error>> {
    let m = String::from_utf8_lossy(unit);
    let (s, e) = (left.len(), left.len() + unit.len() * ref_units);
    let bed = format!("chrT\t{s}\t{e}\tID={label};MOTIFS={m};STRUC=({m})n\n");
    let locus = crate::catalog::parse_trgt_catalog(&bed)?.remove(0);
    let window = [left, &unit.repeat(ref_units), right].concat();
    let ref_ctx = crate::genotype::LocusRefContext::from_window(&locus, 0, &window)?;
    let p = crate::genotype::ShortModelParams {
        flank_realign: super::FlankRealignParams {
            mode: super::FlankRealignMode::On,
            ..super::FlankRealignParams::default()
        },
        ..crate::genotype::ShortModelParams::default()
    };
    let mut hit = ReadAnchorHit {
        seq_plus: read.to_vec(),
        qual_plus: vec![37; read.len()],
        left_end: Some(hard.0),
        right_start: Some(hard.1),
        left_anchor_bp: hard.2,
        right_anchor_bp: hard.3,
    };
    super::realign_hit(&mut hit, (&locus, &p), &ref_ctx, 64, &Default::default());
    Ok((hit.left_end, hit.right_start))
}

/// WS-3P loss A (HG002 TG chr1:187470557): the sample allele `(TG)8 CGCGCA (TG)2` (26 bp, 13
/// units by length) is impure where the reference is pure, so the reference guard passes. At Q37
/// its 4 substitutions cost more than 2 inserted bases plus 2 substitutions, and `on` dropped a
/// unit. A real substitution is a variant, not only a sequencing error: correctly placed junctions
/// stay, for both short sides.
#[test]
fn t15_on_keeps_sample_interruption_count() -> Result<(), Box<dyn std::error::Error>> {
    let mut r = rng("t15");
    let (left, right) = (random_dna(&mut r, 200), random_dna(&mut r, 200));
    let tract = [b"TG".repeat(8), b"CGCGCA".to_vec(), b"TG".repeat(2)].concat();
    let hap = [&left[..], &tract, &right].concat();
    for lb in [20, 40, 64, 100] {
        let read = read_at(&hap, 200, lb);
        let (le, rs) = (lb, lb + 26);
        let short = (lb.min(64), (read.len() - rs).min(64));
        let got = on_realigned(
            ("t15", b"TG", 19),
            (&left, &right),
            &read,
            (le, rs, short.0, short.1),
        )?;
        assert_eq!(got, (Some(le), Some(rs)), "lb {lb}");
    }
    Ok(())
}

/// WS-3P loss B (CHM GA chr12:118363755): the short left anchor landed 4 units deep in an
/// adjacent `(GT)n`, so the hard junctions say 15 for an 11-unit `(GA)n`. With a 3-unit band the
/// best count was the band edge 12, a spurious allele; the read must move to 11 or stay.
#[test]
fn t16_on_never_moves_to_the_band_edge() -> Result<(), Box<dyn std::error::Error>> {
    let mut r = rng("t16");
    let left = [random_dna(&mut r, 170), b"CA".to_vec(), b"GT".repeat(14)].concat();
    let right = random_dna(&mut r, 200);
    let hap = [&left[..], &b"GA".repeat(11), &right].concat();
    let read = read_at(&hap, left.len(), 40);
    let (le, rs) = (40, 62);
    let got = on_realigned(
        ("t16", b"GA", 11),
        (&left, &right),
        &read,
        (le - 8, rs, 12, 64),
    )?;
    assert!(
        got == (Some(le), Some(rs)) || got == (Some(le - 8), Some(rs)),
        "moved to {got:?}"
    );
    Ok(())
}

/// Band-edge rule (WS-3P review): a best count on the band edge, rising or flat to the last
/// slot, never moves; count 0 at index 0 is a real floor and does.
#[test]
fn t17_band_edge_never_moves() {
    let sp = |lo_n: usize, cur: usize, profile: &[f64]| ShadowProfile {
        lo_n,
        profile: profile.to_vec(),
        cur: Some(cur),
    };
    let rising = sp(4, 7, &[0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0]);
    assert_eq!(proposed_move(&rising, 1.0), None, "rising to the last slot");
    let falling = sp(4, 7, &[6.0, 5.0, 4.0, 3.0, 2.0, 1.0, 0.0]);
    assert_eq!(
        proposed_move(&falling, 1.0),
        None,
        "falling to the first slot"
    );
    let flat = sp(4, 7, &[0.0, 1.0, 2.0, 3.0, 10.0, 12.0, 12.0, 12.0]);
    assert_eq!(proposed_move(&flat, 1.0), None, "flat top at the edge");
    let floor = sp(0, 2, &[5.0, 1.0, 0.0, -1.0]);
    assert_eq!(
        proposed_move(&floor, 1.0),
        Some((2, 0)),
        "count 0 is a floor"
    );
    let peak = sp(4, 7, &[0.0, 1.0, 2.0, 3.0, 9.0, 4.0, 0.0]);
    assert_eq!(proposed_move(&peak, 1.0), Some((7, 8)), "interior peak");
}

/// Tract-end check (WS-3P): which right tract ends count as "unit after reference flank".
/// Pins today's behaviour at the default tolerance (rate 0.25, slack 1).
#[test]
fn t18_tract_end_is_unit_after_reference_flank() {
    let right = b"GGTACCTTAAGGCCTTAAGG";
    let tol = (0.25, 1);
    let cag = |n: usize| b"CAG".repeat(n);
    let cases: [(&str, Vec<u8>, bool); 10] = [
        ("pure", cag(10), true),
        ("rotation", b"AGC".repeat(10), true),
        ("one unit", cag(1), true),
        (
            "error in last unit",
            [cag(9), b"CAT".to_vec()].concat(),
            true,
        ),
        ("1 bp insertion", [cag(10), b"T".to_vec()].concat(), true),
        ("2 bp insertion", [cag(10), b"TT".to_vec()].concat(), true),
        ("3 bp insertion", [cag(10), b"TTA".to_vec()].concat(), true),
        // Passes as k = 5 junk `GTTAT` vs flank `GGTAC` (2 mismatches): it resembles the flank.
        ("4 bp insertion", [cag(10), b"TTAT".to_vec()].concat(), true),
        (
            "8 bp insertion",
            [cag(10), b"TTATCTAT".to_vec()].concat(),
            false,
        ),
        ("flank only", b"TTATCTATTA".to_vec(), false),
    ];
    for (label, tract, want) in cases {
        assert_eq!(
            edge_is_flank(&tract, b"CAG", right, false, tol),
            want,
            "{label}"
        );
    }
    // Junk that is reference flank (a misplaced junction) passes at any length.
    let misplaced = [cag(10), right[..8].to_vec()].concat();
    assert!(edge_is_flank(&misplaced, b"CAG", right, false, tol));
}

/// Tract bp the anchors of a fixture's forward mate (`flag 99`) leave at the `bed` locus;
/// `contract`: that read is replaced by a 151 bp reference read with the tract cut to that many bp.
fn fixture_tract(
    fixture: &str,
    bed: &str,
    contract: Option<usize>,
) -> Result<Option<usize>, String> {
    let rows: Vec<Vec<&str>> = (fixture.lines())
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').collect())
        .collect();
    let win = rows.first().ok_or("window")?;
    let read = rows
        .iter()
        .find(|r| r.get(1) == Some(&"99"))
        .ok_or("read")?;
    let locus = (crate::catalog::parse_trgt_catalog(bed).map_err(|e| e.to_string())?).remove(0);
    let start: u64 = win[1].parse().map_err(|e| format!("{e}"))?;
    let ref_ctx = crate::genotype::LocusRefContext::from_window(&locus, start, win[2].as_bytes())
        .map_err(|e| e.to_string())?;
    let mut r = crate::genotype::fragment::tests::fixture_read(read, b"q")?;
    if let Some(keep) = contract {
        let off = |x: u64| usize::try_from(x - start).unwrap_or(0);
        let (ts, te, w) = (off(locus.start0), off(locus.end), win[2].as_bytes());
        let hap = [&w[..ts + keep], &w[te..]].concat();
        r.seq = hap[ts - 70..ts + 81].to_vec();
        r.qual = vec![37; 151];
        r.cigar_ops = vec![151 << 4];
        r.pos0 = i64::try_from(locus.start0).unwrap_or(0) - 70;
        r.end0 = r.pos0 + 151;
    }
    let p = crate::genotype::ShortModelParams::default();
    let hit = crate::genotype::fragment_anchor::locate_read_anchors(&r, &locus, &ref_ctx, &p);
    Ok(hit.left_end.zip(hit.right_start).map(|(le, rs)| rs - le))
}

/// `HG002` `chr2:215980865` `(AGGGC)4` (truth 20,20) between `AGGGG` and `AGGAC..` flanks: read
/// `2:1150:21667:12712` matches the reference but ends 53 bp into the right flank, so the full
/// right probe fits better 15 bp into the tract (a few mismatches) than at the junction (11 bp
/// off the read end): one unit counted. Its tract is shorter than the reference's, so the
/// realigner scores it and moves the junction back (`on`).
#[test]
fn a_full_probe_slid_into_a_lookalike_tract_is_realigned() -> Result<(), String> {
    let fixture = include_str!("../../tests/fixtures/real/hg002_chr2_215980865_slid_read.tsv");
    let bed = "chr2\t215980865\t215980885\tID=RW_neg_chr2_215980865;MOTIFS=AGGGC;STRUC=(AGGGC)n\n";
    assert_eq!(fixture_tract(fixture, bed, None)?, Some(20));
    // Review of 1a1e125: a true 2-unit contraction there, full probes both sides, keeps its count.
    assert_eq!(
        fixture_tract(fixture, bed, Some(10))?,
        Some(10),
        "a real contraction"
    );
    Ok(())
}

/// `HG002` `chr7:148253055` `(GATA)5` (truth 24,40) after a `GATA`-like left flank: read
/// `2:2440:10203:12305` holds 6 units but its anchors leave 9 bp. A read gated only for its
/// contraction moves back to the reference count at most: past it (6) the slide does not say
/// where its tract ends (moved, 17 of 18 reads sat at 6-7 and the 10-unit allele turned mosaic).
#[test]
fn a_contraction_gated_read_moves_no_further_than_the_reference() -> Result<(), String> {
    let fixture = include_str!("../../tests/fixtures/real/hg002_chr7_148253055_six_unit_read.tsv");
    let bed = "chr7\t148253055\t148253075\tID=RW_pos_chr7_148253055;MOTIFS=GATA;STRUC=(GATA)n\n";
    assert_eq!(
        fixture_tract(fixture, bed, None)?,
        Some(9),
        "left where its anchors put it"
    );
    Ok(())
}
