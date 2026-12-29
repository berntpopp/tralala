//! Unit tests for censored-tail trimming (ws-19: trailing junk and fold-backs).

use super::super::{CensoredLongObs, try_extract_censored_obs};
use crate::automaton::DecompScratch;
use crate::catalog::LocusSpec;
use crate::genotype::fragment_anchor::ReadAnchorHit;
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::RawReadRecord;
use crate::seq::revcomp_bytes;

fn rand_bases(n: usize, label: &str) -> Vec<u8> {
    let mut rng = crate::rng::RngStream::new(19, label);
    (0..n)
        .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
        .collect()
}

fn locus(motif: &str) -> Result<LocusSpec, String> {
    let first = motif.split(',').next().unwrap_or(motif);
    let bed = format!("chr9\t3000\t3024\tID=T;MOTIFS={motif};STRUC=({first})n\n");
    let mut loci = crate::catalog::parse_trgt_catalog(&bed).map_err(|e| e.to_string())?;
    loci.pop().ok_or_else(|| "no locus".to_owned())
}

/// Real ONT C9 junk: `GGCCCC` units each miscalled at one base (the substitution varies), 30 %
/// also missing a base. The grammar passes it at about one mismatch per unit, yet it holds no
/// exact motif k-mer (<= 2 %, as real junk) and is no near-pure tandem repeat (periodicity
/// ~0.6-0.76; real junk <= 0.73).
fn miscalled_repeat(n: usize) -> Vec<u8> {
    const VARIANTS: [&[u8]; 4] = [b"GACCCC", b"GAGCCC", b"GTCCCC", b"GACCGC"];
    let mut rng = crate::rng::RngStream::new(19, "MISCALL");
    let mut out = Vec::with_capacity(n + 6);
    while out.len() < n {
        let unit = VARIANTS[usize::try_from(rng.below(4)).unwrap_or(0)];
        let drop = (rng.below(10) < 3).then(|| usize::try_from(rng.below(6)).unwrap_or(0));
        out.extend(
            unit.iter()
                .enumerate()
                .filter(|&(i, _)| Some(i) != drop)
                .map(|(_, &b)| b),
        );
    }
    out.truncate(n);
    out
}

/// The censored observation of a read holding 500 bp of flank, then `tail` (right-censored), or
/// `tail` then 500 bp of flank (left-censored, `tail` given junction-first and laid out mirrored).
fn censored_obs(tail: &[u8], right: bool) -> Result<CensoredLongObs, String> {
    censored_obs_at(tail, right, "GAA")
}

fn censored_obs_at(tail: &[u8], right: bool, motif: &str) -> Result<CensoredLongObs, String> {
    let plus: Vec<u8> = if right {
        tail.to_vec()
    } else {
        tail.iter().rev().copied().collect()
    };
    obs_plus(&plus, right, motif)
}

/// Parts of a tail listed junction-first, laid out on the `+` strand (far part first when
/// left-censored), with the motifs of the locus.
fn obs_parts(parts: &[Vec<u8>], right: bool, motif: &str) -> Result<CensoredLongObs, String> {
    let plus = if right {
        parts.concat()
    } else {
        parts.iter().rev().flatten().copied().collect()
    };
    obs_plus(&plus, right, motif)
}

/// `plus`: the tail in `+`-strand layout (junction at its start if `right`, else at its end).
fn obs_plus(plus: &[u8], right: bool, motif: &str) -> Result<CensoredLongObs, String> {
    let locus = locus(motif)?;
    let tail = plus;
    let flank = rand_bases(500, "F");
    let (seq_plus, left_end, right_start) = if right {
        ([flank.as_slice(), tail].concat(), Some(500), None)
    } else {
        ([tail, &flank].concat(), None, Some(tail.len()))
    };
    let hit = ReadAnchorHit {
        qual_plus: vec![30; seq_plus.len()],
        seq_plus,
        left_end,
        right_start,
        left_anchor_bp: 100,
        right_anchor_bp: 100,
        reverse: false,
        ambiguous_end: false,
    };
    let p = ShortModelParams::default().for_read_tech(true);
    let read = RawReadRecord::default();
    try_extract_censored_obs(&hit, &read, (&locus, &p), &mut DecompScratch::default())
        .ok_or_else(|| "tail not censored".to_owned())
}

fn assert_tail_near(tail: &[u8], right: bool, want: u32) -> Result<(), String> {
    let got = censored_obs(tail, right)?.tail_bp;
    // A window passes with some junk in it: the cut may overshoot the repeat end, never undercut.
    if (want.saturating_sub(60)..=want + 150).contains(&got) {
        Ok(())
    } else {
        Err(format!(
            "tail_bp {got}, want ~{want} (untrimmed {})",
            tail.len()
        ))
    }
}

#[test]
fn clean_censored_tail_keeps_its_length() -> Result<(), String> {
    let obs = censored_obs(&b"GAA".repeat(2_000), true)?;
    assert_eq!(obs.tail_bp, 6_000);
    Ok(())
}

/// Carrier-1 shape: a repeat-like tail ending in ~1 kb of junk still passes the whole-tail purity
/// test; the junk must not count toward the size.
#[test]
fn trailing_junk_does_not_count() -> Result<(), String> {
    // 6150 bp: the repeat ends mid-window, and the cut follows it to within a refine step.
    let tail = [b"GAA".repeat(2_050), rand_bases(1_000, "J")].concat();
    assert_tail_near(&tail, true, 6_150)?;
    // Left-censored: junction at the tail's end in read coordinates.
    assert_tail_near(&tail, false, 6_150)
}

/// A fold-back: the forward repeat turns into its reverse complement (`TTC`) with no flank
/// return; only the forward part counts.
#[test]
fn foldback_counts_only_the_forward_repeat() -> Result<(), String> {
    let fwd = b"GAA".repeat(2_000);
    let tail = [fwd.as_slice(), &revcomp_bytes(&b"GAA".repeat(700))].concat();
    assert_tail_near(&tail, true, 6_000)?;
    assert_tail_near(&tail, false, 6_000)
}

/// Real ONT C9 (carrier 1): ~1.5 kb of GC-rich junk past the repeat passes the grammar purity
/// window by window, but holds almost no motif k-mers.
#[test]
fn gc_rich_junk_past_a_c9_repeat_does_not_count() -> Result<(), String> {
    let tail = [b"GGCCCC".repeat(1_000), miscalled_repeat(1_500)].concat();
    let got = censored_obs_at(&tail, true, "GGCCCC")?.tail_bp;
    // The junk's stray motif k-mers can hold the cut up to one window past the repeat.
    if (5_940..=6_300).contains(&got) {
        Ok(())
    } else {
        Err(format!("tail_bp {got}, want ~6000 (untrimmed 7500)"))
    }
}

/// An interruption block of another unit (SCA10 `ATCCT` inside `ATTCT`) holds no locus motif
/// k-mer, but it is a near-pure tandem repeat: it counts, on either side.
#[test]
fn interruption_block_of_another_unit_counts() -> Result<(), String> {
    let parts = [b"ATTCT".repeat(600), b"ATCCT".repeat(400)];
    for right in [true, false] {
        let got = obs_parts(&parts, right, "ATTCT")?.tail_bp;
        assert_eq!(got, 5_000, "right {right}");
    }
    Ok(())
}

/// RFC1-like motif switch (`AAAAG` then `AAGGG`): both stretches count.
#[test]
fn switch_to_another_motif_counts() -> Result<(), String> {
    let parts = [b"AAAAG".repeat(200), b"AAGGG".repeat(400)];
    for right in [true, false] {
        let got = obs_parts(&parts, right, "AAAAG")?.tail_bp;
        assert_eq!(got, 3_000, "right {right}");
    }
    Ok(())
}

/// DM1-like pack listing both strands' units (`CTG`, `CAG`): a `CTG` read folding back into
/// `CAG` still counts only the forward part (fold-back sets from the primary motif).
#[test]
fn foldback_cut_with_both_strands_listed() -> Result<(), String> {
    let parts = [b"CTG".repeat(1_500), b"CAG".repeat(700)];
    for right in [true, false] {
        let got = obs_parts(&parts, right, "CTG,CAG")?.tail_bp;
        assert!(
            got.abs_diff(4_500) <= 60,
            "right {right}: tail_bp {got}, want ~4500"
        );
    }
    Ok(())
}

/// Intended: a tail whose forward repeat is under `MIN_CENSORED_TAIL_BP` once trimmed is no
/// censored observation (as an untrimmed tail that short), whatever its folded-back remainder.
#[test]
fn tail_trimmed_under_150_bp_is_dropped() -> Result<(), String> {
    let parts = [b"GAA".repeat(40), revcomp_bytes(&b"GAA".repeat(1_000))];
    let obs = obs_parts(&parts, true, "GAA");
    assert!(obs.is_err(), "{obs:?}");
    // The same remainder after 300 bp of forward repeat keeps those 300 bp.
    let parts = [b"GAA".repeat(100), revcomp_bytes(&b"GAA".repeat(1_000))];
    assert!(obs_parts(&parts, true, "GAA")?.tail_bp.abs_diff(300) <= 6);
    Ok(())
}

/// RFC1-like: the primary motif (`AAAAG`) differs from the expanded one (`AAGGG`); a folded
/// `AAGGG` read still counts only its forward part.
#[test]
fn foldback_of_a_non_primary_motif_is_cut() -> Result<(), String> {
    let parts = [b"AAGGG".repeat(1_000), revcomp_bytes(&b"AAGGG".repeat(500))];
    for right in [true, false] {
        let got = obs_parts(&parts, right, "AAAAG,AAGGG")?.tail_bp;
        assert!(
            got.abs_diff(5_000) <= 60,
            "right {right}: tail_bp {got}, want ~5000"
        );
    }
    Ok(())
}

/// A clean homopolymer stall past the repeat (poly-G after `GGGGCC`) is no repeat window.
#[test]
fn homopolymer_stall_does_not_count() -> Result<(), String> {
    let tail = [b"GGGGCC".repeat(300), b"G".repeat(500)].concat();
    let got = censored_obs_at(&tail, true, "GGGGCC")?.tail_bp;
    assert!(got.abs_diff(1_800) <= 60, "tail_bp {got}, want ~1800");
    Ok(())
}

/// The homopolymer guard is narrow: a pure `GGGGCC` tract (period-1 share ~0.67) and a poly-A
/// locus (its motif k-mers) keep their whole tails.
#[test]
fn low_period_repeats_are_not_homopolymer_stalls() -> Result<(), String> {
    assert_eq!(
        censored_obs_at(&b"GGGGCC".repeat(500), true, "GGGGCC")?.tail_bp,
        3_000
    );
    assert_eq!(
        censored_obs_at(&b"A".repeat(2_000), true, "A")?.tail_bp,
        2_000
    );
    Ok(())
}

/// More junk than repeat: the tail as a whole is no repeat, but the read does end in a repeat of
/// 1.2 kb, which counts.
#[test]
fn repeat_before_a_longer_stretch_of_junk_counts() -> Result<(), String> {
    let tail = [b"GAA".repeat(400), rand_bases(4_000, "J")].concat();
    assert_tail_near(&tail, true, 1_200)?;
    assert_tail_near(&tail, false, 1_200)
}

/// Whole units of `motif` (read from its first base) that `tail` shows from the junction on: the
/// repeat, and what of the junk happens to continue it.
fn units_shown(tail: &[u8], motif: &[u8]) -> u32 {
    let shown = (tail.iter().zip(motif.iter().cycle())).take_while(|(a, b)| a == b);
    u32::try_from(shown.count().div_euclid(motif.len())).unwrap_or(u32::MAX)
}

/// The size of a censored read is a lower bound (`LOWER_BOUND_SIZE`): whatever junk follows the
/// repeat and however long, it counts no unit past the repeat, and loses few of the repeat's own.
#[test]
fn junk_past_the_repeat_adds_no_units() -> Result<(), String> {
    let unit33 = "ACGGTCATTGCAGGATCTACCGTGATACATGCA";
    let motifs = ["GAA", "CGG", "GGCCCC", "AAGGG", "CGCGGGGCGGGG", unit33];
    for motif in motifs {
        let bp = motif.len();
        for (i, junk) in [0, 20, 45, 60, 90, 150, 250, 400, 1_000, 4_000]
            .into_iter()
            .enumerate()
        {
            let units = 420_usize.div_ceil(bp) + 7 * i;
            for seed in 0..6 {
                let junk = rand_bases(junk, &format!("J{seed}"));
                let tail = [motif.as_bytes().repeat(units), junk].concat();
                let shown = units_shown(&tail, motif.as_bytes());
                let floor = u32::try_from(units).map_err(|e| e.to_string())? - 4;
                for right in [true, false] {
                    // Left-censored: the same tail mirrored, with its mirrored unit.
                    let m: String = if right {
                        motif.to_owned()
                    } else {
                        motif.chars().rev().collect()
                    };
                    let got = censored_obs_at(&tail, right, &m)?.min_units;
                    assert!(
                        (floor..=shown).contains(&got),
                        "{motif} x {units}, junk {}, right {right}: {got} of {shown}",
                        tail.len() - units * bp
                    );
                }
            }
        }
    }
    Ok(())
}

/// A normal repeat before an unanchored flank is too short for a censored read.
#[test]
fn a_short_repeat_before_an_unanchored_flank_is_no_censored_read() {
    for units in [10, 40] {
        let tail = [b"GAA".repeat(units), rand_bases(4_000, "J")].concat();
        for right in [true, false] {
            let obs = censored_obs(&tail, right);
            assert!(obs.is_err(), "{units} units, right {right}: {obs:?}");
        }
    }
}

/// `seq` with 1 % substitutions, 0.5 % deletions and 0.5 % insertions.
fn with_errors(seq: &[u8], rng: &mut crate::rng::RngStream) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len() + 16);
    for &b in seq {
        let other = b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)];
        match rng.below(200) {
            0 | 1 => out.push(other),
            2 => {}
            3 => out.extend([b, other]),
            _ => out.push(b),
        }
    }
    out
}

/// Read errors neither end the repeat early nor let junk in: a noisy read counts the units it has
/// without its junk, one more where inserted bases and the junk's first ones complete a unit
/// (under 3 % of the reads), and 99 % of the reads at most 8 fewer.
#[test]
fn noisy_reads_are_not_oversized_by_junk() -> Result<(), String> {
    let mut rng = crate::rng::RngStream::new(23, "NOISY");
    let (mut n, mut short, mut over) = (0_u32, 0_u32, Vec::new());
    for motif in ["GAA", "CGG", "GGCCCC", "AAGGG", "CTG", "CCTG"] {
        for (units, junk) in [70, 110, 185, 340]
            .into_iter()
            .flat_map(|u| [70, 200, 380, 900, 3_000].map(|j| (u, j)))
        {
            for i in 0..18 {
                let rep = with_errors(&motif.as_bytes().repeat(units), &mut rng);
                let tail = [
                    &rep[..],
                    &rand_bases(junk, &format!("{motif}{units}{junk}{i}")),
                ]
                .concat();
                let whole = censored_obs_at(&rep, true, motif)?.min_units;
                let shown = whole.max(u32::try_from(units).map_err(|e| e.to_string())?);
                // Under 300 bp of repeat before much junk is no censored read.
                let Ok(obs) = censored_obs_at(&tail, true, motif) else {
                    continue;
                };
                n += 1;
                short += u32::from(obs.min_units + 8 < shown);
                if obs.min_units > shown {
                    over.push(obs.min_units - shown);
                }
            }
        }
    }
    assert!(over.iter().all(|&d| d == 1), "{over:?}");
    assert!(over.len() * 33 < 2_160, "{} of {n}", over.len());
    assert!(n > 1_900 && short * 100 < n, "{short} of {n}");
    Ok(())
}

/// A short tail that switches to a unit of another length counts whole: the cut at the switch
/// left under 150 bp, dropped the reads, and an expansion was called normal with `PASS`.
#[test]
fn a_short_tail_that_switches_unit_length_counts() -> Result<(), String> {
    for (a, b) in [("AAAAG", "AAAGGG"), ("GAA", "GAAAG"), ("GGCCCC", "GGCCCCC")] {
        for half in [120_usize, 140, 200] {
            let parts = [a, b].map(|m| m.as_bytes().repeat(half.div_euclid(m.len())));
            let bp = u32::try_from(parts.concat().len()).map_err(|e| e.to_string())?;
            for right in [true, false] {
                let what = |e| format!("{a}/{b} {half}, right {right}: {e}");
                let both = format!("{a},{b}");
                let got = obs_parts(&parts, right, &both).map_err(what)?.tail_bp;
                assert!(
                    bp - got <= 12,
                    "{a}/{b} {half}, right {right}: {got} of {bp}"
                );
                // Junk after the second repeat still counts nothing.
                let junk = [parts[0].clone(), parts[1].clone(), rand_bases(60, "S")];
                let got = obs_parts(&junk, right, &both).map_err(what)?.tail_bp;
                assert!(
                    got <= bp + 6 && bp - got.min(bp) <= 12,
                    "{a}/{b} {half} and junk, right {right}: {got} of {bp}"
                );
            }
        }
    }
    Ok(())
}

/// Above the highest repeat rate assumed (0.98), junk would look more repetitive than the repeat.
#[test]
fn the_junk_match_stays_below_the_repeat_rate() {
    let broken = |junk: f64| {
        let p = super::LongCensoredParams {
            trim_end_junk_match: junk,
            ..super::LongCensoredParams::DEFAULT
        };
        p.rules().iter().filter(|r| !r.1).count()
    };
    for ok in [0.0, 0.35, 0.97] {
        assert_eq!(broken(ok), 0, "{ok}");
    }
    for bad in [-0.1, 0.98, 0.99, 1.0, f64::NAN] {
        assert_eq!(broken(bad), 1, "{bad}");
    }
    let certain = super::LongCensoredParams {
        trim_end_max_repeat_match: 1.0,
        ..super::LongCensoredParams::DEFAULT
    };
    assert_eq!(certain.rules().iter().filter(|r| !r.1).count(), 1);
}

/// Regression (#9a): when zero windows pass the repeat-purity/periodicity test, `trimmed_tail_len`
/// must return `0` rather than the full untrimmed junk length.
#[test]
fn zero_passing_windows_returns_zero_trimmed_len() {
    let junk = miscalled_repeat(1_200);
    let motifs = vec![b"GGCCCC".to_vec()];
    let p = super::LongCensoredParams::DEFAULT;
    let kept = super::trimmed_tail_len(&junk, true, &motifs, p, |_| false);
    assert_eq!(kept, 0, "all-junk tail must trim to 0, got {kept}");
}
