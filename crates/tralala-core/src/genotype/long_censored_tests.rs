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

/// A short repeat whose far flank found no anchor is no censored read; a longer one is, at no
/// more than its own length (the flank past it never makes it an expansion).
#[test]
fn an_unanchored_flank_adds_no_units() -> Result<(), String> {
    for units in [10_u32, 40, 60, 80, 100] {
        let rep = b"GAA".repeat(usize::try_from(units).map_err(|e| e.to_string())?);
        let tail = [rep, rand_bases(4_000, "J")].concat();
        for right in [true, false] {
            let got = censored_obs(&tail, right).map_or(0, |o| o.min_units);
            assert!(got <= units + 10, "{units} units, right {right}: {got}");
            assert!(
                units > 40 || got == 0,
                "{units} units, right {right}: {got}"
            );
        }
    }
    Ok(())
}
