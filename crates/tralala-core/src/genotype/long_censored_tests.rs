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
    let bed = format!("chr9\t3000\t3024\tID=T;MOTIFS={motif};STRUC=({motif})n\n");
    let mut loci = crate::catalog::parse_trgt_catalog(&bed).map_err(|e| e.to_string())?;
    loci.pop().ok_or_else(|| "no locus".to_owned())
}

/// Real ONT C9 junk is periodic with a systematic miscall in every unit (`GGCCCC` read as
/// `GACCCC`): the grammar passes it at one mismatch per unit, yet no exact motif k-mer is left.
fn miscalled_repeat(units: usize) -> Vec<u8> {
    b"GACCCC".repeat(units)
}

/// The censored observation of a read holding 500 bp of flank, then `tail` (right-censored), or
/// `tail` then 500 bp of flank (left-censored, `tail` given junction-first and laid out mirrored).
fn censored_obs(tail: &[u8], right: bool) -> Result<CensoredLongObs, String> {
    censored_obs_at(tail, right, "GAA")
}

fn censored_obs_at(tail: &[u8], right: bool, motif: &str) -> Result<CensoredLongObs, String> {
    let locus = locus(motif)?;
    let flank = rand_bases(500, "F");
    let (seq_plus, left_end, right_start) = if right {
        ([flank.as_slice(), tail].concat(), Some(500), None)
    } else {
        let t: Vec<u8> = tail.iter().rev().copied().collect();
        ([t.as_slice(), &flank].concat(), None, Some(tail.len()))
    };
    let hit = ReadAnchorHit {
        qual_plus: vec![30; seq_plus.len()],
        seq_plus,
        left_end,
        right_start,
        left_anchor_bp: 100,
        right_anchor_bp: 100,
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
    let tail = [b"GGCCCC".repeat(1_000), miscalled_repeat(250)].concat();
    let got = censored_obs_at(&tail, true, "GGCCCC")?.tail_bp;
    if (5_940..=6_200).contains(&got) {
        Ok(())
    } else {
        Err(format!("tail_bp {got}, want ~6000 (untrimmed 7500)"))
    }
}
