//! A short read end holding 8 flank bases with one error still anchors it (#82, sim lowqxy
//! `VACTERLX_ZIC3` 40 called 39 GQ 51 PASS from one stutter-minus read): the read encloses and
//! is weighed by the stutter model, not pinned by its far-flank placement as a partial. An end
//! that only fits the repeat motif, or is two errors off the flank, stays unanchored.

use std::error::Error;

use tralala_core::catalog::{Karyotype, parse_trgt_catalog};
use tralala_core::genotype::{
    GenotypeConfig, LocusCall, RawReadRecord, ShortModelParams, genotype_locus,
};

type TestResult = Result<(), Box<dyn Error>>;

#[path = "short_common.rs"]
mod short_common;
use short_common::*;

const READ: usize = 150;
const INSERT: usize = 420;

/// `win`'s haplotype with `units` x `CGG` and its repeat bounds.
fn haplotype(win: &SynthShortWindow, units: usize) -> (Vec<u8>, usize, usize) {
    let rep = b"CGG".repeat(units);
    let start = win.left_flank.len();
    let hap = [win.left_flank.as_slice(), &rep, &win.right_flank].concat();
    (hap, start, start + rep.len())
}

/// FR pair of `hap` with read 1 at `h1`; `None` when a mate lies wholly in the repeat or, with
/// `no_enclosing`, covers the whole repeat (by haplotype position).
fn pair_at(
    hap: (&[u8], usize, usize),
    win: &SynthShortWindow,
    (h1, no_enclosing): (usize, bool),
    name: &str,
) -> Option<[RawReadRecord; 2]> {
    let (seq, rs, re) = hap;
    let h2 = h1 + INSERT - READ;
    let encloses = |h: usize| no_enclosing && h < rs && h + READ > re;
    let inside = |h: usize| h >= rs && h + READ <= re;
    if encloses(h1) || encloses(h2) || inside(h1) || inside(h2) || h2 + READ > seq.len() {
        return None;
    }
    let end = win.locus.end;
    let (p1, p2) = (
        map_hap_pos_to_ref(h1, rs, re, end),
        map_hap_pos_to_ref(h2, rs, re, end),
    );
    let tlen = i32::try_from(p2 + 150 - p1).ok()?;
    let r1 = (seq[h1..h1 + READ].to_vec(), p1, tlen);
    let r2 = (seq[h2..h2 + READ].to_vec(), p2, tlen);
    Some(make_fr_pair(name.as_bytes(), r1, r2, 35))
}

/// A haploid chrX `(CGG)40` with no enclosing read plus, with `end` set, one read of a 39-unit
/// template whose 5' end holds 8 left-flank bases rewritten by `end`, mapped elsewhere (sim: a
/// paralog contig) so no alignment places its tract.
fn call_with_stutter(end: Option<fn(&mut [u8])>) -> Result<LocusCall, Box<dyn Error>> {
    let specs = parse_trgt_catalog("chrX\t2000\t2090\tID=ZIC3_X;MOTIFS=CGG;STRUC=(CGG)n\n")?;
    let win = build_synth_window(specs[0].clone(), &b"CGG".repeat(30), 606)?;
    let mut reads = Vec::new();
    add_flank_background_pairs(&mut reads, &win, 15, INSERT);
    let (hap, rs, re) = haplotype(&win, 40);
    for (i, h1) in (rs - INSERT..re + 40).step_by(9).enumerate() {
        let pair = pair_at((&hap, rs, re), &win, (h1, true), &format!("t{i}"));
        reads.extend(pair.into_iter().flatten());
    }
    if let Some(edit) = end {
        let short = haplotype(&win, 39);
        let geom = (short.0.as_slice(), short.1, short.2);
        let mut pair = pair_at(geom, &win, (short.1 - 8, false), "stutter").ok_or("no pair")?;
        let r = &mut pair[0];
        edit(&mut r.seq[..8]);
        r.qual[..8].fill(12);
        r.ref_id = 1;
        r.pos0 = 85_244_124;
        r.end0 = r.pos0 + 150;
        pair[1].next_ref_id = 1;
        pair[1].next_pos0 = 85_244_124;
        reads.extend(pair);
    }
    let cfg = GenotypeConfig {
        sex: Karyotype::Xy,
        ..GenotypeConfig::default()
    };
    Ok(genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None))
}

fn flip(b: u8) -> u8 {
    if b == b'A' { b'T' } else { b'A' }
}

#[test]
fn an_eight_bp_anchor_with_one_error_encloses_and_is_stutter_weighed() -> TestResult {
    let base = call_with_stutter(None)?;
    assert_eq!(base.ploidy, 1);
    assert_eq!(base.read_counts.enclosing, 0);
    let call = call_with_stutter(Some(|s| s[3] = flip(s[3])))?;
    assert_eq!(call.read_counts.enclosing, 1, "{:?}", call.read_counts);
    let cn: Vec<u32> = call.alleles.iter().map(|a| a.repcn).collect();
    // One enclosing stutter read is worth ~30-60:1, never the partial's ~3e6:1 (GQ 51).
    assert!(cn == [40] || call.gq <= 30, "{cn:?} GQ {}", call.gq);
    Ok(())
}

#[test]
fn a_repeat_or_two_error_end_is_no_anchor() -> TestResult {
    let ends: [fn(&mut [u8]); 2] = [
        |s| s.copy_from_slice(b"GGCGGCGG"),
        |s| {
            s[2] = flip(s[2]);
            s[5] = flip(s[5]);
        },
    ];
    for edit in ends {
        let call = call_with_stutter(Some(edit))?;
        assert_eq!(call.read_counts.enclosing, 0, "{:?}", call.read_counts);
    }
    Ok(())
}

#[test]
fn the_one_error_piece_length_is_configurable_and_never_under_8_bp() {
    assert_eq!(ShortModelParams::default().rescue_anchor_mism_min_bp, 8);
    let off = ShortModelParams::from_json(r#"{"rescue_anchor_mism_min_bp":10}"#);
    assert_eq!(off.map(|p| p.rescue_anchor_mism_min_bp), Ok(10));
    assert!(ShortModelParams::from_json(r#"{"rescue_anchor_mism_min_bp":7}"#).is_err());
}
