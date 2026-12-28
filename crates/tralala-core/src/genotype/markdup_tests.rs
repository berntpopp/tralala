//! `markdup` false positives at a repeat (ws-32).

use super::{CopyRule, DupJudge, clear_false_dups};
use crate::automaton::DecompScratch;
use crate::catalog::{LocusSpec, parse_trgt_catalog};
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::fragment::reconcile_and_classify_short;
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::{GenotypeConfig, LocusRefContext, RawReadRecord};
use crate::rng::RngStream;

fn random_bases(seed: u64, n: usize) -> Vec<u8> {
    let mut rng = RngStream::new(seed, "WS32_PARKED");
    (0..n)
        .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
        .collect()
}

fn locus(bed: &str) -> Option<LocusSpec> {
    parse_trgt_catalog(bed).ok().and_then(|mut v| v.pop())
}

/// A reverse 150 bp read whose sequence is `seq`, its last 80 bases parked on the tract
/// (`70S80M` at 170..250): every such read has `markdup`'s unclipped 5' end 250.
fn parked_seq(name: &str, seq: Vec<u8>, flag: u16) -> RawReadRecord {
    RawReadRecord {
        qname: name.as_bytes().to_vec(),
        qual: vec![37; seq.len()],
        seq,
        pos0: 170,
        end0: 250,
        mapq: 60,
        flag: 0x10 | flag,
        cigar_ops: vec![(70 << 4) | 4, 80 << 4],
        lead_soft_clip: 70,
        ..RawReadRecord::default()
    }
}

/// [`parked_seq`] of an expanded `CAG` allele: `flank` bp of the left flank, then repeat.
fn parked(name: &str, lf: &[u8], flank: usize, flag: u16) -> RawReadRecord {
    let seq = [&lf[200 - flank..], &b"CAG".repeat(50)[..150 - flank]].concat();
    parked_seq(name, seq, flag)
}

fn takes_back(judge: &mut DupJudge, reads: &[&RawReadRecord], locus: &LocusSpec) -> Vec<bool> {
    reads
        .iter()
        .map(|r| judge.takes_back(&[r], locus))
        .collect()
}

/// Two molecules parked on one repeat 5' end count once each, and so does a third parked two
/// units off (outside the +-1 stutter window); flagged PCR copies of one, exact or with a 3'
/// base error, five low-quality 3' errors and a moved mapped end, do not count, nor do its
/// stutter copies one unit shorter or longer (flank 3 bp nearer or farther: ws-32 review).
#[test]
fn parked_molecules_count_and_their_pcr_copies_do_not() {
    let Some(locus) = locus("chr1\t200\t260\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n") else {
        return;
    };
    let (lf, rf) = (random_bases(32, 200), random_bases(33, 200));
    let window = [&lf[..], &b"CAG".repeat(20), &rf].concat();
    let Ok(ref_ctx) = LocusRefContext::from_window(&locus, 0, &window) else {
        return;
    };
    let mut err = parked("d", &lf, 30, 0x400);
    for i in 0..6 {
        err.seq[i] = if err.seq[i] == b'A' { b'C' } else { b'A' };
        err.qual[i] = if i == 0 { 37 } else { 2 };
    }
    (err.pos0, err.lead_soft_clip, err.cigar_ops) = (171, 71, vec![(71 << 4) | 4, 79 << 4]);
    let reads = [
        parked("a", &lf, 30, 0),
        parked("b", &lf, 40, 0x400),
        parked("c", &lf, 30, 0x400),
        err,
        parked("e", &lf, 33, 0x400),
        parked("f", &lf, 27, 0x400),
        parked("g", &lf, 36, 0x400),
    ];
    let cfg = GenotypeConfig::default();
    let prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &cfg);
    let mut scratch = DecompScratch::default();
    let frags = reconcile_and_classify_short(&reads, &locus, &ref_ctx, &prof, &mut scratch);
    assert_eq!(
        frags.flanking_partials.len(),
        3,
        "{:?}",
        frags.flanking_partials
    );
    let seed = vec![vec![&reads[0]]];
    let rule = CopyRule::of(&ShortModelParams::default());
    let mut judge = DupJudge::new((&seed, &|_| true), &locus, rule);
    let rest: Vec<&RawReadRecord> = reads[1..].iter().collect();
    let back = takes_back(&mut judge, &rest, &locus);
    assert_eq!(back, [true, false, false, false, false, true]);
}

/// A 60 bp VNTR unit shifted 3 units overlaps a 150 bp read nowhere: no flank is compared, so
/// that shift must not make another molecule a copy (it once dropped every flagged read).
#[test]
fn a_shift_that_compares_no_flank_makes_no_copy() {
    let unit = random_bases(60, 60);
    let motif = String::from_utf8_lossy(&unit).into_owned();
    let bed = format!("chr1\t200\t260\tID=V;MOTIFS={motif};STRUC=({motif})n\n");
    let Some(locus) = locus(&bed) else {
        return;
    };
    let lf = random_bases(61, 200);
    let read = |name: &str, flank: usize, flag: u16| {
        parked_seq(
            name,
            [&lf[200 - flank..], &unit.repeat(4)[..150 - flank]].concat(),
            flag,
        )
    };
    let (kept, other) = (read("a", 30, 0), read("b", 37, 0x400));
    let seed = vec![vec![&kept]];
    let rule = CopyRule {
        stutter_units: 3,
        ..CopyRule::of(&ShortModelParams::default())
    };
    let mut judge = DupJudge::new((&seed, &|_| true), &locus, rule);
    assert_eq!(takes_back(&mut judge, &[&other], &locus), [true]);
}

/// A `CA` slip at a compound `(CAGG)n(CA)n` locus shifts the flank 2 bp, not a `CAGG` unit:
/// shifts come from every motif length (CNBP).
#[test]
fn a_slip_of_a_shorter_motif_is_a_stutter_copy() {
    let Some(locus) = locus("chr1\t200\t260\tID=C;MOTIFS=CAGG,CA;STRUC=(CAGG)n(CA)n\n") else {
        return;
    };
    let lf = random_bases(70, 200);
    let molecule = |ca: usize| [&lf[..], &b"CAGG".repeat(12), &b"CA".repeat(ca)].concat();
    let read = |name: &str, ca: usize, flag: u16| {
        let m = molecule(ca);
        parked_seq(name, m[m.len() - 150..].to_vec(), flag)
    };
    let (kept, slip) = (read("a", 30, 0), read("b", 29, 0x400));
    let seed = vec![vec![&kept]];
    let rule = CopyRule::of(&ShortModelParams::default());
    let mut judge = DupJudge::new((&seed, &|_| true), &locus, rule);
    assert_eq!(takes_back(&mut judge, &[&slip], &locus), [false]);
}

/// A forward read whose 5' end lies in the tract, its mate in the flank: an exact flagged copy
/// of the template stays dropped, a molecule whose flank comes in 4 bp off (no whole unit)
/// comes back.
#[test]
fn forward_reads_with_a_mate_outside_the_repeat() {
    let Some(locus) = locus("chr1\t200\t260\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n") else {
        return;
    };
    let rf = random_bases(80, 400);
    let read = |name: &str, flank: usize, flag: u16| RawReadRecord {
        qname: name.as_bytes().to_vec(),
        seq: [&b"CAG".repeat(50)[..150 - flank], &rf[..flank]].concat(),
        qual: vec![37; 150],
        pos0: 210,
        end0: 260,
        mapq: 60,
        flag: 0x1 | 0x40 | flag,
        cigar_ops: vec![50 << 4, (100 << 4) | 4],
        trail_soft_clip: 100,
        ..RawReadRecord::default()
    };
    let mate = |name: &str, flag: u16| RawReadRecord {
        qname: name.as_bytes().to_vec(),
        seq: rf[200..350].to_vec(),
        qual: vec![37; 150],
        pos0: 460,
        end0: 610,
        mapq: 60,
        flag: 0x1 | 0x80 | 0x10 | flag,
        cigar_ops: vec![150 << 4],
        ..RawReadRecord::default()
    };
    let kept = (read("a", 30, 0), mate("a", 0));
    let copy = (read("c", 30, 0x400), mate("c", 0x400));
    let other = (read("b", 34, 0x400), mate("b", 0x400));
    let seed = vec![vec![&kept.0, &kept.1]];
    let rule = CopyRule::of(&ShortModelParams::default());
    let mut judge = DupJudge::new((&seed, &|_| true), &locus, rule);
    assert!(!judge.takes_back(&[&copy.0, &copy.1], &locus));
    assert!(judge.takes_back(&[&other.0, &other.1], &locus));
}

/// The reads a judge takes back lose their `0x400` for every later filter (motif class call,
/// capture gate); a PCR copy and a duplicate in the flank keep it (ws-32 r6).
#[test]
fn taken_back_templates_lose_the_duplicate_flag() {
    let Some(locus) = locus("chr1\t200\t260\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n") else {
        return;
    };
    let lf = random_bases(32, 200);
    let mut flank = parked("d", &lf, 30, 0x400);
    (flank.pos0, flank.end0, flank.flag) = (20, 170, 0x400);
    let reads = [
        parked("a", &lf, 30, 0),
        parked("b", &lf, 40, 0x400),
        parked("c", &lf, 30, 0x400),
        flank,
    ];
    let rule = CopyRule::of(&ShortModelParams::default());
    let out = clear_false_dups(&reads, &locus, rule);
    let dup: Vec<bool> = out.iter().map(RawReadRecord::is_duplicate).collect();
    assert_eq!(dup, [false, false, true, true]);
}

/// #10e: when both mates of a template have 5' ends in the repeat tract, `clear_false_dups`
/// must sort mate groups by `template_mate_order` so the outcome is invariant to BAM order.
#[test]
fn clear_false_dups_is_invariant_to_mate_order_in_bam() {
    let Some(locus) = locus("chr1\t200\t260\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n") else {
        return;
    };
    let lf = random_bases(40, 200);
    let rf = random_bases(40, 201);
    let mk_fwd = |name: &str, flank: usize, flag: u16| RawReadRecord {
        qname: name.as_bytes().to_vec(),
        seq: [&b"CAG".repeat(50)[..150 - flank], &rf[..flank]].concat(),
        qual: vec![37; 150],
        pos0: 210,
        end0: 260,
        mapq: 60,
        flag: 0x1 | 0x40 | flag,
        cigar_ops: vec![50 << 4, (100 << 4) | 4],
        trail_soft_clip: 100,
        ..RawReadRecord::default()
    };
    let mk_rev = |name: &str, flank: usize, flag: u16| {
        let mut r = parked(name, &lf, flank, flag);
        r.flag |= 0x1 | 0x80;
        r
    };
    // Template "a" (unflagged) and "b" (flagged): R1 (fwd) matches as copy, R2 (rev) differs!
    let a1 = mk_fwd("a", 30, 0);
    let a2 = mk_rev("a", 30, 0);
    let b1 = mk_fwd("b", 30, 0x400);
    let b2 = mk_rev("b", 40, 0x400);
    let rule = CopyRule::of(&ShortModelParams::default());
    let order1 = [a1.clone(), a2.clone(), b1.clone(), b2.clone()];
    let order2 = [a2, a1, b2, b1];
    let kept1: Vec<bool> = clear_false_dups(&order1, &locus, rule)
        .iter()
        .filter(|r| r.qname == b"b")
        .map(RawReadRecord::is_duplicate)
        .collect();
    let kept2: Vec<bool> = clear_false_dups(&order2, &locus, rule)
        .iter()
        .filter(|r| r.qname == b"b")
        .map(RawReadRecord::is_duplicate)
        .collect();
    assert_eq!(kept1, kept2, "BAM mate order changed dup verdict");
}
