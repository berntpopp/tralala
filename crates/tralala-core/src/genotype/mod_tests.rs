use super::pool_split::apportion_counts;
use std::collections::BTreeMap;

use super::{
    Allocs, GenotypeConfig, LocusHarvestInput, LocusRefContext, initial_locus_motif_weights,
    iterate_to_fixed_point, refine_shared_locus_weight,
};
use crate::automaton::DecompScratch;
use crate::catalog::parse_trgt_catalog;
use crate::genotype::fragment::{ClassifiedFragments, FlankingPartialFrag};
use crate::genotype::mate_merge::merge_overlapping_mates;
use crate::genotype::params::ShortModelParams;
use crate::genotype::short_grid::{ActiveBranch, prune_excess_catalog_branches};
use crate::genotype::short_rates::stutter_probs_7;
use crate::genotype::types::{PcrMode, RawReadRecord};
use crate::genotype::unit_kmers::UnitKmers;
use crate::seq::canonical_motif;

#[test]
fn stutter_steps_decay_geometrically() {
    // u|d * rho * (1 - rho)^(k-1) with rho = 0.85 (HipSTR/GangSTR): one-unit slips dominate.
    let p = stutter_probs_7(30, 0, PcrMode::Pcr, &ShortModelParams::default());
    assert!(p[2] > 5.0 * p[1] && p[1] > 5.0 * p[0], "deletions {p:?}");
    assert!(p[4] > 5.0 * p[5] && p[5] > 5.0 * p[6], "insertions {p:?}");
    assert!(p[2] > p[4], "deletion bias {p:?}");
}

fn mate(seq: &[u8], pos0: i64, flag: u16) -> RawReadRecord {
    RawReadRecord {
        seq: seq.to_vec(),
        qual: vec![35; seq.len()],
        pos0,
        end0: pos0 + i64::try_from(seq.len()).unwrap_or(0),
        mapq: 60,
        flag,
        ..RawReadRecord::default()
    }
}

#[test]
fn purely_periodic_mate_overlap_is_not_merged() {
    // The only overlap is inside (CAG)10: 30, 27, 24 ... bp fit equally well, and the
    // reference placement of mates inside a repeat cannot pick one (#18.1).
    let (left, right) = (
        b"ATTGCATGCATTGACGTTAGCATGGATCTTAGGCATTTTT",
        b"GGTACCTTAGGACTTCAAGT",
    );
    let r1 = [left.as_slice(), &b"CAG".repeat(10)].concat();
    let r2 = [b"CAG".repeat(10).as_slice(), right].concat();
    let fwd = mate(&r1, 1_000, 0x1 | 0x20 | 0x40);
    let rev = mate(
        &r2,
        1_000 + i64::try_from(r1.len() - 30).unwrap_or(0),
        0x1 | 0x10 | 0x80,
    );
    assert!(merge_overlapping_mates(&fwd, &rev).is_none());
}

#[test]
fn apportion_counts_conserves_shared_irr_total() {
    assert_eq!(apportion_counts(1, &[(0, 0.5), (1, 0.5)]), vec![(0, 1)]);
    let third = 1.0 / 3.0;
    assert_eq!(
        apportion_counts(1, &[(0, third), (1, third), (2, third)]),
        vec![(0, 1)]
    );
    assert_eq!(
        apportion_counts(5, &[(0, 0.7), (1, 0.3)]),
        vec![(0, 4), (1, 1)]
    );
}

#[test]
fn shared_pool_iteration_stops_on_fixed_point_cycle_or_cap() {
    let at = |c: u32| -> Allocs { vec![BTreeMap::from([(b"AGC".to_vec(), c)])] };
    let flip = |x: &Allocs, _: Option<&Allocs>| if *x == at(5) { at(7) } else { at(5) };
    let mut calls = 0;
    // 5 -> 7 -> 5: stops after two steps on the earlier side, with any cap >= 2.
    let cyc = iterate_to_fixed_point(at(5), 8, |x, l| {
        calls += 1;
        flip(x, l)
    });
    assert_eq!((cyc, calls), (at(5), 2));
    assert_eq!(iterate_to_fixed_point(at(5), 1, flip), at(7));
    // Never repeating: the cap ends it on the last step's allocation.
    let mut n = 0;
    let grow = iterate_to_fixed_point(at(5), 3, |_, _| {
        n += 1;
        at(n)
    });
    assert_eq!(grow, at(3));
    assert_eq!(iterate_to_fixed_point(at(5), 8, |x, _| x.clone()), at(5));
}

/// Issue #1.2: on a > 6-branch pack a rare low-prior class seen only by flanking partials
/// must survive pruning instead of being re-emitted as `novel:<motif>`.
#[test]
fn branch_pruner_keeps_partial_supported_rare_class() {
    let branches: Vec<ActiveBranch> = (0..8_u32)
        .map(|i| ActiveBranch {
            branch_idx: Some(i as usize),
            branch_id: format!("b{i}"),
            ln_prior: -f64::from(i),
            min_counted_units: 0,
            grid_floor_units: 0,
            counted_fixed_bp: 0,
            uncounted_bp: 0,
            unit_bp: 5,
            bp_offset: 0,
            canonical_motifs: vec![b"AAAAG".to_vec()],
            unit_seqs: vec![b"AAAAG".to_vec()],
            unit_kmers: UnitKmers::from_unit_sequences(&[b"AAAAG".as_slice()]),
            edge_units: Default::default(),
            runs: crate::genotype::uncounted_states::UncountedRuns::default(),
            far_weighed: std::sync::OnceLock::new(),
        })
        .collect();
    let frags = ClassifiedFragments {
        flanking_partials: vec![FlankingPartialFrag {
            ev: None,
            min_units: 20,
            overhang_bp: 100,
            mapq: 60,
            branch_id: "b7".to_owned(),
            segments: Vec::new(),
            far_llrs: Vec::new(),
            closes_count: false,
            crosses_literal: false,
            branch_lns: Vec::new(),
            class_fit: Vec::new(),
            units: Vec::new(),
            unique_anchor: true,
            from_seg0: true,
        }],
        ..ClassifiedFragments::default()
    };
    let kept = prune_excess_catalog_branches(branches, &frags);
    assert!(kept.iter().any(|b| b.branch_id == "b7"));
}

fn fr_pair(hap: &[u8], (h, ins, shift): (usize, usize, usize)) -> [RawReadRecord; 2] {
    // Haplotype to reference: right flank shifted back, repeat bases pinned at its start.
    let to_ref = |x: usize| i64::try_from(x.min(600).max(x.saturating_sub(shift))).unwrap_or(0);
    let (p1, p2) = (to_ref(h), to_ref(h + ins - 150));
    let mk = |pos: usize, pos0: i64, flag: u16| RawReadRecord {
        qname: format!("q{h}").into_bytes(),
        next_pos0: if pos == h { p2 } else { p1 },
        cigar_ops: vec![150 << 4],
        ..mate(&hap[pos..pos + 150], pos0, flag)
    };
    [
        mk(h, p1, 0x1 | 0x2 | 0x20 | 0x40),
        mk(h + ins - 150, p2, 0x1 | 0x2 | 0x10 | 0x80),
    ]
}

/// #42: pass-2 refinement reusing the pass-1 `ShortPrep` gives the weight of the old path
/// that recalibrated and reclassified the locus.
#[test]
fn refine_with_pass1_prep_matches_recomputed_refine() -> Result<(), String> {
    let mut state = 0x2545_f491_u32;
    let mut flank = || -> Vec<u8> {
        (0..600)
            .map(|_| {
                state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                b"ACGT"[usize::try_from(state >> 30).unwrap_or(0)]
            })
            .collect()
    };
    let (lf, rf) = (flank(), flank());
    let bed = "chr1\t600\t660\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n";
    let locus = parse_trgt_catalog(bed)
        .map_err(|e| e.to_string())?
        .remove(0);
    let window = [lf.as_slice(), &b"CAG".repeat(20), &rf].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window).map_err(|e| e.to_string())?;
    let hap = [lf.as_slice(), &b"CAG".repeat(200), &rf].concat();
    let reads: Vec<RawReadRecord> = (0..hap.len() - 400)
        .step_by(3)
        .flat_map(|h| fr_pair(&hap, (h, 400, 540)))
        .collect();
    let inp = LocusHarvestInput {
        locus: &locus,
        ref_ctx: &ref_ctx,
        reads: &reads,
    };
    let cfg = GenotypeConfig::default();
    let fams = crate::degenerate::Families::new();
    let prep = initial_locus_motif_weights(&inp, &cfg, &mut DecompScratch::new(), &fams).3;
    let wmap = BTreeMap::from([(canonical_motif(b"CAG"), 1.0)]);
    let alloc = BTreeMap::from([(canonical_motif(b"CAG"), 7)]);
    let ctx = (&alloc, 0.8);
    let reused = refine_shared_locus_weight(inp, &cfg, ctx, wmap.clone(), prep.as_ref());
    let fresh = refine_shared_locus_weight(inp, &cfg, ctx, wmap, None);
    match (prep, reused == fresh) {
        (Some(_), true) if reused.values().all(|&w| w > 0.25) => Ok(()),
        (p, _) => Err(format!(
            "prep {}, reused {reused:?}, fresh {fresh:?}",
            p.is_some()
        )),
    }
}

#[test]
fn on_target_reads_drop_recruits_wherever_they_sit() {
    let r = |name: &[u8], off_target| RawReadRecord {
        qname: name.to_vec(),
        off_target,
        ..RawReadRecord::default()
    };
    let names = |reads: &[RawReadRecord]| -> Vec<Vec<u8>> {
        (super::on_target_reads(reads).iter())
            .map(|r| r.qname.clone())
            .collect()
    };
    // Recruits as a suffix (the harvest order), none at all, and interleaved.
    let suffix = [r(b"a", false), r(b"b", false), r(b"x", true), r(b"y", true)];
    assert_eq!(names(&suffix), [b"a".to_vec(), b"b".to_vec()]);
    assert_eq!(names(&suffix[..2]), [b"a".to_vec(), b"b".to_vec()]);
    let mixed = [r(b"x", true), r(b"a", false), r(b"y", true), r(b"b", false)];
    assert_eq!(names(&mixed), [b"a".to_vec(), b"b".to_vec()]);
    assert_eq!(names(&suffix[2..]).len(), 0);
}
