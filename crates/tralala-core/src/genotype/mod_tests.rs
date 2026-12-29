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
            non_repeat_bp: 0,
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
            open_end: None,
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
    // Plain WGS single-segment locus skips ReadBag unpack in pass 2: empty reads must match full.
    assert!(!super::prep_needs_reads(inp.locus, prep.as_ref()));
    let alloc_ev = super::AllocatedIrrEvidence {
        extra_counts: alloc,
        capture_efficiency: 0.8,
    };
    let empty_inp = LocusHarvestInput { reads: &[], ..inp };
    let call_full = super::genotype_locus_internal(inp, &cfg, &alloc_ev, prep.clone());
    let call_empty = super::genotype_locus_internal(empty_inp, &cfg, &alloc_ev, prep.clone());
    assert_eq!(call_full, call_empty);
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

fn lcg_flanks() -> (Vec<u8>, Vec<u8>) {
    let mut state = 0x2545_f491_u32;
    let mut flank = || -> Vec<u8> {
        (0..600)
            .map(|_| {
                state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                b"ACGT"[usize::try_from(state >> 30).unwrap_or(0)]
            })
            .collect()
    };
    (flank(), flank())
}

#[test]
fn prep_needs_reads_covers_capture_rmut_motif_gated_compound_and_read_evidence()
-> Result<(), String> {
    use crate::catalog::load_pack_json;
    use crate::genotype::types::AssayMode;

    let (lf, rf) = lcg_flanks();
    let plain = parse_trgt_catalog("chr1\t600\t660\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n")
        .map_err(|e| e.to_string())?
        .remove(0);
    let window = [lf.as_slice(), &b"CAG".repeat(20), &rf].concat();
    let ref_ctx = LocusRefContext::from_window(&plain, 0, &window).map_err(|e| e.to_string())?;
    let hap = [lf.as_slice(), &b"CAG".repeat(60), &rf].concat();
    let reads: Vec<RawReadRecord> = (0..hap.len() - 400)
        .step_by(6)
        .flat_map(|h| fr_pair(&hap, (h, 400, 120)))
        .collect();
    let inp = LocusHarvestInput {
        locus: &plain,
        ref_ctx: &ref_ctx,
        reads: &reads,
    };
    let mut cfg = GenotypeConfig::default();
    cfg.short_model.read_evidence.enabled = true;
    let fams = crate::degenerate::Families::new();
    let prep = initial_locus_motif_weights(&inp, &cfg, &mut DecompScratch::new(), &fams).3;
    assert!(!super::prep_needs_reads(&plain, prep.as_ref()));
    let alloc = super::AllocatedIrrEvidence {
        extra_counts: BTreeMap::from([(canonical_motif(b"CAG"), 3)]),
        capture_efficiency: 1.0,
    };
    let full = super::genotype_locus_internal(inp, &cfg, &alloc, prep.clone());
    let empty = super::genotype_locus_internal(
        LocusHarvestInput { reads: &[], ..inp },
        &cfg,
        &alloc,
        prep.clone(),
    );
    assert_eq!(full, empty);
    assert!(full.read_evidence.is_some());

    let mut cap_prep = prep.clone().ok_or("missing prep")?;
    cap_prep.profile.assay = AssayMode::Capture;
    assert!(super::prep_needs_reads(&plain, Some(&cap_prep)));
    assert!(super::prep_needs_reads(&plain, None));
    for (name, json) in [
        (
            "MUC1",
            include_str!("../../../../packs/ADTKD_MUC1/pack.json"),
        ),
        (
            "RFC1",
            include_str!("../../../../packs/CANVAS_RFC1/pack.json"),
        ),
        ("HTT", include_str!("../../../../packs/HD_HTT/pack.json")),
    ] {
        let loc = load_pack_json(json, "hg38").map_err(|e| e.to_string())?;
        assert!(super::prep_needs_reads(&loc, prep.as_ref()), "{name}");
    }
    Ok(())
}

fn vntr_test_locus(
    unit: &[u8],
) -> Result<(crate::catalog::LocusSpec, LocusRefContext, Vec<u8>, Vec<u8>), String> {
    let (lf, rf) = lcg_flanks();
    let line = format!(
        "chr1\t600\t663\tID=LV;MOTIFS={u};STRUC=({u})n\n",
        u = std::str::from_utf8(unit).map_err(|e| e.to_string())?
    );
    let locus = parse_trgt_catalog(&line)
        .map_err(|e| e.to_string())?
        .remove(0);
    let window = [lf.as_slice(), &unit.repeat(3), &rf].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window).map_err(|e| e.to_string())?;
    Ok((locus, ref_ctx, lf, rf))
}

#[test]
fn long_vntr_parallel_classification_is_thread_invariant() -> Result<(), String> {
    use crate::genotype::types::TechMode;

    let unit = b"ACGTTGCATGACCTAGGTCAG";
    let (locus, ref_ctx, lf, rf) = vntr_test_locus(unit)?;
    let reads: Vec<RawReadRecord> = (0..12_usize)
        .map(|i| {
            let reps = if i < 6 { 5 } else { 8 };
            let seq = [&lf[200..], &unit.repeat(reps), &rf[..400]].concat();
            let qlen = seq.len();
            RawReadRecord {
                qname: format!("lr{i:02}").into_bytes(),
                pos0: 200,
                end0: 1_063,
                mapq: 60,
                qual: vec![35; qlen],
                cigar_ops: vec![u32::try_from(qlen).unwrap_or(0) << 4],
                seq,
                ..RawReadRecord::default()
            }
        })
        .collect();
    let cfg = GenotypeConfig {
        tech: TechMode::HiFi,
        ..GenotypeConfig::default()
    };
    let run_in = |threads: usize| -> Result<_, String> {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .map_err(|e| e.to_string())?;
        Ok(pool.install(|| super::genotype_locus(&locus, &ref_ctx, &reads, &cfg, None)))
    };
    let (c1, c4) = (run_in(1)?, run_in(4)?);
    assert_eq!(c1, c4);
    assert_eq!(c1.alleles.len(), 2);
    Ok(())
}

#[test]
fn predecomposed_vntr_consensus_matches_fresh_consensus() -> Result<(), String> {
    use crate::automaton::consensus::build_motif_guided_consensus_predecomposed;
    use crate::automaton::{
        ConsensusRead, build_motif_guided_consensus, decompose_slice_with_spans,
    };

    let unit = b"ACGTTGCATGACCTAGGTCAG";
    let (locus, _, _, _) = vntr_test_locus(unit)?;
    let rep_slice = unit.repeat(5);
    let quals = vec![35_u8; rep_slice.len()];
    let mut sc = DecompScratch::new();
    let (dec, spans) = decompose_slice_with_spans(&locus, &rep_slice, Some(&quals), &mut sc);
    let fresh_reads = vec![
        ConsensusRead {
            seq_ref_plus: &rep_slice,
            quals_ref_plus: Some(&quals),
        };
        6
    ];
    let pre_reads = (0..6).map(|_| {
        (
            rep_slice.as_slice(),
            quals.as_slice(),
            (
                dec.segment_counts.as_slice(),
                spans.as_slice(),
                dec.unit_chain.as_slice(),
            ),
        )
    });
    let fresh = build_motif_guided_consensus(&locus, dec.branch_idx, 5, &fresh_reads, &mut sc)
        .map_err(|e| e.to_string())?;
    let pre =
        build_motif_guided_consensus_predecomposed(&locus, dec.branch_idx, 5, pre_reads, &mut sc)
            .map_err(|e| e.to_string())?;
    assert_eq!(fresh, pre);
    Ok(())
}

/// #10e: pass 1 (`initial_locus_motif_weights`) must filter `off_target` reads before
/// classifying fragments so off-target recruits never enter short-read `ShortPrep`.
#[test]
fn pass1_filters_off_target_reads() -> Result<(), String> {
    let mut rng = crate::rng::RngStream::new(19, "PASS1_OFFTARGET");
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
    let off = RawReadRecord {
        qname: b"off_target_encl".to_vec(),
        seq: win[250..400].to_vec(),
        qual: vec![37; 150],
        ref_id: -1,
        pos0: -1,
        end0: -1,
        next_ref_id: -1,
        next_pos0: -1,
        flag: 0x4,
        off_target: true,
        ..RawReadRecord::default()
    };
    let cfg = GenotypeConfig {
        tech: super::TechMode::ShortRead,
        assay: super::AssayMode::Wgs,
        ..GenotypeConfig::default()
    };
    let inp = LocusHarvestInput {
        locus: &locus,
        ref_ctx: &ref_ctx,
        reads: std::slice::from_ref(&off),
    };
    let fams = crate::degenerate::catalogue_families(std::iter::once(&locus));
    let mut scratch = DecompScratch::new();
    let (_, _, _, prep) = initial_locus_motif_weights(&inp, &cfg, &mut scratch, &fams);
    let prep = prep.ok_or("expected ShortPrep")?;
    assert_eq!(
        prep.frags.enclosing.len(),
        0,
        "off_target read leaked into pass-1 ShortPrep"
    );
    Ok(())
}
