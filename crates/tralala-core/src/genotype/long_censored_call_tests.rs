//! Unit tests for censored-allele calls: lower-bound size and the stutter yield (ws-19).

use super::super::{CensoredLongObs, solve_polyploid_long};
use super::rescue_censored_allele;
use crate::automaton::DecompositionResult;
use crate::catalog::LocusSpec;
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::long_phase::SpanningLongObs;
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::CalledAllele;
use crate::genotype::types::{AssayMode, GenotypeConfig, LocusJob, LocusRefContext, TechMode};

fn fixture() -> Result<(LocusSpec, LocusRefContext), String> {
    let mut locus =
        crate::catalog::parse_trgt_catalog("chr1\t3000\t3018\tID=T;MOTIFS=CTG;STRUC=(CTG)n\n")
            .map_err(|e| e.to_string())?
            .remove(0);
    (locus.start0, locus.end) = (3_000, 3_018);
    let win = [b"ACGT".repeat(750), b"CTG".repeat(6), b"TGCA".repeat(750)].concat();
    let ctx = LocusRefContext::from_window(&locus, 0, &win).map_err(|e| e.to_string())?;
    Ok((locus, ctx))
}

fn profile(locus: &LocusSpec, ctx: &LocusRefContext) -> SampleProfile {
    let mut p = SampleProfile::calibrate(&[], locus, ctx, 2, &GenotypeConfig::default());
    (p.tech, p.assay) = (TechMode::HiFi, AssayMode::Wgs);
    (p.mean_read_len, p.flank_depth) = (15_000.0, 30.0);
    p.short_model = ShortModelParams::default().for_read_tech(true);
    p
}

fn spanning(units: &[u32]) -> Vec<SpanningLongObs> {
    let dec = |u: u32| DecompositionResult {
        branch_idx: 0,
        branch_id: "default".to_owned(),
        repcn: u,
        allele_bp: u * 3,
        segment_counts: Vec::new(),
        motif_counts: vec![u],
        unit_chain: Vec::new(),
        purity: 1.0,
        ln_likelihood: 0.0,
        detected_variants: Vec::new(),
    };
    let obs = |(read_idx, &u): (usize, &u32)| SpanningLongObs {
        ev: None,
        read_idx,
        repeat_seq: b"CTG".repeat(usize::try_from(u).unwrap_or(0)),
        repeat_qual: Vec::new(),
        decomp: dec(u),
        unit_spans: Vec::new(),
        hp: None,
        cpg_meth: None,
        snv_calls: Vec::new(),
        flank_span_bp: None,
    };
    units.iter().enumerate().map(obs).collect()
}

fn censored(units: &[u32]) -> Vec<CensoredLongObs> {
    let obs = |&u: &u32| CensoredLongObs {
        ev: None,
        tail_bp: u * 3,
        own_units: None,
        min_units: u,
        branch_id: "default".to_owned(),
        cpg_meth: None,
        mapq: 60,
        hp: None,
    };
    units.iter().map(obs).collect()
}

/// Sorted `REPCN`s of the diploid long-read call.
fn call(span: &[u32], cens: &[u32]) -> Result<Vec<u32>, String> {
    let mut u: Vec<u32> = alleles(span, cens)?.iter().map(|a| a.repcn).collect();
    u.sort_unstable();
    Ok(u)
}

/// Alleles of the diploid long-read call.
fn alleles(span: &[u32], cens: &[u32]) -> Result<Vec<CalledAllele>, String> {
    alleles_with(span, cens, |_| {})
}

/// [`alleles`] with the model parameters edited by `edit`.
fn alleles_with(
    span: &[u32],
    cens: &[u32],
    edit: impl FnOnce(&mut ShortModelParams),
) -> Result<Vec<CalledAllele>, String> {
    let (locus, ctx) = fixture()?;
    let mut prof = profile(&locus, &ctx);
    edit(&mut prof.short_model);
    let job = diploid_job(&locus, &ctx);
    let (alleles, _, _) = solve_polyploid_long(&job, &spanning(span), &censored(cens), &prof);
    Ok(alleles)
}

/// The diploid job at the fixture locus.
fn diploid_job<'a>(locus: &'a LocusSpec, ctx: &'a LocusRefContext) -> LocusJob<'a> {
    LocusJob {
        locus,
        ref_ctx: ctx,
        reads: &[],
        ploidy: 2,
        sex: GenotypeConfig::default().sex,
        max_long_reads: 0,
        depth: crate::genotype::class_motif::MotifDepth::default(),
        class_motif: crate::genotype::class_motif::ClassMotifParams::DEFAULT,
    }
}

/// Whether the diploid call flags `LOWER_BOUND_SIZE`.
fn lower_bound_flagged(span: &[u32], cens: &[u32]) -> Result<bool, String> {
    let (locus, ctx) = fixture()?;
    let mut call = diploid_job(&locus, &ctx).empty_call();
    call.alleles = alleles(span, cens)?;
    call.read_counts.censored_long = u32::try_from(cens.len()).map_err(|e| e.to_string())?;
    super::super::flag_censored_size(&mut call);
    Ok(call.str_flags.iter().any(|f| f == "LOWER_BOUND_SIZE"))
}

/// dm1fold: a spanned 5/500 with censored reads past 512 (fold-backs) keeps its 5-unit allele:
/// a minor cluster 495 units below the major is an allele, not stutter.
#[test]
fn far_shorter_minor_cluster_is_not_stutter() -> Result<(), String> {
    let span = [[5; 7].as_slice(), &[500; 10]].concat();
    assert_eq!(call(&span, &[680, 640, 600, 560])?, vec![5, 500]);
    Ok(())
}

/// Issue #20 (SCA27B 105/199): a stutter cluster a few units below the major yields to a
/// supported censored expansion.
#[test]
fn close_stutter_cluster_yields_to_a_censored_expansion() -> Result<(), String> {
    let span = [[100; 8].as_slice(), &[105; 20]].concat();
    let got = call(&span, &[190, 185, 180, 175, 170, 165])?;
    assert_eq!(got.first(), Some(&105), "{got:?}");
    assert!(got.get(1).is_some_and(|&u| u >= 190), "{got:?}");
    Ok(())
}

/// A true 500 with a -1/-2-unit stutter tail and no censored reads stays homozygous 500.
#[test]
fn one_two_unit_stutter_collapses_to_hom() -> Result<(), String> {
    let span = [[498; 2].as_slice(), &[499; 3], &[500; 15]].concat();
    let got = call(&span, &[])?;
    assert!(got.iter().all(|u| u.abs_diff(500) <= 1), "{got:?}");
    Ok(())
}

/// With `LOWER_BOUND_SIZE` the size is what the reads show: `REPCN` is the longest tail (the CI
/// low), the `gap_scale` extrapolation only widens the CI upward.
#[test]
fn censored_only_repcn_is_the_observed_lower_bound() -> Result<(), String> {
    let (locus, ctx) = fixture()?;
    let cens = censored(&[1_489, 1_200, 900]);
    let a = rescue_censored_allele(&cens, &locus, &profile(&locus, &ctx), 2);
    assert_eq!((a.repcn, a.ci_lo), (1_489, 1_489));
    assert!(a.ci_hi > a.repcn, "{a:?}");
    assert!(a.allele_bp <= 1_489 * 3, "{a:?}");
    Ok(())
}

/// ws-18 expanded spanners joining the censored expansion raise its lower bound to the
/// shortest of them less `spanner_floor_slack_units` (1): a true lower bound under +-1-unit read
/// noise and somatic spread. One spanner at 301 (true 300) among 15 normal reads, censored tails
/// stopping at 250: `REPCN` 300.
#[test]
fn censored_expansion_is_raised_to_its_shortest_spanner_less_slack() -> Result<(), String> {
    let span = [[10; 15].as_slice(), &[301]].concat();
    let all = alleles(&span, &[250, 240, 230, 220])?;
    let one = all.iter().max_by_key(|a| a.repcn).ok_or("no allele")?;
    assert!((one.repcn, one.ci_lo) == (300, 300), "{one:?}");
    // Spanners 300/310/320 (somatic spread): the floor is the shortest less 1.
    let (locus, ctx) = fixture()?;
    let mut three =
        rescue_censored_allele(&censored(&[250, 240]), &locus, &profile(&locus, &ctx), 2);
    let p = ShortModelParams::default();
    super::join_spanners(&mut three, &[300, 310, 320], (3, &p));
    assert!(
        (three.repcn, three.ci_lo, three.allele_bp) == (299, 299, 897),
        "{three:?}"
    );
    assert!(three.motif_counts.iter().all(|&u| u == 299), "{three:?}");
    Ok(())
}

/// The stutter boundary is inclusive: a minor cluster exactly `long_small_allele_min_sep_units`
/// (5) below the major yields to overshooting censored reads (issue #20's 35 with stutter at 30
/// is that geometry), so a real 25/30 with two such reads loses its 25; 6 below is an allele.
#[test]
fn stutter_boundary_is_the_min_separation_inclusive() -> Result<(), String> {
    let at = [[25; 4].as_slice(), &[30; 6]].concat();
    assert_eq!(call(&at, &[60, 55])?.first(), Some(&30));
    let past = [[24; 4].as_slice(), &[30; 6]].concat();
    assert_eq!(call(&past, &[60, 55])?, vec![24, 30]);
    Ok(())
}

/// ws-27 motiffold v3 RFC1 600/1200 (ONT 30x): EM phasing mixes the two reads spanning 1200 with
/// normal reads (no split), a fold-back/stalled read reaches 1199. At `spanners_to_size` (2)
/// expanded spanners the expansion is sized from them (`alt_seq` set: no `LOWER_BOUND_SIZE`),
/// its CI high at least the longest censored tail; one spanner keeps the lower bound (ws-18 C9).
#[test]
fn enough_expanded_spanners_size_the_expansion() -> Result<(), String> {
    let (locus, ctx) = fixture()?;
    let prof = profile(&locus, &ctx);
    let exp_of = |span: &[u32], cens: &[u32]| {
        let obs = spanning(span);
        let refs: Vec<&SpanningLongObs> = obs.iter().collect();
        let norm = super::super::call_spanning_cluster(
            &refs[..11],
            &locus,
            &prof,
            &mut crate::automaton::DecompScratch::new(),
        );
        let exp = rescue_censored_allele(&censored(cens), &locus, &prof, 2);
        let sc = &mut crate::automaton::DecompScratch::new();
        let out =
            super::super::expanded_spanners_to_censored(&refs, (norm, exp), &prof, (&locus, sc));
        out.into_iter().max_by_key(|a| a.repcn).ok_or("no allele")
    };
    let two = exp_of(
        &[[600; 11].as_slice(), &[1_200, 1_201]].concat(),
        &[1_202, 900],
    )?;
    assert!(
        two.alt_seq.is_some() && two.repcn.abs_diff(1_200) <= 1,
        "{two:?}"
    );
    assert!(two.ci_lo <= two.repcn && two.ci_hi >= 1_202, "{two:?}");
    let one = exp_of(&[[600; 11].as_slice(), &[1_300]].concat(), &[1_399, 900])?;
    assert!(one.alt_seq.is_none() && one.repcn == 1_399, "{one:?}");
    Ok(())
}

/// somhet v3 ONT b3 (200/600, sd 100): an even somatic cluster is sized at the midpoint of its
/// two middle reads, not the lower one (22 reads 177|199 called 177, read median 199).
#[test]
fn even_somatic_cluster_is_sized_at_its_median() -> Result<(), String> {
    let (locus, ctx) = fixture()?;
    let prof = profile(&locus, &ctx);
    let obs = spanning(&[100, 120, 140, 160, 200, 240, 260, 280]);
    let refs: Vec<&SpanningLongObs> = obs.iter().collect();
    let a = super::super::call_spanning_cluster(
        &refs,
        &locus,
        &prof,
        &mut crate::automaton::DecompScratch::new(),
    );
    assert_eq!(a.repcn, 180, "{a:?}");
    Ok(())
}

/// somspreadhifi sweep-0004 (201/593): 15 short reads (200 sd 12) and 8 sparse wide long reads
/// (400-919, median 563). The long cluster's own spread took the short allele's tails, so it
/// was sized near its lowest reads (main 9e4a5a0 calls this shape 415; the sim cell called 413).
/// The gate is max(10u, 10 %) of the read median (ws-26c).
#[test]
fn sparse_wide_somatic_allele_is_sized_at_its_median() -> Result<(), String> {
    let short = [
        170, 182, 184, 185, 195, 197, 204, 205, 205, 206, 207, 208, 209, 210, 216,
    ];
    let long = [400, 431, 498, 550, 576, 652, 790, 919];
    let got = call(&[short.as_slice(), &long].concat(), &[])?;
    assert_eq!(got.len(), 2, "{got:?}");
    assert!(got[0].abs_diff(202) <= 20, "{got:?}");
    assert!(got[1].abs_diff(563) <= 56, "{got:?}");
    Ok(())
}

/// ws-26c review probe: one stray read below a tight allele (30 at 19-21, one at 12) next to a
/// wide expansion (12 reads around 300, sd 60, read median 310). On main the expansion's own
/// spread took the 12 and was called 297; the pooled refit gives it back to the tight allele.
#[test]
fn stray_read_below_a_tight_allele_stays_with_it() -> Result<(), String> {
    let tight: Vec<u32> = (0..30).map(|i| [19, 20, 20, 20, 21][i % 5]).collect();
    let exp = [336, 324, 217, 373, 325, 234, 366, 192, 213, 297, 332, 256];
    assert_eq!(
        call(&[tight.as_slice(), &exp, &[12]].concat(), &[])?,
        vec![20, 310]
    );
    Ok(())
}

/// ws-26c review probe: a mosaic nested on its parent (20 reads at 199-201, 10 around 205 with
/// sd 20) keeps main's call: 200 (reads 183-204) and 214 (reads 210-240).
#[test]
fn mosaic_nested_on_its_parent_keeps_its_split() -> Result<(), String> {
    let parent: Vec<u32> = (0..20).map(|i| [199, 200, 200, 201][i % 4]).collect();
    let mosaic = [191, 214, 183, 213, 204, 217, 200, 210, 199, 240];
    let a = alleles(&[parent.as_slice(), &mosaic].concat(), &[])?;
    let got: Vec<(u32, u32, u32)> = a
        .iter()
        .filter_map(|x| x.spread.map(|sp| (x.repcn, sp.min, sp.max)))
        .collect();
    assert_eq!(got, vec![(200, 183, 204), (214, 210, 240)]);
    Ok(())
}

/// #78 real ONT C9orf72, two runs pooled: 61 normal spanners, 3 expanded spanners (595, 607,
/// 1020) and censored reads reaching 1158 units. The spanners size the expansion, but its CI must
/// reach the second-longest censored read (1085): molecules that long exist (somatic spread),
/// and one stray read alone does not widen it.
#[test]
fn spanned_expansion_ci_reaches_longer_censored_reads() -> Result<(), String> {
    let span = [[8; 61].as_slice(), &[595, 607, 1_020]].concat();
    let cens = [1_158, 1_085, 976, 902, 876, 796, 764, 601, 577];
    let exp = alleles(&span, &cens)?
        .into_iter()
        .max_by_key(|a| a.repcn)
        .ok_or("no allele")?;
    assert!(exp.repcn >= 595, "{exp:?}");
    assert!(
        exp.ci_hi >= 1_085,
        "CI must reach the censored reads: {exp:?}"
    );
    let lone = [[8; 61].as_slice(), &[595, 607, 600]].concat();
    let one = alleles(&lone, &[1_158, 590])?
        .into_iter()
        .max_by_key(|a| a.repcn)
        .ok_or("no allele")?;
    assert!(
        one.ci_hi < 700,
        "one long censored read alone must not widen it: {one:?}"
    );
    Ok(())
}

/// Longest allele of the diploid call, default parameters or `somatic_km_min_censored_past` 0.
fn longest(span: &[u32], cens: &[u32], km: bool) -> Result<CalledAllele, String> {
    let off = |p: &mut ShortModelParams| p.long_censored.somatic_km_min_censored_past = 0;
    let all = if km {
        alleles(span, cens)?
    } else {
        alleles_with(span, cens, off)?
    };
    all.into_iter()
        .max_by_key(|a| a.repcn)
        .ok_or_else(|| "no allele".to_owned())
}

/// #80 sim c9som78c (one somatic mode 900 +- 200 u, ONT): a read spans only molecules shorter
/// than itself, so the spanning reads favour the short end. 24 molecules 600-1175 (median 887)
/// read by reads reaching 300-1220 units: those shorter than the molecule end in the repeat
/// (right-censored). The Kaplan-Meier median sizes the expansion near 887, its CI covers it,
/// and the allele is somatic; the spanning reads alone call it far lower.
#[test]
fn somatic_expansion_is_sized_from_spanning_and_censored_reads() -> Result<(), String> {
    let (mut span, mut cens) = (vec![5; 30], Vec::new());
    for i in 0..24_u32 {
        let (mol, read) = (600 + 25 * i, 300 + 40 * ((7 * i) % 24));
        if read > mol {
            span.push(mol);
        } else {
            cens.push(read);
        }
    }
    let before = longest(&span, &cens, false)?;
    assert!(before.repcn < 800, "spanning-only call: {before:?}");
    let a = longest(&span, &cens, true)?;
    assert!(a.repcn.abs_diff(887) <= 60, "{a:?}");
    assert!(a.ci_lo <= 887 && a.ci_hi >= 887, "{a:?}");
    assert!(a.somatic_sd.is_some(), "{a:?}");
    assert!(a.alt_seq.is_none(), "resized: symbolic ALT, {a:?}");
    assert!(
        !lower_bound_flagged(&span, &cens)?,
        "a defined median is an estimate"
    );
    Ok(())
}

/// #80 fallback: every read past the last spanner ends in the repeat, so the Kaplan-Meier curve
/// never reaches one half; the size is the second-longest censored read, a lower bound
/// (`LOWER_BOUND_SIZE`), as for a censored-only allele.
#[test]
fn censored_fallback_size_is_a_flagged_lower_bound() -> Result<(), String> {
    let span = [[5; 30].as_slice(), &[500, 560, 620]].concat();
    let cens = [880, 820, 760, 700];
    let a = longest(&span, &cens, true)?;
    assert!((a.repcn, a.alt_seq.is_none()) == (820, true), "{a:?}");
    assert!(lower_bound_flagged(&span, &cens)?, "{a:?}");
    // The censored rescue (ws-18 fixture: one expanded spanner is a floor) still flags.
    let rescue = [[10; 15].as_slice(), &[301]].concat();
    assert!(
        lower_bound_flagged(&rescue, &[250, 240, 230, 220])?,
        "censored rescue"
    );
    Ok(())
}

/// A germline expansion (600, +-1-unit noise) with censored reads ending below it, and one with
/// two overshooting censored reads (fold-back, trimming), are called as without the estimator.
#[test]
fn germline_expansion_ignores_the_censored_size_estimate() -> Result<(), String> {
    let span = [
        [5; 20].as_slice(),
        &[599, 600, 600, 600, 601, 600, 599, 601],
    ]
    .concat();
    for cens in [&[580, 540, 420, 300][..], &[612, 640, 580, 300]] {
        assert_eq!(longest(&span, cens, true)?, longest(&span, cens, false)?);
    }
    Ok(())
}

/// Regression (#16b): `rescue_censored_allele` must select the modal `branch_id` with
/// deterministic lexicographical tie-break rather than `censored[0].branch_id`.
#[test]
fn rescue_censored_allele_uses_modal_branch_with_deterministic_tie_break() -> Result<(), String> {
    let (locus, ctx) = fixture()?;
    let prof = profile(&locus, &ctx);
    let mut cens = censored(&[400, 420, 450]);
    cens[0].branch_id = "outlier".to_owned();
    cens[1].branch_id = "pathogenic".to_owned();
    cens[2].branch_id = "pathogenic".to_owned();
    let a = rescue_censored_allele(&cens, &locus, &prof, 2);
    assert_eq!(a.branch_id, "pathogenic");

    let mut tied_ab = censored(&[400, 420]);
    tied_ab[0].branch_id = "zeta".to_owned();
    tied_ab[1].branch_id = "alpha".to_owned();
    let mut tied_ba = tied_ab.clone();
    tied_ba.reverse();
    let a1 = rescue_censored_allele(&tied_ab, &locus, &prof, 2);
    let a2 = rescue_censored_allele(&tied_ba, &locus, &prof, 2);
    assert_eq!(a1.branch_id, "alpha");
    assert_eq!(a2.branch_id, "alpha");
    Ok(())
}
