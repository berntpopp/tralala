//! `<VNTRMUT>` QC gates: template-strand bias, phased allele dropout and junction insertions.

use std::error::Error;

use tralala_core::catalog::CompiledSegment;
use tralala_core::genotype::{AssayMode, GenotypeConfig, PcrMode, TechMode, genotype_locus};
use tralala_core::repeat_mut::edit_norm::{
    extract_noisy_span_mutation, roll_end_insertion_to_next,
};
use tralala_core::repeat_mut::{RepeatMutReport, RepeatMutStatus, VntrMutFilter};
use tralala_core::seq::revcomp_bytes;

mod repeat_mut_common;
use repeat_mut_common::*;

type TestResult = Result<(), Box<dyn Error>>;

/// Short-read MUC1 report: wild type in both pair orientations, plus a `dupC` haplotype whose
/// fragments are all `F1R2`, R1 and R2 overlapping over the same 150 bp.
fn muc1_f1r2_only_dup_c() -> Result<RepeatMutReport, Box<dyn Error>> {
    let muc1 = load_bundled_muc1()?;
    let umap = muc1_unit_map(&muc1);
    let wt_plus = revcomp_bytes(&build_muc1_pack_array(&umap, 26, None));
    let fx = make_locus_window(muc1, &wt_plus, 1_200, 0x000A_2727)?;
    let dup_c = fx.spec.variants.iter().find(|v| v.id == "dupC");
    let mut_x = dup_c.ok_or("dupC")?.apply_to_unit(&umap["X"])?;
    let mut_plus = revcomp_bytes(&build_muc1_pack_array(&umap, 26, Some((11, "X", &mut_x))));
    let full_wt = [fx.lf.as_slice(), &wt_plus, fx.rf.as_slice()].concat();
    let full_mut = [fx.lf.as_slice(), &mut_plus, fx.rf.as_slice()].concat();
    let mut reads = Vec::new();
    tile_pairs(&mut reads, &full_wt, ("wf", 8), (420, false));
    tile_pairs(&mut reads, &full_wt, ("wr", 8), (420, true));
    tile_pairs(&mut reads, &full_mut, ("mf", 4), (150, false));
    let cfg = GenotypeConfig::default();
    Ok(genotype_locus(&fx.spec, &fx.ref_ctx, &reads, &cfg, None).repeat_mut)
}

/// #27: an edit seen only on `F1R2` fragments is one template strand, however the mates
/// overlap; one overlapping pair no longer counts as both strands.
#[test]
fn f1r2_only_overlapping_mates_are_strand_biased() -> TestResult {
    let rm = muc1_f1r2_only_dup_c()?;
    let got = (rm.status, rm.filters.as_slice());
    let want = (
        RepeatMutStatus::Inconclusive,
        &[VntrMutFilter::StrandBias][..],
    );
    assert_eq!(got, want, "{:?}", rm.calls);
    Ok(())
}

/// #28: a phased WGS het whose long haplotype has 2 of 40 spanning reads is dropout, not a
/// confident negative, outside amplicon mode too.
#[test]
fn phased_wgs_het_with_a_starved_haplotype_is_allele_dropout() -> TestResult {
    let muc1 = load_bundled_muc1()?;
    let umap = muc1_unit_map(&muc1);
    let wt25_plus = revcomp_bytes(&build_muc1_pack_array(&umap, 25, None));
    let wt85_plus = revcomp_bytes(&build_muc1_pack_array(&umap, 85, None));
    let fx = make_locus_window(muc1, &wt25_plus, 1_200, 0x000C_3399)?;
    let mut reads = Vec::new();
    add_noisy_ont_spanning_reads(&mut reads, &fx.lf, &wt25_plus, &fx.rf, ("s", 38, 0x601));
    add_noisy_ont_spanning_reads(&mut reads, &fx.lf, &wt85_plus, &fx.rf, ("l", 2, 0x602));
    let cfg = GenotypeConfig {
        tech: TechMode::Ont,
        assay: AssayMode::Wgs,
        pcr: PcrMode::PcrFree,
        ..GenotypeConfig::default()
    };
    let rm = genotype_locus(&fx.spec, &fx.ref_ctx, &reads, &cfg, None).repeat_mut;
    assert_eq!(rm.status, RepeatMutStatus::Inconclusive, "{rm:?}");
    assert_eq!(rm.filters, vec![VntrMutFilter::AlleleDropout], "{rm:?}");
    Ok(())
}

/// #29: an extra `G` between two `X` units is `X:1dupG` only; the same DNA read as the end
/// of the first `X` (`X:60_61insG`) is no second hypothesis.
#[test]
fn junction_insertion_is_one_hypothesis() -> TestResult {
    let muc1 = load_bundled_muc1()?;
    let umap = muc1_unit_map(&muc1);
    let wt_plus = revcomp_bytes(&build_muc1_pack_array(&umap, 26, None));
    let fx = make_locus_window(muc1, &wt_plus, 1_200, 0x000A_2929)?;
    // Unit 13 is the cycle's last `X`, followed by the cycle's first `X`.
    let x_g = [umap["X"].as_slice(), b"G"].concat();
    let ins_plus = revcomp_bytes(&build_muc1_pack_array(&umap, 26, Some((13, "X", &x_g))));
    let full_ins = [fx.lf.as_slice(), &ins_plus, fx.rf.as_slice()].concat();
    let full_wt = [fx.lf.as_slice(), &wt_plus, fx.rf.as_slice()].concat();
    let mut reads = Vec::new();
    tile_short_reads(&mut reads, &full_wt, "w", 15);
    tile_short_reads(&mut reads, &full_ins, "m", 15);
    let cfg = GenotypeConfig::default();
    let rm = genotype_locus(&fx.spec, &fx.ref_ctx, &reads, &cfg, None).repeat_mut;
    let names: Vec<&str> = rm.calls.iter().map(|c| c.canonical_name.as_str()).collect();
    assert_eq!(names, ["X:1dupG"], "{rm:?}");
    Ok(())
}

/// #29, long reads: `X·G·X` aligned as the first unit's tail (`X:60_61insG`) is named as the
/// next unit's head (`X:1dupG`), the bucket the other alignment of the same read lands in.
#[test]
fn long_read_end_insertion_rolls_into_the_next_unit() -> TestResult {
    let muc1 = load_bundled_muc1()?;
    let Some(CompiledSegment::Repeat { id, units, .. }) = muc1.branches[0]
        .segments
        .iter()
        .find(|s| matches!(s, CompiledSegment::Repeat { .. }))
    else {
        return Err("no repeat segment".into());
    };
    let x_i = units.iter().position(|u| u.symbol == "X").ok_or("X")?;
    let x = &units[x_i];
    let tail_form = [x.seq.as_slice(), b"G"].concat();
    let head_form = [b"G", x.seq.as_slice()].concat();
    let tail = extract_noisy_span_mutation(&muc1, id, units, (x_i, 10, &tail_form), 1);
    let head = extract_noisy_span_mutation(&muc1, id, units, (x_i, 11, &head_form), 1);
    let (tail, head) = (tail.ok_or("tail")?, head.ok_or("head")?);
    assert_eq!(tail.canonical_name, "X:60_61insG");
    assert_eq!(head.canonical_name, "X:1dupG");
    let rolled = roll_end_insertion_to_next(tail, (x, &tail_form), x);
    assert_eq!(
        (rolled.canonical_name.as_str(), rolled.pos_1based),
        ("X:1dupG", 1)
    );
    let kept = roll_end_insertion_to_next(head, (x, &head_form), x);
    assert_eq!(kept.canonical_name, "X:1dupG");
    Ok(())
}

/// A locus window with its wild-type and mutant repeat (plus strand).
type MutWindow = (LocusFixture, Vec<u8>, Vec<u8>);

/// MUC1 molecule (plus strand) with `+G` after the last variable unit, an `X` before `6p`.
fn muc1_g_before_6p() -> Result<MutWindow, Box<dyn Error>> {
    let muc1 = load_bundled_muc1()?;
    let umap = muc1_unit_map(&muc1);
    let wt_plus = revcomp_bytes(&build_muc1_pack_array(&umap, 26, None));
    let fx = make_locus_window(muc1, &wt_plus, 1_200, 0x000A_2930)?;
    // Unit 21 is the last cycle unit (an `X`); unit 22 is `6p`.
    let x_g = [umap["X"].as_slice(), b"G"].concat();
    let ins_plus = revcomp_bytes(&build_muc1_pack_array(&umap, 26, Some((21, "X", &x_g))));
    Ok((fx, wt_plus, ins_plus))
}

/// #29: the insertion before the fixed `6p` unit, which the novel tier does not search, keeps
/// its end-of-unit name on short reads and is still called.
#[test]
fn insertion_before_the_fixed_3prime_units_is_called_short() -> TestResult {
    let (fx, wt_plus, ins_plus) = muc1_g_before_6p()?;
    let full_ins = [fx.lf.as_slice(), &ins_plus, fx.rf.as_slice()].concat();
    let full_wt = [fx.lf.as_slice(), &wt_plus, fx.rf.as_slice()].concat();
    let mut reads = Vec::new();
    tile_short_reads(&mut reads, &full_wt, "w", 15);
    tile_short_reads(&mut reads, &full_ins, "m", 15);
    let cfg = GenotypeConfig::default();
    let rm = genotype_locus(&fx.spec, &fx.ref_ctx, &reads, &cfg, None).repeat_mut;
    let names: Vec<&str> = rm.calls.iter().map(|c| c.canonical_name.as_str()).collect();
    assert_eq!(names, ["X:60_61insG"], "{rm:?}");
    Ok(())
}

/// #29: on long reads it keeps the end-of-unit name: `6p` is never searched for new edits.
#[test]
fn insertion_before_the_fixed_3prime_units_is_called_long() -> TestResult {
    let (fx, wt_plus, ins_plus) = muc1_g_before_6p()?;
    let mut reads = Vec::new();
    add_noisy_ont_spanning_reads(&mut reads, &fx.lf, &wt_plus, &fx.rf, ("w", 15, 0x701));
    add_noisy_ont_spanning_reads(&mut reads, &fx.lf, &ins_plus, &fx.rf, ("m", 15, 0x702));
    let cfg = GenotypeConfig {
        tech: TechMode::Ont,
        assay: AssayMode::Wgs,
        pcr: PcrMode::PcrFree,
        ..GenotypeConfig::default()
    };
    let rm = genotype_locus(&fx.spec, &fx.ref_ctx, &reads, &cfg, None).repeat_mut;
    assert_eq!(rm.status, RepeatMutStatus::Detected, "{rm:?}");
    assert_eq!(rm.calls[0].canonical_name, "X:60_61insG", "{rm:?}");
    Ok(())
}

/// Regression (#8d): untagged diploid WGS `MUC1` with 0 spanning reads on the expanded second
/// haplotype and `>= 2` censored reads must report `AlleleDropout`, not `NotDetected`.
#[test]
fn untagged_wgs_with_censored_second_haplotype_is_allele_dropout() -> TestResult {
    let muc1 = load_bundled_muc1()?;
    let umap = muc1_unit_map(&muc1);
    let wt25_plus = revcomp_bytes(&build_muc1_pack_array(&umap, 25, None));
    let wt90_plus = revcomp_bytes(&build_muc1_pack_array(&umap, 90, None));
    let fx = make_locus_window(muc1, &wt25_plus, 1_200, 0x000C_33AA)?;
    let mut reads = Vec::new();
    add_noisy_ont_spanning_reads(&mut reads, &fx.lf, &wt25_plus, &fx.rf, ("s", 24, 0x801));
    // Add 3 right-censored reads that enter from left flank and end inside the long repeat.
    for i in 0..3_usize {
        let seq = [fx.lf.as_slice(), &wt90_plus[..3_600]].concat();
        let len_u32 = u32::try_from(seq.len())?;
        let lf_len = u32::try_from(fx.lf.len())?;
        let clip = len_u32 - lf_len;
        reads.push(tralala_core::genotype::RawReadRecord {
            qname: format!("cens_{i}").into_bytes(),
            qual: vec![30; seq.len()],
            ref_id: 0,
            pos0: i64::try_from(fx.spec.start0)? - i64::try_from(fx.lf.len())?,
            end0: i64::try_from(fx.spec.start0)?,
            mapq: 60,
            flag: 0,
            next_ref_id: -1,
            next_pos0: -1,
            cigar_ops: vec![lf_len << 4, (clip << 4) | 4],
            seq,
            ..tralala_core::genotype::RawReadRecord::default()
        });
    }
    let cfg = GenotypeConfig {
        tech: TechMode::Ont,
        assay: AssayMode::Wgs,
        pcr: PcrMode::PcrFree,
        ..GenotypeConfig::default()
    };
    let rm = genotype_locus(&fx.spec, &fx.ref_ctx, &reads, &cfg, None).repeat_mut;
    assert_eq!(rm.status, RepeatMutStatus::Inconclusive, "{rm:?}");
    assert_eq!(rm.filters, vec![VntrMutFilter::AlleleDropout], "{rm:?}");
    Ok(())
}
