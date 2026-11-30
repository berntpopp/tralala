//! `<VNTRMUT>` QC gates: template-strand bias, phased allele dropout and junction insertions.

use std::error::Error;

use tralala_core::genotype::{GenotypeConfig, genotype_locus};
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
