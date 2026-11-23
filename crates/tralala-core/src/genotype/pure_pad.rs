//! Flank bases a pooled pure in-repeat mate reads past the reference tract (ws-42e).
//!
//! The pool's pure test is purity, not anchoring: a mate of an expanded allele that reads `k`
//! flank bases and `read - k` repeat stays pure while its `k` flank bases miss the motif at most
//! `(1 - pure_irr.min_purity) x read` times, and the aligner parks it on a sink tract of the
//! motif unless its repeat part fits the reference tract, where it aligns end to end and anchors.
//! sim gaarep `FRDA_FXN` (`(GAA)6`, `A`-rich flanks, 20 x 4 sweeps): 2.2-2.9 pooled pairs per
//! sweep held 10-39 bp of flank, cut-off ~38-43 bp, as the budget predicts (43 left, 35 right);
//! `SCA27B_FGF14`'s 150 bp reference tract kept such mates at the locus (0.1 per sweep).

use crate::catalog::LocusSpec;
use crate::genotype::types::{AssayMode, GenotypeConfig, LocusRefContext, TechMode};
use crate::num::f64_to_u32_clamped;

/// `[left, right]` flank bases a pooled pure mate can read (never below `min_anchor_bp - 1`, the
/// classifier's unanchored band): the flank run outward from the tract until the motif's
/// extension of the tract end misses more than the purity budget, cut where the mate's repeat
/// part would fit the reference tract. `flank_pad` off, long reads or no tract: the band.
pub(super) fn pure_pad_bp(
    locus: &LocusSpec,
    ref_ctx: &LocusRefContext,
    (read_len, assay, tech): (f64, AssayMode, TechMode),
    cfg: &GenotypeConfig,
) -> [usize; 2] {
    let p = &cfg.short_model;
    let band = p.min_anchor_bp.saturating_sub(1);
    let gate = p.sink_gate.for_assay(assay).pure_irr;
    let tract = ref_ctx
        .ref_bases
        .get(usize::from(ref_ctx.has_pad_base)..)
        .unwrap_or(&[]);
    let own_curve = assay == AssayMode::Wgs && p.gc_dropout.sample_survival.is_some();
    let constant_knots = gate.flank_pad_needs_sample_curve && !own_curve;
    if !gate.flank_pad || constant_knots || tech.is_long_read() || tract.is_empty() {
        return [band; 2];
    }
    let read = f64_to_u32_clamped(read_len.round()) as usize;
    let budget = f64_to_u32_clamped(((1.0 - gate.min_purity) * read_len.round()).floor());
    // A mate whose repeat part fits the reference tract aligns at the locus (FGF14 (GAA)50).
    let cap = read.saturating_sub(tract.len() + 1);
    let (left, right) = ref_ctx.flanks(locus);
    let reach = |is_left: bool| {
        (locus.motifs_ref_oriented.iter())
            .filter(|m| !m.is_empty() && m.len() <= tract.len())
            .map(|m| {
                let unit = tract_end_unit(tract, m, is_left);
                if is_left {
                    flank_reach(left.iter().rev(), unit.iter().rev().cycle(), budget)
                } else {
                    flank_reach(right.iter(), unit.iter().cycle(), budget)
                }
            })
            .max()
            .unwrap_or(0)
    };
    [reach(true), reach(false)].map(|k| k.min(cap).max(band))
}

/// The rotation of `motif` that best reads the tract's first (`is_left`) or last period: the
/// phase the expanded repeat continues at the junction.
fn tract_end_unit(tract: &[u8], motif: &[u8], is_left: bool) -> Vec<u8> {
    let n = motif.len();
    let end = if is_left {
        &tract[..n]
    } else {
        &tract[tract.len() - n..]
    };
    (0..n)
        .map(|r| [&motif[r..], &motif[..r]].concat())
        .min_by_key(|u| u.iter().zip(end).filter(|(a, b)| a != b).count())
        .unwrap_or_else(|| motif.to_vec())
}

/// Flank bases read outward before the motif extension misses more than `budget` of them.
fn flank_reach<'a>(
    flank: impl Iterator<Item = &'a u8>,
    unit: impl Iterator<Item = &'a u8>,
    budget: u32,
) -> usize {
    let mut misses = 0_u32;
    let mut k = 0_usize;
    for (f, u) in flank.zip(unit) {
        misses += u32::from(f != u);
        if misses > budget {
            break;
        }
        k += 1;
    }
    k
}

#[cfg(test)]
mod tests {
    use super::pure_pad_bp;
    use crate::catalog::parse_trgt_catalog;
    use crate::genotype::types::{AssayMode, GenotypeConfig, LocusRefContext, TechMode};

    /// `(GAA)6` between an `A` run and a `C` run (hg38 `FRDA_FXN` has 16 `A` then `A`-rich Alu
    /// tail left of its tract): left, `A` misses one `GAA` base in three, so 68 bases spend the
    /// 22-miss budget of a 150 bp read at 0.85; right, `C` misses every base, so 22.
    fn fxn_like(tract_units: usize) -> Option<(crate::catalog::LocusSpec, LocusRefContext)> {
        let tract = b"GAA".repeat(tract_units);
        let end = 1_000 + tract.len();
        let cat = format!("chr1\t1000\t{end}\tID=T;MOTIFS=GAA;STRUC=(GAA)n\n");
        let locus = parse_trgt_catalog(&cat).ok()?.remove(0);
        let window = [vec![b'A'; 1_000], tract, vec![b'C'; 1_000]].concat();
        let ctx = LocusRefContext::from_window(&locus, 0, &window).ok()?;
        Some((locus, ctx))
    }

    /// A `WGS` sample with its own `GC` curve.
    fn curved() -> GenotypeConfig {
        let mut p = GenotypeConfig::default();
        p.short_model.gc_dropout.sample_survival = Some(0.8);
        p
    }

    #[test]
    fn a_motif_like_flank_widens_the_pooled_band_by_the_purity_budget() {
        let Some((locus, ctx)) = fxn_like(6) else {
            return;
        };
        let p = curved();
        let wgs = (150.0, AssayMode::Wgs, TechMode::ShortRead);
        assert_eq!(pure_pad_bp(&locus, &ctx, wgs, &p), [68, 22]);
        // Capture's 0.95 gate would leave 7 misses (23 bp left), but capture loci keep the
        // constant knots and so the classifier's band; off the curve requirement it applies.
        let cap = (150.0, AssayMode::Capture, TechMode::ShortRead);
        assert_eq!(pure_pad_bp(&locus, &ctx, cap, &p), [9, 9]);
        let mut any = p;
        any.short_model
            .sink_gate
            .pure_irr
            .flank_pad_needs_sample_curve = false;
        assert_eq!(pure_pad_bp(&locus, &ctx, cap, &any), [23, 9]);
    }

    /// ws-36c r6: without the sample's own curve (no sinks: the tune cells) the constant knots
    /// keep the band they were fitted with.
    #[test]
    fn constant_knots_keep_the_unanchored_band() {
        let Some((locus, ctx)) = fxn_like(6) else {
            return;
        };
        let wgs = (150.0, AssayMode::Wgs, TechMode::ShortRead);
        assert_eq!(
            pure_pad_bp(&locus, &ctx, wgs, &GenotypeConfig::default()),
            [9, 9]
        );
    }

    /// A reference tract holding the mate's repeat part keeps the mate at the locus, anchored
    /// (`SCA27B_FGF14` `(GAA)50`); long reads, and `flank_pad` off, keep the classifier's band.
    #[test]
    fn a_tract_holding_the_mate_or_flank_pad_off_keeps_the_unanchored_band() {
        let p = curved();
        let wgs = (150.0, AssayMode::Wgs, TechMode::ShortRead);
        if let Some((locus, ctx)) = fxn_like(50) {
            assert_eq!(pure_pad_bp(&locus, &ctx, wgs, &p), [9, 9]);
        }
        let Some((locus, ctx)) = fxn_like(6) else {
            return;
        };
        assert_eq!(
            pure_pad_bp(&locus, &ctx, (150.0, AssayMode::Wgs, TechMode::Ont), &p),
            [9, 9]
        );
        let mut off = p;
        off.short_model.sink_gate.pure_irr.flank_pad = false;
        assert_eq!(pure_pad_bp(&locus, &ctx, wgs, &off), [9, 9]);
    }
}
