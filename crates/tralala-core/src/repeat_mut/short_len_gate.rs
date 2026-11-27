//! Short-read `<VNTRMUT>` gates: a weak call on alleles of unresolved length is Inconclusive
//! (#79); a novel call on too few on-target reads is dropped (#86).

use crate::genotype::params::ShortModelParams;
use crate::genotype::types::CalledAllele;
use crate::repeat_mut::{
    RepeatMutReport, RepeatMutStatus, VntrMutFilter, VntrMutTier, VntrMutationCall,
};

/// Whether the diploid per-position wild-type `depth` is under the floor's depth; if so it
/// drops the novel-tier `calls` with fewer ALT fragments or a lower `ln` BF than the floor's
/// bars: a few stray reads are no novel edit, a well-supported one at 10-15x is (#86).
/// Catalogue calls stay.
pub(crate) fn gate_novel_support(
    calls: &mut Vec<VntrMutationCall>,
    depth: f64,
    floor: (f64, u32, f64),
) -> bool {
    let (min_depth, min_alt, min_ln_bf) = floor;
    let thin = depth < min_depth;
    if thin {
        calls.retain(|c| {
            c.tier != VntrMutTier::Novel
                || (c.mut_count >= min_alt && c.ln_bayes_factor >= min_ln_bf)
        });
    }
    thin
}

/// Turns a `Detected` report Inconclusive (`WideCI`) when an allele's 95% CI spans more than
/// `mut_short_max_ci_units` and the top call's `ln` Bayes factor is under
/// `mut_short_unresolved_min_ln_bf`: the per-unit evidence cannot be placed on such alleles.
pub(crate) fn gate_unresolved_length(
    rep: &mut RepeatMutReport,
    alleles: &[CalledAllele],
    p: &ShortModelParams,
) {
    let widest = alleles
        .iter()
        .map(|a| a.ci_hi.saturating_sub(a.ci_lo))
        .max();
    let top_bf = rep.calls.first().map_or(0.0, |c| c.ln_bayes_factor);
    if rep.status != RepeatMutStatus::Detected
        || widest.is_none_or(|w| w <= p.mut_short_max_ci_units)
        || top_bf >= p.mut_short_unresolved_min_ln_bf
    {
        return;
    }
    rep.status = RepeatMutStatus::Inconclusive;
    rep.filters = vec![VntrMutFilter::WideCi];
    rep.calls.clear();
}

#[cfg(test)]
mod tests {
    use super::gate_unresolved_length;
    use crate::genotype::params::ShortModelParams;
    use crate::genotype::types::CalledAllele;
    use crate::repeat_mut::{
        RepeatMutReport, RepeatMutStatus, VntrMutFilter, VntrMutTier, VntrMutationCall,
    };

    fn allele(ci_lo: u32, ci_hi: u32) -> CalledAllele {
        CalledAllele {
            repcn: ci_lo,
            ci_lo,
            ci_hi,
            allele_bp: 0,
            motif_counts: Vec::new(),
            branch_id: "default".to_owned(),
            alt_seq: None,
            class_resolved: true,
            purity: None,
            somatic_sd: None,
            cpg_meth: None,
            spread: None,
            km_sized: false,
        }
    }

    fn detected(ln_bf: f64) -> RepeatMutReport {
        let call = VntrMutationCall {
            canonical_name: "R:2del".to_owned(),
            catalog_id: Some("del1_proximal".to_owned()),
            tier: VntrMutTier::Catalog,
            unit_symbol: "R".to_owned(),
            pos_1based: 2,
            net_len: -1,
            copy_state: 1,
            haplotype: None,
            unit_idx5: None,
            unit_idx3: None,
            mut_count: 2,
            wt_count: 106,
            fwd_count: 1,
            rev_count: 1,
            hap_depth: 5.4,
            eps_slip: 1e-4,
            ln_bayes_factor: ln_bf,
            phred_qual: 31,
            is_pathogenic: true,
        };
        RepeatMutReport {
            status: RepeatMutStatus::Detected,
            calls: vec![call],
            ..RepeatMutReport::default()
        }
    }

    /// Sim celnp reseq2 h23: REPCI 12-31/17-49 and 2 of 108 reads (ln BF 7.2) was called.
    #[test]
    fn weak_call_on_unresolved_alleles_is_inconclusive() {
        let p = ShortModelParams::default();
        let mut rep = detected(7.2);
        gate_unresolved_length(&mut rep, &[allele(12, 31), allele(17, 49)], &p);
        assert_eq!(rep.status, RepeatMutStatus::Inconclusive);
        assert_eq!(rep.filters, vec![VntrMutFilter::WideCi]);
        assert_eq!(rep.calls, Vec::new());
    }

    /// The true DEL1/DEL4/DEL5 hets there have wide CIs too, but ln BF >= 34.
    #[test]
    fn strong_call_or_resolved_alleles_stay_detected() {
        let p = ShortModelParams::default();
        let mut strong = detected(34.0);
        gate_unresolved_length(&mut strong, &[allele(11, 23), allele(18, 39)], &p);
        assert_eq!(strong.status, RepeatMutStatus::Detected);
        let mut resolved = detected(7.2);
        gate_unresolved_length(&mut resolved, &[allele(14, 17), allele(15, 21)], &p);
        assert_eq!(resolved.status, RepeatMutStatus::Detected);
        assert_eq!(resolved.calls.len(), 1);
    }
}
