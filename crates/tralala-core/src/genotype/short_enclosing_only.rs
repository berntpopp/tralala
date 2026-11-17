//! Diagnostic-only ablation (`"enclosing_only"` JSON section, WS-7A): a locus whose reads fully
//! enclose an allele often enough is scored on its enclosing reads alone.

use serde::{Deserialize, Serialize};

use super::AllocatedIrrEvidence;
use crate::genotype::fragment::ClassifiedFragments;

/// The `"enclosing_only"` JSON section. Off by default; not a tuned model setting.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct EnclosingOnlyParams {
    /// When some repeat count is seen in at least this many enclosing reads, the locus drops its
    /// spanning pairs, flanking partials, anchored and paired `IRR`s (`0`: off).
    pub min_reads: u32,
}

impl EnclosingOnlyParams {
    /// The defaults (off).
    pub const DEFAULT: Self = Self { min_reads: 0 };
}

impl Default for EnclosingOnlyParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

/// Applies the ablation (a no-op when off or no count reaches `min_reads`).
pub(super) fn apply(
    p: EnclosingOnlyParams,
    frags: &mut ClassifiedFragments,
    alloc: &mut AllocatedIrrEvidence,
) {
    if p.min_reads == 0 {
        return;
    }
    let mut counts = std::collections::BTreeMap::<u32, u32>::new();
    for e in &frags.enclosing {
        *counts.entry(e.best_decomp.repcn).or_insert(0) += 1;
    }
    if counts.values().all(|&n| n < p.min_reads) {
        return;
    }
    frags.spanning_pairs.clear();
    frags.flanking_partials.clear();
    frags.anchored_irrs.clear();
    alloc.extra_counts.clear();
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::automaton::DecompositionResult;
    use crate::genotype::fragment::{EnclosingFrag, SpanningPairFrag};

    fn enclosing(repcn: u32) -> EnclosingFrag {
        EnclosingFrag {
            repeat_seq: vec![b'A'; 3 * repcn as usize],
            repeat_qual: vec![30; 3 * repcn as usize],
            eff_read_len: 150,
            min_anchor_bp: 10,
            mapq: 60,
            outer_ref_span: None,
            best_decomp: DecompositionResult {
                branch_idx: 0,
                branch_id: "default".into(),
                repcn,
                allele_bp: 3 * repcn,
                segment_counts: vec![repcn],
                motif_counts: vec![repcn],
                unit_chain: Vec::new(),
                purity: 1.0,
                ln_likelihood: 0.0,
                detected_variants: Vec::new(),
            },
            branch_decomps: Vec::new(),
        }
    }

    fn fixture() -> (ClassifiedFragments, AllocatedIrrEvidence) {
        let f = ClassifiedFragments {
            enclosing: vec![enclosing(10), enclosing(10), enclosing(10), enclosing(11)],
            spanning_pairs: vec![SpanningPairFrag {
                obs_ref_span: 400,
                min_repeat_bp: 0,
                mapq: 60,
                far_tail: None,
            }],
            ..ClassifiedFragments::default()
        };
        let mut a = AllocatedIrrEvidence::default();
        let _ = a.extra_counts.insert(b"CAG".to_vec(), 2);
        (f, a)
    }

    #[test]
    fn drops_non_enclosing_only_when_a_count_reaches_min_reads() {
        for (k, dropped) in [(0, false), (3, true), (4, false)] {
            let (mut f, mut a) = fixture();
            apply(EnclosingOnlyParams { min_reads: k }, &mut f, &mut a);
            assert_eq!(f.spanning_pairs.is_empty(), dropped, "k={k}");
            assert_eq!(a.extra_counts.is_empty(), dropped, "k={k}");
            assert_eq!(f.enclosing.len(), 4);
        }
    }

    #[test]
    fn default_is_off() {
        assert_eq!(
            super::super::ShortModelParams::default()
                .enclosing_only
                .min_reads,
            0
        );
    }
}
