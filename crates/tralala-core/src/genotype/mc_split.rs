//! Per-allele `MC` of two alleles of one length (`"mc_split"` JSON section, ws-9c).
//!
//! Both alleles of a length homozygote are built from the same reads, so they report one `MC`
//! even when the haplotypes carry another unit mix (sim multi `ARX` `2_12_2 / 5_10_1` called
//! `2_12_2` twice). The enclosing reads of that length are grouped by their own unit counts;
//! two groups that each explain the length in whole units and each hold a het's share of the
//! reads give each allele its own `MC`. Length, `GT`, `GQ` and sequence are left as they are.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::automaton::{DecompScratch, decompose_slice_for_branch};
use crate::catalog::LocusSpec;
use crate::genotype::fragment::ClassifiedFragments;
use crate::genotype::short_allele::mc_gap;
use crate::genotype::types::CalledAllele;
use crate::num::usize_to_f64;

/// The `"mc_split"` JSON section.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct McSplitParams {
    /// Enclosing reads each of the two unit-count groups needs (`3`; `0` off).
    pub min_reads: usize,
    /// Share of the reads of that length each group needs (`0.25`): a read-error group of a
    /// homozygote holds a few percent, a het's groups about half each.
    pub min_share: f64,
}

impl McSplitParams {
    /// The defaults.
    pub const DEFAULT: Self = Self {
        min_reads: 3,
        min_share: 0.25,
    };

    /// Validation rules.
    #[must_use]
    pub(crate) fn rules(self) -> [(&'static str, bool); 1] {
        let ok = (0.0..=0.5).contains(&self.min_share);
        [("0 <= mc_split.min_share <= 0.5", ok)]
    }
}

impl Default for McSplitParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

/// Gives each of two alleles of one length, count, branch and `MC` its own reads' `MC` when
/// those reads fall into two whole-unit groups ([`two_groups`]).
pub(crate) fn split_equal_length_mc(
    alleles: &mut [CalledAllele],
    locus: &LocusSpec,
    frags: &ClassifiedFragments,
    p: &McSplitParams,
    scratch: &mut DecompScratch,
) {
    let [a, b] = alleles else { return };
    let same = a.allele_bp == b.allele_bp
        && a.repcn == b.repcn
        && a.branch_id == b.branch_id
        && a.motif_counts == b.motif_counts;
    if !same || p.min_reads == 0 || locus.motifs_ref_oriented.len() < 2 {
        return;
    }
    let Some(b_idx) = locus.branches.iter().position(|x| x.id == a.branch_id) else {
        return;
    };
    let bp = a.allele_bp;
    let vectors: Vec<Vec<u32>> = (frags.enclosing.iter())
        .filter(|e| e.repeat_seq.len() == bp as usize)
        .filter(|e| e.branch_decomps.get(b_idx).is_some_and(Option::is_some))
        .filter_map(|e| {
            let q = Some(e.repeat_qual.as_slice());
            decompose_slice_for_branch(locus, b_idx, &e.repeat_seq, q, scratch)
        })
        // A group must hold the length in whole units, not a read error's partial unit.
        .filter(|d| d.allele_bp == bp && mc_gap(locus, d) == 0)
        .map(|d| d.motif_counts)
        .collect();
    if let Some((x, y)) = two_groups(&vectors, p) {
        (a.motif_counts, b.motif_counts) = (x, y);
    }
}

/// The two largest groups of equal vectors when each holds `min_reads` and `min_share` of
/// `vectors` and a third is smaller than the second (else the split is noise), largest first.
fn two_groups(vectors: &[Vec<u32>], p: &McSplitParams) -> Option<(Vec<u32>, Vec<u32>)> {
    let mut groups: BTreeMap<&[u32], usize> = BTreeMap::new();
    for v in vectors {
        *groups.entry(v.as_slice()).or_default() += 1;
    }
    let mut ranked: Vec<(&[u32], usize)> = groups.into_iter().collect();
    // Stable: equal sizes stay in vector order, so the pick is deterministic.
    ranked.sort_by_key(|g| std::cmp::Reverse(g.1));
    let (first, second) = (ranked.first()?, ranked.get(1)?);
    let third = ranked.get(2).map_or(0, |g| g.1);
    let share = usize_to_f64(second.1) / usize_to_f64(vectors.len());
    (second.1 >= p.min_reads && share >= p.min_share && third < second.1)
        .then(|| (first.0.to_vec(), second.0.to_vec()))
}

#[cfg(test)]
mod tests {
    use super::{McSplitParams, two_groups};

    fn reads(groups: &[(&[u32], usize)]) -> Vec<Vec<u32>> {
        let each = groups
            .iter()
            .map(|&(v, n)| std::iter::repeat_n(v.to_vec(), n));
        each.flatten().collect()
    }

    #[test]
    fn two_balanced_groups_split() {
        let p = McSplitParams::DEFAULT;
        let v = reads(&[(&[2, 12, 2], 9), (&[5, 10, 1], 7), (&[2, 13, 1], 1)]);
        assert_eq!(two_groups(&v, &p), Some((vec![2, 12, 2], vec![5, 10, 1])));
    }

    #[test]
    fn read_error_groups_stay_one_allele() {
        let p = McSplitParams::DEFAULT;
        // A homozygote with errors: a 3-read group is 3/23 of the reads.
        let v = reads(&[(&[2, 12, 2], 18), (&[2, 13, 1], 3), (&[3, 11, 2], 2)]);
        assert_eq!(two_groups(&v, &p), None);
        // Too few reads, however balanced.
        assert_eq!(two_groups(&reads(&[(&[1, 2], 2), (&[2, 1], 2)]), &p), None);
        // A third group as large as the second: no diploid split.
        let v = reads(&[(&[1, 2], 6), (&[2, 1], 4), (&[0, 3], 4)]);
        assert_eq!(two_groups(&v, &p), None);
        assert_eq!(two_groups(&reads(&[(&[1, 2], 9)]), &p), None);
    }
}
