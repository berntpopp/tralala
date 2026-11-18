//! Splitting the sample's pure-pair pool among loci by their per-motif weights.

use std::collections::BTreeMap;

use crate::catalog::LocusSpec;
use crate::degenerate::{Families, add_family_weights, catalogue_families};
use crate::genotype::GlobalIrrPool;
use crate::num::{f64_to_u32_clamped, u32_to_f64};

/// Every degenerate family of `loci` ([`catalogue_families`]), and each locus's `weights` under
/// every family label: the sum of its weights on that family's member motifs. A pure `CAG` locus
/// (`HTT`, `TBP`) thus claims the `CNG`/`ANC` pairs its own reads were relabelled into, in
/// proportion to its `AGC` weight, like the family loci (WS-7V2 review).
pub(super) fn add_catalogue_family_weights<'a>(
    loci: impl IntoIterator<Item = &'a LocusSpec>,
    weights: &mut [BTreeMap<Vec<u8>, f64>],
) -> Families {
    let families = catalogue_families(loci);
    for w in weights {
        add_family_weights(&families, w);
    }
    families
}

pub(super) fn partition_pool_by_weights(
    pool: &GlobalIrrPool,
    per_locus_weights: &[BTreeMap<Vec<u8>, f64>],
) -> Vec<BTreeMap<Vec<u8>, u32>> {
    let n = per_locus_weights.len();
    let mut out = vec![BTreeMap::new(); n];
    for (motif, &total_cnt) in &pool.counts_by_motif {
        if total_cnt == 0 {
            continue;
        }
        let sum_w: f64 = per_locus_weights
            .iter()
            .filter_map(|m| m.get(motif).copied())
            .sum();
        if sum_w <= 0.0 {
            continue;
        }
        let shares: Vec<(usize, f64)> = per_locus_weights
            .iter()
            .enumerate()
            .filter_map(|(i, m)| m.get(motif).filter(|&&w| w > 0.0).map(|&w| (i, w / sum_w)))
            .collect();
        for (i, c) in apportion_counts(total_cnt, &shares) {
            out[i].insert(motif.clone(), c);
        }
    }
    out
}

/// Largest-remainder split of `total` by `shares` (fractions summing to 1): the parts sum to
/// `total` exactly, so a shared `IRR` is neither duplicated nor dropped by rounding.
pub(super) fn apportion_counts(total: u32, shares: &[(usize, f64)]) -> Vec<(usize, u32)> {
    let mut parts: Vec<(usize, u32, f64)> = shares
        .iter()
        .map(|&(i, s)| {
            let exact = u32_to_f64(total) * s;
            let floor = f64_to_u32_clamped(exact.floor());
            (i, floor, exact - u32_to_f64(floor))
        })
        .collect();
    let assigned: u32 = parts.iter().map(|p| p.1).sum();
    let mut order: Vec<usize> = (0..parts.len()).collect();
    order.sort_by(|&a, &b| parts[b].2.total_cmp(&parts[a].2).then(a.cmp(&b)));
    for &k in order
        .iter()
        .take(usize::try_from(total.saturating_sub(assigned)).unwrap_or(0))
    {
        parts[k].1 += 1;
    }
    parts
        .into_iter()
        .filter(|p| p.1 > 0)
        .map(|(i, c, _)| (i, c))
        .collect()
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

    use super::{add_catalogue_family_weights, partition_pool_by_weights};
    use crate::genotype::GlobalIrrPool;

    /// A pure `CAG` locus with anchored `AGC` reads gets back its relabelled pairs: `CNG` (three
    /// middle-slot errors) and `ANC` (`TBP`'s `CAA` interruptions), not the normal polyalanine
    /// or `ATXN1`-like locus holding one stray family read.
    #[test]
    fn pure_locus_claims_its_relabelled_family_pairs() {
        let cat = concat!(
            "chr4\t3074876\t3074933\tID=HTT;MOTIFS=CAG;STRUC=(CAG)n\n",
            "chr6\t16327634\t16327723\tID=ATXN1;MOTIFS=CAR;STRUC=(CAR)n\n",
            "chr22\t19766762\t19766807\tID=TBX1;MOTIFS=GCN;STRUC=(GCN)n\n",
        );
        let loci = crate::catalog::parse_trgt_catalog(cat).unwrap_or_default();
        assert_eq!(loci.len(), 3);
        let w = |m: &[u8], x: f64| BTreeMap::from([(m.to_vec(), x)]);
        let mut weights = vec![w(b"AGC", 20.0), w(b"AAC", 1.0), w(b"CCG", 1.0)];
        let fams = add_catalogue_family_weights(&loci, &mut weights);
        assert_eq!(
            fams.keys().cloned().collect::<Vec<_>>(),
            [b"ANC".to_vec(), b"CNG".to_vec()]
        );
        let pool = GlobalIrrPool {
            counts_by_motif: BTreeMap::from([(b"CNG".to_vec(), 6), (b"ANC".to_vec(), 8)]),
            capture_efficiency: 1.0,
        };
        let alloc = partition_pool_by_weights(&pool, &weights);
        assert_eq!(alloc[0].get(b"CNG".as_slice()), Some(&6), "{alloc:?}");
        assert_eq!(alloc[0].get(b"ANC".as_slice()), Some(&8), "{alloc:?}");
    }
}
