//! Splitting the sample's pure-pair pool among loci by their per-motif weights.

use std::collections::BTreeMap;

use crate::catalog::LocusSpec;
use std::collections::BTreeSet;

use crate::degenerate::{Families, mix_family};
use crate::genotype::GlobalIrrPool;
use crate::genotype::types::RawReadRecord;
use crate::num::{f64_to_u32_clamped, u32_to_f64};

type LocalPairs = BTreeMap<Vec<u8>, BTreeSet<Vec<u8>>>;

/// The pool label of a pure read whose best motif is `motif`: the catalogue family (`fams`) it is
/// a codon mix of ([`mix_family`], the rule io's pool uses), else `motif` itself.
pub(super) fn read_label(seq: &[u8], motif: &[u8], fams: &Families, min_extra: usize) -> Vec<u8> {
    let it = fams.iter().map(|(l, m)| (l.as_slice(), m));
    mix_family(seq, motif, it, min_extra).map_or_else(|| motif.to_vec(), |(l, _)| l.to_vec())
}

/// A locus's local pure pairs (motif -> qnames) under their mates' pool labels: a family when a
/// mate is a mix of it and no mate is a mix of another (io's `pair_motif`), else the motif.
pub(super) fn relabel_local_pairs(
    locals: LocalPairs,
    reads: &[RawReadRecord],
    fams: &Families,
    min_extra: usize,
) -> LocalPairs {
    if fams.is_empty() || locals.is_empty() {
        return locals;
    }
    let wanted: BTreeSet<&[u8]> = locals.values().flatten().map(Vec::as_slice).collect();
    let mut seqs: BTreeMap<&[u8], Vec<&[u8]>> = BTreeMap::new();
    for r in reads {
        let primary = !r.is_secondary() && !r.is_supplementary();
        if primary && wanted.contains(r.qname.as_slice()) {
            seqs.entry(r.qname.as_slice()).or_default().push(&r.seq);
        }
    }
    let mut out = LocalPairs::new();
    for (motif, qnames) in locals {
        for q in qnames {
            let mut labels: BTreeSet<Vec<u8>> = seqs
                .get(q.as_slice())
                .into_iter()
                .flatten()
                .map(|s| read_label(s, &motif, fams, min_extra))
                .filter(|l| *l != motif)
                .collect();
            let label = if labels.len() == 1 {
                labels.pop_first()
            } else {
                None
            };
            out.entry(label.unwrap_or_else(|| motif.clone()))
                .or_default()
                .insert(q);
        }
    }
    out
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

/// A family label in the `pool` no locus's own reads claim (an `ATXN2`-like `CAG` expansion
/// whose one `CAA` no anchored mate covers) goes to its members' loci: each weighs under it the
/// sum of its weights on the family's members (the pre-ws-8a rule, now only for orphans).
pub(super) fn claim_orphan_families(
    fams: &Families,
    pool: &GlobalIrrPool,
    weights: &mut [BTreeMap<Vec<u8>, f64>],
) {
    for (label, members) in fams {
        let pooled = pool.counts_by_motif.get(label).is_some_and(|&c| c > 0);
        if !pooled || weights.iter().any(|w| w.contains_key(label)) {
            continue;
        }
        for w in weights.iter_mut() {
            let sum: f64 = members.iter().filter_map(|m| w.get(m)).sum();
            if sum > 0.0 {
                w.insert(label.clone(), sum);
            }
        }
    }
}

/// Each locus's share cut to its source cap (`caps`, pairs; `None`: no cap), its motifs in
/// proportion; the pairs cut stay unassigned (they came from no catalogue locus that can hold them).
pub(super) fn cap_allocs(
    mut allocs: Vec<BTreeMap<Vec<u8>, u32>>,
    caps: &[Option<f64>],
    backgrounds: &[Option<f64>],
) -> Vec<BTreeMap<Vec<u8>, u32>> {
    for ((alloc, cap), background) in allocs.iter_mut().zip(caps).zip(backgrounds) {
        let total: u32 = alloc.values().sum();
        // Capture: a share above the background is the locus's even without anchored IRRs.
        let t = u32_to_f64(total);
        let above = background.filter(|&b| t > b).map_or(0.0, |_| t);
        let Some(cap) = cap
            .map(|c| f64_to_u32_clamped(c.max(above).floor()))
            .filter(|&c| c < total)
        else {
            continue;
        };
        let motifs: Vec<Vec<u8>> = alloc.keys().cloned().collect();
        let shares: Vec<(usize, f64)> = (alloc.values().enumerate())
            .map(|(i, &c)| (i, u32_to_f64(c) / u32_to_f64(total)))
            .collect();
        let kept = apportion_counts(cap, &shares);
        *alloc = kept
            .into_iter()
            .map(|(i, c)| (motifs[i].clone(), c))
            .collect();
    }
    allocs
}

/// With a diagnostic hook: one line per locus holding a pool share (its weights and its pairs).
pub(super) fn dbg_allocs<'a>(
    loci: impl Iterator<Item = &'a LocusSpec>,
    weights: &[BTreeMap<Vec<u8>, f64>],
    allocs: &[BTreeMap<Vec<u8>, u32>],
) {
    if !crate::phase::dbg_enabled() {
        return;
    }
    let txt = |m: &Vec<u8>| String::from_utf8_lossy(m).into_owned();
    for ((locus, w), a) in loci.zip(weights).zip(allocs) {
        if a.is_empty() {
            continue;
        }
        let w: Vec<String> = w
            .iter()
            .map(|(m, x)| format!("{}:{x:.1}", txt(m)))
            .collect();
        let a: Vec<String> = a.iter().map(|(m, c)| format!("{}:{c}", txt(m))).collect();
        crate::phase::dbg(|| {
            format!(
                "pool_share locus={} w={} pairs={}",
                locus.id,
                w.join(","),
                a.join(",")
            )
        });
    }
}

#[cfg(test)]
mod tests {
    use std::collections::{BTreeMap, BTreeSet};

    use super::{cap_allocs, claim_orphan_families, read_label, relabel_local_pairs};
    use crate::degenerate::catalogue_families;
    use crate::genotype::types::RawReadRecord;

    fn fams() -> crate::degenerate::Families {
        let cat = concat!(
            "chr4\t3074876\t3074933\tID=HTT;MOTIFS=CAG;STRUC=(CAG)n\n",
            "chr6\t16327634\t16327723\tID=ATXN1;MOTIFS=CAR;STRUC=(CAR)n\n",
            "chr22\t19766762\t19766807\tID=TBX1;MOTIFS=GCN;STRUC=(GCN)n\n",
        );
        let loci = crate::catalog::parse_trgt_catalog(cat).unwrap_or_default();
        assert_eq!(loci.len(), 3);
        catalogue_families(&loci)
    }

    /// A pool label is what the read itself is: a `GCN` codon mix is `CNG` (claimed by the
    /// polyalanine loci), a pure `CAG` read with an error stays `AGC` (HTT's), and `TBP`-like `CAA`
    /// interruptions make `ANC` (ws-8a: `GCN` pairs no longer reach HTT through `CNG`).
    #[test]
    fn a_read_takes_the_label_its_bases_support() {
        let f = fams();
        let mix = b"GCAGCCGCGGCTGCAGCC".repeat(8);
        assert_eq!(read_label(&mix, b"AGC", &f, 3), b"CNG");
        let mut cag = b"CAG".repeat(50);
        cag[61] = b'C';
        assert_eq!(read_label(&cag, b"AGC", &f, 3), b"AGC");
        let tbp = [b"CAG".repeat(4), b"CAA".to_vec()].concat().repeat(10);
        assert_eq!(read_label(&tbp, b"AGC", &f, 3), b"ANC");
    }

    /// A local pair moves to its mix mate's family; a pure pair keeps its motif.
    #[test]
    fn local_pairs_follow_their_mates() {
        let rec = |q: &str, seq: Vec<u8>| RawReadRecord {
            qname: q.as_bytes().to_vec(),
            seq,
            ..RawReadRecord::default()
        };
        let mix = b"GCAGCCGCGGCTGCAGCC".repeat(8);
        let cag = b"CAG".repeat(50);
        let reads = [
            rec("mix", mix),
            rec("mix", cag.clone()),
            rec("pure", cag.clone()),
            rec("pure", cag),
        ];
        let qs = BTreeSet::from([b"mix".to_vec(), b"pure".to_vec()]);
        let out = relabel_local_pairs(BTreeMap::from([(b"AGC".to_vec(), qs)]), &reads, &fams(), 3);
        let want = |q: &str| BTreeSet::from([q.as_bytes().to_vec()]);
        assert_eq!(out.get(b"CNG".as_slice()), Some(&want("mix")));
        assert_eq!(out.get(b"AGC".as_slice()), Some(&want("pure")));
    }

    /// A capped share keeps its motif proportions; an uncapped or under-cap one is untouched.
    #[test]
    fn caps_cut_a_share_and_drop_the_rest() {
        let a = BTreeMap::from([(b"AGC".to_vec(), 30), (b"CNG".to_vec(), 10)]);
        let out = cap_allocs(
            vec![a.clone(), a.clone(), a.clone()],
            &[Some(8.5), None, Some(99.0)],
            &[None; 3],
        );
        assert_eq!(
            out[0],
            BTreeMap::from([(b"AGC".to_vec(), 6), (b"CNG".to_vec(), 2)])
        );
        assert_eq!(out[1], a);
        assert_eq!(out[2], a);
    }

    /// Capture: a share above the background stays whole however low its anchored cap; one at
    /// the background is capped.
    #[test]
    fn capture_background_lifts_the_cap() {
        let a = BTreeMap::from([(b"CCCCGG".to_vec(), 9)]);
        let low = BTreeMap::from([(b"CCCCGG".to_vec(), 2)]);
        let out = cap_allocs(vec![a, low], &[Some(0.2), Some(0.2)], &[Some(2.0); 2]);
        assert_eq!(out[0], BTreeMap::from([(b"CCCCGG".to_vec(), 9)]));
        assert_eq!(out[1].values().sum::<u32>(), 0);
    }

    /// An `ANC` pair no locus's reads claim goes to the `CAG` locus by its `AGC` weight; once a
    /// locus claims `ANC` itself (`ATXN1`), the `CAG` locus does not (HTT stays off `CNG`).
    #[test]
    fn orphan_family_pairs_go_to_member_loci() {
        let pool = crate::genotype::GlobalIrrPool {
            counts_by_motif: BTreeMap::from([(b"ANC".to_vec(), 6)]),
            capture_efficiency: 1.0,
        };
        let mut w = vec![BTreeMap::from([(b"AGC".to_vec(), 3.0)]), BTreeMap::new()];
        claim_orphan_families(&fams(), &pool, &mut w);
        assert_eq!(w[0].get(b"ANC".as_slice()), Some(&3.0));
        let mut w = vec![
            BTreeMap::from([(b"AGC".to_vec(), 3.0)]),
            BTreeMap::from([(b"ANC".to_vec(), 1.0)]),
        ];
        claim_orphan_families(&fams(), &pool, &mut w);
        assert_eq!(w[0].get(b"ANC".as_slice()), None);
    }
}
