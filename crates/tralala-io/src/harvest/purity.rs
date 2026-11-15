//! Read repeat-purity scoring against the catalog motif table (`IRR` detection).

use tralala_core::num::usize_to_f64;
use tralala_core::seq::{base_to_2bit, for_each_canonical_kmer};

use crate::harvest::sink::{
    ANCHOR_IRR_MIN_PURITY, CatalogMotifTable, PURE_IRR_MIN_PURITY, VNTR_KMER_LEN,
};

/// Evaluates best repeat purity of `seq` across cyclic `STR` motifs and `VNTR` 12-mer dimers.
///
/// Exact for any result `>= 0.80`; motifs that provably cannot reach `0.80` are skipped, so a
/// lower purity may be under-reported or `None` (every caller rejects `< 0.80` anyway).
#[must_use]
pub fn best_catalog_motif_purity<'a>(
    seq: &[u8],
    motif_table: &'a CatalogMotifTable,
) -> Option<(&'a [u8], f64)> {
    if seq.len() < 24 {
        return None;
    }
    let denom = usize_to_f64(seq.len());
    let mut best: Option<(&'a [u8], f64)> = None;
    let bounds = period_hit_bounds(seq);

    for (canon, fwd, rev) in &motif_table.cyclic_motifs {
        if bounds
            .get(fwd.len())
            .is_some_and(|&ub| usize_to_f64(ub) / denom < ANCHOR_IRR_MIN_PURITY)
        {
            continue;
        }
        let pur = cyclic_purity(seq, fwd, denom).max(cyclic_purity(seq, rev, denom));
        if best.is_none_or(|(_, b)| pur > b) {
            best = Some((canon.as_slice(), pur));
        }
    }
    // Union coverage bounds every entry's coverage, so one walk rejects all entries exactly.
    if best.is_none_or(|(_, b)| b < PURE_IRR_MIN_PURITY)
        && (motif_table.vntr_entries.len() < 2
            || vntr_12mer_coverage(seq, &motif_table.vntr_union) >= ANCHOR_IRR_MIN_PURITY)
    {
        for entry in &motif_table.vntr_entries {
            let cov = vntr_12mer_coverage(seq, &entry.kmers12);
            if cov >= ANCHOR_IRR_MIN_PURITY && best.is_none_or(|(_, b)| cov > b) {
                best = Some((entry.canon_motif.as_slice(), cov));
            }
        }
    }
    best
}

/// Per period `p`: summed max `ACGT` count per residue class `i mod p`, an upper bound on the hit
/// count of any period-`p` motif in [`cyclic_purity`] (`usize::MAX` = no bound for that length).
fn period_hit_bounds(seq: &[u8]) -> [usize; VNTR_KMER_LEN + 1] {
    let mut out = [usize::MAX; VNTR_KMER_LEN + 1];
    let mut cnt = [[0_usize; 4]; VNTR_KMER_LEN];
    for (p, slot) in out.iter_mut().enumerate().skip(1) {
        cnt[..p].iter_mut().for_each(|c| *c = [0; 4]);
        for (i, &b) in seq.iter().enumerate() {
            if let Some(k) = base_to_2bit(b) {
                cnt[i % p][usize::from(k)] += 1;
            }
        }
        *slot = cnt[..p].iter().filter_map(|c| c.iter().max()).sum();
    }
    out
}

fn cyclic_purity(seq: &[u8], motif: &[u8], denom: f64) -> f64 {
    let m = motif.len();
    if m == 0 {
        return 0.0;
    }
    let mut best_hits = 0_usize;
    for phase in 0..m {
        let mut hits = 0_usize;
        for (i, &b) in seq.iter().enumerate() {
            if b == motif[(i + phase) % m] {
                hits += 1;
            }
        }
        best_hits = best_hits.max(hits);
    }
    usize_to_f64(best_hits) / denom
}

fn vntr_12mer_coverage(seq: &[u8], kmers12: &[u32]) -> f64 {
    if seq.len() < VNTR_KMER_LEN || kmers12.is_empty() {
        return 0.0;
    }
    let mut covered_until = 0_usize;
    let mut covered_bases = 0_usize;
    for_each_canonical_kmer(seq, VNTR_KMER_LEN, |start, kmer, _| {
        if let Ok(k32) = u32::try_from(kmer)
            && kmers12.binary_search(&k32).is_ok()
        {
            let end = start + VNTR_KMER_LEN;
            covered_bases += end - start.max(covered_until);
            covered_until = end;
        }
    });
    usize_to_f64(covered_bases) / usize_to_f64(seq.len())
}

#[cfg(test)]
mod tests {
    use tralala_core::rng::RngStream;
    use tralala_core::seq::{canonical_motif, revcomp_bytes};

    use super::*;

    fn unfiltered_best(seq: &[u8], table: &CatalogMotifTable) -> Option<(Vec<u8>, f64)> {
        let denom = usize_to_f64(seq.len());
        let mut best: Option<(Vec<u8>, f64)> = None;
        for (canon, fwd, rev) in &table.cyclic_motifs {
            let pur = cyclic_purity(seq, fwd, denom).max(cyclic_purity(seq, rev, denom));
            if best.as_ref().is_none_or(|(_, b)| pur > *b) {
                best = Some((canon.clone(), pur));
            }
        }
        best
    }

    #[test]
    fn period_bound_prefilter_is_exact_at_or_above_anchor_purity() {
        let motifs: [&[u8]; 6] = [b"A", b"AC", b"CAG", b"AAAG", b"ATTCT", b"GGGGCC"];
        let cyclic_motifs = motifs
            .iter()
            .map(|m| (canonical_motif(m), m.to_vec(), revcomp_bytes(m)))
            .collect();
        let table = CatalogMotifTable {
            cyclic_motifs,
            vntr_entries: Vec::new(),
            vntr_union: Vec::new(),
        };
        let mut rng = RngStream::new(7, "PURITY_PREFILTER");
        for trial in 0..600_usize {
            let motif = motifs[trial % motifs.len()];
            // Mix of pure, noisy and random reads so purities straddle the 0.80 cutoff.
            let noise = [0_u64, 5, 12, 20, 35, 100][trial % 6];
            let seq: Vec<u8> = (0..150)
                .map(|i| {
                    if rng.below(100) < noise {
                        b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)]
                    } else {
                        motif[i % motif.len()]
                    }
                })
                .collect();
            let fast = best_catalog_motif_purity(&seq, &table).map(|(c, p)| (c.to_vec(), p));
            let slow = unfiltered_best(&seq, &table);
            match &slow {
                Some((_, p)) if *p >= ANCHOR_IRR_MIN_PURITY => assert_eq!(fast, slow),
                _ => assert!(fast.is_none_or(|(_, p)| p < ANCHOR_IRR_MIN_PURITY)),
            }
        }
    }

    fn random_bases(rng: &mut RngStream, n: usize) -> Vec<u8> {
        (0..n)
            .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
            .collect()
    }

    fn vntr_entry(unit: &[u8]) -> crate::harvest::sink::VntrKmerEntry {
        let mut kmers12 = Vec::new();
        for_each_canonical_kmer(&unit.repeat(3), VNTR_KMER_LEN, |_, k, _| {
            kmers12.extend(u32::try_from(k).ok());
        });
        kmers12.sort_unstable();
        kmers12.dedup();
        crate::harvest::sink::VntrKmerEntry {
            canon_motif: unit.to_vec(),
            kmers12,
        }
    }

    #[test]
    fn vntr_union_gate_is_exact_across_multiple_entries() {
        let mut rng = RngStream::new(11, "PURITY_VNTR_UNION");
        let units: Vec<Vec<u8>> = (0..5).map(|i| random_bases(&mut rng, 30 + 7 * i)).collect();
        let vntr_entries: Vec<_> = units.iter().map(|u| vntr_entry(u)).collect();
        let mut vntr_union: Vec<u32> = vntr_entries
            .iter()
            .flat_map(|e| e.kmers12.clone())
            .collect();
        vntr_union.sort_unstable();
        vntr_union.dedup();
        let table = CatalogMotifTable {
            cyclic_motifs: Vec::new(),
            vntr_entries,
            vntr_union,
        };
        let mut gated_hits = 0_usize;
        for trial in 0..600_usize {
            let (a, b) = (&units[trial % 5], &units[trial % 7 % 5]);
            // Pure, chimeric (union passes, entries may not), noisy and random reads.
            let split = [150, 120, 90, 75][trial % 4];
            let mut seq: Vec<u8> = a.iter().cycle().take(split).copied().collect();
            seq.extend(b.iter().cycle().take(150 - split));
            for _ in 0..[0, 2, 6, 150][trial % 9 % 4] {
                let i = usize::try_from(rng.below(150)).unwrap_or(0);
                seq[i] = b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)];
            }
            let fast = best_catalog_motif_purity(&seq, &table).map(|(c, p)| (c.to_vec(), p));
            let mut slow: Option<(Vec<u8>, f64)> = None;
            for e in &table.vntr_entries {
                let cov = vntr_12mer_coverage(&seq, &e.kmers12);
                if cov >= ANCHOR_IRR_MIN_PURITY && slow.as_ref().is_none_or(|(_, b)| cov > *b) {
                    slow = Some((e.canon_motif.clone(), cov));
                }
            }
            gated_hits += usize::from(slow.is_some());
            assert_eq!(fast, slow);
        }
        assert!(gated_hits > 50 && gated_hits < 550, "{gated_hits}");
    }
}
