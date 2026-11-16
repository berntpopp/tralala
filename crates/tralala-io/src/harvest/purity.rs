//! Read repeat-purity scoring against the catalog motif table (`IRR` detection).

use rayon::prelude::*;
use tralala_core::num::usize_to_f64;
use tralala_core::seq::{base_to_2bit, for_each_canonical_kmer};

use crate::bam::BamRecord;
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
    let counts = ResidueCounts::new(seq);

    for (canon, fwd, rev) in &motif_table.cyclic_motifs {
        if counts
            .hit_bound(fwd.len())
            .is_some_and(|ub| usize_to_f64(ub) / denom < ANCHOR_IRR_MIN_PURITY)
        {
            continue;
        }
        let hits = counts
            .cyclic_hits(seq, fwd)
            .max(counts.cyclic_hits(seq, rev));
        let pur = usize_to_f64(hits) / denom;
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

/// Best purity of an `IRR`-eligible read: primary, paired, not `QC`-fail, not duplex-negative.
/// No `0x400` skip: markdup cannot tell PCR copies of in-repeat pairs (degenerate placements).
pub(crate) fn irr_read_purity(rec: &BamRecord, motif_table: &CatalogMotifTable) -> Option<f64> {
    if (rec.flag & (0x100 | 0x200 | 0x800)) != 0
        || (rec.flag & 0x1) == 0
        || rec.duplex_code() == Some(-1)
    {
        return None;
    }
    best_catalog_motif_purity(&rec.seq, motif_table).map(|(_, pur)| pur)
}

/// [`irr_read_purity`] of every record, scored on the current `rayon` pool, in input order.
pub(crate) fn irr_read_purities(
    recs: &[BamRecord],
    motif_table: &CatalogMotifTable,
) -> Vec<Option<f64>> {
    recs.par_iter()
        .map(|rec| irr_read_purity(rec, motif_table))
        .collect()
}

/// Byte class: `0..4` = exact `ACGT`, `4..8` = the other bytes [`base_to_2bit`] folds onto them.
fn byte_class(b: u8) -> Option<usize> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => base_to_2bit(b).map(|k| 4 + usize::from(k)),
    }
}

/// First row of period `p` in [`ResidueCounts::rows`] (`p >= 1`): `1 + 2 + .. + (p - 1)`.
const fn row_start(p: usize) -> usize {
    (p * (p - 1)) >> 1
}

const RESIDUE_ROWS: usize = row_start(VNTR_KMER_LEN + 1);

/// Per period `p <= 12` and residue class `i mod p`, byte-class counts of one read, so a
/// period-`p` motif's hits at any phase cost `p` table lookups instead of a walk of the read.
struct ResidueCounts {
    /// Row `row_start(p) + r` holds residue class `r` of period `p`.
    rows: [[u32; 8]; RESIDUE_ROWS],
}

impl ResidueCounts {
    fn new(seq: &[u8]) -> Self {
        let mut rows = [[0_u32; 8]; RESIDUE_ROWS];
        for p in 1..=VNTR_KMER_LEN {
            let block = &mut rows[row_start(p)..row_start(p + 1)];
            for chunk in seq.chunks(p) {
                for (row, &b) in block.iter_mut().zip(chunk) {
                    if let Some(k) = byte_class(b) {
                        row[k] += 1;
                    }
                }
            }
        }
        Self { rows }
    }

    fn block(&self, p: usize) -> &[[u32; 8]] {
        &self.rows[row_start(p)..row_start(p + 1)]
    }

    /// Summed max `ACGT` count per residue class `i mod p`: an upper bound on the hits of any
    /// period-`p` motif in [`Self::cyclic_hits`] (`None` = no bound for that length).
    fn hit_bound(&self, p: usize) -> Option<usize> {
        if p == 0 || p > VNTR_KMER_LEN {
            return None;
        }
        let per_row = |c: &[u32; 8]| (0..4).map(|k| c[k] + c[k + 4]).max().unwrap_or(0);
        usize::try_from(self.block(p).iter().map(per_row).sum::<u32>()).ok()
    }

    /// Best-phase count of `seq[i] == motif[(i + phase) % m]` (exact byte equality).
    fn cyclic_hits(&self, seq: &[u8], motif: &[u8]) -> usize {
        let m = motif.len();
        let mut classes = [0_usize; VNTR_KMER_LEN];
        let table_ok = (1..=VNTR_KMER_LEN).contains(&m)
            && motif.iter().zip(&mut classes).all(|(&b, slot)| {
                // Only exact `ACGT` bytes: their class counts exactly the equal read bytes.
                byte_class(b)
                    .filter(|&k| k < 4)
                    .map(|k| *slot = k)
                    .is_some()
            });
        if !table_ok {
            return cyclic_hits_scan(seq, motif);
        }
        let block = self.block(m);
        let phase_hits = |phase: usize| -> u32 {
            let cls = classes[phase..m].iter().chain(&classes[..phase]);
            block.iter().zip(cls).map(|(row, &k)| row[k]).sum()
        };
        (0..m)
            .map(phase_hits)
            .max()
            .and_then(|h| usize::try_from(h).ok())
            .unwrap_or(0)
    }
}

/// Best-phase hit count by walking the read, for motifs the residue table cannot score.
fn cyclic_hits_scan(seq: &[u8], motif: &[u8]) -> usize {
    (0..motif.len())
        .map(|phase| {
            let unit = motif.iter().cycle().skip(phase);
            seq.iter().zip(unit).filter(|(a, b)| a == b).count()
        })
        .max()
        .unwrap_or(0)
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

    /// Pre-`ResidueCounts` reference kernels (`14a97f6`), kept verbatim for equivalence tests.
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

    fn reference_best(seq: &[u8], table: &CatalogMotifTable) -> Option<(Vec<u8>, f64)> {
        if seq.len() < 24 {
            return None;
        }
        let denom = usize_to_f64(seq.len());
        let mut best: Option<(Vec<u8>, f64)> = None;
        let bounds = period_hit_bounds(seq);
        for (canon, fwd, rev) in &table.cyclic_motifs {
            if bounds
                .get(fwd.len())
                .is_some_and(|&ub| usize_to_f64(ub) / denom < ANCHOR_IRR_MIN_PURITY)
            {
                continue;
            }
            let pur = cyclic_purity(seq, fwd, denom).max(cyclic_purity(seq, rev, denom));
            if best.as_ref().is_none_or(|(_, b)| pur > *b) {
                best = Some((canon.clone(), pur));
            }
        }
        best
    }

    #[test]
    fn residue_table_matches_reference_kernel_bit_for_bit() {
        // Includes non-ACGT motif bytes (`N`, lowercase) and a 13 bp motif: the scan fallback.
        let motifs: [&[u8]; 10] = [
            b"A",
            b"AC",
            b"CAG",
            b"GCN",
            b"AAAG",
            b"ATTCT",
            b"GGGGCC",
            b"AAGGGc",
            b"GGCCTGGCGTCC",
            b"AAAAAAAAAAAAG",
        ];
        let cyclic_motifs = motifs
            .iter()
            .map(|m| (m.to_vec(), m.to_vec(), revcomp_bytes(m)))
            .collect();
        let table = CatalogMotifTable {
            cyclic_motifs,
            ..CatalogMotifTable::default()
        };
        let alphabet = b"ACGTACGTACGTNacgtuU";
        let mut rng = RngStream::new(19, "PURITY_RESIDUE_TABLE");
        let mut passing = 0_usize;
        for trial in 0..3_000_usize {
            let motif = motifs[trial % motifs.len()];
            let len = [24, 37, 100, 150, 151, 250][trial % 6];
            let noise = [0_u64, 3, 10, 20, 40, 100][trial % 7 % 6];
            let seq: Vec<u8> = (0..len)
                .map(|i| {
                    if rng.below(100) < noise {
                        alphabet[usize::try_from(rng.below(19)).unwrap_or(0)]
                    } else {
                        motif[i % motif.len()]
                    }
                })
                .collect();
            let fast = best_catalog_motif_purity(&seq, &table).map(|(c, p)| (c.to_vec(), p));
            let slow = reference_best(&seq, &table);
            passing += usize::from(slow.as_ref().is_some_and(|s| s.1 >= ANCHOR_IRR_MIN_PURITY));
            assert_eq!(
                fast.map(|(c, p)| (c, p.to_bits())),
                slow.map(|(c, p)| (c, p.to_bits()))
            );
        }
        assert!(passing > 300 && passing < 2_700, "{passing}");
    }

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
