use tralala_core::rng::RngStream;
use tralala_core::seq::{canonical_motif, for_each_canonical_kmer, revcomp_bytes};

use super::*;
use crate::harvest::motif_table::kmer12_bitset;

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
    let cyclic_motifs: Vec<_> = motifs
        .iter()
        .map(|m| (m.to_vec(), m.to_vec(), revcomp_bytes(m)))
        .collect();
    let table = CatalogMotifTable {
        cyclic_period_mask: cyclic_period_mask(&cyclic_motifs),
        cyclic_by_period: compile_cyclic_by_period(&cyclic_motifs),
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
        assert_exact_at_or_above_anchor(fast, slow);
    }
    assert!(passing > 300 && passing < 2_700, "{passing}");
}

/// Bit-identical when the reference reaches `0.80`; otherwise the fast result stays below.
fn assert_exact_at_or_above_anchor(fast: Option<(Vec<u8>, f64)>, slow: Option<(Vec<u8>, f64)>) {
    if slow.as_ref().is_some_and(|s| s.1 >= ANCHOR_IRR_MIN_PURITY) {
        assert_eq!(
            fast.map(|(c, p)| (c, p.to_bits())),
            slow.map(|(c, p)| (c, p.to_bits()))
        );
    } else {
        assert!(
            fast.as_ref()
                .is_none_or(|(_, p)| *p < ANCHOR_IRR_MIN_PURITY),
            "{fast:?} {slow:?}"
        );
    }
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
    let cyclic_motifs: Vec<_> = motifs
        .iter()
        .map(|m| (canonical_motif(m), m.to_vec(), revcomp_bytes(m)))
        .collect();
    let table = CatalogMotifTable {
        cyclic_period_mask: cyclic_period_mask(&cyclic_motifs),
        cyclic_by_period: compile_cyclic_by_period(&cyclic_motifs),
        cyclic_motifs,
        ..CatalogMotifTable::default()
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

/// `b574e93` `vntr_12mer_coverage`, kept verbatim for equivalence tests.
fn old_coverage(seq: &[u8], kmers12: &[u32]) -> f64 {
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

/// Independent scan-based `best_catalog_motif_purity` oracle (sorted-`Vec` union).
fn old_best(seq: &[u8], table: &CatalogMotifTable, union: &[u32]) -> Option<(Vec<u8>, f64)> {
    if seq.len() < 24 {
        return None;
    }
    let denom = usize_to_f64(seq.len());
    let mut best: Option<(&[u8], f64)> = None;
    let bounds = period_hit_bounds(seq);
    for (canon, fwd, rev) in &table.cyclic_motifs {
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
    if best.is_none_or(|(_, b)| b < table.pure_irr.min_purity)
        && (table.vntr_entries.len() < 2 || old_coverage(seq, union) >= ANCHOR_IRR_MIN_PURITY)
    {
        for entry in &table.vntr_entries {
            let cov = old_coverage(seq, &entry.kmers12);
            if cov >= ANCHOR_IRR_MIN_PURITY && best.is_none_or(|(_, b)| cov > b) {
                best = Some((entry.canon_motif.as_slice(), cov));
            }
        }
    }
    best.map(|(c, p)| (c.to_vec(), p))
}

fn table_with(cyclic: &[Vec<u8>], units: &[Vec<u8>]) -> (CatalogMotifTable, Vec<u32>) {
    let vntr_entries: Vec<_> = units.iter().map(|u| vntr_entry(u)).collect();
    let mut union: Vec<u32> = vntr_entries
        .iter()
        .flat_map(|e| e.kmers12.clone())
        .collect();
    union.sort_unstable();
    union.dedup();
    let cyclic_motifs: Vec<_> = cyclic
        .iter()
        .map(|m| (canonical_motif(m), m.clone(), revcomp_bytes(m)))
        .collect();
    let table = CatalogMotifTable {
        cyclic_period_mask: cyclic_period_mask(&cyclic_motifs),
        cyclic_by_period: compile_cyclic_by_period(&cyclic_motifs),
        cyclic_motifs,
        vntr_union: kmer12_bitset(union.iter().copied()),
        vntr_l1: kmer12_l1_filter(union.iter().copied()),
        vntr_entries,
        ..CatalogMotifTable::default()
    };
    (table, union)
}

#[test]
fn vntr_union_gate_is_exact_across_multiple_entries() {
    let mut rng = RngStream::new(11, "PURITY_VNTR_UNION");
    let units: Vec<Vec<u8>> = (0..5).map(|i| random_bases(&mut rng, 30 + 7 * i)).collect();
    let (table, union) = table_with(&[], &units);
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
        let slow = old_best(&seq, &table, &union);
        gated_hits += usize::from(slow.is_some());
        assert_eq!(fast, slow);
    }
    assert!(gated_hits > 50 && gated_hits < 550, "{gated_hits}");
}

/// A read of `unit` repeats (random phase) with `n - ceil(q * n)` random positions replaced by
/// a byte from `ACGTNacgt`, so its purity lands near `q`.
fn near_purity_read(rng: &mut RngStream, unit: &[u8], n: usize, q_pct: usize) -> Vec<u8> {
    let phase = usize::try_from(rng.below(u64::try_from(unit.len()).unwrap_or(1))).unwrap_or(0);
    let mut seq: Vec<u8> = unit.iter().cycle().skip(phase).take(n).copied().collect();
    for _ in 0..n - (q_pct * n).div_ceil(100) {
        let i = usize::try_from(rng.below(u64::try_from(n).unwrap_or(1))).unwrap_or(0);
        seq[i] = b"ACGTNacgt"[usize::try_from(rng.below(9)).unwrap_or(0)];
    }
    seq
}

#[test]
fn lag_prefilter_and_bitset_match_old_kernel_near_threshold() {
    let mut rng = RngStream::new(23, "PURITY_LAG_PREFILTER");
    let cyclic: Vec<Vec<u8>> = (1..=12).map(|m| random_bases(&mut rng, m)).collect();
    let units = [random_bases(&mut rng, 30), random_bases(&mut rng, 41)];
    let (table, union) = table_with(&cyclic, &units);
    let (mut above, mut below) = (0_usize, 0_usize);
    for trial in 0..12_000_usize {
        let n = [24, 37, 100, 150, 151, 250][trial % 6];
        let q_pct = 78 + trial % 8;
        let seq = match trial % 7 {
            5 => near_purity_read(&mut rng, &units[trial % 2], n, q_pct),
            6 => near_purity_read(&mut rng, &revcomp_bytes(&units[trial % 2]), n, q_pct),
            _ => near_purity_read(&mut rng, &cyclic[trial % 12], n, q_pct),
        };
        let fast = best_catalog_motif_purity(&seq, &table).map(|(c, p)| (c.to_vec(), p));
        let slow = old_best(&seq, &table, &union);
        let hit = slow.as_ref().is_some_and(|s| s.1 >= ANCHOR_IRR_MIN_PURITY);
        (above, below) = (above + usize::from(hit), below + usize::from(!hit));
        assert_exact_at_or_above_anchor(fast, slow);
    }
    assert!(above > 2_000 && below > 2_000, "{above} {below}");
}

/// A clean in-repeat pair (1 and 2 edits) of a degenerate `(GCN)n` polyalanine tract (TBX1,
/// R99, WS-7W). Mate 1's codon mix reaches no cyclic motif's 0.85 and is not a unit dimer:
/// only every unit tuple covers it (`AGC`). Mate 2 is cyclic `CCG` at 0.86, a sibling motif
/// of the same locus, so the pair still pools (under the family label `CNG`).
fn mixed_codon_pair(loci: &[tralala_core::catalog::LocusSpec]) -> Option<Vec<u8>> {
    let table = crate::harvest::sink::compile_catalog_motif_table(loci);
    let r1 = concat!(
        "CTGCCGCCGCGGCCGCCGCTGCCGCCGCCGCAGCTGCCGCCGCGGCCGCCGCGGCCGCGGCCGCGGCCGCGGCCGCCGCCGCC",
        "GCCGCAGCTGCCGCTGCCGCCGCCGCCGCTGCCGCTGCCGCTGCCGCCGCGCCGCCGCAGCTGCCGCC"
    );
    let r2 = concat!(
        "CCGCTGCCGCGGCCGCAGCTGCCGCCGCGGCCGCAGCTGCCGCCGCGGCCGCCGCGGCCGCGGCCGCCGCAGCTGCCGCAGCT",
        "TCCGCGGCCGCCGCTGCCGCGGCCGCCGCCGCCGCAGCTGCCGCCGCCGCCGCCGCTGCCGCCGCCGC"
    );
    let m1 = best_catalog_motif_purity(r1.as_bytes(), &table);
    assert!(
        m1.is_some_and(|(_, p)| p >= table.pure_irr.min_purity),
        "{m1:?}"
    );
    crate::harvest::sink::pair_pure_irr(r1.as_bytes(), r2.as_bytes(), &table).map(<[u8]>::to_vec)
}

#[test]
fn mixed_codon_polyalanine_pair_is_pooled() {
    let cat = "chr22\t19766762\t19766807\tID=T;MOTIFS=GCN;STRUC=(GCN)n\n";
    let loci = tralala_core::catalog::parse_trgt_catalog(cat).unwrap_or_default();
    assert_eq!(mixed_codon_pair(&loci), Some(b"CNG".to_vec()));
}

/// With the packs loaded the `AGC`/`CCG` links point both ways (`XYLT1`, `HTT`) and
/// `NOTCH2NLC` adds `CCG`/`AGG`: the mate pair must still find its locus.
#[test]
fn mixed_codon_pair_pools_beside_other_gc_packs() {
    let packs = [
        include_str!("../../../../packs/HD_HTT/pack.json"),
        include_str!("../../../../packs/DBQD2_XYLT1/pack.json"),
        include_str!("../../../../packs/NIID_NOTCH2NLC/pack.json"),
        include_str!("../../../../packs/TOF_TBX1/pack.json"),
    ];
    let loci: Vec<_> = packs
        .iter()
        .filter_map(|j| tralala_core::catalog::load_pack_json(j, "hg38").ok())
        .collect();
    assert_eq!(loci.len(), 4);
    // Under the family label TBX1 weighs under, or the pool share never reaches TBX1.
    let tbx1 = loci
        .iter()
        .find(|l| l.id == "TOF_TBX1")
        .and_then(|l| l.degenerate_families().into_keys().next());
    assert_eq!(tbx1.as_deref(), Some(b"CNG".as_slice()));
    assert_eq!(mixed_codon_pair(&loci), tbx1);
}
