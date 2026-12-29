//! The catalogue's motif table: which repeat motifs a read is scored against, and the labels its
//! pairs count under in the sample pool.

use std::collections::{BTreeMap, BTreeSet};

use tralala_core::catalog::{CompiledSegment, LocusSpec};
use tralala_core::genotype::short_unit_tuple_kmers;
use tralala_core::genotype::sink_gate::PureIrrParams;
use tralala_core::seq::{for_each_canonical_kmer, revcomp_bytes};

use super::sink::JunctionFlanks;

pub(crate) const VNTR_KMER_LEN: usize = 12;
const MAX_VNTR_DIMER_UNITS: usize = 64;

/// Precompiled multi-unit / long-motif `VNTR` 12-mer set keyed to a locus canonical motif.
#[derive(Debug, Clone)]
pub struct VntrKmerEntry {
    /// Representative canonical motif (`locus.canonical_motifs`) for `GlobalIrrPool` accounting.
    pub canon_motif: Vec<u8>,
    /// Sorted deduplicated 2-bit canonical 12-mers (`u32`) across units, unit-pair dimers and,
    /// for 2..=8 short units, every unit tuple (`short_unit_tuple_kmers`).
    pub kmers12: Vec<u32>,
}

/// Precompiled catalog motif table combining cyclic `STR` triples and `VNTR` 12-mer sets.
#[derive(Debug, Clone, Default)]
pub struct CatalogMotifTable {
    /// Deduplicated `(canonical, forward, revcomp)` cyclic motif lookup triples.
    pub(crate) cyclic_motifs: Vec<(Vec<u8>, Vec<u8>, Vec<u8>)>,
    /// Bit `p` (`1..=12`) set iff some cyclic motif has length `p` (`0`: unchecked/all).
    pub(crate) cyclic_period_mask: u16,
    /// Precompiled cyclic motifs grouped by period `p` (`0`: fallback `len > 12`).
    pub(crate) cyclic_by_period: [Vec<crate::harvest::purity::CompiledCyclic>; VNTR_KMER_LEN + 1],
    /// Multi-unit or `> 12 bp` `VNTR` 12-mer base-coverage entries.
    pub vntr_entries: Vec<VntrKmerEntry>,
    /// Direct-address 12-mer bitset (`kmer12_bitset`) of every `vntr_entries[].kmers12`.
    pub vntr_union: Vec<u64>,
    /// 32 KiB word-blocked 2-bit L1 pre-filter over `vntr_union` (empty when unbuilt; exact superset).
    pub(crate) vntr_l1: Vec<u64>,
    /// Sorted motif pair `(a < b)` of one locus with a `VNTR` entry (`(GCN)n`: `AGC`, `CCG`) ->
    /// that entry's canon (first such locus): mates scored by either motif still make one pair.
    pub vntr_pair_canon: BTreeMap<(Vec<u8>, Vec<u8>), Vec<u8>>,
    /// Degenerate unit families: a codon-mix read counts under the family label.
    pub families: Vec<crate::harvest::family::DegenerateFamily>,
    /// Labels whose reads can count under a single-motif locus's motif (`ref_placed::placement_labels`):
    /// single-motif canonical motifs (shipped + loaded, ws-42b r2) and paired multi-unit units (ws-42c).
    pub placement_labels: BTreeSet<Vec<u8>>,
    /// Pure-read tests (`"sink_gate": {"pure_irr"}`); defaults until a caller sets its config.
    pub pure_irr: PureIrrParams,
    /// Locus junction pieces: a pure-scoring read holding one routes its pair to the locus.
    pub(crate) junctions: JunctionFlanks,
}

impl CatalogMotifTable {
    /// Returns `true` when neither cyclic motifs nor `VNTR` entries are present.
    #[inline]
    #[must_use]
    pub const fn is_empty(&self) -> bool {
        self.cyclic_motifs.is_empty() && self.vntr_entries.is_empty()
    }
}

fn collect_locus_vntr_units(loc: &LocusSpec) -> (Option<Vec<u8>>, Vec<Vec<u8>>) {
    let min_len = if loc.primary_motif_len >= 3 { 3 } else { 1 };
    let mut unique = BTreeSet::new();
    let mut ordered = Vec::new();

    for branch in &loc.branches {
        for seg in &branch.segments {
            let seg_units = match seg {
                CompiledSegment::Repeat { units, .. } | CompiledSegment::Array { units, .. } => {
                    units.as_slice()
                }
                _ => continue,
            };
            for u in seg_units {
                if u.seq.len() >= min_len && unique.insert(u.seq.clone()) {
                    ordered.push(u.seq.clone());
                }
            }
        }
    }
    for m in &loc.motifs_ref_oriented {
        if m.len() >= min_len && unique.insert(m.clone()) {
            ordered.push(m.clone());
        }
    }
    append_variant_vntr_units(loc, min_len, &mut unique, &mut ordered);
    // The locus-side label of a unit-k-mer read (`best_irr_motif_purity_with_kmers`): pool pairs
    // must carry it, or the locus weights give them no share (WS-7W, TBX1 `CCG` vs `AGC`).
    let canon = loc.canonical_motifs.first().cloned();
    (canon, ordered)
}

fn append_variant_vntr_units(
    loc: &LocusSpec,
    min_len: usize,
    unique: &mut BTreeSet<Vec<u8>>,
    ordered: &mut Vec<Vec<u8>>,
) {
    let base_count = ordered.len().min(MAX_VNTR_DIMER_UNITS);
    for var in &loc.variants {
        for idx in 0..base_count {
            if ordered.len() >= MAX_VNTR_DIMER_UNITS {
                return;
            }
            if let Ok(mutated) = var.apply_to_unit(&ordered[idx])
                && mutated.len() >= min_len
                && unique.insert(mutated.clone())
            {
                ordered.push(mutated);
            }
        }
    }
}

fn build_locus_vntr_entry(loc: &LocusSpec) -> Option<VntrKmerEntry> {
    let (canon_opt, units) = collect_locus_vntr_units(loc);
    let canon_motif = canon_opt?;
    if loc.primary_motif_len <= 12 && units.len() < 2 {
        return None;
    }
    let ext_units: Vec<Vec<u8>> = units
        .iter()
        .filter(|u| !u.is_empty())
        .map(|u| u.repeat(VNTR_KMER_LEN.div_ceil(u.len())))
        .collect();
    let cap = ext_units.len().min(MAX_VNTR_DIMER_UNITS);
    let mut kmers12 = Vec::new();
    let mut dimer_buf = Vec::new();

    for u1 in &ext_units[..cap] {
        for u2 in &ext_units[..cap] {
            dimer_buf.clear();
            dimer_buf.extend_from_slice(u1);
            dimer_buf.extend_from_slice(u2);
            for_each_canonical_kmer(&dimer_buf, VNTR_KMER_LEN, |_, kmer, _| {
                if let Ok(k32) = u32::try_from(kmer) {
                    kmers12.push(k32);
                }
            });
        }
    }
    // Mixed codon runs (`(GCN)n` polyalanine) are not unit dimers: a clean pair would miss the pool.
    kmers12.extend(short_unit_tuple_kmers(&units));
    kmers12.sort_unstable();
    kmers12.dedup();
    (!kmers12.is_empty()).then_some(VntrKmerEntry {
        canon_motif,
        kmers12,
    })
}

/// Compiles deduplicated cyclic `(canonical, forward, revcomp)` triples and `VNTR` 12-mer tables.
#[must_use]
pub fn compile_catalog_motif_table(loci: &[LocusSpec]) -> CatalogMotifTable {
    let mut canons = BTreeSet::new();
    let mut vntr_by_canon: BTreeMap<Vec<u8>, Vec<u32>> = BTreeMap::new();
    let mut vntr_pair_canon = BTreeMap::new();

    for loc in loci {
        for cm in &loc.canonical_motifs {
            if !cm.is_empty() && cm.len() <= VNTR_KMER_LEN {
                canons.insert(cm.clone());
            }
        }
        if let Some(entry) = build_locus_vntr_entry(loc) {
            for (i, a) in loc.canonical_motifs.iter().enumerate() {
                for b in &loc.canonical_motifs[i + 1..] {
                    let key = if a < b { (a, b) } else { (b, a) };
                    vntr_pair_canon
                        .entry((key.0.clone(), key.1.clone()))
                        .or_insert_with(|| entry.canon_motif.clone());
                }
            }
            vntr_by_canon
                .entry(entry.canon_motif)
                .or_default()
                .extend_from_slice(&entry.kmers12);
        }
    }
    let cyclic_motifs: Vec<_> = canons
        .into_iter()
        .map(|cm| (cm.clone(), cm.clone(), revcomp_bytes(&cm)))
        .collect();
    let vntr_entries: Vec<_> = vntr_by_canon
        .into_iter()
        .map(|(canon_motif, mut kmers12)| {
            kmers12.sort_unstable();
            kmers12.dedup();
            VntrKmerEntry {
                canon_motif,
                kmers12,
            }
        })
        .collect();
    let all_kmers = || vntr_entries.iter().flat_map(|e| e.kmers12.iter().copied());
    let single =
        crate::harvest::ref_placed::shipped_single_motifs().chain(loaded_single_motifs(loci));
    let placement_labels = crate::harvest::ref_placed::placement_labels(single, &vntr_pair_canon);
    CatalogMotifTable {
        cyclic_period_mask: crate::harvest::purity::cyclic_period_mask(&cyclic_motifs),
        cyclic_by_period: crate::harvest::purity::compile_cyclic_by_period(&cyclic_motifs),
        cyclic_motifs,
        vntr_union: kmer12_bitset(all_kmers()),
        vntr_l1: crate::harvest::purity::kmer12_l1_filter(all_kmers()),
        vntr_entries,
        vntr_pair_canon,
        families: crate::harvest::family::compile_families(loci),
        placement_labels,
        pure_irr: PureIrrParams::DEFAULT,
        junctions: JunctionFlanks::default(),
    }
}

/// Canonical motifs of the single-motif loci (no `VNTR` entry) of `loci`.
pub(crate) fn loaded_single_motifs(loci: &[LocusSpec]) -> impl Iterator<Item = Vec<u8>> + '_ {
    loci.iter()
        .filter_map(|l| match l.canonical_motifs.as_slice() {
            [m] if build_locus_vntr_entry(l).is_none() => Some(m.clone()),
            _ => None,
        })
}

/// Direct-address bitset over all `4^12` canonical 12-mers (`2 MiB`); empty when `kmers` is.
pub(crate) fn kmer12_bitset(kmers: impl IntoIterator<Item = u32>) -> Vec<u64> {
    let mut bits = Vec::new();
    for k in kmers {
        if bits.is_empty() {
            bits = vec![0_u64; 1 << (2 * VNTR_KMER_LEN - 6)];
        }
        if let Some(w) = usize::try_from(k >> 6).ok().and_then(|i| bits.get_mut(i)) {
            *w |= 1 << (k & 63);
        }
    }
    bits
}
