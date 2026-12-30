//! The `21`-mer bait index of the `FASTQ` harvest: which loci a read's k-mers route it to, and
//! where in a locus's flanks they lie.

use rustc_hash::{FxHashMap, FxHashSet};
use tralala_core::catalog::LocusSpec;
use tralala_core::genotype::LocusRefContext;
use tralala_core::seq::for_each_canonical_kmer;

use crate::error::IoError;

pub(super) const BAIT_K: usize = 21;
const FLANK_BAIT_BP: usize = 1_500;
const MAX_BAIT_DIMER_UNITS: usize = 32;
// ponytail: a flank k-mer shared by > 4 catalog loci (Alu/L1) is treated as non-unique; this only
// approximates genome-wide uniqueness, so switch to a FASTA-wide k-mer count if flank depth inflates.
const MAX_BAIT_LOCI: usize = 4;

/// One `(k-mer, locus)` bait: the locus and its unique flank placement `(ref_pos0, is_rc)`, if any.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct BaitEntry {
    pub(super) locus: u32,
    place: Option<(i64, bool)>,
}

/// Packed map value: `SIDE_TAG` set = `NON_UNIQUE_ROUTING? | (len << SIDE_LEN_SHIFT) | offset`
/// into `side`; clear = one inline entry `HAS_POS | RC_BIT | pos << 32 | locus`
/// (`pos < INLINE_POS_LIMIT`).
const SIDE_TAG: u64 = 1 << 63;
const NON_UNIQUE_ROUTING: u64 = 1 << 62;
const HAS_POS: u64 = 1 << 62;
const RC_BIT: u64 = 1 << 61;
const INLINE_POS_LIMIT: u64 = 1 << 29;
const SIDE_LEN_SHIFT: u32 = 40;
const SIDE_LEN_MASK: u64 = (1 << 22) - 1;
const SIDE_OFF_MASK: u64 = (1 << SIDE_LEN_SHIFT) - 1;

pub(super) struct GlobalFastqBaitIndex {
    /// Flank and fixed-segment `21`-mers only; motif `k`-mers never route a read to a locus.
    /// Every k-mer is kept for placement; routing skips those shared by `> MAX_BAIT_LOCI` loci.
    pub(super) kmers: FxHashMap<u64, u64>,
    /// Multi-locus (or non-inlinable) entry groups, each ascending by locus.
    side: Vec<BaitEntry>,
    /// Catalog motif / dimer `21`-mers gating the pure-repeat global `IRR` check.
    pub(super) motif_kmers: FxHashSet<u64>,
}

fn pack_inline(e: BaitEntry) -> Option<u64> {
    let Some((pos, rc)) = e.place else {
        return Some(u64::from(e.locus));
    };
    let p = u64::try_from(pos).ok().filter(|&p| p < INLINE_POS_LIMIT)?;
    Some(u64::from(e.locus) | HAS_POS | (p << 32) | if rc { RC_BIT } else { 0 })
}

fn unpack_inline(v: u64) -> BaitEntry {
    let pos = i64::try_from((v >> 32) & (INLINE_POS_LIMIT - 1)).unwrap_or(0);
    BaitEntry {
        locus: u32::try_from(v & u64::from(u32::MAX)).unwrap_or(u32::MAX),
        place: (v & HAS_POS != 0).then_some((pos, v & RC_BIT != 0)),
    }
}

impl GlobalFastqBaitIndex {
    fn side_group(&self, v: u64) -> &[BaitEntry] {
        let off = usize::try_from(v & SIDE_OFF_MASK).unwrap_or(usize::MAX);
        let len = usize::try_from((v >> SIDE_LEN_SHIFT) & SIDE_LEN_MASK).unwrap_or(0);
        self.side.get(off..off.saturating_add(len)).unwrap_or(&[])
    }

    fn entries_from_val(&self, v: u64) -> impl Iterator<Item = BaitEntry> + '_ {
        let (one, many) = if v & SIDE_TAG == 0 {
            (Some(unpack_inline(v)), &[][..])
        } else {
            (None, self.side_group(v))
        };
        one.into_iter().chain(many.iter().copied())
    }

    /// All `(locus, placement)` entries of `kmer`, ascending by locus.
    #[cfg(test)]
    fn entries(&self, kmer: u64) -> Option<impl Iterator<Item = BaitEntry> + '_> {
        let v = *self.kmers.get(&kmer)?;
        Some(self.entries_from_val(v))
    }

    /// Loci a read `kmer` routes to (`None` when unknown or shared across `> MAX_BAIT_LOCI`
    /// distinct genomic coordinates).
    pub(super) fn routing(&self, kmer: u64) -> Option<impl Iterator<Item = BaitEntry> + '_> {
        let v = *self.kmers.get(&kmer)?;
        if v & SIDE_TAG != 0 && v & NON_UNIQUE_ROUTING != 0 {
            return None;
        }
        Some(self.entries_from_val(v))
    }

    /// Unique flank placement of `kmer` within the flanks of `locus`.
    pub(super) fn placement(&self, kmer: u64, locus: usize) -> Option<(i64, bool)> {
        let locus = u32::try_from(locus).ok()?;
        let v = *self.kmers.get(&kmer)?;
        if v & SIDE_TAG == 0 {
            let e = unpack_inline(v);
            return if e.locus == locus { e.place } else { None };
        }
        let g = self.side_group(v);
        let i = g.binary_search_by_key(&locus, |e| e.locus).ok()?;
        g.get(i).and_then(|e| e.place)
    }
}

/// Adds `e` for `kmer` unless its locus already holds it; spills to `multi` beyond one locus.
fn add_bait_entry(
    kmers: &mut FxHashMap<u64, u64>,
    multi: &mut Vec<Vec<BaitEntry>>,
    kmer: u64,
    e: BaitEntry,
) {
    let spill = |multi: &mut Vec<Vec<BaitEntry>>, group: Vec<BaitEntry>| {
        multi.push(group);
        SIDE_TAG | u64::try_from(multi.len() - 1).unwrap_or(SIDE_OFF_MASK)
    };
    match kmers.entry(kmer) {
        std::collections::hash_map::Entry::Vacant(slot) => {
            slot.insert(pack_inline(e).unwrap_or_else(|| spill(multi, vec![e])));
        }
        std::collections::hash_map::Entry::Occupied(mut slot) => {
            let v = *slot.get();
            if v & SIDE_TAG == 0 {
                let old = unpack_inline(v);
                if old.locus != e.locus {
                    slot.insert(spill(multi, vec![old, e]));
                }
            } else if let Some(g) = usize::try_from(v & SIDE_OFF_MASK)
                .ok()
                .and_then(|i| multi.get_mut(i))
                && g.last().map(|x| x.locus) != Some(e.locus)
            {
                g.push(e);
            }
        }
    }
}

/// `true` when `group` spans `> MAX_BAIT_LOCI` distinct genomic origins (each `None` placement
/// counts as its own unknown origin so duplicated/fixed k-mers never collapse into one origin).
fn is_non_unique_routing<'a>(group: &[BaitEntry], chrom_of: impl Fn(u32) -> &'a str) -> bool {
    if group.len() <= MAX_BAIT_LOCI {
        return false;
    }
    let mut seen: [(&'a str, i64); MAX_BAIT_LOCI] = [("", 0); MAX_BAIT_LOCI];
    let mut n_seen = 0_usize;
    let mut origins = 0_usize;
    for e in group {
        if let Some((pos, _)) = e.place {
            let key = (chrom_of(e.locus), pos);
            if !seen[..n_seen].contains(&key) {
                origins += 1;
                if origins > MAX_BAIT_LOCI {
                    return true;
                }
                seen[n_seen] = key;
                n_seen += 1;
            }
        } else {
            origins += 1;
            if origins > MAX_BAIT_LOCI {
                return true;
            }
        }
    }
    false
}

/// Rewrites build-time `multi` indices into `(len, offset)` groups of one flat side slice.
fn flatten_side<'a>(
    kmers: &mut FxHashMap<u64, u64>,
    mut multi: Vec<Vec<BaitEntry>>,
    chrom_of: impl Fn(u32) -> &'a str,
) -> Result<Vec<BaitEntry>, IoError> {
    let mut side = Vec::with_capacity(multi.iter().map(Vec::len).sum());
    for v in kmers.values_mut().filter(|v| **v & SIDE_TAG != 0) {
        let group = usize::try_from(*v & SIDE_OFF_MASK)
            .ok()
            .and_then(|i| multi.get_mut(i))
            .map(std::mem::take)
            .unwrap_or_default();
        let (Ok(off), Ok(len)) = (u64::try_from(side.len()), u64::try_from(group.len())) else {
            return Err(bait_capacity_error());
        };
        if off > SIDE_OFF_MASK || len > SIDE_LEN_MASK {
            return Err(bait_capacity_error());
        }
        let flag = if is_non_unique_routing(&group, &chrom_of) {
            NON_UNIQUE_ROUTING
        } else {
            0
        };
        *v = SIDE_TAG | flag | (len << SIDE_LEN_SHIFT) | off;
        side.extend(group);
    }
    Ok(side)
}

fn bait_capacity_error() -> IoError {
    IoError::Core(tralala_core::error::CoreError::InvalidCatalog(
        "catalog exceeds the FASTQ bait index capacity".to_owned(),
    ))
}

type FlankSpans = ((usize, usize), (usize, usize));

fn locus_flank_spans(locus: &LocusSpec, ref_ctx: &LocusRefContext) -> FlankSpans {
    let rel_beg = usize::try_from(locus.start0.saturating_sub(ref_ctx.win_start0)).unwrap_or(0);
    let rel_end = usize::try_from(locus.end.saturating_sub(ref_ctx.win_start0))
        .unwrap_or(rel_beg)
        .min(ref_ctx.ref_window.len());
    let left_beg = rel_beg.saturating_sub(FLANK_BAIT_BP);
    let right_end = (rel_end + FLANK_BAIT_BP).min(ref_ctx.ref_window.len());
    ((left_beg, rel_beg), (rel_end, right_end))
}

fn collect_locus_anchor_baits<'a>(
    locus: &'a LocusSpec,
    ref_ctx: &'a LocusRefContext,
    spans: FlankSpans,
) -> Vec<&'a [u8]> {
    let mut bait_seqs: Vec<&[u8]> = Vec::new();
    for (beg, end) in [spans.0, spans.1] {
        if beg < end {
            bait_seqs.push(&ref_ctx.ref_window[beg..end]);
        }
    }
    for branch in &locus.branches {
        for seg in &branch.segments {
            if let tralala_core::catalog::CompiledSegment::Fixed { seq, .. } = seg
                && seq.len() >= BAIT_K
            {
                bait_seqs.push(seq);
            }
        }
    }
    bait_seqs
}

fn collect_locus_motif_baits(locus: &LocusSpec) -> Vec<Vec<u8>> {
    let mut bait_seqs: Vec<Vec<u8>> = Vec::new();
    for motif in &locus.motifs_ref_oriented {
        if !motif.is_empty() {
            let reps = (BAIT_K * 2).div_ceil(motif.len()).max(2);
            bait_seqs.push(motif.repeat(reps));
        }
    }
    if locus.motifs_ref_oriented.len() >= 2 {
        append_motif_dimer_baits(&locus.motifs_ref_oriented, &mut bait_seqs);
    }
    bait_seqs
}

fn append_motif_dimer_baits(motifs: &[Vec<u8>], bait_seqs: &mut Vec<Vec<u8>>) {
    let ext: Vec<Vec<u8>> = motifs
        .iter()
        .filter(|m| !m.is_empty())
        .take(MAX_BAIT_DIMER_UNITS)
        .map(|m| m.repeat(BAIT_K.div_ceil(m.len())))
        .collect();
    for (i, u1) in ext.iter().enumerate() {
        for (j, u2) in ext.iter().enumerate() {
            if i != j {
                let mut dimer = Vec::with_capacity(u1.len() + u2.len());
                dimer.extend_from_slice(u1);
                dimer.extend_from_slice(u2);
                bait_seqs.push(dimer);
            }
        }
    }
}

pub(super) fn build_global_fastq_index(
    loci: &[LocusSpec],
    ref_contexts: &[LocusRefContext],
) -> Result<GlobalFastqBaitIndex, IoError> {
    let mut kmers: FxHashMap<u64, u64> = FxHashMap::default();
    let mut multi: Vec<Vec<BaitEntry>> = Vec::new();
    let mut motif_kmers: FxHashSet<u64> = FxHashSet::default();

    for (loc_idx, (locus, ref_ctx)) in loci.iter().zip(ref_contexts).enumerate() {
        let loc_u32 = u32::try_from(loc_idx).map_err(|_| {
            IoError::Core(tralala_core::error::CoreError::InvalidCatalog(
                "catalog exceeds u32::MAX loci".to_owned(),
            ))
        })?;
        let spans = locus_flank_spans(locus, ref_ctx);
        let flanks = index_unique_flank_kmers(ref_ctx, spans.0, spans.1);
        for seq in collect_locus_anchor_baits(locus, ref_ctx, spans) {
            for_each_canonical_kmer(seq, BAIT_K, |_, kmer, _| {
                let place = flanks.get(&kmer).copied().flatten();
                let e = BaitEntry {
                    locus: loc_u32,
                    place,
                };
                add_bait_entry(&mut kmers, &mut multi, kmer, e);
            });
        }
        for seq in collect_locus_motif_baits(locus) {
            for_each_canonical_kmer(&seq, BAIT_K, |_, kmer, _| {
                motif_kmers.insert(kmer);
            });
        }
    }
    let side = flatten_side(&mut kmers, multi, |i| {
        loci.get(i as usize).map_or("", |l| l.chrom.as_str())
    })?;
    Ok(GlobalFastqBaitIndex {
        kmers,
        side,
        motif_kmers,
    })
}

fn index_unique_flank_kmers(
    ref_ctx: &LocusRefContext,
    left_span: (usize, usize),
    right_span: (usize, usize),
) -> FxHashMap<u64, Option<(i64, bool)>> {
    let mut map: FxHashMap<u64, Option<(i64, bool)>> = FxHashMap::default();
    let win_base = i64::try_from(ref_ctx.win_start0).unwrap_or(0);
    for (beg, end) in [left_span, right_span] {
        if beg >= end || end > ref_ctx.ref_window.len() {
            continue;
        }
        for_each_canonical_kmer(&ref_ctx.ref_window[beg..end], BAIT_K, |off, kmer, is_rc| {
            let g_pos = win_base + i64::try_from(beg + off).unwrap_or(0);
            map.entry(kmer)
                .and_modify(|e| *e = None)
                .or_insert(Some((g_pos, is_rc)));
        });
    }
    map
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

    use tralala_core::rng::RngStream;

    use super::*;

    #[test]
    fn packed_bait_index_matches_per_locus_reference_maps() -> Result<(), IoError> {
        let mut rng = RngStream::new(5, "FASTQ_BAIT_PACK");
        let (mut kmers, mut multi) = (FxHashMap::default(), Vec::new());
        let mut reference: BTreeMap<u64, Vec<BaitEntry>> = BTreeMap::new();
        for locus in 0..40_u32 {
            for _ in 0..300 {
                // Small k-mer space: k-mers shared by 1..=40 loci; positions straddle the inline cap.
                let kmer = rng.below(400);
                let pos = i64::try_from(rng.below(1 << 30)).unwrap_or(0);
                let place = (rng.below(3) > 0).then_some((pos, rng.below(2) == 1));
                let e = BaitEntry { locus, place };
                add_bait_entry(&mut kmers, &mut multi, kmer, e);
                let list = reference.entry(kmer).or_default();
                if list.last().map(|x| x.locus) != Some(locus) {
                    list.push(e);
                }
            }
        }
        let side = flatten_side(&mut kmers, multi, |_| "chr1")?;
        let index = GlobalFastqBaitIndex {
            kmers,
            side,
            motif_kmers: FxHashSet::default(),
        };
        assert_eq!(index.kmers.len(), reference.len());
        for kmer in 0..400 {
            let want = reference.get(&kmer).cloned().unwrap_or_default();
            let got: Vec<BaitEntry> = index.entries(kmer).into_iter().flatten().collect();
            assert_eq!(got, want);
            let routed: Vec<BaitEntry> = index.routing(kmer).into_iter().flatten().collect();
            let routed_want = if is_non_unique_routing(&want, |_| "chr1") {
                Vec::new()
            } else {
                want.clone()
            };
            assert_eq!(routed, routed_want);
            for locus in 0..41_usize {
                let p = want
                    .iter()
                    .find(|e| e.locus as usize == locus)
                    .and_then(|e| e.place);
                assert_eq!(index.placement(kmer, locus), p);
            }
        }
        Ok(())
    }

    #[test]
    fn non_unique_routing_preserves_placement_and_rejects_none_clusters() -> Result<(), IoError> {
        let (mut kmers, mut multi) = (FxHashMap::default(), Vec::new());
        let k_distinct = 42_u64;
        let k_none = 43_u64;
        let k_shared_coord = 44_u64;
        for locus in 0..6_u32 {
            add_bait_entry(
                &mut kmers,
                &mut multi,
                k_distinct,
                BaitEntry {
                    locus,
                    place: Some((1000 + i64::from(locus) * 5000, locus % 2 == 1)),
                },
            );
            add_bait_entry(
                &mut kmers,
                &mut multi,
                k_none,
                BaitEntry { locus, place: None },
            );
            add_bait_entry(
                &mut kmers,
                &mut multi,
                k_shared_coord,
                BaitEntry {
                    locus,
                    place: Some((2100, false)),
                },
            );
        }
        let side = flatten_side(&mut kmers, multi, |_| "chr1")?;
        let index = GlobalFastqBaitIndex {
            kmers,
            side,
            motif_kmers: FxHashSet::default(),
        };
        assert_ne!(index.kmers[&k_distinct] & NON_UNIQUE_ROUTING, 0);
        assert_ne!(index.kmers[&k_none] & NON_UNIQUE_ROUTING, 0);
        assert_eq!(index.kmers[&k_shared_coord] & NON_UNIQUE_ROUTING, 0);
        assert!(index.routing(k_distinct).is_none());
        for locus in 0..6_usize {
            assert_eq!(
                index.placement(k_distinct, locus),
                Some((
                    1000 + i64::try_from(locus).unwrap_or(0) * 5000,
                    locus % 2 == 1
                ))
            );
        }
        assert!(index.routing(k_none).is_none());
        let routed: Vec<u32> = index
            .routing(k_shared_coord)
            .into_iter()
            .flatten()
            .map(|e| e.locus)
            .collect();
        assert_eq!(routed, vec![0, 1, 2, 3, 4, 5]);
        Ok(())
    }
}
