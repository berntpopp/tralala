//! Alignment-free `FASTQ` `k`-mer baiting and lightweight local flank placement (`Opus` `FASTQ` mode).

use std::collections::BTreeMap;
use std::path::Path;

use rustc_hash::{FxHashMap, FxHashSet};
use tralala_core::catalog::LocusSpec;
use tralala_core::genotype::{GlobalIrrPool, LocusRefContext, RawReadRecord};
use tralala_core::seq::{for_each_canonical_kmer, revcomp_bytes};

use crate::bam::parse_illumina_coords;
use crate::error::IoError;
use crate::fastq::{FastqReader, FastqRecordView, PairedFastqReader};
use crate::harvest::sink::{
    CatalogMotifTable, IrrPairCandidate, PURE_IRR_MIN_PURITY, best_catalog_motif_purity,
    commit_deduped_irr_candidates, compile_catalog_motif_table, pair_pure_irr, parse_casava_tuple,
    slice_mean_qual,
};

const BAIT_K: usize = 21;
const FLANK_BAIT_BP: usize = 1_500;
const MAX_BAIT_DIMER_UNITS: usize = 32;
// ponytail: a flank k-mer shared by > 4 catalog loci (Alu/L1) is treated as non-unique; this only
// approximates genome-wide uniqueness, so switch to a FASTA-wide k-mer count if flank depth inflates.
const MAX_BAIT_LOCI: usize = 4;

/// One `(k-mer, locus)` bait: the locus and its unique flank placement `(ref_pos0, is_rc)`, if any.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct BaitEntry {
    locus: u32,
    place: Option<(i64, bool)>,
}

/// Packed map value: `SIDE_TAG` set = `(len << SIDE_LEN_SHIFT) | offset` into `side`; clear = one
/// inline entry `HAS_POS | RC_BIT | pos << 32 | locus` (`pos < INLINE_POS_LIMIT`).
const SIDE_TAG: u64 = 1 << 63;
const HAS_POS: u64 = 1 << 62;
const RC_BIT: u64 = 1 << 61;
const INLINE_POS_LIMIT: u64 = 1 << 29;
const SIDE_LEN_SHIFT: u32 = 40;
const SIDE_OFF_MASK: u64 = (1 << SIDE_LEN_SHIFT) - 1;

struct GlobalFastqBaitIndex {
    /// Flank and fixed-segment `21`-mers only; motif `k`-mers never route a read to a locus.
    /// Every k-mer is kept for placement; routing skips those shared by `> MAX_BAIT_LOCI` loci.
    kmers: FxHashMap<u64, u64>,
    /// Multi-locus (or non-inlinable) entry groups, each ascending by locus.
    side: Vec<BaitEntry>,
    /// Catalog motif / dimer `21`-mers gating the pure-repeat global `IRR` check.
    motif_kmers: FxHashSet<u64>,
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
        let len = usize::try_from((v & !SIDE_TAG) >> SIDE_LEN_SHIFT).unwrap_or(0);
        self.side.get(off..off.saturating_add(len)).unwrap_or(&[])
    }

    /// All `(locus, placement)` entries of `kmer`, ascending by locus.
    fn entries(&self, kmer: u64) -> Option<impl Iterator<Item = BaitEntry> + '_> {
        let v = *self.kmers.get(&kmer)?;
        let (one, many) = if v & SIDE_TAG == 0 {
            (Some(unpack_inline(v)), &[][..])
        } else {
            (None, self.side_group(v))
        };
        Some(one.into_iter().chain(many.iter().copied()))
    }

    /// Loci a read `kmer` routes to (`None` when unknown or shared by `> MAX_BAIT_LOCI` loci).
    fn routing(&self, kmer: u64) -> Option<impl Iterator<Item = BaitEntry> + '_> {
        let v = *self.kmers.get(&kmer)?;
        if v & SIDE_TAG != 0 && self.side_group(v).len() > MAX_BAIT_LOCI {
            return None;
        }
        self.entries(kmer)
    }

    /// Unique flank placement of `kmer` within the flanks of `locus`.
    fn placement(&self, kmer: u64, locus: usize) -> Option<(i64, bool)> {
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

/// Rewrites build-time `multi` indices into `(len, offset)` groups of one flat side slice.
fn flatten_side(
    kmers: &mut FxHashMap<u64, u64>,
    mut multi: Vec<Vec<BaitEntry>>,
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
        if off > SIDE_OFF_MASK || len >= 1 << (63 - SIDE_LEN_SHIFT) {
            return Err(bait_capacity_error());
        }
        *v = SIDE_TAG | (len << SIDE_LEN_SHIFT) | off;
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

fn build_global_fastq_index(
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
    let side = flatten_side(&mut kmers, multi)?;
    Ok(GlobalFastqBaitIndex {
        kmers,
        side,
        motif_kmers,
    })
}

struct CandidateScratch {
    stamps: Vec<u32>,
    epoch: u32,
    hits: Vec<usize>,
}

impl CandidateScratch {
    fn new(num_loci: usize) -> Self {
        Self {
            stamps: vec![0; num_loci],
            epoch: 0,
            hits: Vec::new(),
        }
    }

    fn next_epoch(&mut self) {
        self.epoch = self.epoch.wrapping_add(1);
        if self.epoch == 0 {
            self.stamps.fill(0);
            self.epoch = 1;
        }
        self.hits.clear();
    }

    fn mark_seq(&mut self, seq: &[u8], index: &GlobalFastqBaitIndex) {
        if seq.len() < BAIT_K || index.kmers.is_empty() {
            return;
        }
        let ep = self.epoch;
        for_each_canonical_kmer(seq, BAIT_K, |_, kmer, _| {
            let Some(loc_list) = index.routing(kmer) else {
                return;
            };
            for e in loc_list {
                let idx = e.locus as usize;
                if self.stamps[idx] != ep {
                    self.stamps[idx] = ep;
                    self.hits.push(idx);
                }
            }
        });
    }

    fn sorted_hits(&mut self) -> &[usize] {
        if self.hits.len() > 1 {
            self.hits.sort_unstable();
        }
        &self.hits
    }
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

fn infer_flank_placement(
    seq: &[u8],
    index: &GlobalFastqBaitIndex,
    locus: usize,
) -> Option<(i64, bool)> {
    let mut votes: FxHashMap<(i64, bool), u16> = FxHashMap::default();
    let r_len_i = i64::try_from(seq.len()).unwrap_or(0);

    for_each_canonical_kmer(seq, BAIT_K, |q_off, kmer, q_rc| {
        let Some((ref_pos, ref_rc)) = index.placement(kmer, locus) else {
            return;
        };
        let read_is_rc = q_rc != ref_rc;
        let q_i = i64::try_from(q_off).unwrap_or(0);
        let k_i = i64::try_from(BAIT_K).unwrap_or(21);
        let start0 = if read_is_rc {
            ref_pos - (r_len_i - q_i - k_i)
        } else {
            ref_pos - q_i
        };
        *votes.entry((start0, read_is_rc)).or_insert(0) += 1;
    });

    votes
        .into_iter()
        .filter(|&(_, cnt)| cnt >= 2)
        .max_by_key(|&(_, cnt)| cnt)
        .map(|(placement, _)| placement)
}

fn fastq_view_to_raw(
    view: FastqRecordView<'_>,
    base_flag: u16,
    (index, locus): (&GlobalFastqBaitIndex, usize),
) -> RawReadRecord {
    let coords = parse_illumina_coords(view.qname).map(|fc| {
        (
            u32::from(fc.lane),
            fc.tile,
            i64::from(fc.x),
            i64::from(fc.y),
        )
    });
    if let Some((pos0, is_rc)) = infer_flank_placement(view.seq, index, locus)
        && pos0 >= 0
    {
        let seq = if is_rc {
            revcomp_bytes(view.seq)
        } else {
            view.seq.to_vec()
        };
        let mut qual = view.qual.to_vec();
        if is_rc {
            qual.reverse();
        }
        let len_u32 = u32::try_from(seq.len()).unwrap_or(0);
        let end0 = pos0 + i64::from(len_u32.max(1));
        let flag = (base_flag & !0x4) | if is_rc { 0x10 } else { 0 };
        return RawReadRecord {
            qname: view.qname.to_vec(),
            seq,
            qual,
            ref_id: 0,
            pos0,
            end0,
            mapq: 60,
            flag,
            next_ref_id: -1,
            next_pos0: -1,
            tlen: 0,
            cigar_ops: vec![len_u32 << 4],
            illumina_coords: coords,
            ..RawReadRecord::default()
        };
    }

    RawReadRecord {
        qname: view.qname.to_vec(),
        seq: view.seq.to_vec(),
        qual: view.qual.to_vec(),
        ref_id: -1,
        pos0: -1,
        end0: -1,
        mapq: 0,
        flag: base_flag | 0x4,
        next_ref_id: -1,
        next_pos0: -1,
        tlen: 0,
        illumina_coords: coords,
        ..RawReadRecord::default()
    }
}

fn link_paired_raw_records(r1: &mut RawReadRecord, r2: &mut RawReadRecord, locus: &LocusSpec) {
    match (!r1.is_unmapped(), !r2.is_unmapped()) {
        (true, true) => {
            r1.next_ref_id = 0;
            r1.next_pos0 = r2.pos0;
            r2.next_ref_id = 0;
            r2.next_pos0 = r1.pos0;
            if r2.is_reverse() {
                r1.flag |= 0x20;
            }
            if r1.is_reverse() {
                r2.flag |= 0x20;
            }
            if r1.is_reverse() != r2.is_reverse() {
                let left = r1.pos0.min(r2.pos0);
                let right = r1.end0.max(r2.end0);
                let same_flank = right <= i64::try_from(locus.start0).unwrap_or(0)
                    || left >= i64::try_from(locus.end).unwrap_or(i64::MAX);
                let span = i32::try_from(right - left).unwrap_or(0);
                if (same_flank || span <= 5_000) && span > 0 {
                    r1.flag |= 0x2;
                    r2.flag |= 0x2;
                    r1.tlen = if r1.pos0 <= r2.pos0 { span } else { -span };
                    r2.tlen = -r1.tlen;
                }
            }
        }
        (true, false) => {
            r1.flag |= 0x8;
            r1.next_ref_id = 0;
            r1.next_pos0 = r1.pos0;
            r2.ref_id = 0;
            r2.pos0 = r1.pos0;
            r2.end0 = r1.pos0 + 1;
            r2.next_ref_id = 0;
            r2.next_pos0 = r1.pos0;
        }
        (false, true) => {
            r2.flag |= 0x8;
            r2.next_ref_id = 0;
            r2.next_pos0 = r2.pos0;
            r1.ref_id = 0;
            r1.pos0 = r2.pos0;
            r1.end0 = r2.pos0 + 1;
            r1.next_ref_id = 0;
            r1.next_pos0 = r2.pos0;
        }
        (false, false) => {
            r1.flag |= 0x8;
            r2.flag |= 0x8;
        }
    }
}

struct PairedFastqEnv<'a> {
    loci: &'a [LocusSpec],
    index: &'a GlobalFastqBaitIndex,
    motif_table: &'a CatalogMotifTable,
}

/// Harvests single-end or long-read `FASTQ` (`--fastq`) or paired-end `FASTQ` (`--fastq` + `--fastq2`)
/// across `loci` using an inverted `21`-mer bait index (`O(read_len)` per read).
pub fn harvest_fastq_files(
    fastq1: &Path,
    fastq2: Option<&Path>,
    loci: &[LocusSpec],
    ref_contexts: &[LocusRefContext],
) -> Result<(Vec<Vec<RawReadRecord>>, GlobalIrrPool), IoError> {
    let index = build_global_fastq_index(loci, ref_contexts)?;
    let motif_table = compile_catalog_motif_table(loci);
    let mut locus_reads = vec![Vec::new(); loci.len()];
    let mut irr_candidates = Vec::new();

    if let Some(fq2) = fastq2 {
        harvest_paired_stream(
            fastq1,
            fq2,
            &PairedFastqEnv {
                loci,
                index: &index,
                motif_table: &motif_table,
            },
            &mut locus_reads,
            &mut irr_candidates,
        )?;
    } else {
        harvest_single_stream(
            fastq1,
            &PairedFastqEnv {
                loci,
                index: &index,
                motif_table: &motif_table,
            },
            &mut locus_reads,
            &mut irr_candidates,
        )?;
    }

    let mut counts_by_motif = BTreeMap::new();
    commit_deduped_irr_candidates(irr_candidates, &mut counts_by_motif);
    Ok((
        locus_reads,
        GlobalIrrPool {
            counts_by_motif,
            capture_efficiency: 1.0,
        },
    ))
}

/// Single-end / long reads: flank hits go to their loci; flank-less pure-repeat reads become one
/// global `IRR` fragment each instead of being cloned into every same-motif locus.
fn harvest_single_stream(
    fq: &Path,
    env: &PairedFastqEnv<'_>,
    locus_reads: &mut [Vec<RawReadRecord>],
    irr_candidates: &mut Vec<IrrPairCandidate>,
) -> Result<(), IoError> {
    let mut reader = FastqReader::open(fq)?;
    let mut scratch = CandidateScratch::new(env.loci.len());
    while let Some(view) = reader.next_record()? {
        scratch.next_epoch();
        scratch.mark_seq(view.seq, env.index);
        if scratch.hits.is_empty() {
            irr_candidates.extend(single_pure_irr(view, env));
            continue;
        }
        for &idx in scratch.sorted_hits() {
            locus_reads[idx].push(fastq_view_to_raw(view, 0, (env.index, idx)));
        }
    }
    Ok(())
}

fn single_pure_irr(
    view: FastqRecordView<'_>,
    env: &PairedFastqEnv<'_>,
) -> Option<IrrPairCandidate> {
    let mut motif_hit = false;
    for_each_canonical_kmer(view.seq, BAIT_K, |_, kmer, _| {
        motif_hit |= env.index.motif_kmers.contains(&kmer);
    });
    if !motif_hit {
        return None;
    }
    let (cm, pur) = best_catalog_motif_purity(view.seq, env.motif_table)?;
    (pur >= PURE_IRR_MIN_PURITY).then(|| IrrPairCandidate {
        qname: view.qname.to_vec(),
        motif: cm.to_vec(),
        coords: parse_casava_tuple(view.qname),
        qual_score: slice_mean_qual(view.qual, view.seq.len()),
    })
}

fn harvest_paired_stream(
    fq1: &Path,
    fq2: &Path,
    env: &PairedFastqEnv<'_>,
    locus_reads: &mut [Vec<RawReadRecord>],
    irr_candidates: &mut Vec<IrrPairCandidate>,
) -> Result<(), IoError> {
    let mut reader = PairedFastqReader::open(fq1, fq2)?;
    let mut scratch = CandidateScratch::new(env.loci.len());

    while let Some((v1, v2)) = reader.next_pair()? {
        if let Some(cand) = pair_pure_irr(
            (v1.qname, v1.seq, v1.qual),
            (v2.qname, v2.seq, v2.qual),
            env.motif_table,
        ) {
            irr_candidates.push(cand);
            continue;
        }

        scratch.next_epoch();
        scratch.mark_seq(v1.seq, env.index);
        scratch.mark_seq(v2.seq, env.index);
        for &i in scratch.sorted_hits() {
            let mut r1 = fastq_view_to_raw(v1, 0x1 | 0x40, (env.index, i));
            let mut r2 = fastq_view_to_raw(v2, 0x1 | 0x80, (env.index, i));
            link_paired_raw_records(&mut r1, &mut r2, &env.loci[i]);
            locus_reads[i].push(r1);
            locus_reads[i].push(r2);
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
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
        let side = flatten_side(&mut kmers, multi)?;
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
            let routed_want = if want.len() <= MAX_BAIT_LOCI {
                want.clone()
            } else {
                Vec::new()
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
}
