//! Dynamic mate-guided sink harvesting, mate rescue, and `EOF` unplaced `IRR` collection (`Opus C5, M5`).

use std::collections::{BTreeMap, BTreeSet};

use rustc_hash::{FxHashMap, FxHashSet};
use tralala_core::catalog::LocusSpec;
use tralala_core::genotype::{GlobalIrrPool, RawReadRecord};
use tralala_core::num::usize_to_f64;

use crate::bam::BamIndexedReader;
use crate::error::IoError;
use crate::harvest::bam_convert::bam_record_to_raw;

const SINK_WINDOW_PAD_BP: u64 = 1_000;
const COALESCE_GAP_BP: u64 = 2_048;
const OPTICAL_DIST_SQ_MAX: i64 = 2_500 * 2_500;
const PURE_IRR_MIN_PURITY: f64 = 0.85;
const ANCHOR_IRR_MIN_PURITY: f64 = 0.80;

/// Sorts and merges overlapping or nearby (`<= gap_bp`) half-open intervals `[start0, end)`.
#[must_use]
pub fn coalesce_genomic_intervals(raw: &[(u64, u64)], gap_bp: u64) -> Vec<(u64, u64)> {
    let mut valid: Vec<(u64, u64)> = raw.iter().copied().filter(|&(s, e)| s < e).collect();
    if valid.is_empty() {
        return Vec::new();
    }
    valid.sort_unstable();
    let mut merged = Vec::with_capacity(valid.len());
    let mut cur = valid[0];
    for &(s, e) in &valid[1..] {
        if s <= cur.1.saturating_add(gap_bp) {
            cur.1 = cur.1.max(e);
        } else {
            merged.push(cur);
            cur = (s, e);
        }
    }
    merged.push(cur);
    merged
}

/// Evaluates best cyclic motif purity of `seq` (`+` or `-` orientation) across `motifs` (`(canon, fwd, rev)`).
#[must_use]
pub fn best_catalog_motif_purity<'a>(
    seq: &[u8],
    motif_table: &'a [(Vec<u8>, Vec<u8>, Vec<u8>)],
) -> Option<(&'a [u8], f64)> {
    if seq.len() < 24 {
        return None;
    }
    let denom = usize_to_f64(seq.len());
    let mut best: Option<(&'a [u8], f64)> = None;

    for (canon, fwd, rev) in motif_table {
        let p_fwd = cyclic_purity(seq, fwd, denom);
        let p_rev = cyclic_purity(seq, rev, denom);
        let pur = p_fwd.max(p_rev);
        if best.is_none_or(|(_, b)| pur > b) {
            best = Some((canon.as_slice(), pur));
        }
    }
    best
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

/// Builds deduplicated `(canonical, forward, revcomp)` motif lookup triples across `loci`.
#[must_use]
pub fn compile_catalog_motif_table(loci: &[LocusSpec]) -> Vec<(Vec<u8>, Vec<u8>, Vec<u8>)> {
    let mut canons = BTreeSet::new();
    for loc in loci {
        for cm in &loc.canonical_motifs {
            if !cm.is_empty() {
                canons.insert(cm.clone());
            }
        }
    }
    canons
        .into_iter()
        .map(|cm| {
            let rc = tralala_core::seq::revcomp_bytes(&cm);
            (cm.clone(), cm, rc)
        })
        .collect()
}

#[derive(Debug, Clone)]
pub(crate) struct IrrPairCandidate {
    pub(crate) motif: Vec<u8>,
    pub(crate) coords: Option<(u32, u32, i64, i64)>,
    pub(crate) qual_score: f64,
}

type TileKey = (Vec<u8>, u32, u32);
type PixelList = Vec<(i64, i64)>;

/// Deduplicates `IrrPairCandidate`s on `(lane, tile)` within `2500 px` (`Opus M5`) and tallies motifs.
pub(crate) fn commit_deduped_irr_candidates(
    mut candidates: Vec<IrrPairCandidate>,
    counts_by_motif: &mut BTreeMap<Vec<u8>, u32>,
) {
    candidates.sort_by(|a, b| {
        a.motif
            .cmp(&b.motif)
            .then_with(|| b.qual_score.total_cmp(&a.qual_score))
    });
    let mut kept_coords: BTreeMap<TileKey, PixelList> = BTreeMap::new();
    for cand in candidates {
        if let Some((lane, tile, x, y)) = cand.coords {
            let list = kept_coords
                .entry((cand.motif.clone(), lane, tile))
                .or_default();
            let is_opt_dup = list.iter().any(|&(kx, ky)| {
                let dx = x - kx;
                let dy = y - ky;
                dx.saturating_mul(dx).saturating_add(dy.saturating_mul(dy)) < OPTICAL_DIST_SQ_MAX
            });
            if is_opt_dup {
                continue;
            }
            list.push((x, y));
        }
        *counts_by_motif.entry(cand.motif).or_insert(0) += 1;
    }
}

#[derive(Default)]
struct RescuePlan {
    wanted_by_qname: FxHashMap<Vec<u8>, Vec<(usize, u16)>>,
    sink_intervals: BTreeMap<usize, Vec<(u64, u64)>>,
    expected_irr_mates: usize,
    needs_unplaced_scan: bool,
}

fn build_rescue_plan(
    loci: &[LocusSpec],
    locus_reads: &[Vec<RawReadRecord>],
    num_refs: usize,
) -> RescuePlan {
    let mut plan = RescuePlan::default();

    for (loc_idx, (loc, bag)) in loci.iter().zip(locus_reads).enumerate() {
        let mut mask_by_qname: FxHashMap<&[u8], u8> = FxHashMap::default();
        for r in bag {
            if r.is_paired() && !r.is_secondary() && !r.is_supplementary() && !r.is_qc_fail() {
                let bit = if r.is_second_in_pair() { 2 } else { 1 };
                *mask_by_qname.entry(r.qname.as_slice()).or_insert(0) |= bit;
            }
        }
        collect_locus_missing_mates((loc_idx, loc, bag), &mask_by_qname, num_refs, &mut plan);
    }

    plan
}

fn collect_locus_missing_mates(
    locus_bundle: (usize, &LocusSpec, &[RawReadRecord]),
    mask_by_qname: &FxHashMap<&[u8], u8>,
    num_refs: usize,
    plan: &mut RescuePlan,
) {
    let (loc_idx, loc, bag) = locus_bundle;
    let near_beg = i64::try_from(loc.start0.saturating_sub(650)).unwrap_or(0);
    let near_end = i64::try_from(loc.end.saturating_add(650)).unwrap_or(i64::MAX);

    for r in bag {
        if !r.is_paired()
            || r.is_unmapped()
            || r.is_secondary()
            || r.is_supplementary()
            || r.mapq < 10
        {
            continue;
        }
        if r.lead_soft_clip.max(r.trail_soft_clip) >= 12 {
            plan.needs_unplaced_scan = true;
        }
        let mask = mask_by_qname.get(r.qname.as_slice()).copied().unwrap_or(0);
        if mask == 3 {
            continue;
        }
        let wanted_flag = if r.is_first_in_pair() {
            0x80_u16
        } else {
            0x40_u16
        };
        plan.wanted_by_qname
            .entry(r.qname.clone())
            .or_default()
            .push((loc_idx, wanted_flag));

        let near_boundary = r.end0 >= near_beg && r.pos0 <= near_end;
        if near_boundary {
            plan.expected_irr_mates += 1;
            plan.needs_unplaced_scan = true;
        }
        if let Ok(m_ref) = usize::try_from(r.next_ref_id)
            && m_ref < num_refs
            && let Ok(m_pos) = u64::try_from(r.next_pos0)
        {
            plan.sink_intervals.entry(m_ref).or_default().push((
                m_pos.saturating_sub(SINK_WINDOW_PAD_BP),
                m_pos.saturating_add(SINK_WINDOW_PAD_BP),
            ));
        }
    }
}

struct SinkSweepState<'a> {
    motif_table: &'a [(Vec<u8>, Vec<u8>, Vec<u8>)],
    rescued_keys: FxHashSet<(usize, Vec<u8>, u16)>,
    pending_mates: FxHashMap<Vec<u8>, RawReadRecord>,
    irr_candidates: Vec<IrrPairCandidate>,
    recovered_irr_mates: usize,
}

impl SinkSweepState<'_> {
    fn ingest_record(
        &mut self,
        raw: RawReadRecord,
        wanted_by_qname: &FxHashMap<Vec<u8>, Vec<(usize, u16)>>,
        locus_reads: &mut [Vec<RawReadRecord>],
    ) {
        if raw.is_secondary() || raw.is_supplementary() || raw.is_qc_fail() {
            return;
        }
        let mate_bit = raw.flag & 0xC0;
        if let Some(targets) = wanted_by_qname.get(&raw.qname) {
            let is_irr = best_catalog_motif_purity(&raw.seq, self.motif_table)
                .is_some_and(|(_, pur)| pur >= ANCHOR_IRR_MIN_PURITY);
            let mut matched_any = false;
            for &(loc_idx, want_bit) in targets {
                if (want_bit == 0 || mate_bit == want_bit)
                    && self
                        .rescued_keys
                        .insert((loc_idx, raw.qname.clone(), mate_bit))
                {
                    locus_reads[loc_idx].push(raw.clone());
                    matched_any = true;
                }
            }
            if matched_any {
                if is_irr {
                    self.recovered_irr_mates += 1;
                }
                return;
            }
        }
        if !raw.is_paired() {
            return;
        }
        let Some((cm, pur)) = best_catalog_motif_purity(&raw.seq, self.motif_table) else {
            return;
        };
        if pur < PURE_IRR_MIN_PURITY {
            return;
        }
        if let Some(prev) = self.pending_mates.remove(&raw.qname)
            && (prev.flag & 0xC0) != mate_bit
            && let Some((cm_prev, pur_prev)) =
                best_catalog_motif_purity(&prev.seq, self.motif_table)
            && pur_prev >= PURE_IRR_MIN_PURITY
            && cm_prev == cm
        {
            self.irr_candidates.push(IrrPairCandidate {
                motif: cm.to_vec(),
                coords: prev.illumina_coords.or(raw.illumina_coords),
                qual_score: prev.mean_qual() + raw.mean_qual(),
            });
        } else {
            self.pending_mates.insert(raw.qname.clone(), raw);
        }
    }
}

/// Executes dynamic mate-guided sink chasing and `EOF` unplaced `IRR` sweep on an indexed `BAM`.
pub(crate) fn rescue_mates_and_harvest_sinks(
    reader: &mut BamIndexedReader,
    loci: &[LocusSpec],
    locus_reads: &mut [Vec<RawReadRecord>],
) -> Result<GlobalIrrPool, IoError> {
    let num_refs = reader.header().contigs().len();
    let plan = build_rescue_plan(loci, locus_reads, num_refs);
    let motif_table = compile_catalog_motif_table(loci);
    let mut state = SinkSweepState {
        motif_table: &motif_table,
        rescued_keys: FxHashSet::default(),
        pending_mates: FxHashMap::default(),
        irr_candidates: Vec::new(),
        recovered_irr_mates: 0,
    };

    for (ref_id, ivs) in &plan.sink_intervals {
        let merged = coalesce_genomic_intervals(ivs, COALESCE_GAP_BP);
        if merged.is_empty() {
            continue;
        }
        let records = reader.fetch_intervals_by_id(*ref_id, &merged)?;
        for rec in &records {
            state.ingest_record(bam_record_to_raw(rec), &plan.wanted_by_qname, locus_reads);
        }
    }

    let unplaced_small = reader.index().unplaced_count().is_none_or(|n| n <= 250_000);
    if (plan.needs_unplaced_scan || unplaced_small) && !motif_table.is_empty() {
        reader.for_each_unplaced(|rec| {
            state.ingest_record(bam_record_to_raw(rec), &plan.wanted_by_qname, locus_reads);
            Ok(())
        })?;
    }

    let mut counts_by_motif = BTreeMap::new();
    commit_deduped_irr_candidates(state.irr_candidates, &mut counts_by_motif);

    let capture_efficiency = if plan.expected_irr_mates >= 4 {
        let num = usize_to_f64(state.recovered_irr_mates) + 1.0;
        let den = usize_to_f64(plan.expected_irr_mates) + 1.0;
        (num / den).clamp(0.15, 1.0)
    } else {
        1.0
    };

    Ok(GlobalIrrPool {
        counts_by_motif,
        capture_efficiency,
    })
}
