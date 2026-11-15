//! Short-read fragment reconciliation, mate-overlap merging, optical dedup, and 5-class classification.

use std::collections::{BTreeMap, BTreeSet};

use crate::automaton::{
    DecompScratch, DecompositionResult, decompose_slice, decompose_slice_with_branches,
};
use crate::catalog::LocusSpec;
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::fragment_anchor::{
    FlankRepeatMemo, ReadAnchorHit, best_irr_motif_purity_with_kmers, locate_read_anchors_memo,
};
use crate::genotype::mate_merge::{is_optical_duplicate_coord, merge_overlapping_mates};
use crate::genotype::params::ShortModelParams;
use crate::genotype::short::AllocatedIrrEvidence;
use crate::genotype::types::{EvidenceCounts, LocusRefContext, RawReadRecord};
use crate::genotype::unit_kmers::{UnitKmers, locus_has_multi_or_long_units};
use crate::num::{f64_to_u32_clamped, u32_to_f64, usize_to_f64};

type CasavaCoord = (u32, u32, i64, i64);

/// Enclosing short-read fragment spanning both 5' and 3' flanks.
#[derive(Debug, Clone)]
pub(crate) struct EnclosingFrag {
    pub(crate) repeat_seq: Vec<u8>,
    pub(crate) repeat_qual: Vec<u8>,
    pub(crate) eff_read_len: u32,
    pub(crate) min_anchor_bp: u32,
    pub(crate) mapq: u8,
    /// Outer flank reference span `(u_R - u_L)` when paired with a flank mate.
    pub(crate) outer_ref_span: Option<i64>,
    pub(crate) best_decomp: DecompositionResult,
    /// Per-branch `(repcn, ln_likelihood)` for every branch in `locus.branches`.
    pub(crate) branch_decomps: Vec<Option<(u32, f64)>>,
}

/// Non-enclosing mate pair with 5' flank start `u_L` and 3' flank end `u_R`.
#[derive(Debug, Clone, Copy)]
pub(crate) struct SpanningPairFrag {
    pub(crate) obs_ref_span: i64,
    pub(crate) min_repeat_bp: u32,
    pub(crate) mapq: u8,
}

/// Single-flank anchored read extending `min_units` into the repeat tract.
#[derive(Debug, Clone)]
pub(crate) struct FlankingPartialFrag {
    pub(crate) min_units: u32,
    pub(crate) overhang_bp: u32,
    pub(crate) mapq: u8,
    pub(crate) branch_id: String,
}

/// Flank-anchored read paired with an interior pure-repeat (`IRR`) mate.
#[derive(Debug, Clone)]
pub(crate) struct AnchoredIrrFrag {
    pub(crate) anchor_dist_bp: u32,
    /// Bp of the IRR mate explained by the repeat (`purity × length`): a read with ~12 bp of
    /// unanchorable flank still fits an allele shorter than the read.
    pub(crate) irr_repeat_bp: u32,
    pub(crate) anchor_mapq: u8,
    pub(crate) canonical_motif: Vec<u8>,
}

/// Reconciled short-read evidence across all 5 generative point-process classes.
#[derive(Debug, Clone, Default)]
pub(crate) struct ClassifiedFragments {
    pub(crate) enclosing: Vec<EnclosingFrag>,
    pub(crate) spanning_pairs: Vec<SpanningPairFrag>,
    pub(crate) flanking_partials: Vec<FlankingPartialFrag>,
    pub(crate) anchored_irrs: Vec<AnchoredIrrFrag>,
    /// Optical-deduplicated local `PairedIrr` qnames keyed by canonical motif. They carry no
    /// locus information, so short-read calling pools them sample-wide (issue #25).
    pub(crate) local_paired_irrs: BTreeMap<Vec<u8>, BTreeSet<Vec<u8>>>,
}

impl ClassifiedFragments {
    /// Whether any enclosing read (within one-unit stutter) or anchored `IRR` supports `repcn`.
    #[must_use]
    pub(crate) fn supports_units(&self, repcn: u32) -> bool {
        !self.anchored_irrs.is_empty()
            || self
                .enclosing
                .iter()
                .any(|e| e.best_decomp.repcn.abs_diff(repcn) <= 1)
    }

    /// Total count of local flank-associated fragments `N_local` (`Opus C1`).
    #[inline]
    #[must_use]
    pub(crate) fn local_count(&self) -> usize {
        self.enclosing.len()
            + self.spanning_pairs.len()
            + self.flanking_partials.len()
            + self.anchored_irrs.len()
    }

    #[must_use]
    pub(crate) fn to_evidence_counts(&self, total_pirr: u64) -> EvidenceCounts {
        EvidenceCounts {
            enclosing: u32::try_from(self.enclosing.len()).unwrap_or(u32::MAX),
            spanning_pairs: u32::try_from(self.spanning_pairs.len()).unwrap_or(u32::MAX),
            flanking_partial: u32::try_from(self.flanking_partials.len()).unwrap_or(u32::MAX),
            anchored_irr: u32::try_from(self.anchored_irrs.len()).unwrap_or(u32::MAX),
            paired_irr: u32::try_from(total_pirr).unwrap_or(u32::MAX),
            censored_long: 0,
        }
    }
}

#[derive(Clone)]
struct PendingPairedIrr {
    motif: Vec<u8>,
    qname: Vec<u8>,
    coords: Option<CasavaCoord>,
    qual_score: f64,
}

struct ClassifySink {
    frags: ClassifiedFragments,
    pending_irrs: Vec<PendingPairedIrr>,
}

fn build_enclosing_frag(
    hit: &ReadAnchorHit,
    bounds: (usize, usize),
    meta: (u8, Option<i64>),
    env: &ClassifyEnv<'_>,
    scratch: &mut DecompScratch,
) -> EnclosingFrag {
    let (le, rs) = bounds;
    let (mapq, outer_ref_span) = meta;
    let rep_seq = hit.seq_plus[le..rs].to_vec();
    let rep_qual = if rs <= hit.qual_plus.len() {
        hit.qual_plus[le..rs].to_vec()
    } else {
        vec![30; rep_seq.len()]
    };
    let (best_decomp, branch_decomps) =
        decompose_slice_with_branches(env.locus, &rep_seq, Some(&rep_qual), false, scratch);
    let min_anc = hit
        .left_anchor_bp
        .min(hit.right_anchor_bp)
        .clamp(env.p.enclosing_min_anchor_bp, env.p.enclosing_max_anchor_bp);
    EnclosingFrag {
        repeat_seq: rep_seq,
        repeat_qual: rep_qual,
        eff_read_len: u32::try_from(hit.seq_plus.len()).unwrap_or(150),
        min_anchor_bp: u32::try_from(min_anc).unwrap_or(10),
        mapq,
        outer_ref_span,
        best_decomp,
        branch_decomps,
    }
}

fn partial_repeat_bounds(
    read: &RawReadRecord,
    hit: &ReadAnchorHit,
    (locus, trim_max): (&LocusSpec, i64),
) -> Option<(usize, usize)> {
    let start_i = i64::try_from(locus.start0).unwrap_or(0);
    let end_i = i64::try_from(locus.end).unwrap_or(i64::MAX);
    match (hit.left_end, hit.right_start) {
        (Some(le), None) => {
            let end_idx = if !read.is_unmapped()
                && read.trail_soft_clip == 0
                && read.end0 > end_i
                && (read.end0 - end_i) < trim_max
            {
                let over = usize::try_from(read.end0 - end_i).unwrap_or(0);
                hit.seq_plus.len().saturating_sub(over).max(le)
            } else {
                hit.seq_plus.len()
            };
            Some((le, end_idx))
        }
        (None, Some(rs)) => {
            let lead_trim = if !read.is_unmapped()
                && read.lead_soft_clip == 0
                && read.pos0 >= 0
                && read.pos0 < start_i
                && (start_i - read.pos0) < trim_max
            {
                usize::try_from(start_i - read.pos0).unwrap_or(0).min(rs)
            } else {
                0
            };
            Some((lead_trim, rs))
        }
        _ => None,
    }
}

fn try_flanking_partial(
    read: &RawReadRecord,
    hit: &ReadAnchorHit,
    mapq: u8,
    env: &ClassifyEnv<'_>,
    scratch: &mut DecompScratch,
) -> Option<FlankingPartialFrag> {
    let (locus, p) = (env.locus, &env.p);
    let min_tail = (locus.primary_motif_len as usize).max(p.partial_min_tail_bp);
    let (beg, end) = partial_repeat_bounds(read, hit, (locus, p.partial_trim_max_bp))?;
    if end.saturating_sub(beg) < min_tail {
        return None;
    }
    let tail_s = &hit.seq_plus[beg..end];
    let tail_q = hit.qual_plus.get(beg..end).unwrap_or(&[]);
    let qs_opt = (tail_q.len() == tail_s.len()).then_some(tail_q);
    let dec = decompose_slice(locus, tail_s, qs_opt, true, scratch);
    if dec.repcn == 0 || dec.purity < p.partial_min_purity {
        return None;
    }
    Some(FlankingPartialFrag {
        min_units: dec.repcn,
        overhang_bp: u32::try_from(tail_s.len()).unwrap_or(0),
        mapq,
        branch_id: dec.branch_id,
    })
}

fn left_side_anchor(
    read: &RawReadRecord,
    hit: &ReadAnchorHit,
    env: &ClassifyEnv<'_>,
) -> Option<(i64, u32)> {
    let (locus, max_ins) = (env.locus, env.max_ins);
    let start_i = i64::try_from(locus.start0).ok()?;
    if let Some(le) = hit.left_end
        && hit.right_start.is_none()
    {
        let u_l = start_i - i64::try_from(le).unwrap_or(0);
        let ov = u32::try_from(hit.seq_plus.len().saturating_sub(le)).unwrap_or(0);
        return Some((u_l, ov));
    }
    if !read.is_unmapped() && !read.is_reverse() && read.pos0 >= 0 {
        let p0 = u64::try_from(read.pos0).unwrap_or(0);
        let e0 = u64::try_from(read.end0.max(read.pos0)).unwrap_or(0);
        if e0 <= locus.start0 + env.p.mate_anchor_slack_bp
            && locus.start0.saturating_sub(p0) <= max_ins
        {
            return Some((read.pos0, 0));
        }
    }
    None
}

fn right_side_anchor(
    read: &RawReadRecord,
    hit: &ReadAnchorHit,
    env: &ClassifyEnv<'_>,
) -> Option<(i64, u32)> {
    let (locus, max_ins) = (env.locus, env.max_ins);
    let end_i = i64::try_from(locus.end).ok()?;
    if let Some(rs) = hit.right_start
        && hit.left_end.is_none()
    {
        let right_flank_bp = hit.seq_plus.len().saturating_sub(rs);
        let u_r = end_i + i64::try_from(right_flank_bp).unwrap_or(0);
        let ov = u32::try_from(rs).unwrap_or(0);
        return Some((u_r, ov));
    }
    if !read.is_unmapped() && read.is_reverse() && read.pos0 >= 0 {
        let p0 = u64::try_from(read.pos0).unwrap_or(0);
        let e0 = u64::try_from(read.end0.max(read.pos0)).unwrap_or(0);
        if p0 + env.p.mate_anchor_slack_bp >= locus.end && e0.saturating_sub(locus.end) <= max_ins {
            return Some((read.end0, 0));
        }
    }
    None
}

fn outer_pair_ref_span(r1: &RawReadRecord, r2: &RawReadRecord) -> Option<i64> {
    if r1.is_unmapped() || r2.is_unmapped() || r1.ref_id != r2.ref_id {
        return None;
    }
    if r1.is_reverse() == r2.is_reverse() || r1.pos0 < 0 || r2.pos0 < 0 {
        return None;
    }
    let u_l = r1.pos0.min(r2.pos0);
    let u_r = r1.end0.max(r2.end0);
    (u_r > u_l && u_r - u_l <= 5_000).then_some(u_r - u_l)
}

struct ClassifyEnv<'a> {
    locus: &'a LocusSpec,
    ref_ctx: &'a LocusRefContext,
    max_ins: u64,
    unit_kmers: Option<UnitKmers>,
    p: ShortModelParams,
    memo: FlankRepeatMemo,
}

impl ClassifyEnv<'_> {
    fn irr_purity(&self, seq: &[u8]) -> Option<(Vec<u8>, f64)> {
        let w = self.p.purity_phase_window_bp;
        best_irr_motif_purity_with_kmers(seq, self.locus, self.unit_kmers.as_ref(), w)
    }
}

fn classify_single_record(
    read: &RawReadRecord,
    env: &ClassifyEnv<'_>,
    scratch: &mut DecompScratch,
    sink: &mut ClassifySink,
) {
    let hit = locate_read_anchors_memo(read, env.ref_ctx, (env.locus, &env.p, &env.memo));
    if let (Some(le), Some(rs)) = (hit.left_end, hit.right_start)
        && le <= rs
    {
        sink.frags.enclosing.push(build_enclosing_frag(
            &hit,
            (le, rs),
            (read.mapq, None),
            env,
            scratch,
        ));
        return;
    }
    if let Some(fp) = try_flanking_partial(read, &hit, read.mapq, env, scratch) {
        sink.frags.flanking_partials.push(fp);
        return;
    }
    if !read.is_paired()
        && hit.left_end.is_none()
        && hit.right_start.is_none()
        && let Some((cm, pur)) = env.irr_purity(&read.seq)
        && pur >= env.p.single_irr_min_purity
    {
        sink.pending_irrs.push(PendingPairedIrr {
            motif: cm,
            qname: read.qname.clone(),
            coords: read.illumina_coords,
            qual_score: read.mean_qual(),
        });
    }
}

fn try_merged_pair(
    pair: (&RawReadRecord, &RawReadRecord),
    env: &ClassifyEnv<'_>,
    scratch: &mut DecompScratch,
    out: &mut ClassifiedFragments,
) -> bool {
    let (r1, r2) = pair;
    let Some(merged) = merge_overlapping_mates(r1, r2) else {
        return false;
    };
    let (ov_beg, ov_end) = merged.overlap_bounds;
    let syn_len = merged.seq.len();
    let syn = RawReadRecord {
        qname: r1.qname.clone(),
        seq: merged.seq,
        qual: merged.qual,
        ref_id: if r1.is_unmapped() {
            r2.ref_id
        } else {
            r1.ref_id
        },
        pos0: if !r1.is_unmapped() && !r2.is_unmapped() {
            r1.pos0.min(r2.pos0)
        } else {
            r1.pos0.max(r2.pos0)
        },
        end0: r1.end0.max(r2.end0),
        mapq: r1.mapq.max(r2.mapq),
        flag: if r1.is_unmapped() && r2.is_unmapped() {
            0x4
        } else {
            0
        },
        ..RawReadRecord::default()
    };
    let hit = locate_read_anchors_memo(&syn, env.ref_ctx, (env.locus, &env.p, &env.memo));
    let (ov_in_plus_beg, ov_in_plus_end) = if hit.seq_plus == syn.seq {
        (ov_beg, ov_end)
    } else {
        (
            syn_len.saturating_sub(ov_end),
            syn_len.saturating_sub(ov_beg),
        )
    };
    if let (Some(le), Some(rs)) = (hit.left_end, hit.right_start)
        && le <= rs
        && !(le <= ov_in_plus_beg && ov_in_plus_end <= rs)
    {
        out.enclosing.push(build_enclosing_frag(
            &hit,
            (le, rs),
            (syn.mapq, None),
            env,
            scratch,
        ));
        return true;
    }
    false
}

fn try_anchored_irr_direction(
    anc: (&RawReadRecord, &ReadAnchorHit),
    irr: (&RawReadRecord, &ReadAnchorHit),
    env: &ClassifyEnv<'_>,
) -> Option<AnchoredIrrFrag> {
    let (anc_r, anc_h) = anc;
    let (irr_r, irr_h) = irr;
    if irr_h.left_end.is_some() || irr_h.right_start.is_some() {
        return None;
    }
    if anc_r.mapq < env.p.min_irr_anchor_mapq && !anc_r.is_unmapped() {
        return None;
    }
    let (cm, pur) = env.irr_purity(&irr_r.seq)?;
    if pur < env.p.anchored_irr_min_purity {
        return None;
    }
    let start_i = i64::try_from(env.locus.start0).unwrap_or(0);
    let end_i = i64::try_from(env.locus.end).unwrap_or(0);
    let d_f = if let Some((u_l, _)) = left_side_anchor(anc_r, anc_h, env) {
        u32::try_from((start_i - u_l).max(0)).unwrap_or(0)
    } else if let Some((u_r, _)) = right_side_anchor(anc_r, anc_h, env) {
        u32::try_from((u_r - end_i).max(0)).unwrap_or(0)
    } else {
        return None;
    };
    Some(AnchoredIrrFrag {
        anchor_dist_bp: d_f,
        irr_repeat_bp: f64_to_u32_clamped((pur * usize_to_f64(irr_r.seq.len())).floor()),
        anchor_mapq: if anc_r.is_unmapped() {
            env.p.unmapped_mapq
        } else {
            anc_r.mapq
        },
        canonical_motif: cm,
    })
}

fn try_pure_paired_irr(
    pair: (&RawReadRecord, &RawReadRecord),
    hits: (&ReadAnchorHit, &ReadAnchorHit),
    env: &ClassifyEnv<'_>,
) -> Option<PendingPairedIrr> {
    let (r1, r2) = pair;
    let (h1, h2) = hits;
    if h1.left_end.is_some()
        || h1.right_start.is_some()
        || h2.left_end.is_some()
        || h2.right_start.is_some()
    {
        return None;
    }
    let uk = env.unit_kmers.as_ref();
    let min_pur = if uk.is_some() {
        env.p.pair_irr_min_purity_kmers
    } else {
        env.p.pair_irr_min_purity
    };
    let (cm1, p1) = env.irr_purity(&r1.seq)?;
    let (cm2, p2) = env.irr_purity(&r2.seq)?;
    let same_vntr = cm1 == cm2
        || (env.locus.canonical_motifs.contains(&cm1) && env.locus.canonical_motifs.contains(&cm2));
    (p1 >= min_pur && p2 >= min_pur && same_vntr).then(|| PendingPairedIrr {
        motif: cm1,
        qname: r1.qname.clone(),
        coords: r1.illumina_coords.or(r2.illumina_coords),
        qual_score: r1.mean_qual() + r2.mean_qual(),
    })
}

fn try_pair_spanning(
    pair: (&RawReadRecord, &RawReadRecord),
    anchors: (&ReadAnchorHit, &ReadAnchorHit),
    mapq: u8,
    env: &ClassifyEnv<'_>,
) -> Option<SpanningPairFrag> {
    let (r1, r2) = pair;
    let (h1, h2) = anchors;
    let span_12 = left_side_anchor(r1, h1, env).zip(right_side_anchor(r2, h2, env));
    let span_21 = left_side_anchor(r2, h2, env).zip(right_side_anchor(r1, h1, env));
    let ((u_l, ov_l), (u_r, ov_r)) = span_12.or(span_21)?;
    (u_r > u_l).then_some(SpanningPairFrag {
        obs_ref_span: u_r - u_l,
        min_repeat_bp: ov_l.max(ov_r),
        mapq,
    })
}

fn classify_pair_records(
    pair: (&RawReadRecord, &RawReadRecord),
    env: &ClassifyEnv<'_>,
    scratch: &mut DecompScratch,
    sink: &mut ClassifySink,
) {
    let (r1, r2) = pair;
    if try_merged_pair(pair, env, scratch, &mut sink.frags) {
        return;
    }
    let h1 = locate_read_anchors_memo(r1, env.ref_ctx, (env.locus, &env.p, &env.memo));
    let h2 = locate_read_anchors_memo(r2, env.ref_ctx, (env.locus, &env.p, &env.memo));
    let outer_span = outer_pair_ref_span(r1, r2);
    let mapq = if r1.is_unmapped() && r2.is_unmapped() {
        env.p.unmapped_mapq
    } else {
        r1.mapq.max(r2.mapq)
    };

    for h in [&h1, &h2] {
        if let (Some(le), Some(rs)) = (h.left_end, h.right_start)
            && le <= rs
        {
            sink.frags.enclosing.push(build_enclosing_frag(
                h,
                (le, rs),
                (mapq, outer_span),
                env,
                scratch,
            ));
            return;
        }
    }

    if let Some(mut sp) = try_pair_spanning(pair, (&h1, &h2), mapq, env) {
        sp.min_repeat_bp = spanning_repeat_bound(sp.min_repeat_bp, pair, (&h1, &h2), env, scratch);
        sink.frags.spanning_pairs.push(sp);
        return;
    }

    if let Some(airr) = try_anchored_irr_direction((r1, &h1), (r2, &h2), env)
        .or_else(|| try_anchored_irr_direction((r2, &h2), (r1, &h1), env))
    {
        sink.frags.anchored_irrs.push(airr);
        return;
    }
    if let Some(pirr) = try_pure_paired_irr(pair, (&h1, &h2), env) {
        sink.pending_irrs.push(pirr);
        return;
    }

    let fp1 = try_flanking_partial(r1, &h1, mapq, env, scratch);
    let fp2 = try_flanking_partial(r2, &h2, mapq, env, scratch);
    if let Some(best_fp) = match (fp1, fp2) {
        (Some(a), Some(b)) => Some(if a.overhang_bp >= b.overhang_bp { a } else { b }),
        (a, b) => a.or(b),
    } {
        sink.frags.flanking_partials.push(best_fp);
    }
}

/// Lower bound on the allele from a spanning pair's repeat-side read: whole repeat units in its
/// overhang, capped by the overhang. Flank-like bases at either end and read errors would pass
/// a raw-overhang bound (FMR1 `CG|CGG..` 2 bp, OPDM1 6 bp); units do not. Mixed unit lengths
/// (DM2 CAGG/CA) and undecomposable tails keep the raw overhang less a slack (6 bp default).
fn spanning_repeat_bound(
    raw_bp: u32,
    (r1, r2): (&RawReadRecord, &RawReadRecord),
    (h1, h2): (&ReadAnchorHit, &ReadAnchorHit),
    env: &ClassifyEnv<'_>,
    scratch: &mut DecompScratch,
) -> u32 {
    let motifs = &env.locus.motifs_ref_oriented;
    let unit = env.locus.primary_motif_len;
    let loose = raw_bp.saturating_sub(env.p.spanning_mixed_unit_slack_bp);
    if motifs.iter().any(|m| m.len() != unit as usize) {
        return loose;
    }
    let units = [(r1, h1), (r2, h2)]
        .into_iter()
        .filter_map(|(r, h)| try_flanking_partial(r, h, 0, env, scratch))
        .map(|p| p.min_units)
        .max();
    units.map_or(loose, |u| raw_bp.min(u.saturating_mul(unit)))
}

type OpticalTileKey = (Vec<u8>, u32, u32);

fn deduplicate_optical_irrs(
    mut pending: Vec<PendingPairedIrr>,
) -> BTreeMap<Vec<u8>, BTreeSet<Vec<u8>>> {
    pending.sort_by(|a, b| {
        a.motif
            .cmp(&b.motif)
            .then_with(|| b.qual_score.total_cmp(&a.qual_score))
    });
    let mut kept_coords: BTreeMap<OpticalTileKey, Vec<CasavaCoord>> = BTreeMap::new();
    let mut counts: BTreeMap<Vec<u8>, BTreeSet<Vec<u8>>> = BTreeMap::new();

    for item in pending {
        if let Some(c) = item.coords {
            let seen = kept_coords
                .entry((item.motif.clone(), c.0, c.1))
                .or_default();
            if seen.iter().any(|&prev| is_optical_duplicate_coord(prev, c)) {
                continue;
            }
            seen.push(c);
        }
        counts.entry(item.motif).or_default().insert(item.qname);
    }
    counts
}

/// Bresenham stride: `true` when sorted group `idx` of `total` is kept under `cap` (`0` = no cap).
/// Keeps exactly `cap` evenly spaced groups when `total > cap`.
#[expect(
    clippy::integer_division,
    reason = "Bresenham deterministic stride over sorted qname groups"
)]
pub(crate) const fn stride_keep(idx: usize, total: usize, cap: usize) -> bool {
    cap == 0 || total <= cap || (idx * cap) / total != ((idx + 1) * cap) / total
}

/// Deterministically reconciles mates by `qname`, striding ultra-deep (`> max_short_templates`) panels
/// for copy-number solving while returning `(ClassifiedFragments, thin_ratio)`.
pub(crate) fn reconcile_and_classify_short_capped(
    reads: &[RawReadRecord],
    locus: &LocusSpec,
    ref_ctx: &LocusRefContext,
    profile: &SampleProfile,
    scratch: &mut DecompScratch,
) -> (ClassifiedFragments, f64) {
    let mut by_qname: BTreeMap<&[u8], Vec<&RawReadRecord>> = BTreeMap::new();
    for r in reads {
        if SampleProfile::should_retain_read(r, profile.assay) && !r.is_supplementary() {
            by_qname.entry(r.qname.as_slice()).or_default().push(r);
        }
    }
    let total_grp = by_qname.len();
    let p = profile.short_model;
    let env = ClassifyEnv {
        locus,
        ref_ctx,
        max_ins: (profile.max_insert as u64).max(p.default_max_insert_bp as u64),
        unit_kmers: locus_has_multi_or_long_units(locus).then(|| UnitKmers::from_locus(locus)),
        p,
        memo: FlankRepeatMemo::default(),
    };
    let mut sink = ClassifySink {
        frags: ClassifiedFragments::default(),
        pending_irrs: Vec::new(),
    };

    let contig = super::background::locus_contig(reads, locus);
    let mut kept_grp = 0_usize;
    for (idx, (_, mut grp)) in by_qname.into_iter().enumerate() {
        if !stride_keep(idx, total_grp, p.max_short_templates) {
            continue;
        }
        kept_grp += 1;
        grp.sort_by_key(|r| (r.is_second_in_pair(), r.is_unmapped(), r.pos0));
        if grp.len() >= 2
            && super::background::is_distant_background(
                (grp[0], grp[1]),
                locus,
                (contig, env.unit_kmers.as_ref()),
                &p,
            )
        {
            continue;
        }
        if grp.len() >= 2 {
            classify_pair_records((grp[0], grp[1]), &env, scratch, &mut sink);
        } else if let Some(single) = grp.first() {
            classify_single_record(single, &env, scratch, &mut sink);
        }
    }
    sink.frags.local_paired_irrs = deduplicate_optical_irrs(sink.pending_irrs);
    let ratio = if total_grp > p.max_short_templates {
        usize_to_f64(kept_grp) / usize_to_f64(total_grp)
    } else {
        1.0
    };
    (sink.frags, ratio)
}

/// Scales `SampleProfile` depth/rho and allocated global IRRs to match `thin_ratio`.
pub(crate) fn scale_ultra_deep_cn_inputs(
    profile: &SampleProfile,
    alloc: &AllocatedIrrEvidence,
    thin_ratio: f64,
) -> (SampleProfile, AllocatedIrrEvidence) {
    let (mut cn_prof, mut cn_alloc) = (profile.clone(), alloc.clone());
    if thin_ratio < 1.0 {
        cn_prof.flank_depth = (cn_prof.flank_depth * thin_ratio).max(1.0);
        cn_prof.rho *= thin_ratio;
        for c in cn_alloc.extra_counts.values_mut() {
            *c = f64_to_u32_clamped((u32_to_f64(*c) * thin_ratio).round());
        }
    }
    (cn_prof, cn_alloc)
}

/// Deterministically reconciles mates by `qname` and classifies short-read fragments (`Opus C4, I5, M5`).
pub(crate) fn reconcile_and_classify_short(
    reads: &[RawReadRecord],
    locus: &LocusSpec,
    ref_ctx: &LocusRefContext,
    profile: &SampleProfile,
    scratch: &mut DecompScratch,
) -> ClassifiedFragments {
    reconcile_and_classify_short_capped(reads, locus, ref_ctx, profile, scratch).0
}
