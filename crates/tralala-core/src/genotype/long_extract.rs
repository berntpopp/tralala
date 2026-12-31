//! What each long read says about a locus: a spanned repeat, or one it ends inside.

use rayon::prelude::*;

use super::{censored, long_scratch};
use crate::automaton::{
    DecompScratch, DecompositionResult, decompose_slice, decompose_slice_with_spans,
};
use crate::catalog::LocusSpec;
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::flank_realign::FlankRealignMode;
use crate::genotype::flank_span::flank_span_bp;
use crate::genotype::fragment_anchor::{
    FlankRepeatMemo, ReadAnchorHit, best_irr_motif_purity, locate_read_anchors_memo,
};
use crate::genotype::long_phase::SpanningLongObs;
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::{LocusJob, RawReadRecord};

#[path = "long_boundary_snap.rs"]
mod long_boundary_snap;

/// Fewest repeat bases a read must end in to be a censored observation.
pub(super) const MIN_CENSORED_TAIL_BP: usize = 150;

/// A read that ends inside the repeat: the allele is at least `min_units` long.
#[derive(Debug, Clone)]
pub(super) struct CensoredLongObs {
    pub(super) tail_bp: u32,
    /// Units of the locus's own repeat, when the tail goes on past it ([`censored::foreign`]).
    pub(super) own_units: Option<u32>,
    pub(super) min_units: u32,
    pub(super) branch_id: String,
    pub(super) cpg_meth: Option<f32>,
    pub(super) mapq: u8,
    pub(super) hp: Option<u8>,
    pub(super) ev: Option<crate::genotype::read_evidence::ReadEvidence>,
}

/// The censored observation of a one-sided read. A tail holding more junk than repeat past the
/// junction fails the repeat test as a whole; when it starts as repeat it is trimmed first and
/// what is left must pass.
pub(super) fn try_extract_censored_obs(
    hit: &ReadAnchorHit,
    read: &RawReadRecord,
    (locus, p): (&LocusSpec, &ShortModelParams),
    scratch: &mut DecompScratch,
) -> Option<CensoredLongObs> {
    let (t_seq, t_qual) = match (hit.left_end, hit.right_start) {
        (Some(le), None) if hit.seq_plus.len().saturating_sub(le) >= MIN_CENSORED_TAIL_BP => {
            (&hit.seq_plus[le..], hit.qual_plus.get(le..))
        }
        (None, Some(rs)) if rs >= MIN_CENSORED_TAIL_BP => {
            (&hit.seq_plus[..rs], hit.qual_plus.get(..rs))
        }
        _ => return None,
    };
    let qs = t_qual.filter(|q| q.len() == t_seq.len());
    let dec = decompose_slice(locus, t_seq, qs, true, scratch);
    let at_start = hit.left_end.is_some();
    let whole = is_repeat_like(dec.purity, t_seq, (locus, p));
    if !whole && !starts_as_repeat((t_seq, qs), at_start, (locus, p), scratch) {
        return None;
    }
    let (t_seq, dec) = trim_censored_tail((t_seq, qs, dec), at_start, (locus, p), scratch)?;
    if !whole && !is_repeat_like(dec.purity, t_seq, (locus, p)) {
        return None;
    }
    // Whole units only: the size is a lower bound.
    let tail_bp = u32::try_from(t_seq.len()).unwrap_or(0);
    let raw_u = tail_bp.div_euclid(locus.primary_motif_len.max(1));
    Some(CensoredLongObs {
        ev: censored::evidence(
            hit,
            (t_seq, dec.repcn.max(raw_u), &dec),
            (locus, p),
            scratch,
        ),
        tail_bp,
        own_units: censored::foreign::own_units(t_seq, at_start, (locus, p.long_censored), scratch),
        min_units: dec.repcn.max(raw_u),
        branch_id: dec.branch_id,
        cpg_meth: read.cpg_meth,
        mapq: read.mapq,
        hp: read.hp,
    })
}

/// Whether the [`censored::LongCensoredParams::trim_window_bp`] of a longer tail next to the
/// junction are repeat.
fn starts_as_repeat(
    (t_seq, qs): (&[u8], Option<&[u8]>),
    at_start: bool,
    (locus, p): (&LocusSpec, &ShortModelParams),
    scratch: &mut DecompScratch,
) -> bool {
    let (n, w) = (t_seq.len(), p.long_censored.trim_window_bp);
    if w == 0 || n <= w {
        return false;
    }
    let at = if at_start { 0..w } else { n - w..n };
    let (seq, quals) = (&t_seq[at.clone()], qs.and_then(|q| q.get(at)));
    let purity = decompose_slice(locus, seq, quals, true, scratch).purity;
    is_repeat_like(purity, seq, (locus, p))
}

/// `(tail, decomposition)` cut by [`censored::trimmed_tail_len`] (re-decomposed when cut);
/// `None` when under [`MIN_CENSORED_TAIL_BP`] remains.
fn trim_censored_tail<'a>(
    (t_seq, qs, dec): (&'a [u8], Option<&[u8]>, DecompositionResult),
    at_start: bool,
    (locus, p): (&LocusSpec, &ShortModelParams),
    scratch: &mut DecompScratch,
) -> Option<(&'a [u8], DecompositionResult)> {
    let n = t_seq.len();
    let keep = censored::trimmed_tail_len(
        t_seq,
        at_start,
        &locus.motifs_ref_oriented,
        p.long_censored,
        |r| {
            let (w, q) = (&t_seq[r.clone()], qs.and_then(|q| q.get(r)));
            let purity = decompose_slice(locus, w, q, true, scratch).purity;
            is_repeat_like(purity, w, (locus, p))
        },
    );
    if keep >= n {
        return Some((t_seq, dec));
    }
    if keep < MIN_CENSORED_TAIL_BP {
        return None;
    }
    let kept = if at_start { 0..keep } else { n - keep..n };
    let (seq, quals) = (&t_seq[kept.clone()], qs.and_then(|q| q.get(kept)));
    Some((seq, decompose_slice(locus, seq, quals, true, scratch)))
}

/// Grammar purity >= `overflow_gap_min_decomp_purity` or an `IRR`-like motif purity >= 0.78.
fn is_repeat_like(
    decomp_purity: f64,
    slice: &[u8],
    (locus, p): (&LocusSpec, &ShortModelParams),
) -> bool {
    decomp_purity >= p.overflow_gap_min_decomp_purity
        || best_irr_motif_purity(slice, locus, p.purity_phase_window_bp)
            .is_some_and(|(_, q)| q >= 0.78)
}

const MAX_LONG_LOCUS_DIST_BP: u64 = 5_000;

/// Whether a mapped read's aligned interval lies on another contig or far outside the primary
/// locus window (e.g. a paralog read harvested for short-read rescue).
fn is_far_from_locus(r: &RawReadRecord, locus: &LocusSpec, contig: Option<i32>) -> bool {
    if r.is_unmapped() || r.pos0 < 0 {
        return false;
    }
    if contig.is_some_and(|cid| r.ref_id >= 0 && r.ref_id != cid) {
        return true;
    }
    if r.end0 <= r.pos0 {
        return false;
    }
    let margin = locus.flank_bp.max(MAX_LONG_LOCUS_DIST_BP);
    let pos0 = u64::try_from(r.pos0).unwrap_or(0);
    let end0 = u64::try_from(r.end0).unwrap_or(0);
    end0.saturating_add(margin) < locus.start0 || pos0 > locus.end.saturating_add(margin)
}

fn classify_one_long_read(
    (r_idx, r): (usize, &RawReadRecord),
    job: &LocusJob<'_>,
    (profile, short_model, contig): (&SampleProfile, &ShortModelParams, Option<i32>),
    (scratch, memo): (&mut DecompScratch, &FlankRepeatMemo),
) -> (Option<SpanningLongObs>, Option<CensoredLongObs>) {
    if !SampleProfile::should_retain_read(r, profile.assay)
        || r.is_supplementary()
        || is_far_from_locus(r, job.locus, contig)
    {
        return (None, None);
    }
    let mut hit = locate_read_anchors_memo(r, job.ref_ctx, (job.locus, short_model, memo, contig));
    long_boundary_snap::snap_boundaries(&mut hit, job.locus, job.ref_ctx);
    if let (Some(le), Some(rs)) = (hit.left_end, hit.right_start)
        && le <= rs
    {
        let rep_seq = hit.seq_plus[le..rs].to_vec();
        let rep_qual = if rs <= hit.qual_plus.len() {
            hit.qual_plus[le..rs].to_vec()
        } else {
            vec![30; rep_seq.len()]
        };
        let (decomp, unit_spans) =
            decompose_slice_with_spans(job.locus, &rep_seq, Some(&rep_qual), scratch);
        // Short slices (contractions) carry too few units to judge purity.
        let p = &profile.short_model;
        if rep_seq.len() >= 30 && !is_repeat_like(decomp.purity, &rep_seq, (job.locus, p)) {
            return (None, None);
        }
        let ev = censored::span_evidence(
            &hit,
            (le, rs),
            (&decomp, &unit_spans),
            (job.locus, p),
            scratch,
        );
        return (
            Some(SpanningLongObs {
                ev,
                read_idx: r_idx,
                repeat_seq: rep_seq,
                repeat_qual: rep_qual,
                decomp,
                unit_spans,
                hp: r.hp,
                cpg_meth: r.cpg_meth,
                snv_calls: Vec::new(),
                flank_span_bp: (job.locus.primary_motif_len
                    <= p.long_consensus.part_unit_max_motif_len)
                    .then(|| {
                        let tract = (job.locus.start0, job.locus.end);
                        flank_span_bp(&hit.seq_plus, (le, rs), tract, job.ref_ctx)
                    })
                    .flatten(),
            }),
            None,
        );
    }
    let c = (!r.off_target)
        .then(|| try_extract_censored_obs(&hit, r, (job.locus, &profile.short_model), scratch))
        .flatten();
    (None, c)
}

/// Whether a uniquely placed primary read is aligned across the whole locus and
/// `min_crossing_flank_bp` of either flank: such a read shows an allele, whatever its repeat.
fn crosses_locus(r: &RawReadRecord, job: &LocusJob<'_>, profile: &SampleProfile) -> bool {
    let (Ok(pos0), Ok(end0)) = (u64::try_from(r.pos0), u64::try_from(r.end0)) else {
        return false;
    };
    let flank = profile.short_model.long_second_allele.min_crossing_flank_bp;
    let placed = r.mapq >= profile.short_model.hemizygous.paralog_min_mapq.max(1);
    SampleProfile::should_retain_read(r, profile.assay)
        && !(r.is_supplementary() || r.is_unmapped() || r.off_target)
        && placed
        && pos0 + flank <= job.locus.start0
        && end0 >= job.locus.end + flank
}

/// The spanning and the censored reads, and how many reads [`crosses_locus`] holds for that are
/// neither: their repeat is deleted with its flank edges, or is not the locus's repeat.
pub(super) fn extract_long_observations(
    job: &LocusJob<'_>,
    profile: &SampleProfile,
) -> (Vec<SpanningLongObs>, Vec<CensoredLongObs>, usize) {
    // Flank realigner `on` is short-read only (#53): long reads keep their hard junctions.
    let mut sm = profile.short_model;
    if sm.flank_realign.mode == FlankRealignMode::On {
        sm.flank_realign.mode = FlankRealignMode::Off;
    }
    let contig = crate::genotype::background::locus_contig(job.reads, job.locus);
    let ctx = (profile, &sm, contig);
    let memo = FlankRepeatMemo::default();
    let par = job.locus.primary_motif_len > 12 && job.reads.len() >= 8;
    let items: Vec<_> = if par && rayon::current_num_threads() > 1 {
        let init = || long_scratch(profile, job);
        (job.reads.par_iter().enumerate())
            .map_init(init, |sc, pair| {
                classify_one_long_read(pair, job, ctx, (sc, &memo))
            })
            .collect()
    } else {
        let mut sc = long_scratch(profile, job);
        (job.reads.iter().enumerate())
            .map(|pair| classify_one_long_read(pair, job, ctx, (&mut sc, &memo)))
            .collect()
    };
    let (mut sp, mut ce) = (Vec::new(), Vec::new());
    let mut unread = 0;
    for ((s, c), r) in items.into_iter().zip(job.reads) {
        let lost = s.is_none() && c.is_none() && crosses_locus(r, job, profile);
        unread += usize::from(lost);
        sp.extend(s);
        ce.extend(c);
    }
    (sp, ce, unread)
}
