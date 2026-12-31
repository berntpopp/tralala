//! Short-read fragment reconciliation, mate-overlap merging, and 5-class classification.

use super::markdup::{CopyRule, DupJudge};
use std::collections::{BTreeMap, BTreeSet};

use crate::automaton::{DecompScratch, DecompositionResult};
use crate::catalog::LocusSpec;
use crate::catalog::types::CompiledSegment;
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::edge_chance::EdgeChance;
use crate::genotype::fragment_anchor::{
    FlankRepeatMemo, ReadAnchorHit, best_irr_motif_purity_with_kmers, locate_read_anchors_memo,
    mates_overlap_as_aligned,
};
use crate::genotype::fragment_span::{
    outer_pair_ref_span, spanning_repeat_bound, try_pair_spanning,
};
use crate::genotype::mate_merge::{chance_overlap, merge_overlapping_mates, template_mate_order};
use crate::genotype::params::ShortModelParams;
use crate::genotype::read_evidence::ReadEvidence;
use pair_irr::{PendingPairedIrr, has_flank_hit, settle_pending_irrs, try_pure_paired_irr};

#[path = "fragment_pair_irr.rs"]
mod pair_irr;
pub(crate) use pair_irr::AnchoredIrrRule;
#[path = "fragment_partial.rs"]
mod partial;
use crate::genotype::short::AllocatedIrrEvidence;
use crate::genotype::types::{AssayMode, EvidenceCounts, LocusRefContext, RawReadRecord};
use crate::genotype::unique_anchor::{UniqueFlank, flank_piece};
use crate::genotype::unit_kmers::UnitKmers;
use crate::genotype::weak_anchor::{irr_mate_bam_plus, irr_mate_end_llrs};
use crate::num::{f64_to_u32_clamped, stride_keep, u32_to_f64, usize_to_f64};
use crate::seq::revcomp_bytes;
pub(crate) use partial::FlankingPartialFrag;
pub(super) use partial::try_flanking_partial;
use partial::{Demoted, push_enclosing, settle_edge_cuts};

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
    /// The fit each branch's fit is measured against ([`crate::genotype::short_rates::feasible_fit_norm`]).
    pub(crate) fit_norm_ln: f64,
    /// Its read evidence when enabled ([`crate::genotype::read_evidence`]).
    pub(crate) ev: Option<ReadEvidence>,
    /// Units to an equally likely other count ([`super::run_soft`]); `None`: a hard count.
    pub(crate) run_alt: Option<i32>,
    /// Its sequence was read on the reverse strand (one read; a merged mate pair is `false`).
    pub(crate) read_reverse: bool,
    /// The tract length its flank words show ([`super::flank_span`]).
    pub(crate) flank_span_bp: Option<u32>,
}

/// Non-enclosing mate pair with 5' flank start `u_L` and 3' flank end `u_R`.
#[derive(Debug, Clone)]
pub(crate) struct SpanningPairFrag {
    pub(crate) obs_ref_span: i64,
    pub(crate) min_repeat_bp: u32,
    pub(crate) mapq: u8,
    /// The tail that set `min_repeat_bp` and its far-flank peak (`spanning_far_weight`).
    pub(crate) far_tail: Option<(FlankingPartialFrag, f64)>,
}

/// Flank-anchored read paired with an interior pure-repeat (`IRR`) mate.
#[derive(Debug, Clone)]
pub(crate) struct AnchoredIrrFrag {
    pub(crate) anchor_dist_bp: u32,
    /// Bp of the IRR mate explained by the repeat (`purity × length`): the purity-window end.
    pub(crate) irr_repeat_bp: u32,
    /// Anchored mate in the left flank (its near junction is the left one).
    pub(crate) anchored_left: bool,
    /// Length of the in-repeat mate.
    pub(crate) read_len: u32,
    /// Per candidate strand, [`end_flank_llrs`](crate::genotype::weak_anchor::end_flank_llrs) of its ends next to and away from the anchored mate's flank, and its unit phase.
    pub(crate) end_llrs: Vec<crate::genotype::weak_anchor::EndLlrs>,
    pub(crate) anchor_mapq: u8,
    pub(crate) canonical_motif: Vec<u8>,
    /// The anchor mate's flank piece is unique ([`UniqueFlank`]): the locus's own read.
    pub(crate) unique_anchor: bool,
    /// The in-repeat mate's bases: its pool label ([`crate::degenerate::mix_family`]).
    pub(crate) irr_seq: Vec<u8>,
    /// Active branches placing it by unit 12-mers, not its label (`short_grid::mark_kmer_branches`).
    pub(crate) kmer_branches: Vec<String>,
}

/// Reconciled short-read evidence across all 5 generative point-process classes.
#[derive(Debug, Clone, Default)]
pub(crate) struct ClassifiedFragments {
    pub(crate) enclosing: Vec<EnclosingFrag>,
    pub(crate) spanning_pairs: Vec<SpanningPairFrag>,
    pub(crate) flanking_partials: Vec<FlankingPartialFrag>,
    pub(crate) anchored_irrs: Vec<AnchoredIrrFrag>,
    /// Local `PairedIrr` qnames (one per template) keyed by canonical motif. They carry no
    /// locus information, so short-read calling pools them sample-wide (issue #25).
    pub(crate) local_paired_irrs: BTreeMap<Vec<u8>, BTreeSet<Vec<u8>>>,
    /// A satellite-embedded locus (`satellite.rs`): no pool claim.
    pub(crate) satellite_locus: bool,
    /// ... whose flank is too pure for any `IRR` to count (`irr_purity_bar_max`).
    pub(crate) satellite_irr_blind: bool,
    /// The reference flank is a satellite of the motif (with or without a contig): flag calls.
    pub(crate) satellite_flank: bool,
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

    /// The locus's own reads for `NoReads`: [`Self::local_count`] less the partials and
    /// anchored `IRR`s whose flank piece is not unique ([`UniqueFlank`]).
    #[must_use]
    pub(crate) fn own_count(&self) -> usize {
        let p = (self.flanking_partials.iter())
            .filter(|f| f.unique_anchor)
            .count();
        let a = (self.anchored_irrs.iter())
            .filter(|a| a.unique_anchor)
            .count();
        self.enclosing.len() + self.spanning_pairs.len() + p + a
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
            placed_long: 0,
        }
    }
}

#[derive(Default)]
struct ClassifySink {
    frags: ClassifiedFragments,
    pending_irrs: Vec<PendingPairedIrr>,
    edge_cuts: Vec<partial::EdgeCut>,
}

/// Whether a read end's `2 * min_anchor_bp` bases (`+` strand) lie in a literal of the locus:
/// its short flank piece is then the literal's (`DBQD2_XYLT1`'s `tail` holds the 5' flank's last
/// 7 bp `CGCTCGG`, so reads starting there made 0-unit enclosing alleles; ws-16).
fn in_literal(end: &[u8], env: &ClassifyEnv<'_>) -> bool {
    let k = end.len();
    let q = if env.locus.orientation_flip {
        revcomp_bytes(end)
    } else {
        end.to_vec()
    };
    k > 0
        && (env.locus.branches.iter().flat_map(|b| &b.segments)).any(
            |s| matches!(s, CompiledSegment::Fixed { seq, .. } if seq.windows(k).any(|w| w == q)),
        )
}

pub(super) fn left_side_anchor(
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
    if !read.is_unmapped()
        && !read.is_reverse()
        && read.pos0 >= 0
        && env.contig.is_none_or(|c| read.ref_id == c)
    {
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

pub(super) fn right_side_anchor(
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
    if !read.is_unmapped()
        && read.is_reverse()
        && read.pos0 >= 0
        && env.contig.is_none_or(|c| read.ref_id == c)
    {
        let p0 = u64::try_from(read.pos0).unwrap_or(0);
        let e0 = u64::try_from(read.end0.max(read.pos0)).unwrap_or(0);
        if p0 + env.p.mate_anchor_slack_bp >= locus.end && e0.saturating_sub(locus.end) <= max_ins {
            return Some((read.end0, 0));
        }
    }
    None
}

/// A template's identity for counting molecules: its mapped outer start, end and first read's
/// strand (what PCR copies share), or its name when a read is unmapped.
fn molecule_key(reads: &[&RawReadRecord]) -> Vec<u8> {
    let (Some(first), true) = (reads.first(), reads.iter().all(|r| !r.is_unmapped())) else {
        return reads.first().map(|r| r.qname.clone()).unwrap_or_default();
    };
    let start = reads.iter().map(|r| r.pos0).min().unwrap_or(first.pos0);
    let end = reads.iter().map(|r| r.end0).max().unwrap_or(first.end0);
    format!("{start}-{end}-{}", first.is_reverse()).into_bytes()
}

pub(super) struct ClassifyEnv<'a> {
    pub(super) locus: &'a LocusSpec,
    pub(super) ref_ctx: &'a LocusRefContext,
    max_ins: u64,
    pub(super) p: ShortModelParams,
    memo: FlankRepeatMemo,
    edge: EdgeChance,
    /// Locus contig; `None` (e.g. FASTQ-baited reads) skips the positional side-anchor contig check.
    contig: Option<i32>,
    sat: super::satellite::SatelliteGate,
    pub(super) unique: UniqueFlank,
    /// An `Amplicon` or `Cas9` library: every template has the same two ends.
    pub(super) fixed_ends: bool,
    /// [`SampleProfile::pure_pad_bp`]: an anchored IRR within it is a pure pair (ws-42e).
    pure_pad_bp: [usize; 2],
}

impl<'a> ClassifyEnv<'a> {
    fn new(
        (locus, ref_ctx): (&'a LocusSpec, &'a LocusRefContext),
        profile: &SampleProfile,
        contig: Option<i32>,
    ) -> Self {
        let mut p = profile.short_model;
        // Amplicon reads share their starts: one ambiguous junction drops every copy of an allele.
        p.junction_ref_check &= profile.assay != AssayMode::Amplicon;
        let max_ins = (profile.max_insert as u64).max(p.default_max_insert_bp as u64);
        Self {
            locus,
            ref_ctx,
            max_ins,
            p,
            memo: FlankRepeatMemo::default(),
            edge: EdgeChance::new(locus, ref_ctx, &p),
            contig,
            sat: super::satellite::SatelliteGate::new((locus, ref_ctx), contig, max_ins, &p),
            unique: UniqueFlank::new(
                locus,
                p.sink_gate.no_reads.min_unique_anchor_bp,
                p.sink_gate.pure_irr.min_purity,
            ),
            fixed_ends: matches!(profile.assay, AssayMode::Amplicon | AssayMode::Cas9),
            pure_pad_bp: profile.pure_pad_bp,
        }
    }

    /// The locus [`UnitKmers`], built once in the memo (shared with flank anchoring).
    pub(super) fn unit_kmers(&self) -> Option<&UnitKmers> {
        self.memo.unit_kmers(self.locus)
    }

    fn anchor(&self, read: &RawReadRecord) -> ReadAnchorHit {
        let ctx = (self.locus, &self.p, &self.memo, self.contig);
        let mut hit = locate_read_anchors_memo(read, self.ref_ctx, ctx);
        self.sat.place_anchors(read, &mut hit);
        hit
    }

    fn irr_purity(&self, s: &[u8]) -> Option<(Vec<u8>, f64)> {
        best_irr_motif_purity_with_kmers(
            s,
            self.locus,
            self.unit_kmers(),
            self.p.purity_phase_window_bp,
        )
    }
}

fn classify_single_record(
    read: &RawReadRecord,
    env: &ClassifyEnv<'_>,
    scratch: &mut DecompScratch,
    sink: &mut ClassifySink,
) {
    let hit = env.anchor(read);
    let mapq = read_mapq(read, env.p.unmapped_mapq);
    if let (Some(le), Some(rs)) = (hit.left_end, hit.right_start)
        && le <= rs
    {
        let mol = molecule_key(&[read]);
        let demoted = push_enclosing(sink, (&hit, (le, rs)), (mapq, None, mol), env, scratch);
        sink.frags
            .flanking_partials
            .extend(demoted.and_then(|d| d.0));
        return;
    }
    if let Some(fp) = try_flanking_partial(read, &hit, mapq, env, scratch) {
        sink.frags.flanking_partials.push(fp);
        return;
    }
    if !read.is_paired()
        && hit.is_bare()
        && let Some((cm, pur)) = env.irr_purity(&read.seq)
        && pur >= env.p.single_irr_min_purity
    {
        sink.pending_irrs.push(PendingPairedIrr {
            motif: cm,
            qname: read.qname.clone(),
            fallback: None,
        });
    }
}

/// Coordinates `(ref_id, pos0, end0, flag)` for a merged mate pair: same-contig mapped mates
/// span both, a single mapped mate keeps its own coordinates, and cross-contig or both-unmapped
/// mates stay unplaced so coordinates from different contigs are never mixed.
pub(super) fn merged_pair_coords(r1: &RawReadRecord, r2: &RawReadRecord) -> (i32, i64, i64, u16) {
    match (r1.is_unmapped(), r2.is_unmapped()) {
        (false, false) if r1.ref_id == r2.ref_id => {
            (r1.ref_id, r1.pos0.min(r2.pos0), r1.end0.max(r2.end0), 0)
        }
        (true, false) => (r2.ref_id, r2.pos0, r2.end0, 0),
        (false, true) => (r1.ref_id, r1.pos0, r1.end0, 0),
        _ => (-1, -1, -1, 0x4),
    }
}

fn try_merged_pair(
    pair: (&RawReadRecord, &RawReadRecord),
    env: &ClassifyEnv<'_>,
    scratch: &mut DecompScratch,
    sink: &mut ClassifySink,
) -> bool {
    let (r1, r2) = pair;
    let Some(merged) = merge_overlapping_mates(r1, r2) else {
        return false;
    };
    let (ov_beg, ov_end) = merged.overlap_bounds;
    let geo = (env.ref_ctx, env.locus, &env.p, env.contig);
    if !mates_overlap_as_aligned((r1, r2), ov_end - ov_beg, geo) {
        return false;
    }
    let syn_len = merged.seq.len();
    let (ref_id, pos0, end0, flag) = merged_pair_coords(r1, r2);
    let mapq = pair_mapq(r1, r2, env.p.unmapped_mapq);
    let syn = RawReadRecord {
        qname: r1.qname.clone(),
        seq: merged.seq,
        qual: merged.qual,
        ref_id,
        pos0,
        end0,
        mapq,
        flag,
        ..RawReadRecord::default()
    };
    let hit = env.anchor(&syn);
    let ov = if hit.seq_plus == syn.seq {
        (ov_beg, ov_end)
    } else {
        (
            syn_len.saturating_sub(ov_end),
            syn_len.saturating_sub(ov_beg),
        )
    };
    if let (Some(le), Some(rs)) = (hit.left_end, hit.right_start)
        && le <= rs
        && !(le <= ov.0 && ov.1 <= rs)
        && !(env.fixed_ends && chance_overlap(merged.mismatches, ov, (le, rs), env.p.min_anchor_bp))
    {
        let mol = molecule_key(&[r1, r2]);
        let demoted = push_enclosing(sink, (&hit, (le, rs)), (syn.mapq, None, mol), env, scratch);
        sink.frags
            .flanking_partials
            .extend(demoted.and_then(|d| d.0));
        return true;
    }
    false
}

fn try_anchored_irr_direction(
    (anc_r, anc_h): (&RawReadRecord, &ReadAnchorHit),
    (irr_r, irr_h): (&RawReadRecord, &ReadAnchorHit),
    env: &ClassifyEnv<'_>,
) -> Option<AnchoredIrrFrag> {
    // A read whose anchors were dropped as ambiguous (a tandem copy's) is no evidence at all.
    if !irr_h.is_bare() || anc_h.ambiguous_end {
        return None;
    }
    if anc_r.mapq < env.p.min_irr_anchor_mapq && !anc_r.is_unmapped() {
        return None;
    }
    let (cm, pur) = env.irr_purity(&irr_r.seq)?;
    if pur < env.p.anchored_irr_min_purity || !env.sat.irr_ok(pur) {
        return None;
    }
    let placed = (env.locus, env.ref_ctx);
    if super::background::is_flank_placed(irr_r, placed, (env.contig, &cm), &env.p) {
        return None;
    }
    let (d_f, left) = if let Some((u_l, _)) = left_side_anchor(anc_r, anc_h, env) {
        (i64::try_from(env.locus.start0).unwrap_or(0) - u_l, true)
    } else if let Some((u_r, _)) = right_side_anchor(anc_r, anc_h, env) {
        (u_r - i64::try_from(env.locus.end).unwrap_or(0), false)
    } else {
        return None;
    };
    let d_f = u32::try_from(d_f.max(0)).unwrap_or(0);
    if env.unique.clipped_repeat_anchor(anc_r, anc_h, left) {
        return None;
    }
    Some(AnchoredIrrFrag {
        anchor_dist_bp: d_f,
        irr_repeat_bp: f64_to_u32_clamped((pur * usize_to_f64(irr_r.seq.len())).floor()),
        anchored_left: left,
        read_len: u32::try_from(irr_r.seq.len()).unwrap_or(u32::MAX),
        end_llrs: irr_mate_end_llrs(
            irr_r,
            (left, irr_mate_bam_plus((anc_r, anc_h), irr_r, left), pur),
            (env.locus, env.ref_ctx),
            &env.p,
        ),
        anchor_mapq: read_mapq(anc_r, env.p.unmapped_mapq),
        canonical_motif: cm,
        unique_anchor: env.unique.is_unique(flank_piece(anc_r, anc_h, left)),
        irr_seq: irr_r.seq.clone(),
        kmer_branches: Vec::new(),
    })
}

/// The first mate that encloses the repeat is pushed (`None`). A mate demoted by a weak end
/// piece does not end the pair: the other mate, the spanning and `IRR` classes come first, and
/// its partial (`Some`) competes with the mates' own.
fn enclose_pair(
    (r1, r2): (&RawReadRecord, &RawReadRecord),
    (h1, h2): (&ReadAnchorHit, &ReadAnchorHit),
    (mapq, span): (u8, Option<i64>),
    (env, scratch): (&ClassifyEnv<'_>, &mut DecompScratch),
    sink: &mut ClassifySink,
) -> Option<Demoted> {
    let mut demoted = None;
    for h in [h1, h2] {
        if let (Some(le), Some(rs)) = (h.left_end, h.right_start)
            && le <= rs
        {
            let mol = molecule_key(&[r1, r2]);
            let fp = push_enclosing(sink, (h, (le, rs)), (mapq, span, mol), env, scratch)?;
            demoted = demoted.or(fp.0);
        }
    }
    Some(Demoted(demoted))
}

const fn read_mapq(r: &RawReadRecord, unmapped: u8) -> u8 {
    if r.is_unmapped() { unmapped } else { r.mapq }
}

fn pair_mapq(r1: &RawReadRecord, r2: &RawReadRecord, unmapped: u8) -> u8 {
    if r1.is_unmapped() && r2.is_unmapped() {
        unmapped
    } else {
        r1.mapq.max(r2.mapq)
    }
}

fn classify_pair_records(
    pair: (&RawReadRecord, &RawReadRecord),
    env: &ClassifyEnv<'_>,
    scratch: &mut DecompScratch,
    sink: &mut ClassifySink,
) {
    let (r1, r2) = pair;
    if try_merged_pair(pair, env, scratch, sink) {
        return;
    }
    let (h1, h2) = (env.anchor(r1), env.anchor(r2));
    let outer_span = outer_pair_ref_span(r1, r2);
    let mapq = pair_mapq(r1, r2, env.p.unmapped_mapq);

    let Some(Demoted(demoted)) =
        enclose_pair(pair, (&h1, &h2), (mapq, outer_span), (env, scratch), sink)
    else {
        return;
    };

    if let Some(mut sp) = try_pair_spanning(pair, (&h1, &h2), mapq, env) {
        spanning_repeat_bound(&mut sp, pair, (&h1, &h2), env, scratch);
        sink.frags.spanning_pairs.push(sp);
        return;
    }

    if let Some(airr) = try_anchored_irr_direction((r1, &h1), (r2, &h2), env)
        .or_else(|| try_anchored_irr_direction((r2, &h2), (r1, &h1), env))
    {
        pair_irr::push_anchored_irr(sink, airr, &r1.qname, env.pure_pad_bp);
        return;
    }
    let pirr = try_pure_paired_irr(pair, (&h1, &h2), env);
    if let Some(irr) = pirr.clone()
        && !has_flank_hit((&h1, &h2))
    {
        sink.pending_irrs.push(irr);
        return;
    }
    let fp1 = try_flanking_partial(r1, &h1, mapq, env, scratch);
    let fp2 = try_flanking_partial(r2, &h2, mapq, env, scratch);
    let best_fp = [fp1, fp2, demoted]
        .into_iter()
        .flatten()
        .reduce(|a, b| if a.overhang_bp >= b.overhang_bp { a } else { b });
    match (pirr, best_fp) {
        (Some(irr), fallback) => sink.pending_irrs.push(PendingPairedIrr { fallback, ..irr }),
        (None, Some(fp)) => sink.frags.flanking_partials.push(fp),
        (None, None) => {}
    }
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
    let p = profile.short_model;
    let contig = super::background::locus_contig(reads, locus);
    let env = ClassifyEnv::new((locus, ref_ctx), profile, contig);
    let mut by_qname: BTreeMap<&[u8], Vec<&RawReadRecord>> = BTreeMap::new();
    for r in reads {
        // Before thinning: parked satellite reads would stride out the locus's own templates.
        if !r.is_secondary() && !r.is_qc_fail() && !r.is_supplementary() && env.sat.keeps(r, locus)
        {
            by_qname.entry(r.qname.as_slice()).or_default().push(r);
        }
    }
    // Background before thinning: it holds no evidence, so it must not count toward the cap
    // (300x FRAXE/C9: ~3,850 templates, most background, strided out half the anchored IRRs).
    let groups: Vec<Vec<&RawReadRecord>> = by_qname
        .into_values()
        .map(|mut grp| {
            grp.sort_by(|a, b| template_mate_order(a, b));
            grp
        })
        .filter(|grp| {
            !super::background::is_distant_background_group(
                grp,
                locus,
                (contig, env.unit_kmers()),
                &p,
            )
        })
        .collect();
    let (total_grp, mut kept_grp) = (groups.len(), 0_usize);
    let mut sink = ClassifySink::default();
    let kept = |i: usize| stride_keep(i, total_grp, p.max_short_templates);
    let mut judge = DupJudge::for_groups((&groups, &kept), locus, CopyRule::of(&p));
    let mut kept_jobs = pair_irr::should_parallelize(locus, total_grp).then(Vec::new);
    for (idx, mut grp) in groups.into_iter().enumerate() {
        if !kept(idx) {
            continue;
        }
        kept_grp += 1;
        let taken_back = judge.as_mut().is_some_and(|j| j.takes_back(&grp, locus));
        let ukm = env.unit_kmers();
        grp.retain(|r| {
            !super::background::is_placed_elsewhere(r, (locus, ref_ctx), (contig, ukm), &p)
        });
        let dup = !taken_back
            && !grp
                .iter()
                .all(|r| SampleProfile::should_retain_read(r, profile.assay));
        if let Some(jobs) = kept_jobs.as_mut() {
            jobs.push((grp, dup));
        } else {
            classify_template(&grp, dup, (&env, scratch), &mut sink);
        }
    }
    if let Some(jobs) = kept_jobs.as_deref() {
        pair_irr::run_template_classifications(jobs, &env, scratch, &mut sink);
    }
    // No optical dedup: depth counts optical copies too; the qname set counts a template once.
    settle_pending_irrs(sink.pending_irrs, &mut sink.frags);
    env.sat.scrub(&mut sink.frags);
    settle_edge_cuts(sink.edge_cuts, &mut sink.frags, p.edge_insert_min_reads);
    super::run_soft::settle(&mut sink.frags.enclosing, locus);
    // Unthinned, every template is kept (1.0); no templates at all is NaN, which `min` drops.
    let ratio = (usize_to_f64(kept_grp) / usize_to_f64(total_grp)).min(1.0);
    (sink.frags, ratio)
}

/// Classifies one template; a `dup` (filtered `0x400`) template keeps only in-repeat classes: markdup
/// keys on coordinates, degenerate for in-repeat reads bwa parks on one tract, so it flags genuine ones.
fn classify_template(
    grp: &[&RawReadRecord],
    dup: bool,
    (env, scratch): (&ClassifyEnv<'_>, &mut DecompScratch),
    sink: &mut ClassifySink,
) {
    let f = &sink.frags;
    let lens = (
        f.enclosing.len(),
        f.spanning_pairs.len(),
        f.flanking_partials.len(),
        sink.edge_cuts.len(),
    );
    if grp.len() >= 2 {
        classify_pair_records((grp[0], grp[1]), env, scratch, sink);
    } else if let Some(single) = grp.first() {
        classify_single_record(single, env, scratch, sink);
    }
    if dup {
        let f = &mut sink.frags;
        f.enclosing.truncate(lens.0);
        f.spanning_pairs.truncate(lens.1);
        f.flanking_partials.truncate(lens.2);
        sink.edge_cuts.truncate(lens.3);
    }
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
#[cfg(test)]
pub(crate) fn reconcile_and_classify_short(
    reads: &[RawReadRecord],
    locus: &LocusSpec,
    ref_ctx: &LocusRefContext,
    profile: &SampleProfile,
    scratch: &mut DecompScratch,
) -> ClassifiedFragments {
    reconcile_and_classify_short_capped(reads, locus, ref_ctx, profile, scratch).0
}

#[cfg(test)]
#[path = "fragment_tests.rs"]
pub(crate) mod tests;
