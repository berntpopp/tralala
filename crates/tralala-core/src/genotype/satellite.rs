//! Satellite-embedded loci (WS-5M2): a locus whose reference flank, read as a read, is itself
//! in-repeat for the locus motif (`HSat3` `AATGG` around `chr10:38.49M`). There a pure mate is
//! the flank's own satellite, not evidence of a longer allele, and short flank probes match reads
//! of any other copy, so: only reads placed nearby at `min_mapq` (or purer than the flank) are
//! classified, a flank anchor must sit where the alignment puts it, an anchored `IRR` mate must
//! be purer than the flank, local pure pairs are dropped and the locus claims no pool share
//! (its pure pairs cannot be told from the satellite's), and an allele a read cannot enclose
//! is flagged as a lower bound at capped `GQ`.

use serde::{Deserialize, Serialize};

use crate::catalog::LocusSpec;
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::fragment::ClassifiedFragments;
use crate::genotype::fragment_anchor::ReadAnchorHit;
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::{LocusCall, LocusRefContext, RawReadRecord};
use crate::genotype::unit_kmers::best_irr_motif_purity_with_kmers;

/// `STR_FLAGS` entry (and `SatelliteFlank` `FILTER`) of a flagged call.
pub const SATELLITE_FLAG: &str = "SATELLITE_FLANK";

/// The `"satellite_flank"` sub-section of `"sink_gate"`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct SatelliteFlankParams {
    /// Gate satellite-embedded loci (`true`; `false` is the legacy model).
    pub enabled: bool,
    /// Reference bp scanned on each side of the repeat (`500`, a fragment's reach) for a
    /// read-length window (`purity_phase_window_bp`) that scores in-repeat for a locus motif
    /// (`anchored_irr_min_purity`): such a flank emits pure mates by itself.
    pub scan_bp: usize,
    /// Smallest `MAPQ` of a read classified at such a locus (`20`): a satellite read of another
    /// copy matches the flank probes and is parked here at low `MAPQ`.
    pub min_mapq: u8,
    /// Largest disagreement in bp between a flank anchor's read offset and the read's
    /// alignment there (`30`): a probe hit elsewhere in a satellite read is no anchor.
    pub anchor_slack_bp: i64,
    /// Purity margin (`0.05`) by which an in-repeat mate must exceed the flank's best window
    /// to count as an anchored `IRR` (and to be kept when placed off the locus).
    pub irr_excess_purity: f64,
    /// Highest purity bar (`0.97`) at which `IRR`s stay usable: above it a read cannot be told
    /// from the near-pure flank, every `IRR` is dropped, and every call there is flagged (else a
    /// real expansion would come out at reference length, unflagged).
    pub irr_purity_bar_max: f64,
    /// `GQ` cap of a flagged call (`10`, the long-read `LowGQ` floor; below the short-read one): its long allele is a lower bound.
    pub max_gq: u32,
}

impl SatelliteFlankParams {
    /// The defaults, `const` for test fixtures.
    pub const DEFAULT: Self = Self {
        enabled: true,
        scan_bp: 500,
        min_mapq: 20,
        anchor_slack_bp: 30,
        irr_excess_purity: 0.05,
        irr_purity_bar_max: 0.97,
        max_gq: 10,
    };
}

impl Default for SatelliteFlankParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

/// The best locus-motif purity of a read-length window within `scan_bp` of the repeat when
/// it scores in-repeat (`anchored_irr_min_purity`): the flank then emits pure mates by itself.
#[must_use]
pub(crate) fn satellite_flank_purity(
    locus: &LocusSpec,
    ref_ctx: &LocusRefContext,
    p: &ShortModelParams,
) -> Option<f64> {
    let sp = p.sink_gate.satellite_flank;
    if !sp.enabled {
        return None;
    }
    let w = p.purity_phase_window_bp.max(30);
    let (left, right) = ref_ctx.flanks(locus);
    let left = &left[left.len().saturating_sub(sp.scan_bp)..];
    let right = &right[..right.len().min(sp.scan_bp)];
    let purity = |win: &[u8]| {
        best_irr_motif_purity_with_kmers(win, locus, None, w)
            .filter(|(m, _)| locus.canonical_motifs.contains(m))
            .map_or(0.0, |(_, pur)| pur)
    };
    let best = [left, right]
        .iter()
        .flat_map(|side| side.windows(w).step_by((w >> 2).max(1)).map(purity))
        .fold(0.0_f64, f64::max);
    (best >= p.anchored_irr_min_purity).then_some(best)
}

/// Per-locus read gate; inert off satellite loci and when the locus contig is unknown.
pub(crate) struct SatelliteGate {
    on: bool,
    /// The flank alone is a satellite (reference only, contig known or not): calls get flagged.
    flagged: bool,
    contig: i32,
    min_mapq: u8,
    slack: i64,
    span: (i64, i64),
    repeat: (i64, i64),
    /// Purity an in-repeat read needs here: the flank's best plus `irr_excess_purity`.
    irr_min_purity: f64,
    /// The bar is past `irr_purity_bar_max`: no `IRR` can count here.
    irr_blind: bool,
    window: usize,
}

impl SatelliteGate {
    pub(crate) fn new(
        (locus, ref_ctx): (&LocusSpec, &LocusRefContext),
        contig: Option<i32>,
        max_ins: u64,
        p: &ShortModelParams,
    ) -> Self {
        let reach = i64::try_from(max_ins).unwrap_or(0);
        let beg = i64::try_from(locus.start0).unwrap_or(0);
        let end = i64::try_from(locus.end).unwrap_or(0);
        let sp = p.sink_gate.satellite_flank;
        let purity = satellite_flank_purity(locus, ref_ctx, p);
        let flank = contig.and(purity);
        Self {
            on: flank.is_some(),
            flagged: purity.is_some(),
            irr_min_purity: flank.unwrap_or(0.0) + sp.irr_excess_purity,
            irr_blind: flank.is_some_and(|f| f + sp.irr_excess_purity > sp.irr_purity_bar_max),
            window: p.purity_phase_window_bp,
            contig: contig.unwrap_or(-1),
            min_mapq: sp.min_mapq,
            slack: sp.anchor_slack_bp,
            span: (beg - reach, end + reach),
            repeat: (beg, end),
        }
    }

    /// Whether `r` is classified: placed on the locus contig within a fragment at `min_mapq`,
    /// or, wherever placed, an in-repeat read purer than the flank (a longer allele's mate).
    pub(crate) fn keeps(&self, r: &RawReadRecord, locus: &LocusSpec) -> bool {
        let placed = !r.is_unmapped()
            && r.ref_id == self.contig
            && r.mapq >= self.min_mapq
            && r.pos0 < self.span.1
            && r.end0 > self.span.0;
        let pure = || {
            best_irr_motif_purity_with_kmers(&r.seq, locus, None, self.window)
                .is_some_and(|(_, pur)| self.irr_ok(pur))
        };
        !self.on || placed || pure()
    }

    /// Clears each flank anchor whose read offset is not where the alignment puts that flank
    /// junction (kept reads are placed forward, so `seq_plus` is the read as aligned).
    pub(crate) fn place_anchors(&self, r: &RawReadRecord, hit: &mut ReadAnchorHit) {
        if !self.on {
            return;
        }
        let forward = hit.seq_plus == r.seq;
        let off = |q: usize| i64::try_from(q).unwrap_or(i64::MAX);
        let read_start = r.pos0 - i64::from(r.lead_soft_clip);
        let read_end = r.end0 + i64::from(r.trail_soft_clip);
        let len = off(hit.seq_plus.len());
        if let Some(le) = hit.left_end
            && (!forward || (read_start + off(le) - self.repeat.0).abs() > self.slack)
        {
            (hit.left_end, hit.left_anchor_bp) = (None, 0);
        }
        if let Some(rs) = hit.right_start
            && (!forward || (read_end - (len - off(rs)) - self.repeat.1).abs() > self.slack)
        {
            (hit.right_start, hit.right_anchor_bp) = (None, 0);
        }
    }

    /// Whether an in-repeat mate of purity `pur` counts as an anchored `IRR`: a longer
    /// allele's read is purer than the degenerate flank satellite; a flank copy is not.
    pub(crate) fn irr_ok(&self, pur: f64) -> bool {
        !self.on || pur >= self.irr_min_purity
    }

    /// Drops local pure pairs (the flank's own satellite) and marks the locus, which then
    /// claims no pool share: its pure pairs cannot be told from the satellite's.
    pub(crate) fn scrub(&self, f: &mut ClassifiedFragments) {
        f.satellite_flank = self.flagged;
        if self.on {
            f.local_paired_irrs.clear();
            f.satellite_locus = true;
            f.satellite_irr_blind = self.irr_blind;
        }
    }
}

/// Flags (and caps the `GQ` of) a satellite-locus call (FASTQ-baited too: no contig) with an allele
/// no read can enclose (its length is a flanking lower bound), or any call at an `IRR`-blind one.
pub(crate) fn flag_call(call: &mut LocusCall, f: &ClassifiedFragments, profile: &SampleProfile) {
    let p = &profile.short_model;
    let anchors = f64::from(u32::try_from(p.enclosing_min_anchor_bp).unwrap_or(0));
    let enclosable = profile.mean_read_len - 2.0 * anchors;
    let unenclosed = call
        .alleles
        .iter()
        .any(|a| f64::from(a.allele_bp) > enclosable);
    if f.satellite_flank && (unenclosed || f.satellite_irr_blind) {
        call.gq = call.gq.min(p.sink_gate.satellite_flank.max_gq);
        call.str_flags.push(SATELLITE_FLAG.to_owned());
    }
}
