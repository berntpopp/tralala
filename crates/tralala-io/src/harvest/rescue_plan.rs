//! Mate-rescue plan: which mates each locus wants, the sweep windows planned for them and for
//! reference sink tracts, and the `IRR` capture efficiency their outcome implies.

use rustc_hash::{FxHashMap, FxHashSet};
use std::collections::BTreeMap;
use tralala_core::catalog::LocusSpec;
use tralala_core::genotype::{RawReadRecord, ReadBag};
use tralala_core::num::usize_to_f64;

use super::rescue_guard::WindowOrigin;
use super::{CatalogMotifTable, SINK_WINDOW_PAD_BP};
use crate::harvest::ref_sinks::SinkTract;

#[derive(Clone, Copy)]
pub(super) struct WantedTarget {
    pub(super) loc_idx: usize,
    pub(super) want_bit: u16,
    pub(super) near_boundary: bool,
    /// Contig and start of the mate window planned for it, if any.
    pub(super) window: Option<(usize, u64)>,
}

#[derive(Default)]
pub(super) struct RescuePlan {
    pub(super) wanted_by_qname: FxHashMap<Vec<u8>, Vec<WantedTarget>>,
    pub(super) local_paired_qnames: FxHashSet<Vec<u8>>,
    pub(super) sink_intervals: BTreeMap<usize, Vec<(u64, u64)>>,
    /// Why each `sink_intervals` entry was planned (same order): the rescue guard and the
    /// `TRL_DBG` window profile read it.
    pub(super) sink_origins: BTreeMap<usize, Vec<WindowOrigin>>,
    pub(super) expected_irr_mates: usize,
    /// Near-boundary mates in windows the rescue guard dropped: they are mapped there, so they
    /// would have been found; they count as recovered `IRR` mates (dropped windows are
    /// pileups, mostly satellite), never as missed ones.
    pub(super) dropped_near_mates: usize,
}

pub(super) fn build_rescue_plan(
    loci: &[LocusSpec],
    locus_reads: &[ReadBag],
    limits: (usize, usize),
) -> RescuePlan {
    let mut plan = RescuePlan::default();

    for (loc_idx, (loc, bag)) in loci.iter().zip(locus_reads).enumerate() {
        let bag = &bag.to_records()[..];
        let mut mask_by_qname: FxHashMap<&[u8], u8> = FxHashMap::default();
        for r in bag {
            if r.is_paired() && !r.is_secondary() && !r.is_supplementary() && !r.is_qc_fail() {
                let bit = if r.is_second_in_pair() { 2 } else { 1 };
                let entry = mask_by_qname.entry(r.qname.as_slice()).or_insert(0);
                *entry |= bit;
                if *entry == 3 {
                    plan.local_paired_qnames.insert(r.qname.clone());
                }
            }
        }
        collect_locus_missing_mates((loc_idx, loc, bag), &mask_by_qname, limits, &mut plan);
    }

    plan
}

fn collect_locus_missing_mates(
    locus_bundle: (usize, &LocusSpec, &[RawReadRecord]),
    mask_by_qname: &FxHashMap<&[u8], u8>,
    (num_refs, max_windows): (usize, usize),
    plan: &mut RescuePlan,
) {
    let (loc_idx, loc, bag) = locus_bundle;
    let mut windows = 0_usize;
    let near_beg = i64::try_from(loc.start0.saturating_sub(650)).unwrap_or(0);
    let near_end = i64::try_from(loc.end.saturating_add(650)).unwrap_or(i64::MAX);
    let mut seen_qname: FxHashSet<&[u8]> = FxHashSet::default();

    for r in bag {
        if !r.is_paired()
            || r.is_unmapped()
            || r.is_secondary()
            || r.is_supplementary()
            || r.is_qc_fail()
        {
            continue;
        }
        if mask_by_qname.get(r.qname.as_slice()).copied().unwrap_or(0) == 3
            || (r.mapq < 10 && windows >= max_windows)
            || !seen_qname.insert(r.qname.as_slice())
        {
            continue;
        }
        let want_bit = if r.is_first_in_pair() { 0x80 } else { 0x40 };
        // Every mate is rescued (as the streaming path does): a paralogous flank leaves the anchor
        // MAPQ 0 while its mate, carrying the long allele, is parked off-locus. Only confident
        // anchors feed the IRR capture-efficiency estimate; the classifier gates IRR anchors itself.
        let near_boundary = r.mapq >= 10 && r.end0 >= near_beg && r.pos0 <= near_end;
        let window = usize::try_from(r.next_ref_id)
            .ok()
            .filter(|&m_ref| m_ref < num_refs)
            .zip(u64::try_from(r.next_pos0).ok());
        plan.wanted_by_qname
            .entry(r.qname.clone())
            .or_default()
            .push(WantedTarget {
                loc_idx,
                want_bit,
                near_boundary,
                window: window
                    .map(|(m_ref, m_pos)| (m_ref, m_pos.saturating_sub(SINK_WINDOW_PAD_BP))),
            });
        plan.expected_irr_mates += usize::from(near_boundary);
        if let Some((m_ref, m_pos)) = window {
            plan.sink_intervals.entry(m_ref).or_default().push((
                m_pos.saturating_sub(SINK_WINDOW_PAD_BP),
                m_pos.saturating_add(SINK_WINDOW_PAD_BP),
            ));
            let origin = WindowOrigin::Mate(loc_idx);
            plan.sink_origins.entry(m_ref).or_default().push(origin);
            windows += 1;
        }
    }
}

/// Fetches the reference tracts of catalogue motifs where bwa parks in-repeat pairs
/// (see [`crate::harvest::ref_sinks`]); tracts of other motifs or unknown contigs are ignored.
pub(super) fn add_reference_sinks(
    plan: &mut RescuePlan,
    sinks: &[SinkTract],
    motif_table: &CatalogMotifTable,
    header: &crate::bam::BamHeader,
) {
    let wanted: FxHashSet<&[u8]> = motif_table
        .cyclic_motifs
        .iter()
        .map(|m| m.0.as_slice())
        .chain(
            motif_table
                .vntr_entries
                .iter()
                .map(|e| e.canon_motif.as_slice()),
        )
        .collect();
    for (i, t) in sinks
        .iter()
        .enumerate()
        .filter(|(_, t)| !t.long_read && wanted.contains(t.motif.as_slice()))
    {
        // FASTA (`1`) and BAM (`chr1`) naming may differ, as for the loci themselves.
        if let Some(id) = crate::harvest::bam_convert::resolve_bam_contig_id(header, &t.chrom) {
            plan.sink_intervals.entry(id).or_default().push((
                t.start0.saturating_sub(SINK_WINDOW_PAD_BP),
                t.end.saturating_add(SINK_WINDOW_PAD_BP),
            ));
            plan.sink_origins
                .entry(id)
                .or_default()
                .push(WindowOrigin::Sink(i));
        }
    }
}

/// `IRR` capture efficiency: recovered `IRR` mates over the near-boundary mates not recovered
/// as plain flank reads (`1.0` below 4 of them). Mates of guard-dropped windows count as
/// recovered `IRR`: so a drop can only raise it (shorter alleles), never inflate an allele.
pub(super) fn capture_efficiency(
    plan: &RescuePlan,
    recovered_irr: usize,
    recovered_plain: usize,
) -> f64 {
    let denom_mates = plan.expected_irr_mates.saturating_sub(recovered_plain);
    if denom_mates < 4 {
        return 1.0;
    }
    // Guard-dropped near mates were never decoded: split them IRR/plain by the share seen among
    // recovered near mates, so η matches the guard-off value whichever kind was dropped.
    let (irr, other) = (usize_to_f64(recovered_irr), usize_to_f64(recovered_plain));
    let irr_share = if irr + other > 0.0 {
        irr / (irr + other)
    } else {
        0.0
    };
    let dropped = usize_to_f64(plan.dropped_near_mates);
    let den = (usize_to_f64(denom_mates) - (1.0 - irr_share) * dropped).max(irr) + 1.0;
    let num = (irr + irr_share * dropped).min(den - 1.0) + 1.0;
    (num / den).clamp(0.15, 1.0)
}
