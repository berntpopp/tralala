//! Mate-rescue plan: which mates each locus wants, the sweep windows planned for them and for
//! reference sink tracts, and the `IRR` capture efficiency their outcome implies.

use rustc_hash::{FxHashMap, FxHashSet};
use std::collections::BTreeMap;
use tralala_core::catalog::LocusSpec;
use tralala_core::genotype::{HeldRead, ReadBag};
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
    /// Locally held pairs the sweep passes over ([`super::local_pairs::withheld_pairs`]).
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

pub(super) fn accumulate_locus_missing_mates(
    plan: &mut RescuePlan,
    base_idx: usize,
    loci: &[LocusSpec],
    locus_reads: &[ReadBag],
    limits: (usize, usize),
) {
    for (offset, (loc, bag)) in loci.iter().zip(locus_reads).enumerate() {
        let loc_idx = base_idx + offset;
        let mut mask_by_qname: FxHashMap<&[u8], u8> = FxHashMap::default();
        for r in bag {
            if is_primary_mate(r) {
                let bit = if r.flag() & 0x80 != 0 { 2 } else { 1 };
                *mask_by_qname.entry(r.qname()).or_insert(0) |= bit;
            }
        }
        collect_locus_missing_mates((loc_idx, loc, bag), &mask_by_qname, limits, plan);
    }
}

pub(super) fn build_rescue_plan(
    loci: &[LocusSpec],
    locus_reads: &[ReadBag],
    limits: (usize, usize),
) -> RescuePlan {
    let mut plan = RescuePlan::default();
    accumulate_locus_missing_mates(&mut plan, 0, loci, locus_reads, limits);
    plan
}

/// Distance beyond `[loc.start0, loc.end]` at which a confident (`MAPQ >= 10`) flank read whose
/// mate also points outside the ±1 kb zone is skipped from mate-rescue planning (`P5a`).
const OUTER_FLANK_SKIP_BP: u64 = 1_000;

/// Paired, and neither secondary, QC-fail nor supplementary.
fn is_primary_mate(r: &HeldRead) -> bool {
    r.flag() & (0x1 | 0x100 | 0x200 | 0x800) == 0x1
}

/// `true` for a confident (`MAPQ >= 10`) outer-edge flank read (`> 1,000 bp` outside
/// `[loc.start0, loc.end]`) whose mapped mate lies on the same contig and same distant side.
/// Skipped on loci without paralogs so harvest-boundary flank pairs never bloat `RescuePlan`.
fn is_outer_flank_pair(r: &HeldRead, loc: &LocusSpec, (outer_beg, outer_end): (i64, i64)) -> bool {
    if !loc.paralogs.is_empty() || r.mapq() < 10 || (r.flag() & 0x8) != 0 {
        return false;
    }
    let (pos0, end0) = r.ref_span();
    let (mate_ref, mate_pos0) = r.mate_place();
    if mate_ref != r.ref_id() || mate_pos0 < 0 {
        return false;
    }
    (end0 < outer_beg && mate_pos0 < outer_beg) || (pos0 > outer_end && mate_pos0 > outer_end)
}

fn collect_locus_missing_mates(
    locus_bundle: (usize, &LocusSpec, &ReadBag),
    mask_by_qname: &FxHashMap<&[u8], u8>,
    (num_refs, max_windows): (usize, usize),
    plan: &mut RescuePlan,
) {
    let (loc_idx, loc, bag) = locus_bundle;
    let mut windows = 0_usize;
    let near_beg = i64::try_from(loc.start0.saturating_sub(650)).unwrap_or(0);
    let near_end = i64::try_from(loc.end.saturating_add(650)).unwrap_or(i64::MAX);
    let outer = (
        i64::try_from(loc.start0.saturating_sub(OUTER_FLANK_SKIP_BP)).unwrap_or(0),
        i64::try_from(loc.end.saturating_add(OUTER_FLANK_SKIP_BP)).unwrap_or(i64::MAX),
    );
    let mut seen_qname: FxHashSet<&[u8]> = FxHashSet::default();

    for r in bag {
        if !is_primary_mate(r) || r.flag() & 0x4 != 0 {
            continue;
        }
        if mask_by_qname.get(r.qname()).copied().unwrap_or(0) == 3
            || is_outer_flank_pair(r, loc, outer)
            || (r.mapq() < 10 && windows >= max_windows)
            || !seen_qname.insert(r.qname())
        {
            continue;
        }
        let want_bit = if r.flag() & 0x40 != 0 { 0x80 } else { 0x40 };
        // Every mate is rescued (as the streaming path does): a paralogous flank leaves the anchor
        // MAPQ 0 while its mate, carrying the long allele, is parked off-locus. Only confident
        // anchors feed the IRR capture-efficiency estimate; the classifier gates IRR anchors itself.
        let (pos0, end0) = r.ref_span();
        let near_boundary = r.mapq() >= 10 && end0 >= near_beg && pos0 <= near_end;
        let (mate_ref, mate_pos0) = r.mate_place();
        let window = usize::try_from(mate_ref)
            .ok()
            .filter(|&m_ref| m_ref < num_refs)
            .zip(u64::try_from(mate_pos0).ok());
        plan.wanted_by_qname
            .entry(r.qname().to_vec())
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

#[cfg(test)]
mod tests {
    use super::*;
    use tralala_core::catalog::parse_trgt_catalog;
    use tralala_core::genotype::RawReadRecord;

    #[test]
    fn outer_edge_high_mapq_flank_pairs_are_skipped_from_rescue_plan() {
        let loci = parse_trgt_catalog("chr1\t5000\t5030\tID=L;MOTIFS=CAG;STRUC=(CAG)n\n").unwrap();
        let mk = |q: &str, mapq, pos0, next_ref_id, next_pos0| RawReadRecord {
            qname: q.as_bytes().to_vec(),
            flag: 0x41,
            ref_id: 0,
            mapq,
            pos0,
            end0: pos0 + 150,
            next_ref_id,
            next_pos0,
            ..RawReadRecord::default()
        };
        let bag = vec![
            // Outer-edge MAPQ 60 read (> 1 kb left/right) with same-side far mate -> skipped.
            mk("outer_left", 60, 3_000, 0, 2_700),
            mk("outer_right", 60, 6_500, 0, 6_900),
            // Outer-edge MAPQ 60 read with cross-contig or opposite-side mate -> kept.
            mk("outer_xchr", 60, 6_500, 1, 50_000),
            mk("outer_span", 60, 3_000, 0, 6_900),
            // Outer-edge MAPQ 60 read whose mate points into the locus zone -> kept.
            mk("outer_inward", 60, 3_000, 0, 4_800),
            // Outer-edge MAPQ 0 read -> kept (paralogous flank safety).
            mk("outer_lowq", 0, 3_000, 0, 2_700),
            // Near-boundary MAPQ 60 read -> kept.
            mk("near_ok", 60, 4_700, 1, 90_000),
        ];
        let plan = build_rescue_plan(&loci, &[ReadBag::from(bag)], (2, 16));
        for skipped in [b"outer_left".as_slice(), b"outer_right"] {
            assert!(!plan.wanted_by_qname.contains_key(skipped));
        }
        for kept in [
            b"outer_xchr".as_slice(),
            b"outer_span",
            b"outer_inward",
            b"outer_lowq",
            b"near_ok",
        ] {
            assert!(plan.wanted_by_qname.contains_key(kept));
        }
        assert_eq!(plan.expected_irr_mates, 1);
    }
}
