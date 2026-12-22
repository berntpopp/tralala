//! The spans each locus harvests (its window and its paralogs), and the reads placed in them.

use std::collections::BTreeMap;

use tralala_core::catalog::LocusSpec;
use tralala_core::genotype::{HeldRead, RawReadRecord, ReadBag, TechMode};

use crate::bam::{BamHeader, BamRecord};
use crate::bgzf::VirtualOffset;
use crate::error::IoError;
use crate::harvest::bam_convert::{bam_record_to_raw, resolve_bam_contig_id};
use crate::harvest::sink::coalesce_genomic_intervals;
use crate::harvest::source::{
    FetchMode, Fetched, IndexedAlignments, contig_runs, fetch_jobs_in_order,
};
use crate::io_stats::{self, IoSource};

const SHORT_HARVEST_PAD_BP: u64 = 2_500;
const AUTO_HARVEST_PAD_BP: u64 = 5_000;
const REGION_MERGE_GAP_BP: u64 = 4_096;
const CPG_METH_WINDOW_PAD_BP: u64 = 500;

#[derive(Clone, Copy)]
pub(super) struct TargetSpan {
    pub(super) locus_idx: usize,
    pub(super) start0: u64,
    pub(super) end: u64,
    pub(super) prefix_max_end: u64,
    pub(super) is_paralog: bool,
}

fn harvest_pad_bp(locus: &LocusSpec, tech_hint: TechMode) -> u64 {
    match tech_hint {
        TechMode::ShortRead => locus.flank_bp.clamp(1_500, SHORT_HARVEST_PAD_BP),
        TechMode::Auto | TechMode::HiFi | TechMode::Ont | TechMode::Clr => locus
            .flank_bp
            .clamp(SHORT_HARVEST_PAD_BP, AUTO_HARVEST_PAD_BP),
    }
}

pub(super) fn build_contig_target_spans(
    header: &BamHeader,
    loci: &[LocusSpec],
    tech_hint: TechMode,
) -> BTreeMap<usize, Vec<TargetSpan>> {
    let mut by_ref: BTreeMap<usize, Vec<TargetSpan>> = BTreeMap::new();
    for (loc_idx, loc) in loci.iter().enumerate() {
        let pad = harvest_pad_bp(loc, tech_hint);
        if let Some(ref_id) = resolve_bam_contig_id(header, &loc.chrom) {
            let max_len = header.contigs()[ref_id].len;
            by_ref.entry(ref_id).or_default().push(TargetSpan {
                locus_idx: loc_idx,
                start0: loc.start0.saturating_sub(pad),
                end: loc.end.saturating_add(pad).min(max_len).max(loc.start0 + 1),
                prefix_max_end: 0,
                is_paralog: false,
            });
        }
        for par in &loc.paralogs {
            if let Some(p_id) = resolve_bam_contig_id(header, &par.chrom) {
                let max_len = header.contigs()[p_id].len;
                by_ref.entry(p_id).or_default().push(TargetSpan {
                    locus_idx: loc_idx,
                    start0: par.start0.saturating_sub(500),
                    end: par.end.saturating_add(500).min(max_len).max(par.start0 + 1),
                    prefix_max_end: 0,
                    is_paralog: true,
                });
            }
        }
    }
    for spans in by_ref.values_mut() {
        spans.sort_unstable_by_key(|s| (s.start0, s.end, s.locus_idx, s.is_paralog));
        let mut running_max = 0_u64;
        for s in spans {
            running_max = running_max.max(s.end);
            s.prefix_max_end = running_max;
        }
    }
    by_ref
}

pub(super) fn candidate_span_slice(
    spans: &[TargetSpan],
    rec_beg: u64,
    rec_end: u64,
) -> &[TargetSpan] {
    let hi = spans.partition_point(|s| s.start0 < rec_end);
    let lo = spans[..hi].partition_point(|s| s.prefix_max_end <= rec_beg);
    &spans[lo..hi]
}

fn resolve_locus_cpg_meth(
    rec: &BamRecord,
    raw: &RawReadRecord,
    loc: &LocusSpec,
    is_paralog: bool,
) -> Option<f32> {
    let fallback = rec.mean_cpg_methylation?;
    if is_paralog {
        return Some(fallback);
    }
    let win_beg = loc.start0.saturating_sub(CPG_METH_WINDOW_PAD_BP);
    let win_end = loc.end.saturating_add(CPG_METH_WINDOW_PAD_BP);
    raw.project_ref_span_to_query(win_beg, win_end)
        .and_then(|(qb, qe)| rec.cpg_methylation_in_query_range(qb, qe))
        .map_or(Some(fallback), |(mean_p, _)| Some(mean_p))
}

/// `rec` as each locus whose spans it overlaps holds it, in span order: packed once, the copies
/// sharing its bytes, each with the `CpG` mean of the locus's first such span.
pub(super) fn place_at_loci(
    rec: &BamRecord,
    spans: &[TargetSpan],
    loci: &[LocusSpec],
) -> Vec<(usize, HeldRead)> {
    let Ok(rec_beg) = u64::try_from(rec.pos0) else {
        return Vec::new();
    };
    let mut hits: Vec<&TargetSpan> = Vec::new();
    for sp in candidate_span_slice(spans, rec_beg, rec.reference_end0()) {
        if sp.end > rec_beg && !hits.iter().any(|h| h.locus_idx == sp.locus_idx) {
            hits.push(sp);
        }
    }
    if hits.is_empty() {
        return Vec::new();
    }
    let raw = bam_record_to_raw(rec);
    let cpg =
        |sp: &&TargetSpan| resolve_locus_cpg_meth(rec, &raw, &loci[sp.locus_idx], sp.is_paralog);
    let means: Vec<Option<f32>> = hits.iter().map(cpg).collect();
    let held = HeldRead::new(raw);
    if let ([sp], [mean]) = (&hits[..], &means[..]) {
        return vec![(sp.locus_idx, held.with_cpg_meth(*mean))];
    }
    let held = held.shared();
    hits.iter()
        .zip(means)
        .map(|(sp, mean)| (sp.locus_idx, held.clone().with_cpg_meth(mean)))
        .collect()
}

/// One fetched record as its loci hold it: packed as it is decoded, so a fetch never holds the
/// whole records, nor any read of the merged gaps between spans.
struct PlacedRead {
    virtual_offset: VirtualOffset,
    end0: u64,
    copies: Vec<(usize, HeldRead)>,
}

impl Fetched for PlacedRead {
    fn virtual_offset(&self) -> VirtualOffset {
        self.virtual_offset
    }
    fn reference_end0(&self) -> u64 {
        self.end0
    }
    fn kept(&self) -> bool {
        !self.copies.is_empty()
    }
}

/// Fetches every locus span, each contig's merged intervals split into runs fetched in parallel
/// and assigned in run order ([`contig_runs`], [`fetch_jobs_in_order`]): equal to one serial
/// fetch per contig, whatever the run split or thread count. The fetch hands each record once
/// (by virtual offset; `CRAM`: by name, flag and start), so a locus holds it once.
pub(super) fn harvest_locus_spans<R: IndexedAlignments + Send>(
    readers: (&mut R, &(impl Fn() -> Result<R, IoError> + Sync)),
    loci: &[LocusSpec],
    effective_tech: TechMode,
    window_bp: u64,
) -> Result<Vec<ReadBag>, IoError> {
    let spans_by_ref = build_contig_target_spans(readers.0.header(), loci, effective_tech);
    io_stats::set_source(IoSource::Locus);
    io_stats::add_intervals(IoSource::Locus, spans_by_ref.values().map(Vec::len).sum());
    let merged = spans_by_ref.iter().map(|(&ref_id, spans)| {
        let raw_ivs: Vec<(u64, u64)> = spans.iter().map(|s| (s.start0, s.end)).collect();
        (
            ref_id,
            coalesce_genomic_intervals(&raw_ivs, REGION_MERGE_GAP_BP),
        )
    });
    let jobs = contig_runs(merged, window_bp);
    let place = |rec: &BamRecord| {
        let spans = usize::try_from(rec.ref_id)
            .ok()
            .and_then(|id| spans_by_ref.get(&id));
        let copies = match spans {
            Some(spans) if rec.duplex_code() != Some(-1) => place_at_loci(rec, spans, loci),
            _ => Vec::new(),
        };
        PlacedRead {
            virtual_offset: rec.virtual_offset,
            end0: rec.reference_end0(),
            copies,
        }
    };
    let mut locus_reads = vec![ReadBag::default(); loci.len()];
    fetch_jobs_in_order(
        readers,
        (&jobs, &place),
        FetchMode::Full,
        window_bp,
        |_, reads| {
            for (idx, held) in reads.into_iter().flat_map(|r| r.copies) {
                locus_reads[idx].push_held(held);
            }
        },
    )?;
    Ok(locus_reads)
}
