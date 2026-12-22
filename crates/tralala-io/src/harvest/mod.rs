//! Unified `BAM` (indexed + stream fallback) and `FASTQ` locus read harvester (`Opus C5, I9, I10`).

pub mod bam_convert;
pub mod family;
pub mod fastq_bait;
pub mod frag_gc;
mod motif_table;
mod off_target;
mod pending;
mod pooled;
pub mod profile;
mod purity;
mod ref_placed;
pub mod ref_sinks;
pub mod sink;
mod sink_profile;
pub(crate) mod source;
mod stream_rescue;
#[cfg(test)]
mod test_packs;

use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::path::Path;
use std::sync::Arc;

use rayon::prelude::*;
use rustc_hash::FxHashSet;
use tralala_core::catalog::{ChromClass, Karyotype, LocusSpec, SexInferenceParams};
use tralala_core::genotype::sink_gate::PureIrrParams;
use tralala_core::genotype::{
    AssayMode, GlobalIrrPool, HeldRead, LocusRefContext, RawReadRecord, ReadBag, ShortModelParams,
    TechMode,
};

use crate::bam::{BamHeader, BamIndexedReader, BamRecord, BamStreamReader};
use crate::bgzf::VirtualOffset;
use crate::error::IoError;
use crate::fasta::IndexedFasta;
use crate::harvest::source::{FetchMode, IndexedAlignments, contig_runs, fetch_jobs_in_order};
use crate::io_stats::{self, IoSource};

pub use bam_convert::{
    SexIndexCounts, bam_record_to_raw, canonical_human_contig_id, infer_sex_from_index,
    infer_sex_from_index_with_status, platform_hint_from_header, resolve_bam_contig_id,
    resolve_fasta_contig_name, resolve_locus_and_context, sex_index_counts,
};
pub use fastq_bait::harvest_fastq_files;
pub use pooled::{InputReads, harvest_pooled_loci};
pub use profile::{BamIrrProfile, profile_bam_file, write_profile_tsv};
pub use ref_sinks::SinkTract;
pub use sink::{
    CatalogMotifTable, VntrKmerEntry, best_catalog_motif_purity, coalesce_genomic_intervals,
    compile_catalog_motif_table,
};

const SHORT_HARVEST_PAD_BP: u64 = 2_500;
const AUTO_HARVEST_PAD_BP: u64 = 5_000;
const REGION_MERGE_GAP_BP: u64 = 4_096;
const CPG_METH_WINDOW_PAD_BP: u64 = 500;

/// Complete harvested evidence bundle across a locus catalog ready for parallel genotyping.
#[derive(Debug, Clone)]
pub struct HarvestedDataset {
    /// Sample identifier (`@RG SM:` or file stem).
    pub sample_name: String,
    /// Index read counts for `--sex auto` (`None` for `FASTQ`, `CRAM` and unindexed `BAM`).
    pub sex_counts: Option<SexIndexCounts>,
    /// Sequencing chemistry hint inferred from `BAM` `@RG`/`@PG` headers, if present.
    pub platform_hint: Option<TechMode>,
    /// Reference contig `(name, length)` list for `VCF` `##contig` headers.
    pub contigs: Vec<(String, u64)>,
    /// Resolved `LocusSpec` list (with `ReferenceGap`s populated).
    pub loci: Vec<LocusSpec>,
    /// Clamped per-locus reference flank windows and unpatched `VCF` `REF` alleles.
    pub ref_contexts: Vec<LocusRefContext>,
    /// Per-locus harvested `RawReadRecord` bags (including paralogs and rescued mates).
    pub locus_reads: Vec<ReadBag>,
    /// Sample-wide off-target sink and unplaced `*` `PairedIrr` pool (`Opus C5`).
    pub global_irr_pool: GlobalIrrPool,
    /// Whether the reference sink tracts were fetched: only indexed short-read harvests do.
    pub irr_sinks_used: bool,
    /// What the user should know of this harvest, one line each.
    pub notes: Vec<String>,
}

impl HarvestedDataset {
    /// `--sex auto` karyotype and whether it fell back to `XX` (no or non-WGS index counts).
    #[must_use]
    pub fn infer_sex(&self, p: &SexInferenceParams) -> (Karyotype, bool) {
        self.sex_counts
            .map_or((Karyotype::Xx, true), |c| c.infer(p))
    }

    /// Panel fallback for [`Self::infer_sex`]: see [`infer_sex_from_locus_depth`].
    #[must_use]
    pub fn infer_sex_from_loci(&self, p: &SexInferenceParams) -> Option<(Karyotype, f64)> {
        infer_sex_from_locus_depth(&self.loci, &self.locus_reads, p)
    }
}

/// `XX`/`XY` and the `chrX`/autosome ratio from the median primary-read depth over each
/// harvested locus and its flanks, non-PAR `chrX` against autosomes (#76: panels, where the
/// whole-genome index counts fail); `None` with too few loci carrying reads.
#[must_use]
pub fn infer_sex_from_locus_depth(
    loci: &[LocusSpec],
    bags: &[ReadBag],
    p: &SexInferenceParams,
) -> Option<(Karyotype, f64)> {
    let (mut x, mut auto) = (Vec::new(), Vec::new());
    for (l, bag) in loci.iter().zip(bags) {
        match l.chrom_class {
            ChromClass::Autosome => auto.push(flank_depth(l, bag)),
            ChromClass::X if l.start0 >= p.x_par1_end && l.end <= p.x_par2_start => {
                x.push(flank_depth(l, bag));
            }
            _ => {}
        }
    }
    p.karyotype_from_locus_depth(&mut x, &mut auto)
}

/// Mapped primary reads, neither QC-fail nor duplicate, overlapping `[start0 - flank, end + flank)`: paralog
/// and rescued reads placed elsewhere do not count.
fn flank_depth(l: &LocusSpec, bag: &ReadBag) -> u32 {
    const SKIP: u16 = 0x4 | 0x100 | 0x200 | 0x400 | 0x800;
    let lo = i64::try_from(l.start0.saturating_sub(l.flank_bp)).unwrap_or(i64::MAX);
    let hi = i64::try_from(l.end.saturating_add(l.flank_bp)).unwrap_or(i64::MAX);
    let counts = |r: &&HeldRead| {
        let (pos0, end0) = r.ref_span();
        r.flag() & SKIP == 0 && !r.is_off_target() && pos0 < hi && end0 > lo
    };
    let n = bag.iter().filter(counts).count();
    u32::try_from(n).unwrap_or(u32::MAX)
}

#[derive(Clone, Copy)]
struct TargetSpan {
    locus_idx: usize,
    start0: u64,
    end: u64,
    prefix_max_end: u64,
    is_paralog: bool,
}

fn harvest_pad_bp(locus: &LocusSpec, tech_hint: TechMode) -> u64 {
    match tech_hint {
        TechMode::ShortRead => locus.flank_bp.clamp(1_500, SHORT_HARVEST_PAD_BP),
        TechMode::Auto | TechMode::HiFi | TechMode::Ont | TechMode::Clr => locus
            .flank_bp
            .clamp(SHORT_HARVEST_PAD_BP, AUTO_HARVEST_PAD_BP),
    }
}

fn build_contig_target_spans(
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

fn candidate_span_slice(spans: &[TargetSpan], rec_beg: u64, rec_end: u64) -> &[TargetSpan] {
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

/// Whether `rec` overlaps a span: the cheap test run in parallel before converting it.
fn overlaps_any_span(rec: &BamRecord, spans: &[TargetSpan]) -> bool {
    let Ok(rec_beg) = u64::try_from(rec.pos0) else {
        return false;
    };
    candidate_span_slice(spans, rec_beg, rec.reference_end0())
        .iter()
        .any(|sp| sp.end > rec_beg)
}

/// Pushes `held` (`rec` converted) to every overlapping span's locus that has not seen `rec`
/// yet, each with its own `CpG` mean; the last one takes `held` itself.
fn assign_record_to_overlapping_spans(
    (rec, held): (&BamRecord, HeldRead),
    spans: &[TargetSpan],
    loci: &[LocusSpec],
    seen_per_locus: &mut [FxHashSet<VirtualOffset>],
    locus_reads: &mut [ReadBag],
) {
    let Ok(rec_beg) = u64::try_from(rec.pos0) else {
        return;
    };
    let mut hits = Vec::new();
    for sp in candidate_span_slice(spans, rec_beg, rec.reference_end0()) {
        if sp.end > rec_beg && seen_per_locus[sp.locus_idx].insert(rec.virtual_offset) {
            hits.push(sp);
        }
    }
    let Some((last, rest)) = hits.split_last() else {
        return;
    };
    // Only a methylation-tagged read projects its per-locus CpG window: flag, start, CIGAR and
    // the query length (the projection clamps to `seq.len()`).
    let raw = rec.mean_cpg_methylation.map(|_| RawReadRecord {
        flag: rec.flag,
        pos0: i64::from(rec.pos0),
        seq: rec.seq.clone(),
        cigar_ops: rec.cigar.iter().map(|op| op.raw()).collect(),
        ..RawReadRecord::default()
    });
    let cpg = |sp: &TargetSpan| {
        resolve_locus_cpg_meth(rec, raw.as_ref()?, &loci[sp.locus_idx], sp.is_paralog)
    };
    let held = if rest.is_empty() { held } else { held.shared() };
    for sp in rest {
        locus_reads[sp.locus_idx].push_held(held.clone().with_cpg_meth(cpg(sp)));
    }
    locus_reads[last.locus_idx].push_held(held.with_cpg_meth(cpg(last)));
}

struct PreparedCatalog {
    loci: Vec<LocusSpec>,
    ref_contexts: Vec<LocusRefContext>,
    contigs: Vec<(String, u64)>,
}

fn prepare_loci_and_contigs(
    raw_loci: &[LocusSpec],
    fasta: &IndexedFasta,
    tech_hint: TechMode,
) -> Result<PreparedCatalog, IoError> {
    // Each locus does a few small FASTA preads; serial, their latency dominated prep on network
    // filesystems (~35 s at 2% CPU on cephfs). Collected in order, first error by locus order.
    let resolved: Vec<_> = raw_loci
        .par_iter()
        .map(|spec| resolve_locus_and_context(spec, fasta, tech_hint))
        .collect();
    let mut loci = Vec::with_capacity(raw_loci.len());
    let mut ref_contexts = Vec::with_capacity(raw_loci.len());
    for r in resolved {
        let (res, ctx) = r?;
        loci.push(res);
        ref_contexts.push(ctx);
    }
    let contigs: Vec<(String, u64)> = fasta
        .contig_names()
        .iter()
        .filter_map(|name| fasta.contig_len(name).map(|len| (name.clone(), len)))
        .collect();
    Ok(PreparedCatalog {
        loci,
        ref_contexts,
        contigs,
    })
}

/// Rejects a `BAM` aligned to another build than the `FASTA` (e.g. hg19 `chrM` vs `GRCh37` `MT`),
/// which name aliasing alone would silently pair, shifting every coordinate.
fn check_bam_contig_lengths(
    header: &BamHeader,
    loci: &[LocusSpec],
    contigs: &[(String, u64)],
) -> Result<(), IoError> {
    for loc in loci {
        let Some(ref_id) = resolve_bam_contig_id(header, &loc.chrom) else {
            continue;
        };
        let bam_len = header.contigs()[ref_id].len;
        if let Some(&(_, fasta_len)) = contigs.iter().find(|(n, _)| *n == loc.chrom)
            && fasta_len != bam_len
        {
            return Err(IoError::ContigLengthMismatch {
                contig: loc.chrom.clone(),
                fasta_len,
                bam_len,
            });
        }
    }
    Ok(())
}

fn fallback_stem_name(path: &Path) -> String {
    let stem = path
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("sample");
    stem.strip_suffix(".fastq")
        .or_else(|| stem.strip_suffix(".fq"))
        .unwrap_or(stem)
        .to_owned()
}

pub(crate) fn resolve_effective_tech(
    tech_hint: TechMode,
    platform_hint: Option<TechMode>,
) -> TechMode {
    if tech_hint == TechMode::Auto {
        platform_hint.unwrap_or(TechMode::Auto)
    } else {
        tech_hint
    }
}

/// What a run on a file without an index goes without.
fn unindexed_note(bam_path: &Path) -> String {
    format!(
        "'{}' has no .bai or .csi index: read in one pass, without reference sink tracts, \
         GC tract survival and index-based sex; 'samtools index' enables them",
        bam_path.display()
    )
}

/// The loci no read can come from: their contig is not in the alignment header.
pub(crate) fn absent_contigs_note(header: &BamHeader, loci: &[LocusSpec]) -> Option<String> {
    let absent = |l: &&LocusSpec| resolve_bam_contig_id(header, &l.chrom).is_none();
    let n = loci.iter().filter(absent).count();
    let contigs: BTreeSet<&str> = loci
        .iter()
        .filter(absent)
        .map(|l| l.chrom.as_str())
        .collect();
    let mut names: Vec<&str> = contigs.iter().copied().take(5).collect();
    if contigs.len() > names.len() {
        names.push("...");
    }
    (n > 0).then(|| {
        format!(
            "{n} of {} loci lie on contigs the alignment header does not list ({}): no reads \
             for them",
            loci.len(),
            names.join(", ")
        )
    })
}

/// Harvests reads for `raw_loci` from `bam_path` (supporting `-` for `stdin`, `.bai`/`.csi`
/// coalesced seeks when indexed (a damaged index is an error), reading index chunks closer than `merge_gap` compressed bytes
/// in one request, or single-pass bidirectional-rescue streaming on unindexed `BAM`s).
pub fn harvest_bam_loci(
    bam_path: &Path,
    fasta: &IndexedFasta,
    raw_loci: &[LocusSpec],
    (tech_hint, assay): (TechMode, AssayMode),
    sweep: SinkSweep<'_>,
) -> Result<HarvestedDataset, IoError> {
    let merge_gap = sweep.model.io_merge_gap_bytes;
    if bam_path == Path::new("-") {
        let stdin = std::io::stdin();
        let stream = BamStreamReader::new(stdin.lock())?;
        return stream_rescue::harvest_bam_stream(
            stream,
            "stdin",
            fasta,
            raw_loci,
            (tech_hint, sweep.model),
        );
    }
    match BamIndexedReader::open(bam_path) {
        Ok(reader) => {
            let mut reader = reader.with_merge_gap_bytes(merge_gap);
            let platform_hint = platform_hint_from_header(reader.header());
            let effective_tech = resolve_effective_tech(tech_hint, platform_hint);
            let prep = prepare_loci_and_contigs(raw_loci, fasta, effective_tech)?;
            check_bam_contig_lengths(reader.header(), &prep.loci, &prep.contigs)?;
            // Siblings share the parsed index: only the file handle and header are per reader.
            let index = reader.index_arc();
            let open_sibling = || {
                BamIndexedReader::from_parts(File::open(bam_path)?, Arc::clone(&index))
                    .map(|r| r.with_merge_gap_bytes(merge_gap))
            };
            harvest_indexed_bam(
                bam_path,
                (&mut reader, &open_sibling),
                prep,
                (effective_tech, platform_hint, assay),
                sweep,
            )
        }
        Err(IoError::MissingIndex(_)) => {
            let stream = BamStreamReader::open(bam_path)?;
            let fallback = fallback_stem_name(bam_path);
            let mut ds = stream_rescue::harvest_bam_stream(
                stream,
                &fallback,
                fasta,
                raw_loci,
                (tech_hint, sweep.model),
            )?;
            ds.notes.insert(0, unindexed_note(bam_path));
            Ok(ds)
        }
        Err(other) => Err(other),
    }
}

/// Fetches every locus span, each contig's merged intervals split into runs fetched in parallel
/// and assigned in run order ([`contig_runs`], [`fetch_jobs_in_order`]): equal to one serial
/// fetch per contig, whatever the run split or thread count.
fn harvest_locus_spans<R: IndexedAlignments + Send>(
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
    let mut locus_reads = vec![ReadBag::default(); loci.len()];
    let mut seen_per_locus: Vec<FxHashSet<VirtualOffset>> = vec![FxHashSet::default(); loci.len()];
    fetch_jobs_in_order(
        readers,
        (&jobs, &BamRecord::clone),
        FetchMode::Full,
        window_bp,
        |ref_id, records| {
            let Some(spans) = spans_by_ref.get(&ref_id) else {
                return;
            };
            // Converting (and packing) is the costly part: done in parallel, assigned in order.
            let held: Vec<Option<HeldRead>> = records
                .par_iter()
                .map(|rec| {
                    let wanted = rec.duplex_code() != Some(-1)
                        && usize::try_from(rec.ref_id) == Ok(ref_id)
                        && overlaps_any_span(rec, spans);
                    wanted.then(|| HeldRead::new(bam_record_to_raw(rec)))
                })
                .collect();
            for (rec, held) in records.iter().zip(held) {
                if let Some(held) = held {
                    let (seen, reads) = (&mut seen_per_locus, &mut locus_reads);
                    assign_record_to_overlapping_spans((rec, held), spans, loci, seen, reads);
                }
            }
        },
    )?;
    Ok(locus_reads)
}

/// What an alignment harvest fetches beyond the loci, and the model settings it does so by.
#[derive(Debug, Clone, Copy)]
pub struct SinkSweep<'a> {
    /// Reference sink tracts to fetch.
    pub sinks: &'a [SinkTract],
    /// The run's model. The harvest reads `max_rescue_windows_per_locus`,
    /// `sink_fetch_window_bp`, `io_merge_gap_bytes`, `min_anchor_bp` (the floor under
    /// `junction_key_bp`), the pure-pair purities, and `sink_gate` as given: for an assay's
    /// gate, build with [`Self::new`].
    pub model: ShortModelParams,
}

impl<'a> SinkSweep<'a> {
    /// The sweep of `sinks` under `model`, its gate set for `assay`.
    #[must_use]
    pub fn new(sinks: &'a [SinkTract], model: &ShortModelParams, assay: AssayMode) -> Self {
        let sink_gate = model.sink_gate.for_assay(assay);
        Self {
            sinks,
            model: ShortModelParams {
                sink_gate,
                ..*model
            },
        }
    }
}

fn harvest_indexed_bam<R: IndexedAlignments + Send>(
    bam_path: &Path,
    (reader, open_sibling): (&mut R, &(impl Fn() -> Result<R, IoError> + Sync)),
    prep: PreparedCatalog,
    (effective_tech, platform_hint, assay): (TechMode, Option<TechMode>, AssayMode),
    sweep: SinkSweep<'_>,
) -> Result<HarvestedDataset, IoError> {
    let window_bp = sweep.model.sink_fetch_window_bp;
    let PreparedCatalog {
        loci,
        ref_contexts,
        contigs,
    } = prep;
    let sample_name = reader
        .header()
        .sample_name()
        .map_or_else(|| fallback_stem_name(bam_path), str::to_owned);
    let sex_counts = reader.index_sex_counts();
    let absent = absent_contigs_note(reader.header(), &loci);
    tralala_core::phase::mark("index+header+locus prep");
    let mut locus_reads = harvest_locus_spans(
        (&mut *reader, open_sibling),
        &loci,
        effective_tech,
        window_bp,
    )?;
    tralala_core::phase::mark("locus fetch");

    // A long read spans the whole repeat, so bwa's in-repeat pair scatter does not arise; a
    // short-flank long amplicon of an expansion parks on a long-read tract instead.
    let sinks = if effective_tech.is_long_read() {
        let ctx = (loci.as_slice(), ref_contexts.as_slice());
        io_stats::set_source(IoSource::OffTarget);
        let readers = (&mut *reader, open_sibling);
        let cfg = (sweep.sinks, window_bp, assay, sweep.model.min_anchor_bp);
        off_target::recruit_off_target_reads(readers, ctx, &mut locus_reads, cfg)?;
        &[]
    } else {
        sweep.sinks
    };
    tralala_core::phase::mark("off-target recruit");
    // Unpaired long reads have no mates to rescue and long-read genotyping ignores `GlobalIrrPool`,
    // unless junction routing is explicitly enabled.
    let unpaired_long = effective_tech.is_long_read()
        && !sweep.model.sink_gate.pure_irr.route_junctions
        && locus_reads
            .iter()
            .all(|b| b.shapes().all(|(flag, _, _)| flag & 0x1 == 0));
    let (global_irr_pool, evicted) = if unpaired_long {
        tralala_core::phase::mark("rescue plan");
        tralala_core::phase::mark("sink sweep");
        tralala_core::phase::mark("unplaced tail");
        (GlobalIrrPool::default(), 0)
    } else {
        sink::harvest_sinks(
            (reader, open_sibling),
            (&loci, &ref_contexts),
            &mut locus_reads,
            SinkSweep { sinks, ..sweep },
        )?
    };

    Ok(HarvestedDataset {
        sample_name,
        sex_counts,
        platform_hint,
        contigs,
        loci,
        ref_contexts,
        locus_reads,
        global_irr_pool,
        irr_sinks_used: !sinks.is_empty(),
        notes: absent
            .into_iter()
            .chain(pending::eviction_note(evicted))
            .collect(),
    })
}

/// Harvests reads for `raw_loci` from an indexed `CRAM` (`<cram_path>.crai`), decoding against
/// `fasta_path` (the `-f` reference). Sex is not inferred from `CRAI`; pass `--sex`.
#[cfg(feature = "cram")]
pub fn harvest_cram_loci(
    (cram_path, fasta_path): (&Path, &Path),
    fasta: &IndexedFasta,
    raw_loci: &[LocusSpec],
    (tech_hint, assay): (TechMode, AssayMode),
    sweep: SinkSweep<'_>,
) -> Result<HarvestedDataset, IoError> {
    let mut reader = crate::cram::CramIndexedReader::open(cram_path, fasta_path)?;
    // Siblings share the decoded reference and boundary containers.
    let siblings = reader.siblings();
    let open = || siblings.open();
    let platform_hint = platform_hint_from_header(reader.header());
    let effective_tech = resolve_effective_tech(tech_hint, platform_hint);
    let prep = prepare_loci_and_contigs(raw_loci, fasta, effective_tech)?;
    check_bam_contig_lengths(reader.header(), &prep.loci, &prep.contigs)?;
    harvest_indexed_bam(
        cram_path,
        (&mut reader, &open),
        prep,
        (effective_tech, platform_hint, assay),
        sweep,
    )
}

/// Harvests reads for `raw_loci` directly from single/long or paired `FASTQ` files.
pub fn harvest_fastq_loci(
    fastq1: &Path,
    fastq2: Option<&Path>,
    fasta: &IndexedFasta,
    raw_loci: &[LocusSpec],
    (tech_hint, pure_irr): (TechMode, PureIrrParams),
) -> Result<HarvestedDataset, IoError> {
    let prep = prepare_loci_and_contigs(raw_loci, fasta, tech_hint)?;
    let (locus_reads, global_irr_pool) =
        harvest_fastq_files(fastq1, fastq2, &prep.loci, &prep.ref_contexts, pure_irr)?;
    Ok(HarvestedDataset {
        sample_name: fallback_stem_name(fastq1),
        sex_counts: None,
        platform_hint: None,
        contigs: prep.contigs,
        loci: prep.loci,
        ref_contexts: prep.ref_contexts,
        locus_reads,
        global_irr_pool,
        irr_sinks_used: false,
        notes: Vec::new(),
    })
}

#[cfg(test)]
mod index_state_tests;
#[cfg(test)]
#[path = "locus_fetch_tests.rs"]
mod locus_fetch_tests;
#[cfg(test)]
mod neighbour_tests;
