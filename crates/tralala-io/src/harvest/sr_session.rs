//! Reusable indexed `BAM`/`CRAM` session for exact lock-`eta`-first 2-pass short-read streaming
//! (`P1` redesigned, `#56`/`#11` P5b).
//!
//! Pass 1 streams loci in bounded sub-batches, accumulating the exact global [`RescuePlan`],
//! candidate withheld pure pairs, `--sex auto` flank-depth counts, and paired/length tallies
//! while dropping every `ReadBag` immediately. It then executes the global sink sweep + unplaced
//! tail into a sparse `rescued_by_locus` map, resolves `kept_pairs` on the tiny subset of loci
//! with locus-paired IRRs, and locks global `eta` (`capture_efficiency`) and [`GlobalIrrPool`]
//! BEFORE Pass 2 solves any locus.

use std::collections::BTreeMap;
use std::fs::File;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use rayon::prelude::*;
use rustc_hash::FxHashSet;
use tralala_core::catalog::{ChromClass, Karyotype, LocusSpec, SexInferenceParams};
use tralala_core::genotype::{
    GlobalIrrPool, HeldRead, LocusRefContext, ReadBag, ShortModelParams, TechMode,
};

use crate::bam::{BamHeader, BamIndexedReader};
use crate::error::IoError;
use crate::fasta::IndexedFasta;
use crate::harvest::bam_convert::{
    SexIndexCounts, check_bam_contig_lengths, platform_hint_from_header, resolve_bam_contig_id,
    resolve_loci_with_slabs,
};
use crate::harvest::locus_spans::harvest_locus_spans;
use crate::harvest::source::IndexedAlignments;
use crate::harvest::{SinkSweep, absent_contigs_note, pending, resolve_effective_tech};
use crate::io_stats::{self, IoSource};

use super::rescue_plan::{
    RescuePlan, accumulate_locus_missing_mates, add_reference_sinks, capture_efficiency,
};
use super::{
    COALESCE_GAP_BP, CatalogMotifTable, HeldLoci, JunctionFlanks, PendingIrrTracker, Routes,
    SinkSweepState, SweptWindows, coalesce_genomic_intervals, compile_catalog_motif_table,
    kept_pairs, rescue_guard, sweep_sink_contigs, withheld_pairs,
};

enum SrSessionReader {
    Bam {
        reader: Box<BamIndexedReader>,
        path: PathBuf,
        index: Arc<crate::bai::BamIndex>,
        merge_gap: u64,
    },
    #[cfg(feature = "cram")]
    Cram {
        reader: Box<crate::cram::CramIndexedReader>,
        siblings: crate::cram::CramSiblings,
    },
}

/// Reusable indexed `BAM`/`CRAM` session for exact lock-`eta`-first 2-pass short-read streaming.
pub struct ShortReadSession {
    inner: SrSessionReader,
    /// Sample identifier (`@RG SM` or file stem).
    pub sample_name: String,
    /// Distinct `@RG SM` names from the alignment header.
    pub header_samples: Vec<String>,
    /// Index read counts for `--sex auto` (`None` on `CRAM`).
    pub sex_counts: Option<SexIndexCounts>,
    /// Sequencing chemistry hint from alignment headers.
    pub platform_hint: Option<TechMode>,
    /// Effective resolved technology (`ShortRead` or `Auto`).
    pub effective_tech: TechMode,
    /// Optional index note (e.g., `.csi` fallback warning).
    pub index_note: Option<String>,
    /// Reference contigs `(name, len)` in `.fai` order.
    pub contigs: Vec<(String, u64)>,
}

impl std::fmt::Debug for ShortReadSession {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("ShortReadSession")
            .field("sample_name", &self.sample_name)
            .field("effective_tech", &self.effective_tech)
            .finish_non_exhaustive()
    }
}

/// Harvested Pass-2 sub-batch: resolved loci, reference contexts, and read bags (with rescued mates).
pub type SrSubbatch = (Vec<LocusSpec>, Vec<LocusRefContext>, Vec<ReadBag>);

/// Locked global Pass-1 outputs ready for Pass-2 fixed-batch SR genotyping.
#[derive(Debug)]
pub struct SrPass1Result {
    /// Locked global off-target + unplaced pure-pair pool and exact `capture_efficiency` (`eta`).
    pub global_irr_pool: GlobalIrrPool,
    /// Sparse rescued mates per original catalog locus index (drained during Pass 2).
    pub rescued_by_locus: BTreeMap<usize, Vec<HeldRead>>,
    /// Eviction warning note if the pending-mate table reached its bound.
    pub eviction_note: Option<String>,
    /// Exact locus-depth `--sex auto` fallback result across all catalog loci.
    pub sex_by_depth: Option<(Karyotype, f64)>,
    /// Exact `reads_look_unpaired_or_long` predicate across all harvested + rescued reads.
    pub reads_look_unpaired_or_long: bool,
}

#[derive(Default)]
struct Pass1Stats {
    x_depths: Vec<u32>,
    auto_depths: Vec<u32>,
    n_reads: usize,
    n_paired: usize,
    n_long: usize,
}

impl Pass1Stats {
    fn observe_subbatch(
        &mut self,
        loci: &[LocusSpec],
        bags: &[ReadBag],
        sex_p: &SexInferenceParams,
    ) {
        for (l, bag) in loci.iter().zip(bags) {
            match l.chrom_class {
                ChromClass::Autosome => self.auto_depths.push(locus_flank_depth(l, bag)),
                ChromClass::X if l.start0 >= sex_p.x_par1_end && l.end <= sex_p.x_par2_start => {
                    self.x_depths.push(locus_flank_depth(l, bag));
                }
                _ => {}
            }
            for (flag, len, _) in bag.shapes() {
                self.n_reads += 1;
                self.n_paired += usize::from(flag & 0x1 != 0);
                self.n_long += usize::from(len >= 500);
            }
        }
    }

    fn observe_rescued(&mut self, rescued: &BTreeMap<usize, Vec<HeldRead>>) {
        for reads in rescued.values() {
            for r in reads {
                self.n_reads += 1;
                self.n_paired += usize::from(r.flag() & 0x1 != 0);
                self.n_long += usize::from(r.seq().len() >= 500);
            }
        }
    }

    const fn looks_unpaired_or_long(&self) -> bool {
        self.n_reads > 0 && (self.n_paired == 0 || self.n_long * 2 >= self.n_reads)
    }
}

fn locus_flank_depth(l: &LocusSpec, bag: &ReadBag) -> u32 {
    const SKIP: u16 = 0x4 | 0x100 | 0x200 | 0x400 | 0x800;
    let lo = i64::try_from(l.start0.saturating_sub(l.flank_bp)).unwrap_or(i64::MAX);
    let hi = i64::try_from(l.end.saturating_add(l.flank_bp)).unwrap_or(i64::MAX);
    let n = bag
        .iter()
        .filter(|r| {
            let (pos0, end0) = r.ref_span();
            r.flag() & SKIP == 0 && !r.is_off_target() && pos0 < hi && end0 > lo
        })
        .count();
    u32::try_from(n).unwrap_or(u32::MAX)
}

type SinkIntervals = BTreeMap<usize, Vec<(u64, u64)>>;

fn interval_overlaps(merged: &SinkIntervals, id: usize, beg: u64, end: u64) -> bool {
    let ivs = merged.get(&id).map_or(&[][..], Vec::as_slice);
    let at = ivs.partition_point(|iv| iv.1 <= beg);
    ivs.get(at).is_some_and(|iv| iv.0 < end)
}

/// Indices of loci whose harvest span (or any paralog span) overlaps `sink_intervals` (merged with
/// `COALESCE_GAP_BP`): only these loci can hold a pair overlapping `SweptWindows`.
fn loci_overlapping_swept(
    header: &BamHeader,
    raw_loci: &[LocusSpec],
    sink_intervals: &SinkIntervals,
) -> Vec<usize> {
    // Conservative pad >= max(SHORT_HARVEST_PAD_BP, AUTO_HARVEST_PAD_BP) (5,000 bp) + read length.
    const PAD: u64 = 5_500;
    if sink_intervals.is_empty() {
        return Vec::new();
    }
    let merged: SinkIntervals = sink_intervals
        .iter()
        .map(|(&id, ivs)| (id, coalesce_genomic_intervals(ivs, COALESCE_GAP_BP)))
        .collect();
    raw_loci
        .par_iter()
        .enumerate()
        .filter_map(|(idx, loc)| {
            let main_hit = resolve_bam_contig_id(header, &loc.chrom).is_some_and(|id| {
                interval_overlaps(
                    &merged,
                    id,
                    loc.start0.saturating_sub(PAD),
                    loc.end.saturating_add(PAD),
                )
            });
            let par_hit = !main_hit
                && loc.paralogs.iter().any(|p| {
                    resolve_bam_contig_id(header, &p.chrom).is_some_and(|id| {
                        interval_overlaps(
                            &merged,
                            id,
                            p.start0.saturating_sub(1_000),
                            p.end.saturating_add(1_000),
                        )
                    })
                });
            (main_hit || par_hit).then_some(idx)
        })
        .collect()
}

fn fallback_stem(path: &Path) -> String {
    let stem = path
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("sample");
    stem.strip_suffix(".fastq")
        .or_else(|| stem.strip_suffix(".fq"))
        .unwrap_or(stem)
        .to_owned()
}

fn open_sr_reader(
    path: &Path,
    fasta_path: &Path,
    merge_gap: u64,
) -> Result<Option<(SrSessionReader, Option<String>)>, IoError> {
    if path == Path::new("-") {
        return Ok(None);
    }
    if path
        .extension()
        .is_some_and(|e| e.eq_ignore_ascii_case("cram"))
    {
        #[cfg(feature = "cram")]
        {
            let reader = Box::new(crate::cram::CramIndexedReader::open(path, fasta_path)?);
            let siblings = reader.siblings();
            return Ok(Some((SrSessionReader::Cram { reader, siblings }, None)));
        }
        #[cfg(not(feature = "cram"))]
        {
            let _ = fasta_path;
            return Ok(None);
        }
    }
    let _ = fasta_path;
    match BamIndexedReader::open(path) {
        Ok(r) => {
            let reader = r.with_merge_gap_bytes(merge_gap);
            let index = reader.index_arc();
            let note = reader.index_note().map(str::to_owned);
            Ok(Some((
                SrSessionReader::Bam {
                    reader: Box::new(reader),
                    path: path.to_path_buf(),
                    index,
                    merge_gap,
                },
                note,
            )))
        }
        Err(IoError::MissingIndex(_)) => Ok(None),
        Err(e) => Err(e),
    }
}

impl ShortReadSession {
    /// Opens an indexed `BAM` or `CRAM` if and only if its resolved technology is NOT long-read
    /// (`ShortRead` or `Auto`); returns `Ok(None)` for `stdin`, unindexed `BAM`, or long-read.
    pub fn try_open(
        path: &Path,
        fasta_path: &Path,
        fasta: &IndexedFasta,
        (tech_hint, merge_gap): (TechMode, u64),
    ) -> Result<Option<Self>, IoError> {
        let Some((inner, index_note)) = open_sr_reader(path, fasta_path, merge_gap)? else {
            return Ok(None);
        };
        let (header, sex_counts) = match &inner {
            SrSessionReader::Bam { reader, .. } => (reader.header(), reader.index_sex_counts()),
            #[cfg(feature = "cram")]
            SrSessionReader::Cram { reader, .. } => (reader.header(), reader.index_sex_counts()),
        };
        let platform_hint = platform_hint_from_header(header);
        let effective_tech = resolve_effective_tech(tech_hint, platform_hint);
        if effective_tech.is_long_read() {
            return Ok(None);
        }
        let (sample_name, header_samples) = header.samples_or(&fallback_stem(path));
        let contigs = fasta
            .contig_names()
            .iter()
            .filter_map(|n| fasta.contig_len(n).map(|l| (n.clone(), l)))
            .collect();
        Ok(Some(Self {
            inner,
            sample_name,
            header_samples,
            sex_counts,
            platform_hint,
            effective_tech,
            index_note,
            contigs,
        }))
    }

    fn header(&self) -> &BamHeader {
        match &self.inner {
            SrSessionReader::Bam { reader, .. } => reader.header(),
            #[cfg(feature = "cram")]
            SrSessionReader::Cram { reader, .. } => reader.header(),
        }
    }

    /// Note listing loci whose contigs are absent from the alignment header, if any.
    #[must_use]
    pub fn absent_contigs_note(&self, loci: &[LocusSpec]) -> Option<String> {
        absent_contigs_note(self.header(), loci)
    }

    /// Pass 1: streams all loci in bounded sub-batches to build the exact `RescuePlan`, runs the
    /// global sink sweep + unplaced tail, resolves `kept_pairs`, and locks global `eta` and
    /// `GlobalIrrPool` BEFORE Pass 2 solves any locus.
    pub fn lock_global_pool_and_rescue(
        &mut self,
        raw_loci: &[LocusSpec],
        fasta: &IndexedFasta,
        sweep: &SinkSweep<'_>,
        (sex_p, sub_batch): (&SexInferenceParams, usize),
    ) -> Result<SrPass1Result, IoError> {
        let model = &sweep.model;
        let motif_table = CatalogMotifTable {
            pure_irr: model.sink_gate.pure_irr,
            junctions: JunctionFlanks::default(),
            ..compile_catalog_motif_table(raw_loci)
        };
        let num_refs = self.header().contigs().len();
        let limits = (num_refs, model.max_rescue_windows_per_locus);
        let mut plan = RescuePlan::default();
        let mut stats = Pass1Stats::default();
        let step = sub_batch.max(1);
        for base in (0..raw_loci.len()).step_by(step) {
            let end = base.saturating_add(step).min(raw_loci.len());
            let (loci, _) =
                resolve_loci_with_slabs(&raw_loci[base..end], fasta, self.effective_tech)?;
            check_bam_contig_lengths(self.header(), &loci, fasta)?;
            let bags = self.fetch_spans(&loci, model.sink_fetch_window_bp)?;
            stats.observe_subbatch(&loci, &bags, sex_p);
            accumulate_locus_missing_mates(&mut plan, base, &loci, &bags, limits);
        }
        tralala_core::phase::mark("pass1 locus scan");
        let rescue_windows = plan.sink_intervals.values().map(Vec::len).sum();
        add_reference_sinks(&mut plan, sweep.sinks, &motif_table, self.header());
        self.apply_guard(&mut plan, &model.sink_gate.rescue_guard, rescue_windows);
        plan.local_paired_qnames =
            self.collect_withheld_pairs(raw_loci, fasta, (&plan.sink_intervals, model), step)?;
        tralala_core::phase::mark("rescue plan");
        let irr_spans = (!model.sink_gate.irr_from_rescue).then(|| rescue_guard::sink_spans(&plan));
        let (mut rescued, tracker, rec_irr, rec_plain) =
            self.run_sparse_sweep(raw_loci, sweep, &plan, (&motif_table, irr_spans.as_ref()))?;
        stats.observe_rescued(&rescued);
        let evicted = tracker.evicted();
        let counts_by_motif =
            self.finalize_pooled_counts(tracker, raw_loci, fasta, (&plan, &rescued, model))?;
        let eta = capture_efficiency(&plan, rec_irr, rec_plain);
        let sex_by_depth =
            sex_p.karyotype_from_locus_depth(&mut stats.x_depths, &mut stats.auto_depths);
        rescued.retain(|_, v| !v.is_empty());
        Ok(SrPass1Result {
            global_irr_pool: GlobalIrrPool {
                counts_by_motif,
                capture_efficiency: eta,
            },
            rescued_by_locus: rescued,
            eviction_note: pending::eviction_note(evicted),
            sex_by_depth,
            reads_look_unpaired_or_long: stats.looks_unpaired_or_long(),
        })
    }

    fn collect_withheld_pairs(
        &mut self,
        raw_loci: &[LocusSpec],
        fasta: &IndexedFasta,
        (sink_intervals, model): (&SinkIntervals, &ShortModelParams),
        sub_batch: usize,
    ) -> Result<FxHashSet<Vec<u8>>, IoError> {
        let overlap = loci_overlapping_swept(self.header(), raw_loci, sink_intervals);
        if overlap.is_empty() {
            return Ok(FxHashSet::default());
        }
        let swept = SweptWindows::new((sink_intervals, COALESCE_GAP_BP), false);
        let mut out = FxHashSet::default();
        for chunk in overlap.chunks(sub_batch.max(1)) {
            let sub_raw: Vec<LocusSpec> = chunk.iter().map(|&i| raw_loci[i].clone()).collect();
            let (loci, ctxs) = resolve_loci_with_slabs(&sub_raw, fasta, self.effective_tech)?;
            let bags = self.fetch_spans(&loci, model.sink_fetch_window_bp)?;
            let held = HeldLoci {
                loci: &loci,
                ref_contexts: &ctxs,
                bags: &bags,
                model,
            };
            out.extend(withheld_pairs(held, &swept));
        }
        Ok(out)
    }

    /// Pass 2: resolves one sub-batch of loci, fetches their locus spans, and appends any
    /// sparse rescued mates from Pass 1 (draining them from `rescued`).
    pub fn resolve_and_harvest_subbatch(
        &mut self,
        (raw_sub, base_idx): (&[LocusSpec], usize),
        fasta: &IndexedFasta,
        window_bp: u64,
        rescued: &mut BTreeMap<usize, Vec<HeldRead>>,
    ) -> Result<SrSubbatch, IoError> {
        let (loci, ctxs) = resolve_loci_with_slabs(raw_sub, fasta, self.effective_tech)?;
        check_bam_contig_lengths(self.header(), &loci, fasta)?;
        let mut bags = self.fetch_spans(&loci, window_bp)?;
        for (offset, bag) in bags.iter_mut().enumerate() {
            if let Some(mates) = rescued.remove(&(base_idx + offset)) {
                for m in mates {
                    bag.push_held(m);
                }
            }
        }
        Ok((loci, ctxs, bags))
    }

    fn fetch_spans(&mut self, loci: &[LocusSpec], window_bp: u64) -> Result<Vec<ReadBag>, IoError> {
        let tech = self.effective_tech;
        match &mut self.inner {
            SrSessionReader::Bam {
                reader,
                path,
                index,
                merge_gap,
            } => {
                let p = path.as_path();
                let open = || {
                    BamIndexedReader::from_parts(File::open(p)?, Arc::clone(index))
                        .map(|r| r.with_merge_gap_bytes(*merge_gap))
                };
                harvest_locus_spans((reader.as_mut(), &open), loci, tech, window_bp)
            }
            #[cfg(feature = "cram")]
            SrSessionReader::Cram { reader, siblings } => {
                let open = || siblings.open();
                harvest_locus_spans((reader.as_mut(), &open), loci, tech, window_bp)
            }
        }
    }

    fn apply_guard(
        &self,
        plan: &mut RescuePlan,
        guard: &tralala_core::genotype::sink_gate::RescueGuardParams,
        rescue_windows: usize,
    ) {
        match &self.inner {
            SrSessionReader::Bam { reader, .. } => {
                rescue_guard::guard_plan(plan, guard, reader.as_ref(), rescue_windows);
            }
            #[cfg(feature = "cram")]
            SrSessionReader::Cram { reader, .. } => {
                rescue_guard::guard_plan(plan, guard, reader.as_ref(), rescue_windows);
            }
        }
    }

    fn run_sparse_sweep<'m>(
        &mut self,
        raw_loci: &[LocusSpec],
        sweep: &SinkSweep<'_>,
        plan: &RescuePlan,
        (motif_table, irr_spans): (&'m CatalogMotifTable, Option<&'m super::IrrSpans>),
    ) -> Result<SparseSweepOut<'m>, IoError> {
        let mut rescued: BTreeMap<usize, Vec<HeldRead>> = BTreeMap::new();
        let mut state = SinkSweepState {
            motif_table,
            rescued_keys: FxHashSet::default(),
            irr_tracker: PendingIrrTracker::default(),
            recovered_irr_mates: 0,
            recovered_plain_mates: 0,
            rescued_mates: 0,
            routes: Routes::default(),
            irr_spans,
        };
        let win = sweep.model.sink_fetch_window_bp;
        match &mut self.inner {
            SrSessionReader::Bam {
                reader,
                path,
                index,
                merge_gap,
            } => {
                let p = path.as_path();
                let open = || {
                    BamIndexedReader::from_parts(File::open(p)?, Arc::clone(index))
                        .map(|r| r.with_merge_gap_bytes(*merge_gap))
                };
                run_sweep_with_reader(
                    (reader.as_mut(), &open),
                    win,
                    plan,
                    &mut state,
                    (raw_loci, &mut rescued, sweep.sinks),
                )?;
            }
            #[cfg(feature = "cram")]
            SrSessionReader::Cram { reader, siblings } => {
                let open = || siblings.open();
                run_sweep_with_reader(
                    (reader.as_mut(), &open),
                    win,
                    plan,
                    &mut state,
                    (raw_loci, &mut rescued, sweep.sinks),
                )?;
            }
        }
        io_stats::add_records(Some(IoSource::MateRescue), state.rescued_mates);
        Ok((
            rescued,
            state.irr_tracker,
            state.recovered_irr_mates,
            state.recovered_plain_mates,
        ))
    }

    fn finalize_pooled_counts(
        &mut self,
        tracker: PendingIrrTracker<'_>,
        raw_loci: &[LocusSpec],
        fasta: &IndexedFasta,
        (plan, rescued, model): (
            &RescuePlan,
            &BTreeMap<usize, Vec<HeldRead>>,
            &ShortModelParams,
        ),
    ) -> Result<BTreeMap<Vec<u8>, u32>, IoError> {
        let mut at_orig: BTreeMap<usize, FxHashSet<Vec<u8>>> = BTreeMap::new();
        for name in tracker.locus_pair_names() {
            for t in plan.wanted_by_qname.get(name).into_iter().flatten() {
                at_orig.entry(t.loc_idx).or_default().insert(name.to_vec());
            }
        }
        if at_orig.is_empty() {
            return Ok(tracker.into_counts(|_| false));
        }
        let orig_indices: Vec<usize> = at_orig.keys().copied().collect();
        let sub_raw: Vec<LocusSpec> = orig_indices.iter().map(|&i| raw_loci[i].clone()).collect();
        let (loci, ctxs) = resolve_loci_with_slabs(&sub_raw, fasta, self.effective_tech)?;
        let mut bags = self.fetch_spans(&loci, model.sink_fetch_window_bp)?;
        for (local_i, &orig_i) in orig_indices.iter().enumerate() {
            if let Some(mates) = rescued.get(&orig_i) {
                for m in mates {
                    bags[local_i].push_held(m.clone());
                }
            }
        }
        let at_local: BTreeMap<usize, FxHashSet<&[u8]>> = orig_indices
            .iter()
            .enumerate()
            .filter_map(|(local_i, orig_i)| {
                let set = at_orig.get(orig_i)?;
                Some((local_i, set.iter().map(Vec::as_slice).collect()))
            })
            .collect();
        let held = HeldLoci {
            loci: &loci,
            ref_contexts: &ctxs,
            bags: &bags,
            model,
        };
        let kept: FxHashSet<Vec<u8>> = kept_pairs(held, &at_local)
            .into_iter()
            .map(<[u8]>::to_vec)
            .collect();
        Ok(tracker.into_counts(|q| kept.contains(q)))
    }
}

type SparseSweepOut<'m> = (
    BTreeMap<usize, Vec<HeldRead>>,
    PendingIrrTracker<'m>,
    usize,
    usize,
);

fn run_sweep_with_reader<R: IndexedAlignments + Send>(
    (reader, open_sibling): (&mut R, &(impl Fn() -> Result<R, IoError> + Sync)),
    window_bp: u64,
    plan: &RescuePlan,
    state: &mut SinkSweepState<'_>,
    (raw_loci, rescued, sinks): (
        &[LocusSpec],
        &mut BTreeMap<usize, Vec<HeldRead>>,
        &[crate::harvest::SinkTract],
    ),
) -> Result<(), IoError> {
    sweep_sink_contigs(
        (&mut *reader, open_sibling),
        window_bp,
        plan,
        state,
        (raw_loci, rescued, sinks),
    )?;
    tralala_core::phase::mark("sink sweep");
    if !state.motif_table.is_empty() {
        state.ingest_unplaced(reader, plan, rescued)?;
    }
    tralala_core::phase::mark("unplaced tail");
    Ok(())
}
