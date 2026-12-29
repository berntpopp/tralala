//! Dynamic mate-guided sink harvesting, mate rescue, and `EOF` unplaced `IRR` collection (`Opus C5, M5`).

use crate::harvest::ref_sinks::SinkTract;
use crate::harvest::sink_profile::WindowTally;
use std::collections::BTreeMap;

use rustc_hash::FxHashSet;
use tralala_core::catalog::LocusSpec;
use tralala_core::genotype::{
    GlobalIrrPool, LocusRefContext, RawReadRecord, ReadBag, ShortModelParams,
};

use crate::bam::BamRecord;
use crate::bgzf::VirtualOffset;
use crate::error::IoError;
use crate::harvest::bam_convert::bam_record_to_raw;
use crate::harvest::source::{
    FetchMode, Fetched, IndexedAlignments, LiteFilter, contig_runs, fetch_jobs_in_order,
};
use crate::io_stats::{self, IoSource};
use rayon::prelude::*;

const SINK_WINDOW_PAD_BP: u64 = 1_000;
const COALESCE_GAP_BP: u64 = 2_048;
pub(crate) const ANCHOR_IRR_MIN_PURITY: f64 = 0.80;
/// Unplaced reads scored per parallel batch (memory bound only; output does not depend on it).
const UNPLACED_BATCH: usize = 16_384;
/// Base budget per unplaced batch, so long unaligned reads (HiFi/ONT tails) stay bounded in memory.
const UNPLACED_BATCH_BASES: usize = 32 << 20;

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

pub(crate) use crate::harvest::motif_table::VNTR_KMER_LEN;
pub use crate::harvest::motif_table::{
    CatalogMotifTable, VntrKmerEntry, compile_catalog_motif_table,
};
pub use crate::harvest::purity::best_catalog_motif_purity;
pub(crate) use crate::harvest::purity::irr_read_purity;

/// The shared catalog motif of a synchronized `(R1, R2)` read pair (`FASTQ` or `BAM`) when both
/// mates are pure repeat reads of it (a `PairedIrr`).
#[must_use]
pub(crate) fn pair_pure_irr<'a>(
    seq1: &[u8],
    seq2: &[u8],
    motif_table: &'a CatalogMotifTable,
) -> Option<&'a [u8]> {
    let (cm1, p1) = best_catalog_motif_purity(seq1, motif_table)?;
    if p1 < motif_table.pure_irr.min_purity {
        return None;
    }
    let (cm2, p2) = best_catalog_motif_purity(seq2, motif_table)?;
    if p2 < motif_table.pure_irr.min_purity {
        return None;
    }
    motif_table.pair_motif(cm1, cm2)
}

/// Counts one pure pair of `motif`, allocating its key only the first time. No optical dedup:
/// depth counts optical copies too.
pub(crate) fn count_irr_pair(counts: &mut BTreeMap<Vec<u8>, u32>, motif: &[u8]) {
    if let Some(c) = counts.get_mut(motif) {
        *c += 1;
    } else {
        counts.insert(motif.to_vec(), 1);
    }
}

struct SinkSweepState<'a> {
    motif_table: &'a CatalogMotifTable,
    rescued_keys: FxHashSet<(usize, Vec<u8>, u16)>,
    irr_tracker: PendingIrrTracker<'a>,
    recovered_irr_mates: usize,
    recovered_plain_mates: usize,
    rescued_mates: usize,
    routes: Routes,
    /// `Some`: only records starting in these per-contig spans feed `irr_tracker`.
    irr_spans: Option<&'a IrrSpans>,
}

/// What the sweep keeps of one record, decided as it is decoded ([`sift`]): a
/// pileup's records are never held whole, only wanted mates are.
struct SweepRec<'a> {
    virtual_offset: VirtualOffset,
    pos0: i32,
    end0: u64,
    /// Held even when unused (the `TRL_DBG` window profile counts every record).
    profiled: bool,
    kind: SweepKind<'a>,
}

enum SweepKind<'a> {
    /// Unused by the sweep.
    Skip,
    /// A pure read the `IRR` tracker takes.
    Pure {
        qname: Box<[u8]>,
        mate_bit: u16,
        motif: &'a [u8],
    },
    /// A pure-scoring read holding a locus junction ([`JunctionFlanks::locus_of`]), whole
    /// (fetched via `FetchMode::Full` when `route_junctions` is enabled so qualities and mate
    /// coordinates are preserved on both `BAM` and `CRAM`).
    Junction(Box<BamRecord>, usize),
    /// A record with a wanted qname, whole, with its purity.
    Wanted(Box<(BamRecord, Purity<'a>)>),
}

impl Fetched for SweepRec<'_> {
    fn virtual_offset(&self) -> VirtualOffset {
        self.virtual_offset
    }
    fn reference_end0(&self) -> u64 {
        self.end0
    }
    fn kept(&self) -> bool {
        self.profiled || !matches!(self.kind, SweepKind::Skip)
    }
}

/// The per-contig spans whose records alone feed the `IRR` tracker (`None`: all of them).
type IrrSpans = BTreeMap<usize, Vec<(u64, u64)>>;

/// A read's best catalogue motif and its purity ([`irr_read_purity`]).
type Purity<'a> = Option<(&'a [u8], f64)>;

/// `rec` as [`SinkSweepState::ingest_bam_record`] would use it: read-only, so the reader threads
/// sift in parallel and in-order ingest stays thread-count invariant.
fn sift<'a>(
    rec: &BamRecord,
    plan: &RescuePlan,
    (motif_table, irr_spans): (&'a CatalogMotifTable, Option<&IrrSpans>),
) -> SweepRec<'a> {
    let item = |kind| SweepRec {
        virtual_offset: rec.virtual_offset,
        pos0: rec.pos0,
        end0: rec.reference_end0(),
        profiled: false,
        kind,
    };
    if (rec.flag & (0x100 | 0x200 | 0x800)) != 0 || rec.duplex_code() == Some(-1) {
        return item(SweepKind::Skip);
    }
    // Cheap membership + span checks first: skip purity on rescue-only windows and local pairs.
    let wanted = plan.wanted_by_qname.contains_key(rec.qname.as_slice());
    let local = plan.local_paired_qnames.contains(rec.qname.as_slice());
    let out_of_spans = irr_spans.is_some_and(|s| !rescue_guard::in_spans(s, rec));
    if !wanted && (local || out_of_spans) {
        return item(SweepKind::Skip);
    }
    let pur = if local || out_of_spans {
        None
    } else {
        irr_read_purity(rec, motif_table)
    };
    if wanted {
        return item(SweepKind::Wanted(Box::new((rec.clone(), pur))));
    }
    match pur.filter(|&(_, p)| p >= motif_table.pure_irr.min_purity) {
        Some((motif, _)) => match motif_table.junctions.locus_of(&rec.seq, motif) {
            Some(loc) => item(SweepKind::Junction(Box::new(rec.clone()), loc)),
            None => item(SweepKind::Pure {
                qname: rec.qname.clone().into_boxed_slice(),
                mate_bit: rec.flag & 0xC0,
                motif,
            }),
        },
        None => item(SweepKind::Skip),
    }
}

impl<'a> SinkSweepState<'a> {
    /// Ingests sifted `recs` in order; `on_used` sees each one's start and whether the sweep
    /// used it (profile only).
    fn ingest_sifted(
        &mut self,
        recs: &[SweepRec<'a>],
        plan: &RescuePlan,
        locus_reads: &mut [ReadBag],
        mut on_used: impl FnMut(i32, bool),
    ) {
        for r in recs {
            let used = match &r.kind {
                SweepKind::Skip => false,
                SweepKind::Pure {
                    qname,
                    mate_bit,
                    motif,
                } => {
                    if !self.routes.claims(qname) {
                        self.irr_tracker
                            .ingest_pure(qname, *mate_bit, motif, self.motif_table);
                    }
                    true
                }
                SweepKind::Junction(rec, loc) => {
                    self.routes.take(rec, *loc, &mut self.irr_tracker);
                    true
                }
                SweepKind::Wanted(w) => self.ingest_bam_record(&w.0, w.1, plan, locus_reads),
            };
            on_used(r.pos0, used);
        }
    }

    /// Sifts `recs` in parallel (`rayon`), then ingests them in order: thread-count invariant.
    fn ingest_batch(&mut self, recs: &[BamRecord], plan: &RescuePlan, locus_reads: &mut [ReadBag]) {
        let ctx = (self.motif_table, self.irr_spans);
        let sifted: Vec<SweepRec<'a>> = recs.par_iter().map(|r| sift(r, plan, ctx)).collect();
        self.ingest_sifted(&sifted, plan, locus_reads, |_, _| ());
        self.routes.add_mates(recs);
    }

    /// Ingests the unplaced tail in reusable [`RecordBatch`] slices ([`Self::ingest_batch`]).
    fn ingest_unplaced(
        &mut self,
        reader: &mut impl IndexedAlignments,
        plan: &RescuePlan,
        locus_reads: &mut [ReadBag],
    ) -> Result<(), IoError> {
        io_stats::set_source(IoSource::Unplaced);
        let timed = io_stats::timing_enabled() || io_stats::dbg_enabled();
        let t_start = timed.then(std::time::Instant::now);
        let mut sift_dur = std::time::Duration::ZERO;
        let mut batch = RecordBatch::with_capacity(UNPLACED_BATCH);
        let route_junctions = self.motif_table.pure_irr.route_junctions;
        let mut on_rec = |rec: &BamRecord| -> Result<(), IoError> {
            batch.push_copy(rec);
            if batch.len() == UNPLACED_BATCH || batch.bases() >= UNPLACED_BATCH_BASES {
                let ts = timed.then(std::time::Instant::now);
                self.ingest_batch(batch.as_slice(), plan, locus_reads);
                if let Some(t) = ts {
                    sift_dur += t.elapsed();
                }
                batch.clear();
            }
            Ok(())
        };
        let n = if route_junctions {
            reader.for_each_unplaced(&mut on_rec)?
        } else {
            let wanted = |qname: &[u8]| plan.wanted_by_qname.contains_key(qname);
            reader.for_each_unplaced_lite(&wanted, &mut on_rec)?
        };
        if !batch.is_empty() {
            let ts = timed.then(std::time::Instant::now);
            self.ingest_batch(batch.as_slice(), plan, locus_reads);
            if let Some(t) = ts {
                sift_dur += t.elapsed();
            }
        }
        if let Some(t0) = t_start {
            use std::io::Write as _;
            let total = t0.elapsed();
            let decode = total.saturating_sub(sift_dur);
            let _ = writeln!(
                std::io::stderr().lock(),
                "tralala: timing: unplaced_split decode_wall={:.3} sift_wall={:.3} records={n}",
                decode.as_secs_f64(),
                sift_dur.as_secs_f64()
            );
        }
        Ok(())
    }

    fn ingest_bam_record(
        &mut self,
        rec: &BamRecord,
        pur: Option<(&'a [u8], f64)>,
        plan: &RescuePlan,
        locus_reads: &mut [ReadBag],
    ) -> bool {
        if (rec.flag & (0x100 | 0x200 | 0x800)) != 0 || rec.duplex_code() == Some(-1) {
            return false;
        }
        let mate_bit = rec.flag & 0xC0;
        let targets = plan.wanted_by_qname.get(rec.qname.as_slice());
        let rescued =
            targets.is_some_and(|t| self.try_rescue_wanted_mate(rec, mate_bit, t, locus_reads));
        if plan.local_paired_qnames.contains(rec.qname.as_slice())
            || self
                .irr_spans
                .is_some_and(|s| !rescue_guard::in_spans(s, rec))
        {
            return rescued;
        }
        self.irr_tracker
            .ingest_bam_record(rec, pur, self.motif_table, (targets.is_some(), None));
        rescued || pur.is_some_and(|(_, p)| p >= self.motif_table.pure_irr.min_purity)
    }

    fn try_rescue_wanted_mate(
        &mut self,
        rec: &BamRecord,
        mate_bit: u16,
        targets: &[WantedTarget],
        locus_reads: &mut [ReadBag],
    ) -> bool {
        let mut raw_opt: Option<RawReadRecord> = None;
        let mut is_irr_opt: Option<bool> = None;
        let mut matched_any = false;

        for &t in targets {
            if (t.want_bit == 0 || mate_bit == t.want_bit)
                && self
                    .rescued_keys
                    .insert((t.loc_idx, rec.qname.clone(), mate_bit))
            {
                let raw = raw_opt.get_or_insert_with(|| bam_record_to_raw(rec));
                locus_reads[t.loc_idx].push(raw.clone());
                self.rescued_mates += 1;
                matched_any = true;
                if t.near_boundary {
                    let is_irr = *is_irr_opt.get_or_insert_with(|| {
                        best_catalog_motif_purity(&rec.seq, self.motif_table)
                            .is_some_and(|(_, pur)| pur >= ANCHOR_IRR_MIN_PURITY)
                    });
                    if is_irr {
                        self.recovered_irr_mates += 1;
                    } else {
                        self.recovered_plain_mates += 1;
                    }
                }
            }
        }
        matched_any
    }
}

/// Fetches each sink contig's records in parallel ([`fetch_jobs_in_order`]) and ingests them
/// strictly in contig order: output equals the serial sweep.
fn sweep_sink_contigs<R: IndexedAlignments + Send>(
    readers: (&mut R, &(impl Fn() -> Result<R, IoError> + Sync)),
    window_bp: u64,
    plan: &RescuePlan,
    state: &mut SinkSweepState<'_>,
    (loci, locus_reads, sinks): (&[LocusSpec], &mut [ReadBag], &[SinkTract]),
) -> Result<(), IoError> {
    let merged = plan
        .sink_intervals
        .iter()
        .map(|(&id, ivs)| (id, coalesce_genomic_intervals(ivs, COALESCE_GAP_BP)));
    let jobs = contig_runs(merged, window_bp);
    let (ivs, why) = (&plan.sink_intervals, &plan.sink_origins);
    let mut wins = WindowTally::new(ivs, why, COALESCE_GAP_BP, readers.0.header());
    let ctx = (state.motif_table, state.irr_spans);
    let profiled = wins.is_some();
    let sifter = |rec: &BamRecord| SweepRec {
        profiled,
        ..sift(rec, plan, ctx)
    };
    // `sift` keeps only wanted mates whole; skip body decode for records `sift` drops early.
    // Opt-in `route_junctions` fetches full records so routed reads keep qualities & mate coords.
    let wanted = |qname: &[u8]| plan.wanted_by_qname.contains_key(qname);
    let skip_rec = |rid: usize, pos0: u64, flag: u16, qname: &[u8]| {
        rescue_guard::skip_sweep_body(plan, ctx.1, (rid, pos0, flag, qname))
    };
    let mode = if state.motif_table.pure_irr.route_junctions {
        FetchMode::Full
    } else {
        FetchMode::Lite(LiteFilter {
            whole: &wanted,
            skip: Some(&skip_rec),
            drop_skipped: !profiled,
        })
    };
    let done = fetch_jobs_in_order(
        readers,
        (&jobs, &sifter),
        mode,
        window_bp,
        |ref_id, records| {
            state.ingest_sifted(&records, plan, locus_reads, |pos0, used| {
                if let Some(w) = wins.as_mut() {
                    w.add(ref_id, pos0, used);
                }
            });
        },
    );
    if let Some(w) = &wins {
        w.log(loci, sinks);
    }
    done
}

/// [`harvest_sinks`]' pool alone.
#[cfg(test)]
pub(crate) fn rescue_mates_and_harvest_sinks<R: IndexedAlignments + Send>(
    readers: (&mut R, &(impl Fn() -> Result<R, IoError> + Sync)),
    loci: (&[LocusSpec], &[LocusRefContext]),
    locus_reads: &mut [ReadBag],
    sweep: &super::SinkSweep<'_>,
) -> Result<GlobalIrrPool, IoError> {
    harvest_sinks(readers, loci, locus_reads, sweep).map(|(pool, _)| pool)
}

/// The motifs a sweep looks for, with the locus junctions if pairs are routed by them.
fn sweep_motif_table(
    loci: &[LocusSpec],
    ref_contexts: &[LocusRefContext],
    model: &ShortModelParams,
) -> CatalogMotifTable {
    let pure_irr = model.sink_gate.pure_irr;
    let junctions = if pure_irr.route_junctions {
        let key = model.min_anchor_bp.max(pure_irr.junction_key_bp);
        JunctionFlanks::new(loci, ref_contexts, (key, pure_irr.junction_max_piece_bp))
    } else {
        JunctionFlanks::default()
    };
    CatalogMotifTable {
        pure_irr,
        junctions,
        ..compile_catalog_motif_table(loci)
    }
}

/// Executes dynamic mate-guided sink chasing and `EOF` unplaced `IRR` sweep on an indexed `BAM`;
/// `open_sibling` opens another reader of the same file (up to one per `rayon` worker) for the
/// concurrent sink fetch, which holds at most two windows of `window_bp` merged sink span at once
/// (one being ingested, the next prefetched). Also returns the reads given up at the pending bound.
pub(crate) fn harvest_sinks<R: IndexedAlignments + Send>(
    readers: (&mut R, &(impl Fn() -> Result<R, IoError> + Sync)),
    (loci, ref_contexts): (&[LocusSpec], &[LocusRefContext]),
    locus_reads: &mut [ReadBag],
    &super::SinkSweep { sinks, ref model }: &super::SinkSweep<'_>,
) -> Result<(GlobalIrrPool, u64), IoError> {
    let gate = &model.sink_gate;
    let (reader, open_sibling) = readers;
    let num_refs = reader.header().contigs().len();
    let mut plan = build_rescue_plan(
        loci,
        locus_reads,
        (num_refs, model.max_rescue_windows_per_locus),
    );
    let motif_table = sweep_motif_table(loci, ref_contexts, model);
    let rescue_windows = plan.sink_intervals.values().map(Vec::len).sum();
    add_reference_sinks(&mut plan, sinks, &motif_table, reader.header());
    rescue_guard::guard_plan(&mut plan, &gate.rescue_guard, &*reader, rescue_windows);
    let swept = SweptWindows::new(
        (&plan.sink_intervals, COALESCE_GAP_BP),
        gate.pure_irr.route_junctions || reader.pools_alignments(),
    );
    let held = HeldLoci {
        loci,
        ref_contexts,
        bags: &[],
        model,
    };
    plan.local_paired_qnames = withheld_pairs(held.with_bags(locus_reads), &swept);
    tralala_core::phase::mark("rescue plan");
    let irr_spans = (!gate.irr_from_rescue).then(|| rescue_guard::sink_spans(&plan));
    let mut state = SinkSweepState {
        motif_table: &motif_table,
        rescued_keys: FxHashSet::default(),
        irr_tracker: PendingIrrTracker::default(),
        recovered_irr_mates: 0,
        recovered_plain_mates: 0,
        rescued_mates: 0,
        routes: Routes::default(),
        irr_spans: irr_spans.as_ref(),
    };
    let ctx = (loci, &mut *locus_reads, sinks);
    sweep_sink_contigs(
        (&mut *reader, open_sibling),
        model.sink_fetch_window_bp,
        &plan,
        &mut state,
        ctx,
    )?;
    tralala_core::phase::mark("sink sweep");
    if !motif_table.is_empty() {
        state.ingest_unplaced(&mut *reader, &plan, locus_reads)?;
    }
    std::mem::take(&mut state.routes).finish(reader, locus_reads, &mut state.rescued_keys)?;
    tralala_core::phase::mark("unplaced tail");
    io_stats::add_records(Some(IoSource::MateRescue), state.rescued_mates);
    let (rec_irr, rec_plain) = (state.recovered_irr_mates, state.recovered_plain_mates);
    let evicted = state.irr_tracker.evicted();
    let pool = GlobalIrrPool {
        counts_by_motif: pooled_counts(state.irr_tracker, held.with_bags(locus_reads), |q| {
            let targets = plan.wanted_by_qname.get(q).into_iter().flatten();
            targets.map(|t| t.loc_idx).collect()
        }),
        capture_efficiency: rescue_plan::capture_efficiency(&plan, rec_irr, rec_plain),
    };
    Ok((pool, evicted))
}

/// The tracker's pure-pair counts without the pairs a locus holding both mates keeps as its
/// own; `loci_of` lists the loci that may hold a name.
pub(crate) fn pooled_counts(
    tracker: PendingIrrTracker<'_>,
    held: HeldLoci<'_>,
    loci_of: impl Fn(&[u8]) -> Vec<usize>,
) -> BTreeMap<Vec<u8>, u32> {
    let mut at: BTreeMap<usize, FxHashSet<&[u8]>> = BTreeMap::new();
    for name in tracker.locus_pair_names() {
        for loc_idx in loci_of(name) {
            at.entry(loc_idx).or_default().insert(name);
        }
    }
    let kept: FxHashSet<Vec<u8>> = kept_pairs(held, &at)
        .into_iter()
        .map(<[u8]>::to_vec)
        .collect();
    tracker.into_counts(|q| kept.contains(q))
}

#[path = "junction.rs"]
mod junction;
pub(crate) use junction::JunctionFlanks;
use junction::Routes;
#[path = "irr_tracker.rs"]
mod irr_tracker;
pub(crate) use irr_tracker::PendingIrrTracker;
#[path = "local_pairs.rs"]
mod local_pairs;
pub(crate) use local_pairs::HeldLoci;
use local_pairs::{SweptWindows, kept_pairs, withheld_pairs};
#[path = "rescue_plan.rs"]
mod rescue_plan;
use rescue_plan::{RescuePlan, WantedTarget, add_reference_sinks, build_rescue_plan};
#[path = "rescue_guard.rs"]
pub(crate) mod rescue_guard;
#[cfg(test)]
use rescue_guard::{WindowOrigin, apply_rescue_guard};

/// Reusable batch of [`BamRecord`] slots: copies incoming records into existing slot buffers
/// instead of allocating/dropping per-record `Vec`s each batch.
struct RecordBatch {
    slots: Vec<BamRecord>,
    len: usize,
    bases: usize,
}

impl RecordBatch {
    fn with_capacity(cap: usize) -> Self {
        Self {
            slots: Vec::with_capacity(cap),
            len: 0,
            bases: 0,
        }
    }

    fn push_copy(&mut self, src: &BamRecord) {
        self.bases += src.seq.len();
        if self.len == self.slots.len() {
            self.slots.push(src.clone());
        } else {
            copy_bam_record(src, &mut self.slots[self.len]);
        }
        self.len += 1;
    }

    fn as_slice(&self) -> &[BamRecord] {
        &self.slots[..self.len]
    }
    const fn len(&self) -> usize {
        self.len
    }
    const fn is_empty(&self) -> bool {
        self.len == 0
    }
    const fn bases(&self) -> usize {
        self.bases
    }
    fn clear(&mut self) {
        (self.len, self.bases) = (0, 0);
    }
}

fn copy_bam_record(src: &BamRecord, dst: &mut BamRecord) {
    let BamRecord {
        virtual_offset,
        ref_id,
        pos0,
        mapq,
        flag,
        next_ref_id,
        next_pos0,
        tlen,
        qname,
        cigar,
        seq,
        qual,
        hp,
        rq,
        has_sa,
        nm,
        dx,
        mean_cpg_methylation,
        cpg_sites,
    } = src;
    (dst.virtual_offset, dst.ref_id, dst.pos0, dst.mapq, dst.flag) =
        (*virtual_offset, *ref_id, *pos0, *mapq, *flag);
    (dst.next_ref_id, dst.next_pos0, dst.tlen) = (*next_ref_id, *next_pos0, *tlen);
    (
        dst.hp,
        dst.rq,
        dst.has_sa,
        dst.nm,
        dst.dx,
        dst.mean_cpg_methylation,
    ) = (*hp, *rq, *has_sa, *nm, *dx, *mean_cpg_methylation);
    dst.qname.clear();
    dst.qname.extend_from_slice(qname);
    dst.cigar.clear();
    dst.cigar.extend_from_slice(cigar);
    dst.seq.clear();
    dst.seq.extend_from_slice(seq);
    dst.qual.clear();
    dst.qual.extend_from_slice(qual);
    dst.cpg_sites.clear();
    dst.cpg_sites.extend_from_slice(cpg_sites);
}

#[cfg(test)]
#[path = "sift_tests.rs"]
mod sift_tests;
#[cfg(test)]
#[path = "sink_tests.rs"]
mod tests;

#[cfg(test)]
mod record_batch_tests {
    use super::*;
    use crate::bam::{CigarKind, CigarOp};

    #[test]
    fn record_batch_reuses_slots_and_preserves_every_field() -> Result<(), IoError> {
        let mut batch = RecordBatch::with_capacity(2);
        let r1 = BamRecord {
            virtual_offset: VirtualOffset(42),
            ref_id: -1,
            pos0: -1,
            flag: 0x4D,
            next_ref_id: 2,
            next_pos0: 100,
            tlen: 250,
            qname: b"read_one".to_vec(),
            cigar: vec![CigarOp::new(CigarKind::Match, 10)?],
            seq: b"CAGCAGCAGC".to_vec(),
            qual: vec![37; 10],
            hp: Some(1),
            rq: Some(0.99),
            has_sa: true,
            nm: Some(2),
            dx: Some(-1),
            mean_cpg_methylation: Some(0.5),
            cpg_sites: vec![(1, 200)],
            ..BamRecord::default()
        };
        let r2 = BamRecord {
            virtual_offset: VirtualOffset(99),
            ref_id: -1,
            pos0: -1,
            flag: 0x8D,
            qname: b"r2".to_vec(),
            seq: b"AAAA".to_vec(),
            ..BamRecord::default()
        };
        batch.push_copy(&r1);
        let (ptr_q, ptr_s) = (
            batch.as_slice()[0].qname.as_ptr(),
            batch.as_slice()[0].seq.as_ptr(),
        );
        batch.clear();
        batch.push_copy(&r2);
        assert_eq!(batch.as_slice(), std::slice::from_ref(&r2));
        assert_eq!(batch.as_slice()[0].qname.as_ptr(), ptr_q);
        assert_eq!(batch.as_slice()[0].seq.as_ptr(), ptr_s);
        batch.clear();
        batch.push_copy(&r1);
        assert_eq!(batch.as_slice(), std::slice::from_ref(&r1));
        Ok(())
    }
}
