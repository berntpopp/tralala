//! Indexed alignment input as the harvest paths need it: `BAM` + `BAI`/`CSI`, or `CRAM` + `CRAI`.

use std::sync::atomic::{AtomicUsize, Ordering};

use rayon::prelude::*;
use rustc_hash::FxHashSet;

use tralala_core::genotype::sink_gate::RescueGuardParams;

use crate::bam::{BamHeader, BamIndexedReader, BamRecord};
use crate::bgzf::VirtualOffset;
use crate::error::IoError;
use crate::harvest::bam_convert::{SexIndexCounts, sex_index_counts};

/// Region fetch, unplaced sweep and index metadata over one indexed alignment file.
pub(crate) trait IndexedAlignments {
    fn header(&self) -> &BamHeader;
    fn fetch_intervals_by_id(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
    ) -> Result<Vec<BamRecord>, IoError>;
    /// `map` of each record [`Self::fetch_intervals_by_id`] returns; a reader that maps as it
    /// decodes never holds the records.
    fn fetch_intervals_map<T: Send>(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
        map: &(impl Fn(&BamRecord) -> T + Sync),
    ) -> Result<Vec<T>, IoError> {
        Ok(self
            .fetch_intervals_by_id(ref_id, intervals)?
            .iter()
            .map(map)
            .collect())
    }
    /// [`Self::fetch_intervals_map`] for a `map` that reads only the contig, position, flags,
    /// mapping quality, name, `CIGAR`, bases and `dx` tag of a record whose name `whole`
    /// rejects (`CRAM` then leaves qualities, mate fields and other tags out); records `map`
    /// takes to `None` are dropped.
    fn fetch_intervals_lite<T: Send>(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
        map: &(impl Fn(&BamRecord) -> Option<T> + Sync),
        _whole: &(dyn Fn(&[u8]) -> bool + Sync),
    ) -> Result<Vec<T>, IoError> {
        let mapped = self.fetch_intervals_map(ref_id, intervals, map)?;
        Ok(mapped.into_iter().flatten().collect())
    }
    fn for_each_unplaced<F>(&mut self, on_record: F) -> Result<u64, IoError>
    where
        F: FnMut(&BamRecord) -> Result<(), IoError>;
    /// Per-contig index read counts for sex inference; `None` when the index has none.
    fn index_sex_counts(&self) -> Option<SexIndexCounts>;
    /// Records the index puts in `[start0, end)` of `ref_id`, from its compressed byte span
    /// (no decoding); `None` when unknown.
    fn estimate_records(
        &self,
        _ref_id: usize,
        _iv: (u64, u64),
        _p: &RescueGuardParams,
    ) -> Option<f64> {
        None
    }
    /// `p` with its bytes-per-record figures measured on this file where the index allows
    /// (the configured values are the fallback).
    fn calibrated_guard(&self, p: &RescueGuardParams) -> RescueGuardParams {
        *p
    }
}

impl IndexedAlignments for BamIndexedReader {
    fn header(&self) -> &BamHeader {
        Self::header(self)
    }
    fn fetch_intervals_by_id(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
    ) -> Result<Vec<BamRecord>, IoError> {
        Self::fetch_intervals_by_id(self, ref_id, intervals)
    }
    fn fetch_intervals_map<T: Send>(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
        map: &(impl Fn(&BamRecord) -> T + Sync),
    ) -> Result<Vec<T>, IoError> {
        Self::fetch_intervals_map(self, ref_id, intervals, map)
    }
    fn fetch_intervals_lite<T: Send>(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
        map: &(impl Fn(&BamRecord) -> Option<T> + Sync),
        _whole: &(dyn Fn(&[u8]) -> bool + Sync),
    ) -> Result<Vec<T>, IoError> {
        self.fetch_intervals_filter_map(ref_id, intervals, map)
    }
    fn for_each_unplaced<F>(&mut self, on_record: F) -> Result<u64, IoError>
    where
        F: FnMut(&BamRecord) -> Result<(), IoError>,
    {
        Self::for_each_unplaced(self, on_record)
    }
    fn index_sex_counts(&self) -> Option<SexIndexCounts> {
        Some(sex_index_counts(self.header(), self.index()))
    }
    /// The chunks a fetch of `iv` would read (whole `BGZF` blocks by compressed bytes, the
    /// in-block offsets of a chunk inside one block by uncompressed bytes), times `iv`'s share of
    /// the 16 kb tiles they cover: records overlapping `iv`, not its tiles (a window beside a
    /// pileup in the same tile is not the pileup).
    fn estimate_records(
        &self,
        ref_id: usize,
        iv: (u64, u64),
        p: &RescueGuardParams,
    ) -> Option<f64> {
        use tralala_core::num::{u64_to_f64, usize_to_f64};
        let chunk = |(b, e): &(VirtualOffset, VirtualOffset)| {
            let blocks = u64_to_f64(e.block_offset().saturating_sub(b.block_offset()));
            let inner =
                usize_to_f64(e.uncompressed_offset()) - usize_to_f64(b.uncompressed_offset());
            let recs =
                blocks / p.bam_bytes_per_record + inner / p.bam_uncompressed_bytes_per_record;
            recs.max(0.0)
        };
        let shift = self.index().min_shift();
        let tiles = ((iv.1.saturating_sub(1) >> shift) + 1).saturating_sub(iv.0 >> shift);
        let share = u64_to_f64(iv.1.saturating_sub(iv.0)) / u64_to_f64(tiles.max(1) << shift);
        let recs: f64 = self
            .index()
            .query_intervals(ref_id, &[iv])
            .iter()
            .map(chunk)
            .sum();
        Some(recs * share.min(1.0))
    }
    /// Compressed bytes per record from the index pseudo-bins (each contig's byte span over its
    /// mapped + placed-unmapped records).
    fn calibrated_guard(&self, p: &RescueGuardParams) -> RescueGuardParams {
        use tralala_core::num::u64_to_f64;
        let (mut bytes, mut recs) = (0_u64, 0_u64);
        for id in 0..self.header().contigs().len() {
            if let Some(m) = self.index().ref_metadata(id) {
                let span = m.unmapped_end.block_offset();
                bytes += span.saturating_sub(m.unmapped_begin.block_offset());
                recs += m.mapped_count + m.unmapped_count;
            }
        }
        let mut out = *p;
        if bytes > 0 && recs > 0 {
            out.bam_bytes_per_record = u64_to_f64(bytes) / u64_to_f64(recs);
        }
        out
    }
}

#[cfg(feature = "cram")]
impl IndexedAlignments for crate::cram::CramIndexedReader {
    fn header(&self) -> &BamHeader {
        Self::header(self)
    }
    fn fetch_intervals_by_id(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
    ) -> Result<Vec<BamRecord>, IoError> {
        Self::fetch_intervals_by_id(self, ref_id, intervals)
    }
    fn fetch_intervals_map<T: Send>(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
        map: &(impl Fn(&BamRecord) -> T + Sync),
    ) -> Result<Vec<T>, IoError> {
        Self::fetch_intervals_map(self, ref_id, intervals, map)
    }
    fn fetch_intervals_lite<T: Send>(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
        map: &(impl Fn(&BamRecord) -> Option<T> + Sync),
        whole: &(dyn Fn(&[u8]) -> bool + Sync),
    ) -> Result<Vec<T>, IoError> {
        Self::fetch_intervals_lite(self, ref_id, intervals, map, &whole)
    }
    fn for_each_unplaced<F>(&mut self, on_record: F) -> Result<u64, IoError>
    where
        F: FnMut(&BamRecord) -> Result<(), IoError>,
    {
        Self::for_each_unplaced(self, on_record)
    }
    fn index_sex_counts(&self) -> Option<SexIndexCounts> {
        None
    }
    fn estimate_records(
        &self,
        ref_id: usize,
        iv: (u64, u64),
        p: &RescueGuardParams,
    ) -> Option<f64> {
        Some(self.estimate_bytes(ref_id, iv) / p.cram_bytes_per_record)
    }
}

/// The names of the records a light fetch keeps whole (`None`: every record is whole).
pub(crate) type WholeFilter<'a> = Option<&'a (dyn Fn(&[u8]) -> bool + Sync)>;

/// One region fetch: a contig and its sorted, disjoint intervals.
pub(crate) type FetchJob = (usize, Vec<(u64, u64)>);

/// Consecutive runs of `items` whose summed `len` stays within `budget` (an item over budget
/// gets a run to itself).
pub(crate) fn budget_chunks<T>(items: &[T], budget: u64, len: impl Fn(&T) -> u64) -> Vec<&[T]> {
    let mut chunks = Vec::new();
    let (mut start, mut span) = (0_usize, 0_u64);
    for (i, item) in items.iter().enumerate() {
        let l = len(item);
        if i > start && span.saturating_add(l) > budget {
            chunks.extend(items.get(start..i));
            (start, span) = (i, 0);
        }
        span = span.saturating_add(l);
    }
    chunks.extend(items.get(start..).filter(|w| !w.is_empty()));
    chunks
}

/// Summed span of half-open intervals.
pub(crate) fn interval_span(ivs: &[(u64, u64)]) -> u64 {
    ivs.iter().map(|&(s, e)| e.saturating_sub(s)).sum()
}

/// Each contig's sorted, disjoint `merged` intervals as position-ordered runs of at most
/// `window_bp / threads` span, and at most `1 / threads` of the contig's span, so one contig's
/// fetch spreads over the reader pool: readers then work on one or two contigs at a time, and
/// a `CRAM` holds that many decoded contigs, not one per reader.
pub(crate) fn contig_runs(
    contigs: impl IntoIterator<Item = (usize, Vec<(u64, u64)>)>,
    window_bp: u64,
) -> Vec<FetchJob> {
    let threads = u64::try_from(rayon::current_num_threads()).unwrap_or(1);
    let run_bp = window_bp.div_ceil(threads.max(1));
    let mut jobs = Vec::new();
    for (ref_id, merged) in contigs {
        let widest = merged.iter().map(|&(s, e)| e.saturating_sub(s)).max();
        crate::io_stats::add_merged(merged.len(), widest.unwrap_or(0));
        let merged = split_long(&merged, run_bp.max(MIN_PIECE_BP));
        let run_bp = run_bp.min(interval_span(&merged).div_ceil(threads.max(1)));
        let runs = budget_chunks(&merged, run_bp, |&(s, e)| e.saturating_sub(s));
        jobs.extend(runs.into_iter().map(|run| (ref_id, run.to_vec())));
    }
    jobs
}

/// Shortest piece [`split_long`] cuts: each piece re-reads up to one 16 kb `BAI` linear-index
/// tile before its start, so pieces stay at least four tiles long.
const MIN_PIECE_BP: u64 = 4 << 14;

/// `ivs` with every interval longer than `piece_bp` cut into consecutive pieces of at most
/// `piece_bp`: a merged tract of dense mate windows (a satellite) then spreads over the reader
/// pool and the fetch windows instead of being one serial fetch held in memory whole. The pieces
/// become consecutive runs, so [`fetch_jobs_in_order`] hands the same records in the same order.
fn split_long(ivs: &[(u64, u64)], piece_bp: u64) -> Vec<(u64, u64)> {
    let mut out = Vec::with_capacity(ivs.len());
    for &(s, e) in ivs {
        let mut at = s;
        while e.saturating_sub(at) > piece_bp {
            out.push((at, at + piece_bp));
            at += piece_bp;
        }
        out.push((at, e));
    }
    out
}

/// Fetches `jobs` with up to one reader per `rayon` worker (`reader` plus siblings from
/// `open_sibling`; one that fails to open just means fewer), in windows
/// of at most `window_bp` interval span, and hands each job's records to `on_records` strictly
/// in job order: output equals the serial fetch, and each window's records are freed once handed.
/// The next window is fetched while one is being handed, so at most two are held at once.
/// With `whole`, readers fetch light records but for names it accepts
/// ([`IndexedAlignments::fetch_intervals_lite`]).
///
/// A record overlapping several consecutive runs of one contig ([`contig_runs`]) is handed only
/// with the first: it starts before every record the later runs alone hold, so the records
/// handed equal one fetch of the whole contig, in the same (coordinate) order.
pub(crate) fn fetch_jobs_in_order<R: IndexedAlignments + Send, T: Fetched + Send>(
    (reader, open_sibling): (&mut R, &(impl Fn() -> Result<R, IoError> + Sync)),
    (jobs, map): (&[FetchJob], &(impl Fn(&BamRecord) -> T + Sync)),
    whole: WholeFilter<'_>,
    window_bp: u64,
    mut on_records: impl FnMut(usize, &[T]) + Send,
) -> Result<(), IoError> {
    let windows = budget_chunks(jobs, window_bp, |(_, ivs)| interval_span(ivs));
    let widest = windows.iter().map(|w| w.len()).max().unwrap_or(0);
    let wanted = rayon::current_num_threads().min(widest);
    let mut siblings: Vec<R> = (1..wanted).map_while(|_| open_sibling().ok()).collect();
    let mut pool: Vec<&mut R> = std::iter::once(reader).chain(&mut siblings).collect();
    let mut straddling: Straddling = (None, FxHashSet::default());
    let Some(first) = windows.first() else {
        return Ok(());
    };
    let mut fetched = fetch_window(&mut pool, first, (map, whole))?;
    for (i, window) in windows.iter().enumerate() {
        // The next window is fetched while this one is handed over (at most two in memory).
        let (next, ()) = rayon::join(
            || {
                windows
                    .get(i + 1)
                    .map(|w| fetch_window(&mut pool, w, (map, whole)))
            },
            || hand_window(window, fetched, &mut straddling, &mut on_records),
        );
        fetched = next.transpose()?.unwrap_or_default();
    }
    Ok(())
}

/// The contig of the last handed run and the virtual offsets of its records reaching past it.
type Straddling = (Option<usize>, FxHashSet<VirtualOffset>);

/// Fetches `window`'s jobs, in job order. Each reader pulls the next unclaimed job, so no
/// reader idles while jobs remain; which reader fetches a job never changes its records.
fn fetch_window<R: IndexedAlignments + Send, T: Fetched + Send>(
    pool: &mut [&mut R],
    window: &[FetchJob],
    (map, whole): (&(impl Fn(&BamRecord) -> T + Sync), WholeFilter<'_>),
) -> Result<Vec<Vec<T>>, IoError> {
    let next = AtomicUsize::new(0);
    // Every job runs and the first error in job order wins: the error reported does not
    // depend on thread timing.
    let mut fetched: Vec<(usize, Result<Vec<T>, IoError>)> = pool
        .par_iter_mut()
        .flat_map_iter(|r| {
            std::iter::from_fn(|| {
                let i = next.fetch_add(1, Ordering::Relaxed);
                let (id, ivs) = window.get(i)?;
                Some((
                    i,
                    match whole {
                        Some(w) => {
                            let kept = |rec: &BamRecord| Some(map(rec)).filter(Fetched::kept);
                            r.fetch_intervals_lite(*id, ivs, &kept, w)
                        }
                        None => r.fetch_intervals_map(*id, ivs, map),
                    },
                ))
            })
            .collect::<Vec<_>>()
        })
        .collect();
    fetched.sort_unstable_by_key(|&(i, _)| i);
    fetched.into_iter().map(|(_, v)| v).collect()
}

/// Hands each job's records to `on_records`, minus those the contig's previous run held.
fn hand_window<T: Fetched>(
    window: &[FetchJob],
    fetched: Vec<Vec<T>>,
    straddling: &mut Straddling,
    on_records: &mut impl FnMut(usize, &[T]),
) {
    for (mut records, (id, ivs)) in fetched.into_iter().zip(window) {
        let run_end = ivs.last().map_or(0, |iv| iv.1);
        let next = (Some(*id), straddlers(&records, run_end));
        if straddling.0 == Some(*id) {
            records.retain(|r| !straddling.1.contains(&r.virtual_offset()));
        }
        *straddling = next;
        on_records(*id, &records);
    }
}

/// Records reaching past `run_end`: the only ones the contig's next run can fetch again.
fn straddlers<T: Fetched>(records: &[T], run_end: u64) -> FxHashSet<VirtualOffset> {
    records
        .iter()
        .filter(|r| r.reference_end0() > run_end)
        .map(Fetched::virtual_offset)
        .collect()
}

/// What [`fetch_jobs_in_order`] needs of a handed item to drop a run's straddling duplicates.
pub(crate) trait Fetched {
    fn virtual_offset(&self) -> VirtualOffset;
    fn reference_end0(&self) -> u64;
    /// `false`: the consumer ignores this item, so a light fetch drops it as decoded and a
    /// dense pileup is never held (#56); every run of a contig drops it alike, so the
    /// straddler dedup stays exact.
    fn kept(&self) -> bool {
        true
    }
}

impl Fetched for BamRecord {
    fn virtual_offset(&self) -> VirtualOffset {
        self.virtual_offset
    }
    fn reference_end0(&self) -> u64 {
        Self::reference_end0(self)
    }
}
