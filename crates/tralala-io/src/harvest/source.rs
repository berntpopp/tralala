//! Indexed alignment input as the harvest paths need it: `BAM` + `BAI`/`CSI`, or `CRAM` + `CRAI`.

use std::collections::BTreeMap;
use std::sync::Mutex;

use rayon::prelude::*;
use rustc_hash::FxHashSet;

use tralala_core::genotype::sink_gate::RescueGuardParams;

use crate::bam::{BamHeader, BamIndexedReader, BamRecord};
use crate::bgzf::VirtualOffset;
use crate::error::IoError;
use crate::harvest::bam_convert::{SexIndexCounts, sex_index_counts};

/// Optional per-record skip predicate (`(ref_id, pos0, flag, qname) -> skip_body`).
pub(crate) type RecordSkip<'a> = &'a (dyn Fn(usize, u64, u16, &[u8]) -> bool + Sync);

/// Light-fetch filtering controls: `whole(qname)` forces a full decode, `skip(...)` marks
/// records whose body (`CIGAR`/bases/tags) is unneeded, and `drop_skipped` drops them before `map`.
#[derive(Clone, Copy)]
pub(crate) struct LiteFilter<'a> {
    pub(crate) whole: &'a (dyn Fn(&[u8]) -> bool + Sync),
    pub(crate) skip: Option<RecordSkip<'a>>,
    pub(crate) drop_skipped: bool,
}

impl<'a> LiteFilter<'a> {
    pub(crate) const fn whole_only(whole: &'a (dyn Fn(&[u8]) -> bool + Sync)) -> Self {
        Self {
            whole,
            skip: None,
            drop_skipped: false,
        }
    }
}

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
    /// [`Self::fetch_intervals_map`] dropping `None` results as records are decoded (keeps full
    /// decodes like `route_junctions` from buffering skipped sink records in memory).
    fn fetch_intervals_filter_map<T: Send>(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
        map: &(impl Fn(&BamRecord) -> Option<T> + Sync),
    ) -> Result<Vec<T>, IoError> {
        let mapped = self.fetch_intervals_map(ref_id, intervals, map)?;
        Ok(mapped.into_iter().flatten().collect())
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
        _filter: LiteFilter<'_>,
    ) -> Result<Vec<T>, IoError> {
        let mapped = self.fetch_intervals_map(ref_id, intervals, map)?;
        Ok(mapped.into_iter().flatten().collect())
    }
    /// Header-only fetch (`frag_gc`): readers that support it decode only the fixed alignment
    /// header + reference span; others fall back to [`Self::fetch_intervals_lite`] with no whole
    /// records.
    fn fetch_intervals_headers<T: Send>(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
        map: &(impl Fn(&BamRecord) -> Option<T> + Sync),
    ) -> Result<Vec<T>, IoError> {
        self.fetch_intervals_lite(ref_id, intervals, map, LiteFilter::whole_only(&|_| false))
    }
    fn for_each_unplaced<F>(&mut self, on_record: F) -> Result<u64, IoError>
    where
        F: FnMut(&BamRecord) -> Result<(), IoError>;
    /// [`Self::for_each_unplaced`] decoding at light level except for names accepted by `whole`.
    fn for_each_unplaced_lite<F>(
        &mut self,
        _whole: &(impl Fn(&[u8]) -> bool + Sync),
        on_record: F,
    ) -> Result<u64, IoError>
    where
        F: FnMut(&BamRecord) -> Result<(), IoError>,
    {
        self.for_each_unplaced(on_record)
    }
    /// Controls nested Rayon parallelism and large read-ahead buffers inside a single reader
    /// (disabled while [`fetch_windows_in_order`] runs multiple readers in parallel).
    fn set_nested_parallel(&mut self, _allow: bool) {}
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
    /// Whether this reads several alignments of one sample, which may place a read apart.
    fn pools_alignments(&self) -> bool {
        false
    }
    /// Whether off-target recruitment should probe with [`Self::fetch_intervals_lite`] first to
    /// avoid expensive full-container decodes and whole-contig reference loads (`CRAM`).
    fn prefers_two_pass_probe(&self) -> bool {
        false
    }
    /// Pre-announces a [`fetch_jobs_in_order`] batch so `CRAM` can identify which containers are
    /// actually shared across jobs (`edge`) and filter every other container on decode.
    fn prepare_jobs(&self, _jobs: &[FetchJob]) {}
    /// Clears state set by [`Self::prepare_jobs`].
    fn clear_jobs(&self) {}
    /// Optional container-major parallel streaming path for long-read/indexed `CRAM` harvests.
    fn fetch_loci_container_major(
        &mut self,
        _intervals_by_ref: &[(usize, Vec<(u64, u64)>)],
        _place: &(impl Fn(usize, &BamRecord) -> Vec<(usize, tralala_core::genotype::HeldRead)> + Sync),
        _locus_count: usize,
    ) -> Option<Result<Vec<tralala_core::genotype::ReadBag>, IoError>> {
        None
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
    fn fetch_intervals_filter_map<T: Send>(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
        map: &(impl Fn(&BamRecord) -> Option<T> + Sync),
    ) -> Result<Vec<T>, IoError> {
        Self::fetch_intervals_filter_map(self, ref_id, intervals, map)
    }
    fn fetch_intervals_lite<T: Send>(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
        map: &(impl Fn(&BamRecord) -> Option<T> + Sync),
        filter: LiteFilter<'_>,
    ) -> Result<Vec<T>, IoError> {
        Self::fetch_intervals_lite(self, ref_id, intervals, map, filter)
    }
    fn fetch_intervals_headers<T: Send>(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
        map: &(impl Fn(&BamRecord) -> Option<T> + Sync),
    ) -> Result<Vec<T>, IoError> {
        Self::fetch_intervals_headers(self, ref_id, intervals, map)
    }
    fn for_each_unplaced<F>(&mut self, on_record: F) -> Result<u64, IoError>
    where
        F: FnMut(&BamRecord) -> Result<(), IoError>,
    {
        Self::for_each_unplaced(self, on_record)
    }
    fn for_each_unplaced_lite<F>(
        &mut self,
        whole: &(impl Fn(&[u8]) -> bool + Sync),
        on_record: F,
    ) -> Result<u64, IoError>
    where
        F: FnMut(&BamRecord) -> Result<(), IoError>,
    {
        Self::for_each_unplaced_lite(self, whole, on_record)
    }
    fn set_nested_parallel(&mut self, allow: bool) {
        Self::set_nested_parallel(self, allow);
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
        filter: LiteFilter<'_>,
    ) -> Result<Vec<T>, IoError> {
        Self::fetch_intervals_lite_filtered(self, ref_id, intervals, map, filter)
    }
    fn fetch_intervals_headers<T: Send>(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
        map: &(impl Fn(&BamRecord) -> Option<T> + Sync),
    ) -> Result<Vec<T>, IoError> {
        Self::fetch_intervals_headers(self, ref_id, intervals, map)
    }
    fn for_each_unplaced<F>(&mut self, on_record: F) -> Result<u64, IoError>
    where
        F: FnMut(&BamRecord) -> Result<(), IoError>,
    {
        Self::for_each_unplaced(self, on_record)
    }
    fn for_each_unplaced_lite<F>(
        &mut self,
        whole: &(impl Fn(&[u8]) -> bool + Sync),
        on_record: F,
    ) -> Result<u64, IoError>
    where
        F: FnMut(&BamRecord) -> Result<(), IoError>,
    {
        Self::for_each_unplaced_lite(self, whole, on_record)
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
    fn prefers_two_pass_probe(&self) -> bool {
        true
    }
    fn prepare_jobs(&self, jobs: &[FetchJob]) {
        Self::prepare_jobs(self, jobs);
    }
    fn clear_jobs(&self) {
        Self::clear_jobs(self);
    }
    fn fetch_loci_container_major(
        &mut self,
        intervals_by_ref: &[(usize, Vec<(u64, u64)>)],
        place: &(impl Fn(usize, &BamRecord) -> Vec<(usize, tralala_core::genotype::HeldRead)> + Sync),
        locus_count: usize,
    ) -> Option<Result<Vec<tralala_core::genotype::ReadBag>, IoError>> {
        crate::lr_session::fetch_loci_container_major(self, intervals_by_ref, place, locus_count)
    }
}

/// How [`fetch_jobs_in_order`] decodes each record: full, light unless `whole(qname)`, or
/// header-only (`frag_gc`).
#[derive(Clone, Copy)]
pub(crate) enum FetchMode<'a> {
    Full,
    Lite(LiteFilter<'a>),
    HeadersOnly,
}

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
    mode: FetchMode<'_>,
    window_bp: u64,
    on_records: impl FnMut(usize, Vec<T>) + Send,
) -> Result<(), IoError> {
    reader.prepare_jobs(jobs);
    let res = fetch_windows_in_order(
        (reader, open_sibling),
        (jobs, map),
        mode,
        window_bp,
        on_records,
    );
    reader.clear_jobs();
    res
}

/// Most fetched items waiting for an earlier job (`<= ~50 MB` of sifted sweep records).
const MAX_READY_ITEMS: usize = 1 << 18;

struct PipeState<T> {
    next_claim: usize,
    next_hand: usize,
    in_flight_bp: u64,
    /// Items held in `ready`.
    ready_items: usize,
    ready: BTreeMap<usize, Result<Vec<T>, IoError>>,
    first_err: Option<IoError>,
    handing: bool,
    starved: bool,
}

fn fetch_one<R: IndexedAlignments, T: Fetched + Send>(
    r: &mut R,
    (id, ivs): &FetchJob,
    (map, mode): (&(impl Fn(&BamRecord) -> T + Sync), FetchMode<'_>),
) -> Result<Vec<T>, IoError> {
    let kept = |rec: &BamRecord| Some(map(rec)).filter(Fetched::kept);
    match mode {
        FetchMode::Full => r.fetch_intervals_filter_map(*id, ivs, &kept),
        FetchMode::Lite(w) => r.fetch_intervals_lite(*id, ivs, &kept, w),
        FetchMode::HeadersOnly => r.fetch_intervals_headers(*id, ivs, &kept),
    }
}

fn hand_one<T: Fetched>(
    (id, ivs): &FetchJob,
    mut records: Vec<T>,
    straddling: &mut Straddling,
    on_records: &mut impl FnMut(usize, Vec<T>),
) {
    let run_end = ivs.last().map_or(0, |iv| iv.1);
    let next = (Some(*id), straddlers(&records, run_end));
    if straddling.0 == Some(*id) {
        records.retain(|r| !straddling.1.contains(&r.virtual_offset()));
    }
    *straddling = next;
    on_records(*id, records);
}

/// Sliding-window fetch: keeps up to `2 * window_bp` of span (light modes: `MAX_READY_ITEMS`
/// waiting items) in flight across all readers while draining completed jobs strictly in job order. Only on memory-budget backpressure do workers
/// yield back to `rayon` (helping nested BGZF/CRAM decode) and rejoin before resuming together.
fn fetch_windows_in_order<R: IndexedAlignments + Send, T: Fetched + Send>(
    (reader, open_sibling): (&mut R, &(impl Fn() -> Result<R, IoError> + Sync)),
    (jobs, map): (&[FetchJob], &(impl Fn(&BamRecord) -> T + Sync)),
    mode: FetchMode<'_>,
    window_bp: u64,
    mut on_records: impl FnMut(usize, Vec<T>) + Send,
) -> Result<(), IoError> {
    if jobs.is_empty() {
        return Ok(());
    }
    let widest = budget_chunks(jobs, window_bp, |(_, ivs)| interval_span(ivs))
        .iter()
        .map(|w| w.len())
        .max()
        .unwrap_or(0);
    let wanted = rayon::current_num_threads().min(widest);
    let mut siblings: Vec<R> = (1..wanted).map_while(|_| open_sibling().ok()).collect();
    let mut pool: Vec<&mut R> = std::iter::once(reader).chain(&mut siblings).collect();
    let mut straddling: Straddling = (None, FxHashSet::default());
    if pool.len() <= 1 {
        for job in jobs {
            let recs = fetch_one(pool[0], job, (map, mode))?;
            hand_one(job, recs, &mut straddling, &mut on_records);
        }
        return Ok(());
    }
    for r in &mut pool {
        r.set_nested_parallel(false);
    }
    let spans: Vec<u64> = jobs.iter().map(|(_, ivs)| interval_span(ivs)).collect();
    // Light items are few and small, so their number bounds memory: by span, one satellite window
    // (over 1M reads in 60 kb) held every other reader back until it was done.
    let budget = match mode {
        FetchMode::Full => window_bp.saturating_mul(2),
        FetchMode::Lite(_) | FetchMode::HeadersOnly => u64::MAX,
    };
    let state = Mutex::new(PipeState {
        next_claim: 0,
        next_hand: 0,
        in_flight_bp: 0,
        ready_items: 0,
        ready: BTreeMap::new(),
        first_err: None,
        handing: false,
        starved: false,
    });
    let consumer = Mutex::new((&mut straddling, &mut on_records));
    loop {
        let done = state.lock().map_or(true, |mut s| {
            s.starved = false;
            s.first_err.is_some() || s.next_claim >= jobs.len()
        });
        if done {
            break;
        }
        pool.par_iter_mut().for_each(|r| {
            run_fetch_worker(*r, (jobs, &spans, budget), (map, mode), (&state, &consumer));
        });
    }
    pool[0].set_nested_parallel(true);
    match state.into_inner() {
        Ok(s) => s.first_err.map_or(Ok(()), Err),
        Err(_) => Err(IoError::InvalidBam(
            "fetch worker mutex poisoned".to_owned(),
        )),
    }
}

fn run_fetch_worker<R: IndexedAlignments, T: Fetched + Send>(
    r: &mut R,
    (jobs, spans, budget): (&[FetchJob], &[u64], u64),
    ctx: (&(impl Fn(&BamRecord) -> T + Sync), FetchMode<'_>),
    (state, consumer): (
        &Mutex<PipeState<T>>,
        &Mutex<(&mut Straddling, &mut (impl FnMut(usize, Vec<T>) + Send))>,
    ),
) {
    loop {
        let claim = {
            let Ok(mut st) = state.lock() else {
                return;
            };
            if st.first_err.is_some() || st.next_claim >= jobs.len() || st.starved {
                None
            } else if st.next_claim == st.next_hand
                || (st.in_flight_bp < budget && st.ready_items < MAX_READY_ITEMS)
            {
                let i = st.next_claim;
                st.next_claim += 1;
                st.in_flight_bp = st.in_flight_bp.saturating_add(spans[i]);
                Some(i)
            } else {
                // Memory budget full: yield back and mark starved so active workers also return
                // after draining `next_hand`, allowing the outer loop to re-wake the full pool.
                st.starved = true;
                None
            }
        };
        let Some(i) = claim else {
            return;
        };
        let res = fetch_one(r, &jobs[i], ctx);
        drain_ready(i, res, (jobs, spans), (state, consumer));
    }
}

fn drain_ready<T: Fetched>(
    i: usize,
    res: Result<Vec<T>, IoError>,
    (jobs, spans): (&[FetchJob], &[u64]),
    (state, consumer): (
        &Mutex<PipeState<T>>,
        &Mutex<(&mut Straddling, &mut (impl FnMut(usize, Vec<T>) + Send))>,
    ),
) {
    let Ok(mut st) = state.lock() else {
        return;
    };
    st.ready_items += res.as_ref().map_or(0, Vec::len);
    st.ready.insert(i, res);
    if st.handing {
        return;
    }
    st.handing = true;
    while st.first_err.is_none() {
        let idx = st.next_hand;
        let Some(entry) = st.ready.remove(&idx) else {
            break;
        };
        st.next_hand += 1;
        st.ready_items -= entry.as_ref().map_or(0, Vec::len);
        st.in_flight_bp = st.in_flight_bp.saturating_sub(spans[idx]);
        match entry {
            Ok(records) => {
                drop(st);
                if let Ok(mut c) = consumer.lock() {
                    let (straddling, on_records) = &mut *c;
                    hand_one(&jobs[idx], records, straddling, *on_records);
                }
                let Ok(next_st) = state.lock() else {
                    return;
                };
                st = next_st;
            }
            Err(e) => st.first_err = Some(e),
        }
    }
    st.handing = false;
}

/// The contig of the last handed run and the virtual offsets of its records reaching past it.
type Straddling = (Option<usize>, FxHashSet<VirtualOffset>);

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
