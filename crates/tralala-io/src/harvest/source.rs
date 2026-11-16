//! Indexed alignment input as the harvest paths need it: `BAM` + `BAI`/`CSI`, or `CRAM` + `CRAI`.

use rayon::prelude::*;

use crate::bam::{BamHeader, BamIndexedReader, BamRecord};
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
    fn for_each_unplaced<F>(&mut self, on_record: F) -> Result<u64, IoError>
    where
        F: FnMut(&BamRecord) -> Result<(), IoError>;
    /// Per-contig index read counts for sex inference; `None` when the index has none.
    fn index_sex_counts(&self) -> Option<SexIndexCounts>;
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
    fn for_each_unplaced<F>(&mut self, on_record: F) -> Result<u64, IoError>
    where
        F: FnMut(&BamRecord) -> Result<(), IoError>,
    {
        Self::for_each_unplaced(self, on_record)
    }
    fn index_sex_counts(&self) -> Option<SexIndexCounts> {
        Some(sex_index_counts(self.header(), self.index()))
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
    fn for_each_unplaced<F>(&mut self, on_record: F) -> Result<u64, IoError>
    where
        F: FnMut(&BamRecord) -> Result<(), IoError>,
    {
        Self::for_each_unplaced(self, on_record)
    }
    fn index_sex_counts(&self) -> Option<SexIndexCounts> {
        None
    }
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

/// Fetches `jobs` with up to one reader per `rayon` worker (`reader` plus at most
/// `max_readers - 1` from `open_sibling`; one that fails to open just means fewer), in windows
/// of at most `window_bp` interval span, and hands each job's records to `on_records` strictly
/// in job order: output equals the serial fetch, and each window's records are freed once handed.
pub(crate) fn fetch_jobs_in_order<R: IndexedAlignments + Send>(
    (reader, open_sibling, max_readers): (&mut R, &(impl Fn() -> Result<R, IoError> + Sync), usize),
    jobs: &[FetchJob],
    window_bp: u64,
    mut on_records: impl FnMut(usize, &[BamRecord]),
) -> Result<(), IoError> {
    let windows = budget_chunks(jobs, window_bp, |(_, ivs)| interval_span(ivs));
    let widest = windows.iter().map(|w| w.len()).max().unwrap_or(0);
    let wanted = rayon::current_num_threads().min(max_readers).min(widest);
    let mut siblings: Vec<R> = (1..wanted).map_while(|_| open_sibling().ok()).collect();
    let mut pool: Vec<&mut R> = std::iter::once(reader).chain(&mut siblings).collect();
    for window in windows {
        let shard = window.len().div_ceil(pool.len());
        let fetched = pool
            .par_iter_mut()
            .zip(window.par_chunks(shard))
            .map(|(r, part)| {
                part.iter()
                    .map(|(id, ivs)| r.fetch_intervals_by_id(*id, ivs))
                    .collect::<Result<Vec<_>, IoError>>()
            })
            .collect::<Result<Vec<_>, IoError>>()?;
        for (records, (id, _)) in fetched.into_iter().flatten().zip(window) {
            on_records(*id, &records);
        }
    }
    Ok(())
}
