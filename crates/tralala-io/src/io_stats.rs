//! Process-wide per-source `BAM` I/O counters, printed by the CLI under `TRL_DBG`. Debug only:
//! nothing reads them back into a result, so they cannot affect output.

use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering::Relaxed};

/// Harvest phase an indexed `BAM` read is charged to.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum IoSource {
    /// Locus windows (and paralog windows).
    Locus,
    /// Long-read off-target recruitment.
    OffTarget,
    /// Reference sink tracts; mate-rescue windows are fetched in the same merged sweep, so the
    /// sweep's reads are charged here.
    Sink,
    /// Mate-rescue windows: their interval count and the mates rescued into loci (their reads
    /// are in [`Self::Sink`]).
    MateRescue,
    /// Unplaced tail sweep.
    Unplaced,
}

/// Every source, in report order.
pub const SOURCES: [IoSource; 5] = [
    IoSource::Locus,
    IoSource::OffTarget,
    IoSource::Sink,
    IoSource::MateRescue,
    IoSource::Unplaced,
];

impl IoSource {
    /// Short report label.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Locus => "locus",
            Self::OffTarget => "off_target",
            Self::Sink => "sink+rescue",
            Self::MateRescue => "rescue",
            Self::Unplaced => "unplaced",
        }
    }
}

/// Counters of one source.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct IoCounts {
    /// Requested genomic intervals before merging.
    pub intervals: u64,
    /// Fetched intervals after merging (before splitting long ones).
    pub merged: u64,
    /// Widest merged interval in bp.
    pub widest_bp: u64,
    /// Region fetch calls (one per fetch job or tail sweep).
    pub fetches: u64,
    /// `BAI`/`CSI` chunks scanned (one seek each).
    pub chunks: u64,
    /// Read requests issued on the file (`read`/`pread` calls).
    pub reads: u64,
    /// Compressed bytes read from the file.
    pub bytes: u64,
    /// Records returned by the fetches (rescue: mates added to loci).
    pub records: u64,
}

const FIELDS: usize = 8;
const INTERVALS: usize = 0;
const MERGED: usize = 1;
const WIDEST: usize = 2;
const FETCHES: usize = 3;
const CHUNKS: usize = 4;
const READS: usize = 5;
const BYTES: usize = 6;
const RECORDS: usize = 7;
static CURRENT: AtomicUsize = AtomicUsize::new(0);
static COUNTS: [[AtomicU64; FIELDS]; SOURCES.len()] =
    [const { [const { AtomicU64::new(0) }; FIELDS] }; SOURCES.len()];

/// Charges later reads to `source` (phases run one after another).
pub(crate) fn set_source(source: IoSource) {
    CURRENT.store(source as usize, Relaxed);
}

fn counter(source: usize, field: usize) -> Option<&'static AtomicU64> {
    COUNTS.get(source).and_then(|s| s.get(field))
}

fn add(source: usize, field: usize, n: usize) {
    if let Some(c) = counter(source, field) {
        c.fetch_add(u64::try_from(n).unwrap_or(u64::MAX), Relaxed);
    }
    #[cfg(test)]
    THREAD.with(|t| t[field].set(t[field].get() + u64::try_from(n).unwrap_or(u64::MAX)));
}

#[cfg(test)]
thread_local! {
    /// This thread's charges, any source: exact deltas while parallel tests charge the globals.
    static THREAD: [std::cell::Cell<u64>; FIELDS] =
        const { [const { std::cell::Cell::new(0) }; FIELDS] };
}

/// This thread's `(fetches, chunks, reads, bytes, records)` so far (CRAM tests only).
#[cfg(all(test, feature = "cram"))]
pub(crate) fn thread_counts() -> [u64; 5] {
    THREAD.with(|t| [FETCHES, CHUNKS, READS, BYTES, RECORDS].map(|f| t[f].get()))
}

/// Adds `n` requested intervals to `source`.
pub(crate) fn add_intervals(source: IoSource, n: usize) {
    add(source as usize, INTERVALS, n);
}

/// Merged intervals of the current source: their count and widest span.
pub(crate) fn add_merged(n: usize, widest_bp: u64) {
    let s = CURRENT.load(Relaxed);
    add(s, MERGED, n);
    if let Some(c) = counter(s, WIDEST) {
        c.fetch_max(widest_bp, Relaxed);
    }
}

/// `n` records returned to `source` (`None`: the current source).
pub(crate) fn add_records(source: Option<IoSource>, n: usize) {
    let s = source.map_or_else(|| CURRENT.load(Relaxed), |s| s as usize);
    add(s, RECORDS, n);
}

/// One fetch call scanning `chunks` index chunks, charged to the current source.
pub(crate) fn add_fetch(chunks: usize) {
    let s = CURRENT.load(Relaxed);
    add(s, FETCHES, 1);
    add(s, CHUNKS, chunks);
}

/// One file read request of `bytes`, charged to the current source.
pub(crate) fn add_read(bytes: usize) {
    let s = CURRENT.load(Relaxed);
    add(s, READS, 1);
    add(s, BYTES, bytes);
}

/// Current counters of every source, in [`SOURCES`] order.
#[must_use]
pub fn snapshot() -> [(IoSource, IoCounts); SOURCES.len()] {
    SOURCES.map(|s| {
        let c = &COUNTS[s as usize];
        let v = |f: usize| c[f].load(Relaxed);
        (
            s,
            IoCounts {
                intervals: v(INTERVALS),
                merged: v(MERGED),
                widest_bp: v(WIDEST),
                fetches: v(FETCHES),
                chunks: v(CHUNKS),
                reads: v(READS),
                bytes: v(BYTES),
                records: v(RECORDS),
            },
        )
    })
}
