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
    /// Mate-rescue windows: only their interval count (their reads are in [`Self::Sink`]).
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
    /// Region fetch calls (one per fetch job or tail sweep).
    pub fetches: u64,
    /// `BAI`/`CSI` chunks scanned (one seek each).
    pub chunks: u64,
    /// Read requests issued on the file (`read`/`pread` calls).
    pub reads: u64,
    /// Compressed bytes read from the file.
    pub bytes: u64,
}

const FIELDS: usize = 5;
static CURRENT: AtomicUsize = AtomicUsize::new(0);
static COUNTS: [[AtomicU64; FIELDS]; SOURCES.len()] =
    [const { [const { AtomicU64::new(0) }; FIELDS] }; SOURCES.len()];

/// Charges later reads to `source` (phases run one after another).
pub(crate) fn set_source(source: IoSource) {
    CURRENT.store(source as usize, Relaxed);
}

fn add(source: usize, field: usize, n: u64) {
    if let Some(c) = COUNTS.get(source).and_then(|s| s.get(field)) {
        c.fetch_add(n, Relaxed);
    }
}

/// Adds `n` requested intervals to `source`.
pub(crate) fn add_intervals(source: IoSource, n: usize) {
    add(source as usize, 0, u64::try_from(n).unwrap_or(u64::MAX));
}

/// One fetch call scanning `chunks` index chunks, charged to the current source.
pub(crate) fn add_fetch(chunks: usize) {
    let s = CURRENT.load(Relaxed);
    add(s, 1, 1);
    add(s, 2, u64::try_from(chunks).unwrap_or(u64::MAX));
}

/// One file read request of `bytes`, charged to the current source.
pub(crate) fn add_read(bytes: usize) {
    let s = CURRENT.load(Relaxed);
    add(s, 3, 1);
    add(s, 4, u64::try_from(bytes).unwrap_or(u64::MAX));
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
                intervals: v(0),
                fetches: v(1),
                chunks: v(2),
                reads: v(3),
                bytes: v(4),
            },
        )
    })
}
