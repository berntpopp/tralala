//! Process-wide per-source `BAM` I/O counters, printed by the CLI under `TRL_DBG`. Debug only:
//! nothing reads them back into a result, so they cannot affect output.

use std::io::Write as _;
use std::sync::OnceLock;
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
    if dbg_enabled() {
        log_cram_stats();
    }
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

/// Process-wide `CRAM` decode counters for profiling (`TRL_DBG`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct CramIoCounts {
    /// Unplaced containers decoded in `for_each_unplaced_batched`.
    pub unplaced_containers: u64,
    /// Unplaced containers upgraded to `DecodeLevel::Full` (or full fallback).
    pub unplaced_full_upgrades: u64,
    /// Placed containers decoded in `lazy_container`.
    pub placed_lazy_containers: u64,
    /// Placed lazy containers upgraded in `kept_record`.
    pub kept_record_upgrades: u64,
    /// Bytes hashed by `normalized_md5`.
    pub md5_bytes: u64,
    /// Compressed bytes decoded by `rans_nx16`.
    pub rans_nx16_in_bytes: u64,
    /// Uncompressed bytes decoded by `rans_nx16`.
    pub rans_nx16_out_bytes: u64,
    /// Cumulative thread nanoseconds inside `rans_nx16::decode` (measured under `TRL_DBG`).
    pub rans_nx16_ns: u64,
    /// Compressed bytes decoded by `rans4x8` (measured under `TRL_DBG`).
    pub rans_4x8_in_bytes: u64,
    /// Uncompressed bytes decoded by `rans4x8` (measured under `TRL_DBG`).
    pub rans_4x8_out_bytes: u64,
}

const CRAM_FIELDS: usize = 10;
const C_UNP_CONT: usize = 0;
const C_UNP_UPG: usize = 1;
const C_LAZY_CONT: usize = 2;
const C_KEPT_UPG: usize = 3;
const C_MD5_BYTES: usize = 4;
const C_NX16_IN: usize = 5;
const C_NX16_OUT: usize = 6;
const C_NX16_NS: usize = 7;
const C_4X8_IN: usize = 8;
const C_4X8_OUT: usize = 9;
static CRAM: [AtomicU64; CRAM_FIELDS] = [const { AtomicU64::new(0) }; CRAM_FIELDS];
static DBG_ON: OnceLock<bool> = OnceLock::new();
static TIMING_ON: OnceLock<bool> = OnceLock::new();

#[inline]
pub(crate) fn dbg_enabled() -> bool {
    *DBG_ON.get_or_init(|| std::env::var_os("TRL_DBG").is_some())
}

#[inline]
pub(crate) fn timing_enabled() -> bool {
    *TIMING_ON
        .get_or_init(|| std::env::var_os("TRL_TIMING").is_some_and(|v| !v.is_empty() && v != "0"))
}

#[cfg(feature = "cram")]
#[inline]
fn add_cram(field: usize, n: u64) {
    CRAM[field].fetch_add(n, Relaxed);
}

#[cfg(feature = "cram")]
pub(crate) fn add_cram_unplaced_container() {
    add_cram(C_UNP_CONT, 1);
}

#[cfg(feature = "cram")]
pub(crate) fn add_cram_unplaced_upgrade() {
    add_cram(C_UNP_UPG, 1);
}

#[cfg(feature = "cram")]
pub(crate) fn add_cram_lazy_container() {
    add_cram(C_LAZY_CONT, 1);
}

#[cfg(feature = "cram")]
pub(crate) fn add_cram_kept_upgrade() {
    add_cram(C_KEPT_UPG, 1);
}

#[cfg(feature = "cram")]
pub(crate) fn add_cram_md5_bytes(bytes: usize) {
    add_cram(C_MD5_BYTES, u64::try_from(bytes).unwrap_or(u64::MAX));
}

#[cfg(feature = "cram")]
pub(crate) fn add_cram_rans_nx16(in_bytes: usize, out_bytes: usize, ns: u64) {
    add_cram(C_NX16_IN, u64::try_from(in_bytes).unwrap_or(u64::MAX));
    add_cram(C_NX16_OUT, u64::try_from(out_bytes).unwrap_or(u64::MAX));
    add_cram(C_NX16_NS, ns);
}

#[cfg(feature = "cram")]
pub(crate) fn add_cram_rans_4x8(in_bytes: usize, out_bytes: usize) {
    add_cram(C_4X8_IN, u64::try_from(in_bytes).unwrap_or(u64::MAX));
    add_cram(C_4X8_OUT, u64::try_from(out_bytes).unwrap_or(u64::MAX));
}

/// Counts decoded `rANS 4x8` (method 4) bytes in raw CRAM slice `src` under `TRL_DBG`.
#[cfg(feature = "cram")]
pub(crate) fn count_cram_rans4x8(src: &[u8], unread: &rustc_hash::FxHashSet<i32>) {
    let mut s = crate::rans_nx16::Src(src);
    let mut idx = 0_usize;
    while !s.0.is_empty() {
        let (Ok(method), Ok(ctype), Ok(cid)) = (s.u8(), s.u8(), crate::cram_blocks::itf8(&mut s))
        else {
            break;
        };
        let (Ok(comp), Ok(ulen)) = (
            crate::cram_blocks::itf8(&mut s)
                .and_then(|v| usize::try_from(v).map_err(|_| crate::rans_nx16::bad("len"))),
            crate::cram_blocks::itf8(&mut s)
                .and_then(|v| usize::try_from(v).map_err(|_| crate::rans_nx16::bad("len"))),
        ) else {
            break;
        };
        if s.take(comp.saturating_add(4)).is_err() {
            break;
        }
        if idx > 0 && method == 4 && ulen > 0 && (ctype == 5 || !unread.contains(&cid)) {
            add_cram_rans_4x8(comp, ulen);
        }
        idx += 1;
    }
}

/// Current `CRAM` decode counters.
#[must_use]
pub fn cram_snapshot() -> CramIoCounts {
    let v = |f: usize| CRAM[f].load(Relaxed);
    CramIoCounts {
        unplaced_containers: v(C_UNP_CONT),
        unplaced_full_upgrades: v(C_UNP_UPG),
        placed_lazy_containers: v(C_LAZY_CONT),
        kept_record_upgrades: v(C_KEPT_UPG),
        md5_bytes: v(C_MD5_BYTES),
        rans_nx16_in_bytes: v(C_NX16_IN),
        rans_nx16_out_bytes: v(C_NX16_OUT),
        rans_nx16_ns: v(C_NX16_NS),
        rans_4x8_in_bytes: v(C_4X8_IN),
        rans_4x8_out_bytes: v(C_4X8_OUT),
    }
}

fn log_cram_stats() {
    let c = cram_snapshot();
    if c == CramIoCounts::default() {
        return;
    }
    let nx16_ms = tralala_core::num::u64_to_f64(c.rans_nx16_ns) / 1e6;
    let _ = writeln!(
        std::io::stderr().lock(),
        "tralala: dbg: cram unplaced_containers={} unplaced_full_upgrades={} \
         placed_lazy_containers={} kept_record_upgrades={} md5_bytes={} \
         rans_nx16_in={} rans_nx16_out={} rans_nx16_cpu_ms={nx16_ms:.2} \
         rans_4x8_in={} rans_4x8_out={}",
        c.unplaced_containers,
        c.unplaced_full_upgrades,
        c.placed_lazy_containers,
        c.kept_record_upgrades,
        c.md5_bytes,
        c.rans_nx16_in_bytes,
        c.rans_nx16_out_bytes,
        c.rans_4x8_in_bytes,
        c.rans_4x8_out_bytes,
    );
}
