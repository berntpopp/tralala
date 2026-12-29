//! `TRL_TIMING`: per-phase wall, CPU, peak-RSS and read-I/O lines on `stderr` (Linux `/proc`;
//! zeros elsewhere).

use std::io::{self, Write};
use std::sync::Mutex;
use std::time::Instant;

/// `/proc/self/io` counters per phase: bytes read via syscalls, read syscalls, storage bytes.
const IO_KEYS: [&str; 3] = ["rchar:", "syscr:", "read_bytes:"];

/// Process counters at one mark.
#[derive(Clone, Copy)]
struct Snap {
    at: Instant,
    cpu: f64,
    hwm_kb: u64,
    io: [u64; 3],
}

impl Snap {
    fn now() -> Self {
        let io_text = std::fs::read_to_string("/proc/self/io").unwrap_or_default();
        Self {
            at: Instant::now(),
            cpu: cpu_secs(),
            hwm_kb: status_kb("VmHWM:"),
            io: IO_KEYS.map(|k| field(&io_text, k)),
        }
    }
}

/// Counters at the previous mark.
static LAST: Mutex<Option<Snap>> = Mutex::new(None);

/// Installs the phase hook when `TRL_TIMING` is set (not empty or `0`); otherwise every mark
/// stays a no-op.
pub(crate) fn init() {
    if std::env::var_os("TRL_TIMING").is_none_or(|v| v.is_empty() || v == "0") {
        return;
    }
    if let Ok(mut last) = LAST.lock() {
        *last = Some(Snap::now());
    }
    tralala_core::phase::set_hook(mark);
}

/// Installs the core diagnostic-line hook when `TRL_DBG` is set.
pub(crate) fn init_dbg() {
    if std::env::var_os("TRL_DBG").is_some() {
        tralala_core::phase::set_dbg_hook(dbg_line);
    }
}

fn dbg_line(line: &str) {
    let _ = writeln!(io::stderr().lock(), "tralala: dbg: {line}");
}

fn mark(phase: &'static str) {
    let Ok(mut last) = LAST.lock() else { return };
    let Some(prev) = *last else {
        return;
    };
    let now = Snap::now();
    let io = |i: usize| now.io[i].saturating_sub(prev.io[i]);
    let _ = writeln!(
        io::stderr().lock(),
        "tralala: timing: {phase:<26} wall={:.3} cpu={:.2} hwm_delta_mb={} rss_mb={} rchar_mb={} syscr={} read_bytes_mb={}",
        now.at.duration_since(prev.at).as_secs_f64(),
        now.cpu - prev.cpu,
        now.hwm_kb.saturating_sub(prev.hwm_kb) >> 10,
        status_kb("VmRSS:") >> 10,
        io(0) >> 20,
        io(1),
        io(2) >> 20,
    );
    *last = Some(now);
}

/// `utime + stime` from `/proc/self/stat` (fields 14-15, counted after the `comm` field).
// ponytail: assumes USER_HZ = 100 (the Linux userspace ABI); reading sysconf needs libc.
fn cpu_secs() -> f64 {
    let stat = std::fs::read_to_string("/proc/self/stat").unwrap_or_default();
    let after_comm = stat.rsplit_once(')').map_or("", |(_, rest)| rest);
    let ticks: u64 = after_comm
        .split_whitespace()
        .skip(11)
        .take(2)
        .filter_map(|f| f.parse::<u64>().ok())
        .sum();
    tralala_core::num::u64_to_f64(ticks) / 100.0
}

/// A `kB` field of `/proc/self/status` (`VmHWM:`, `VmRSS:`).
fn status_kb(key: &str) -> u64 {
    field(
        &std::fs::read_to_string("/proc/self/status").unwrap_or_default(),
        key,
    )
}

/// The first number after the line starting with `key` (`/proc` `key: value [unit]` files).
fn field(text: &str, key: &str) -> u64 {
    text.lines()
        .find_map(|l| l.strip_prefix(key))
        .and_then(|v| v.split_whitespace().next()?.parse().ok())
        .unwrap_or(0)
}

#[cfg(all(test, target_os = "linux"))]
mod tests {
    #[test]
    fn proc_fields_parse_on_linux() {
        assert!(super::cpu_secs() >= 0.0);
        let rss = super::status_kb("VmRSS:");
        assert!(rss > 0 && super::status_kb("VmHWM:") >= rss);
        let io = std::fs::read_to_string("/proc/self/io").unwrap_or_default();
        assert!(io.is_empty() || super::field(&io, "syscr:") > 0);
        assert_eq!(super::field("rchar: 12\nsyscr: 3\n", "syscr:"), 3);
    }
}
