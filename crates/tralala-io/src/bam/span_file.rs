//! An indexed `BAM` file read in large planned spans: every index chunk of a fetch is known up
//! front, so chunks closer than a gap are merged into one byte span and each span is read with
//! one positional read (split into pieces read in parallel). On network storage a request costs
//! a round trip, so few large requests beat many buffer-sized ones. The bytes served are the
//! file's bytes whatever the plan: the plan only decides request sizes, never output.

use std::fs::File;
use std::io::{self, Read, Seek, SeekFrom};
use std::os::unix::fs::FileExt;

use rayon::prelude::*;

use crate::bgzf::VirtualOffset;

/// First request size outside the plan (the header, a record spilling past a chunk): above
/// the 99th-percentile compressed `BGZF` block of a 30x short-read `BAM` (~16 KiB). Consecutive
/// misses double it (a long read spilling over many blocks), up to [`MAX_UNPLANNED_BYTES`].
const UNPLANNED_READ_BYTES: u64 = 24 << 10;
const MAX_UNPLANNED_BYTES: u64 = 1 << 20;
/// Most bytes buffered at once; a longer span (a satellite sink, the unplaced tail) is read in
/// consecutive buffers of this size.
const MAX_BUFFER_BYTES: u64 = 16 << 20;
/// Pieces of one buffer read in parallel (`MAX_BUFFER_BYTES / PIECE_BYTES` requests in flight).
const PIECE_BYTES: usize = 4 << 20;
/// Bytes planned past a chunk's last block start for that block, whose size is unknown until
/// read (`<= 64 KiB`, typically ~10 KiB). A longer block or a record running past it is read
/// on demand.
const CHUNK_TAIL_BYTES: u64 = 24 << 10;

/// Default gap in compressed bytes under which two chunk spans are read as one.
pub(crate) const DEFAULT_MERGE_GAP_BYTES: u64 = 256 << 10;

/// A `BAM` [`File`] served from a buffer filled by planned positional reads.
#[derive(Debug)]
pub(crate) struct SpanFile {
    file: File,
    len: u64,
    pos: u64,
    buf: Vec<u8>,
    buf_start: u64,
    plan: Vec<(u64, u64)>,
    /// Size of the next unplanned read.
    miss_bytes: u64,
    /// Whether large spans buffer up to `MAX_BUFFER_BYTES` and read 4 MiB pieces in parallel.
    parallel_read: bool,
}

impl SpanFile {
    pub(crate) fn new(file: File) -> io::Result<Self> {
        let len = file.metadata()?.len();
        Ok(Self {
            file,
            len,
            pos: 0,
            buf: Vec::new(),
            buf_start: 0,
            plan: Vec::new(),
            miss_bytes: UNPLANNED_READ_BYTES,
            parallel_read: true,
        })
    }

    /// Enables or disables parallel 4 MiB piece reads and 16 MiB buffering (disabled during
    /// multi-reader fetches to bound per-worker memory to `PIECE_BYTES` and avoid nested Rayon).
    pub(crate) const fn set_parallel_read(&mut self, allow: bool) {
        self.parallel_read = allow;
    }

    /// Plans the reads of `chunks` (sorted by start): their byte spans, merged when closer than
    /// `gap_bytes`. Buffered bytes stay valid.
    pub(crate) fn plan_chunks(
        &mut self,
        chunks: &[(VirtualOffset, VirtualOffset)],
        gap_bytes: u64,
        stop_block: u64,
    ) {
        let spans = chunks.iter().map(|(b, e)| {
            let (b, e) = (b.block_offset(), e.block_offset());
            (
                b,
                clamp_end(b, e, stop_block).saturating_add(CHUNK_TAIL_BYTES),
            )
        });
        self.plan = merge_spans(spans, gap_bytes);
    }

    /// Plans one span from `start` to the end of the file (the unplaced tail).
    pub(crate) fn plan_to_end(&mut self, start: u64) {
        self.plan = vec![(start, self.len)];
    }

    /// Refills the buffer at `pos` up to the end of its planned span (or an unplanned read).
    fn refill(&mut self) -> io::Result<()> {
        let i = self.plan.partition_point(|&(_, e)| e <= self.pos);
        let end = match self.plan.get(i) {
            Some(&(s, e)) if s <= self.pos => {
                self.miss_bytes = UNPLANNED_READ_BYTES;
                e
            }
            _ => {
                let n = self.miss_bytes;
                self.miss_bytes = (n * 2).min(MAX_UNPLANNED_BYTES);
                self.pos.saturating_add(n)
            }
        };
        let max_buf = if self.parallel_read {
            MAX_BUFFER_BYTES
        } else {
            PIECE_BYTES as u64
        };
        let end = end.min(self.pos.saturating_add(max_buf)).min(self.len);
        let n = usize::try_from(end.saturating_sub(self.pos)).unwrap_or(0);
        self.buf.clear();
        self.buf.resize(n, 0);
        let (file, start) = (&self.file, self.pos);
        let read = if self.parallel_read && self.buf.len() > PIECE_BYTES {
            self.buf
                .par_chunks_mut(PIECE_BYTES)
                .enumerate()
                .try_for_each(|(k, piece)| {
                    let off = (k as u64).saturating_mul(PIECE_BYTES as u64);
                    crate::io_stats::add_read(piece.len());
                    file.read_exact_at(piece, start.saturating_add(off))
                })
        } else {
            crate::io_stats::add_read(self.buf.len());
            file.read_exact_at(&mut self.buf, start)
        };
        if read.is_err() {
            // A failed read leaves nothing buffered: no zero-filled bytes pass for file data.
            self.buf.clear();
        }
        self.buf_start = start;
        read
    }

    /// Frees the buffer (up to 16 MiB after the unplaced tail); the next read refills it.
    pub(crate) fn release_buffer(&mut self) {
        self.buf = Vec::new();
    }
}

impl Read for SpanFile {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if self.pos >= self.len || out.is_empty() {
            return Ok(0);
        }
        let buf_end = self.buf_start.saturating_add(self.buf.len() as u64);
        if self.pos < self.buf_start || self.pos >= buf_end {
            self.refill()?;
        }
        let at = usize::try_from(self.pos - self.buf_start).unwrap_or(usize::MAX);
        let avail = self.buf.get(at..).unwrap_or_default();
        let take = avail.len().min(out.len());
        out[..take].copy_from_slice(&avail[..take]);
        self.pos += take as u64;
        Ok(take)
    }
}

impl Seek for SpanFile {
    fn seek(&mut self, to: SeekFrom) -> io::Result<u64> {
        let pos = match to {
            SeekFrom::Start(p) => Some(p),
            SeekFrom::End(d) => self.len.checked_add_signed(d),
            SeekFrom::Current(d) => self.pos.checked_add_signed(d),
        };
        self.pos = pos.ok_or_else(|| io::Error::from(io::ErrorKind::InvalidInput))?;
        Ok(self.pos)
    }
}

/// `end` capped at `stop_block` when that lies past `beg`: a long read starting before the
/// chunk puts the linear-index bound at or before its start, and that bound says nothing.
pub(crate) fn clamp_end(beg: u64, end: u64, stop_block: u64) -> u64 {
    if stop_block > beg {
        end.min(stop_block)
    } else {
        end
    }
}

/// Sorted half-open `spans` merged when the gap between them is at most `gap_bytes`.
fn merge_spans(spans: impl Iterator<Item = (u64, u64)>, gap_bytes: u64) -> Vec<(u64, u64)> {
    let mut merged: Vec<(u64, u64)> = Vec::new();
    for (s, e) in spans {
        match merged.last_mut() {
            Some(last) if s <= last.1.saturating_add(gap_bytes) => last.1 = last.1.max(e),
            _ => merged.push((s, e)),
        }
    }
    merged
}

#[cfg(test)]
mod tests {
    use super::*;

    fn temp_file(bytes: &[u8]) -> (std::path::PathBuf, File) {
        use std::sync::atomic::{AtomicU64, Ordering};
        static NEXT: AtomicU64 = AtomicU64::new(0);
        let id = NEXT.fetch_add(1, Ordering::Relaxed);
        let path = std::env::temp_dir().join(format!("tralala_span_{}_{id}", std::process::id()));
        std::fs::write(&path, bytes).unwrap();
        let file = File::open(&path).unwrap();
        (path, file)
    }

    #[test]
    fn serves_file_bytes_whatever_the_plan() {
        // Over one buffer (16 MiB) and several parallel pieces (4 MiB).
        let data: Vec<u8> = (0..20_000_000_u32).map(|i| (i * 7 % 251) as u8).collect();
        let (path, file) = temp_file(&data);
        let mut f = SpanFile::new(file).unwrap();
        let voff = |b: u64| VirtualOffset::new(b, 0);
        f.plan_chunks(
            &[(voff(10), voff(5_000)), (voff(900_000), voff(1_200_000))],
            1 << 20,
            1_000_000,
        );
        assert_eq!(f.plan, vec![(10, 1_000_000 + CHUNK_TAIL_BYTES)]);
        for &(at, n) in &[
            (10_u64, 70_000),
            (19_999_990, 64),
            (1_100_000, 300_000),
            (5, 9),
        ] {
            f.seek(SeekFrom::Start(at)).unwrap();
            let mut got = Vec::new();
            f.by_ref().take(n).read_to_end(&mut got).unwrap();
            let end = usize::try_from(at + n).unwrap().min(data.len());
            assert_eq!(got, data[usize::try_from(at).unwrap()..end]);
        }
        f.plan_to_end(100);
        f.seek(SeekFrom::Start(100)).unwrap();
        let mut rest = Vec::new();
        f.read_to_end(&mut rest).unwrap();
        std::fs::remove_file(&path).unwrap();
        assert_eq!(rest, data[100..]);
    }

    #[test]
    fn failed_read_serves_no_stale_or_zero_bytes() {
        let data: Vec<u8> = (0..300_000_u32)
            .map(|i| u8::try_from(i % 249 + 1).unwrap())
            .collect();
        let (path, file) = temp_file(&data);
        let mut f = SpanFile::new(file).unwrap();
        std::fs::OpenOptions::new()
            .write(true)
            .open(&path)
            .unwrap()
            .set_len(0)
            .unwrap();
        f.seek(SeekFrom::Start(100)).unwrap();
        assert!(f.read(&mut [0_u8; 16]).is_err());
        std::fs::write(&path, &data).unwrap();
        let mut got = [0_u8; 16];
        f.read_exact(&mut got).unwrap();
        std::fs::remove_file(&path).unwrap();
        assert_eq!(got[..], data[100..116]);
        assert_eq!(clamp_end(100, 500, 50), 500);
        assert_eq!(clamp_end(100, 500, 300), 300);
    }

    #[test]
    fn merges_spans_within_gap_only() {
        let spans = [(0, 10), (15, 20), (40, 50), (45, 60)];
        assert_eq!(merge_spans(spans.into_iter(), 5), vec![(0, 20), (40, 60)]);
        assert_eq!(
            merge_spans(spans.into_iter(), 0),
            vec![(0, 10), (15, 20), (40, 60)]
        );
    }
}
