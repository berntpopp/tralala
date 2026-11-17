//! Buffered file access, the shared reference cache and the container plan of [`super`].

use std::collections::VecDeque;
use std::fs::File;
use std::io::{BufReader, Read, Seek, SeekFrom};
use std::path::Path;
use std::sync::{Arc, Mutex};

use noodles_cram as cram;
use noodles_fasta as fasta;
use noodles_sam::alignment::RecordBuf;

use crate::IoError;

/// Read buffer of the `CRAM` file and the `FASTA` reference: a container or a contig is read in
/// a few large requests instead of thousands of 1-8 KiB ones.
const READ_BUF_BYTES: usize = 4 << 20;

/// Resident decoded reference bases above which the shared cache is emptied before a new contig
/// is loaded (hg38's chr1-4 fit): readers walk contigs in order, so older ones are done. Half
/// this re-read 3x the `FASTA` at `-t 8`, four readers spanning two or three long contigs.
const REFERENCE_BUDGET_BP: u64 = 1 << 30;

/// The decoded reference shared by a `CRAM` reader and its siblings: each contig is read from
/// the `FASTA` once while resident, not once per reader that visits it.
#[derive(Clone)]
pub(super) struct CramReference {
    pub(super) repo: fasta::Repository,
    /// Contigs loaded since the cache was last emptied, as `(ref_id, length)`.
    resident: Arc<Mutex<Vec<(usize, u64)>>>,
    pub(super) budget_bp: u64,
}

impl std::fmt::Debug for CramReference {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("CramReference").finish_non_exhaustive()
    }
}

impl CramReference {
    /// Opens the indexed `fasta_path` (plain or `bgzip`), plain files with a large read buffer.
    pub(super) fn open(fasta_path: &Path) -> Result<Self, IoError> {
        let gz = fasta_path
            .extension()
            .is_some_and(|e| e == "gz" || e == "bgz");
        let repo = if gz {
            let fa = fasta::io::indexed_reader::Builder::default().build_from_path(fasta_path)?;
            fasta::Repository::new(fasta::repository::adapters::IndexedReader::new(fa))
        } else {
            let mut fai = fasta_path.as_os_str().to_owned();
            fai.push(".fai");
            let file = BufReader::with_capacity(READ_BUF_BYTES, File::open(fasta_path)?);
            let fa = fasta::io::IndexedReader::new(file, fasta::fai::fs::read(fai)?);
            fasta::Repository::new(fasta::repository::adapters::IndexedReader::new(fa))
        };
        Ok(Self {
            repo,
            resident: Arc::default(),
            budget_bp: REFERENCE_BUDGET_BP,
        })
    }

    /// Notes that `ref_id` (`len` bp) is about to be decoded against, first emptying the cache
    /// when it would exceed the budget. A reader still decoding an evicted contig holds its own
    /// handle to it, so eviction never changes records, only what a later load costs.
    pub(super) fn enter(&self, ref_id: usize, len: u64) {
        let Ok(mut resident) = self.resident.lock() else {
            return;
        };
        if resident.iter().any(|&(id, _)| id == ref_id) {
            return;
        }
        let held: u64 = resident.iter().map(|&(_, l)| l).sum();
        if !resident.is_empty() && held.saturating_add(len) > self.budget_bp {
            self.repo.clear();
            resident.clear();
        }
        resident.push((ref_id, len));
    }

    pub(super) fn clear(&self) {
        self.repo.clear();
        if let Ok(mut resident) = self.resident.lock() {
            resident.clear();
        }
    }
}

/// Decoded containers kept for the sibling readers, oldest dropped first.
const SHARED_CONTAINERS: usize = 8;

/// Decoded records of one container, by file offset.
pub(super) type Decoded = (u64, Arc<[RecordBuf]>);

/// The first and last container of each recent fetch, shared by a `CRAM` file's readers: two
/// readers fetching neighbouring runs of a contig both need their boundary container, and the
/// one that comes second takes it from here. Decoding is deterministic, so where a record came
/// from never changes it.
#[derive(Clone, Default)]
pub(super) struct ContainerCache(Arc<Mutex<VecDeque<Decoded>>>);

impl std::fmt::Debug for ContainerCache {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("ContainerCache").finish_non_exhaustive()
    }
}

impl ContainerCache {
    pub(super) fn get(&self, offset: u64) -> Option<Arc<[RecordBuf]>> {
        let cache = self.0.lock().ok()?;
        cache
            .iter()
            .find(|d| d.0 == offset)
            .map(|d| Arc::clone(&d.1))
    }

    pub(super) fn put(&self, (offset, records): &Decoded) {
        let Ok(mut cache) = self.0.lock() else {
            return;
        };
        if cache.iter().all(|d| d.0 != *offset) {
            cache.push_back((*offset, Arc::clone(records)));
            if cache.len() > SHARED_CONTAINERS {
                cache.pop_front();
            }
        }
    }
}

/// Offsets of the containers whose `CRAI` slices on `ref_id` overlap some sorted disjoint
/// 0-based half-open interval of `ivs` (`noodles` query semantics), once each, in file order.
pub(super) fn container_offsets(
    index: &cram::crai::Index,
    ref_id: usize,
    ivs: &[(u64, u64)],
) -> Vec<u64> {
    let mut out: Vec<u64> = Vec::new();
    for r in index {
        let (Some(id), Some(start)) = (r.reference_sequence_id(), r.alignment_start()) else {
            continue;
        };
        let (Ok(start), Ok(span)) = (
            u64::try_from(usize::from(start)),
            u64::try_from(r.alignment_span()),
        ) else {
            continue;
        };
        // Closed 1-based slice span `[start, start + span - 1]` against `[s0 + 1, e]`.
        let end = start.saturating_add(span).saturating_sub(1);
        let i = ivs.partition_point(|&(_, e)| e < start);
        let hit = span > 0 && ivs.get(i).is_some_and(|&(s0, _)| s0 < end);
        if id == ref_id && hit && out.last() != Some(&r.offset()) {
            out.push(r.offset());
        }
    }
    out
}

/// The `CRAM` file, charging every read request to [`crate::io_stats`] as the `BAM` path does.
struct CountedFile(File);

impl Read for CountedFile {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let n = self.0.read(buf)?;
        crate::io_stats::add_read(n);
        Ok(n)
    }
}

impl Seek for CountedFile {
    fn seek(&mut self, pos: SeekFrom) -> std::io::Result<u64> {
        self.0.seek(pos)
    }
}

/// Buffered `CRAM` file whose seeks stay inside the buffer when they can: the next container is
/// usually already buffered, so seeking to it costs no read.
pub(super) struct SeekBuf {
    inner: BufReader<CountedFile>,
    pos: u64,
}

impl SeekBuf {
    pub(super) fn open(path: &Path) -> Result<Self, IoError> {
        Ok(Self {
            inner: BufReader::with_capacity(READ_BUF_BYTES, CountedFile(File::open(path)?)),
            pos: 0,
        })
    }
}

impl Read for SeekBuf {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let n = self.inner.read(buf)?;
        self.pos += u64::try_from(n).unwrap_or(0);
        Ok(n)
    }
}

impl Seek for SeekBuf {
    fn seek(&mut self, pos: SeekFrom) -> std::io::Result<u64> {
        let delta = match pos {
            SeekFrom::Start(to) => i64::try_from(i128::from(to) - i128::from(self.pos)).ok(),
            SeekFrom::Current(d) => Some(d),
            SeekFrom::End(_) => None,
        };
        let to = delta.and_then(|d| self.pos.checked_add_signed(d));
        if let (Some(d), Some(to)) = (delta, to) {
            self.inner.seek_relative(d)?;
            self.pos = to;
            return Ok(to);
        }
        self.pos = self.inner.seek(pos)?;
        Ok(self.pos)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    type TestResult = Result<(), Box<dyn std::error::Error>>;

    #[test]
    fn buffered_seeks_read_what_the_file_holds() -> TestResult {
        let dir = std::env::temp_dir().join(format!("tralala_seekbuf_{}", std::process::id()));
        std::fs::create_dir_all(&dir)?;
        let path = dir.join("f.bin");
        // Over twice the buffer, so seeks land inside, behind and past it.
        let data: Vec<u8> = (0..(READ_BUF_BYTES * 2 + 12_345))
            .map(|i| u8::try_from(i % 251).unwrap_or(0))
            .collect();
        std::fs::write(&path, &data)?;
        let mut f = SeekBuf::open(&path)?;
        let len = u64::try_from(data.len())?;
        let at = |p: u64| usize::try_from(p).unwrap_or(0);
        let mut got = [0_u8; 64];
        for pos in [
            SeekFrom::Start(10),
            SeekFrom::Start(5),
            SeekFrom::Current(1_000),
            SeekFrom::Start(len - 64),
            SeekFrom::Start(3),
            SeekFrom::End(-64),
            SeekFrom::Current(-200),
            SeekFrom::Start(u64::try_from(READ_BUF_BYTES)? + 7),
        ] {
            let p = f.seek(pos)?;
            f.read_exact(&mut got)?;
            assert_eq!(&got[..], &data[at(p)..at(p) + 64], "{pos:?}");
            assert_eq!(f.stream_position()?, p + 64, "{pos:?}");
        }
        let _ = std::fs::remove_dir_all(&dir);
        Ok(())
    }

    #[test]
    fn container_cache_keeps_the_newest_once_each() {
        let cache = ContainerCache::default();
        let recs: Arc<[RecordBuf]> = Arc::from(vec![RecordBuf::default()]);
        for off in 0..u64::try_from(SHARED_CONTAINERS).unwrap_or(0) + 2 {
            cache.put(&(off, Arc::clone(&recs)));
            cache.put(&(off, Arc::clone(&recs)));
        }
        assert!(cache.get(0).is_none() && cache.get(1).is_none());
        assert!(cache.get(2).is_some_and(|r| Arc::ptr_eq(&r, &recs)));
        assert_eq!(
            cache.0.lock().map(|c| c.len()).ok(),
            Some(SHARED_CONTAINERS)
        );
    }
}
