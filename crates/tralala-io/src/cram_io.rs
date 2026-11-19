//! Buffered file access, the shared reference cache and the container plan of [`super`].

use std::collections::VecDeque;
use std::fs::File;
use std::io::{BufReader, Read, Seek, SeekFrom};
use std::ops::Range;
use std::path::Path;
use std::sync::{Arc, Mutex};

use noodles_cram as cram;
use noodles_fasta as fasta;

use crate::IoError;

/// Read buffer of the `CRAM` file and the `FASTA` reference: a container or a contig is read in
/// a few large requests instead of thousands of 1-8 KiB ones.
const READ_BUF_BYTES: usize = 4 << 20;

/// Decoded reference bases of contigs no reader is decoding against that stay resident (hg38's
/// longest fits): readers walk contigs in order, so older ones are done, but between two fetch
/// windows every contig is idle for a moment, and the next window often continues one. Contigs
/// in use are never dropped, so a contig is never loaded twice at once. The old 1 Gbp cache
/// emptied all at once kept up to 1 GB of finished contigs resident (issue #56).
const REFERENCE_BUDGET_BP: u64 = 1 << 28;

/// One loaded (or loading) contig: `(ref_id, length, its single-contig repository)`. A reader
/// decoding against it holds a clone of the `Arc`, so it is idle when the count is one.
type ResidentContig = (usize, u64, Arc<fasta::Repository>);

/// The decoded reference shared by a `CRAM` reader and its siblings: each contig is read from
/// the `FASTA` once while resident, not once per reader that visits it, and dropped on its own.
#[derive(Clone)]
pub(super) struct CramReference {
    /// Every contig through one cache: `noodles`' own queries and unplaced records.
    pub(super) repo: fasta::Repository,
    fasta: SharedFasta,
    /// Contigs held, least recently entered first.
    resident: Arc<Mutex<VecDeque<ResidentContig>>>,
    loading: Arc<Mutex<()>>,
    pub(super) budget_bp: u64,
}

impl std::fmt::Debug for CramReference {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("CramReference").finish_non_exhaustive()
    }
}

/// One `FASTA` reader behind every repository of a [`CramReference`].
#[derive(Clone)]
struct SharedFasta(Arc<Mutex<Box<dyn fasta::repository::Adapter>>>);

impl fasta::repository::Adapter for SharedFasta {
    fn get(&mut self, name: &[u8]) -> Option<std::io::Result<fasta::Record>> {
        match self.0.lock() {
            Ok(mut fasta) => fasta.get(name),
            Err(_) => Some(Err(std::io::Error::other("reference reader poisoned"))),
        }
    }
}

impl CramReference {
    /// Opens the indexed `fasta_path` (plain or `bgzip`), plain files with a large read buffer.
    pub(super) fn open(fasta_path: &Path) -> Result<Self, IoError> {
        let gz = fasta_path
            .extension()
            .is_some_and(|e| e == "gz" || e == "bgz");
        let adapter: Box<dyn fasta::repository::Adapter> = if gz {
            let fa = fasta::io::indexed_reader::Builder::default().build_from_path(fasta_path)?;
            Box::new(fasta::repository::adapters::IndexedReader::new(fa))
        } else {
            let mut fai = fasta_path.as_os_str().to_owned();
            fai.push(".fai");
            Box::new(ContigReader {
                file: File::open(fasta_path)?,
                index: fasta::fai::fs::read(fai)?,
            })
        };
        let fasta = SharedFasta(Arc::new(Mutex::new(adapter)));
        Ok(Self {
            repo: fasta::Repository::new(fasta.clone()),
            fasta,
            resident: Arc::default(),
            loading: Arc::default(),
            budget_bp: REFERENCE_BUDGET_BP,
        })
    }

    /// Loads contig `name` into `repo` unless it is there, one load at a time: `noodles` copies a
    /// contig as it caches it, so concurrent loads would each hold two copies at once. A load
    /// error recurs when the decode asks for it.
    pub(super) fn load(&self, repo: &fasta::Repository, name: &[u8]) {
        if repo.is_empty()
            && let Ok(_one) = self.loading.lock()
        {
            let _ = repo.get(name);
        }
    }

    /// The repository to decode contig `ref_id` (`len` bp) against, held while decoding.
    /// Entering a new contig first drops idle ones, least recently entered first, while the
    /// held bases would exceed the budget; contigs in use are bounded by one per reader (a
    /// reader never waits here: it may be a task stolen by a reader below it on the stack). Which contigs are resident never changes records,
    /// only what a later load costs.
    pub(super) fn enter(&self, ref_id: usize, len: u64) -> Arc<fasta::Repository> {
        let Ok(mut resident) = self.resident.lock() else {
            return Arc::new(fasta::Repository::new(self.fasta.clone()));
        };
        if let Some(i) = resident.iter().position(|c| c.0 == ref_id)
            && let Some(c) = resident.remove(i)
        {
            let repo = Arc::clone(&c.2);
            resident.push_back(c);
            return repo;
        }
        self.evict_idle(&mut resident, len);
        let repo = Arc::new(fasta::Repository::new(self.fasta.clone()));
        resident.push_back((ref_id, len, Arc::clone(&repo)));
        repo
    }

    /// Drops idle contigs, least recently entered first, while the held bases plus `extra`
    /// exceed the budget.
    fn evict_idle(&self, resident: &mut VecDeque<ResidentContig>, extra: u64) {
        let mut held = resident
            .iter()
            .map(|c| c.1)
            .sum::<u64>()
            .saturating_add(extra);
        resident.retain(|c| {
            let evict = held > self.budget_bp && Arc::strong_count(&c.2) == 1;
            held -= if evict { c.1 } else { 0 };
            !evict
        });
    }

    /// Called as a reader stops decoding against its contig: a finished contig is dropped now,
    /// not at the next contig entered, while other readers still load and decode theirs. The
    /// newest contig stays (counted as held): its next jobs would reload it per fetch.
    pub(super) fn release(&self) {
        if let Ok(mut resident) = self.resident.lock()
            && let Some(newest) = resident.pop_back()
        {
            self.evict_idle(&mut resident, newest.1);
            resident.push_back(newest);
        }
    }

    /// Drops every idle contig.
    pub(super) fn clear(&self) {
        self.repo.clear();
        if let Ok(mut resident) = self.resident.lock() {
            resident.retain(|c| Arc::strong_count(&c.2) > 1);
        }
    }

    /// The contigs held, least recently entered first.
    #[cfg(test)]
    pub(super) fn resident_ids(&self) -> Vec<usize> {
        self.resident
            .lock()
            .map(|r| r.iter().map(|c| c.0).collect())
            .unwrap_or_default()
    }
}

/// Whole contigs of a plain indexed `FASTA`, each read in one exact-size request and stripped
/// of its line ends in place: the bases `noodles`' line-by-line reader yields, without its
/// buffer regrowth.
struct ContigReader {
    file: File,
    index: fasta::fai::Index,
}

impl fasta::repository::Adapter for ContigReader {
    fn get(&mut self, name: &[u8]) -> Option<std::io::Result<fasta::Record>> {
        let Some(rec) = self.index.as_ref().iter().find(|r| r.name() == name) else {
            let name = String::from_utf8_lossy(name);
            return Some(Err(std::io::Error::new(
                std::io::ErrorKind::InvalidInput,
                format!("invalid reference sequence name: {name}"),
            )));
        };
        let layout = (rec.line_base_count().get(), rec.line_width().get());
        let seq = read_contig(&mut self.file, rec.position(), rec.length(), layout);
        Some(seq.map(|seq| {
            let def = fasta::record::Definition::new(name.to_vec(), None);
            fasta::Record::new(def, fasta::record::Sequence::from(seq))
        }))
    }
}

/// The `len` bases at `offset` of a `FASTA` whose full lines hold `bases` bases in `width` bytes.
#[expect(
    clippy::integer_division,
    reason = "exact FAI base-count-to-line integer arithmetic"
)]
fn read_contig<R: Read + Seek>(
    file: &mut R,
    offset: u64,
    len: u64,
    (bases, width): (u64, u64),
) -> std::io::Result<Vec<u8>> {
    let invalid = || std::io::Error::from(std::io::ErrorKind::InvalidData);
    if bases == 0 || width < bases {
        return if len == 0 {
            Ok(Vec::new())
        } else {
            Err(invalid())
        };
    }
    // The last line's terminator is never read: a file may end without one.
    let (full, rem) = (len / bases, len % bases);
    let raw_len = if rem == 0 {
        (full * width).saturating_sub(width - bases)
    } else {
        full * width + rem
    };
    let mut raw = vec![0; usize::try_from(raw_len).map_err(|_| invalid())?];
    file.seek(SeekFrom::Start(offset))?;
    file.read_exact(&mut raw)?;
    let to_usize = |n: u64| usize::try_from(n).map_err(|_| invalid());
    let (bases, width) = (to_usize(bases)?, to_usize(width)?);
    let (mut kept, mut line) = (0, 0);
    while line < raw.len() {
        let end = (line + bases).min(raw.len());
        raw.copy_within(line..end, kept);
        kept += end - line;
        line += width;
    }
    raw.truncate(kept);
    Ok(raw)
}

/// Decoded containers kept for the sibling readers, oldest dropped first.
const SHARED_CONTAINERS: usize = 8;

/// One decoded container: its records re-encoded as raw `BAM` records back to back, each with
/// its contig, its closed 1-based reference span (`None` without a position) and the range of
/// its record body (after the length word) in `bam`.
#[derive(Debug, Default)]
pub(super) struct DecodedContainer {
    pub(super) bam: Vec<u8>,
    pub(super) recs: Vec<DecodedRecord>,
}

/// A record of a [`DecodedContainer`]: contig, closed 1-based span, body range in `bam`.
pub(super) type DecodedRecord = (Option<usize>, Option<(u64, u64)>, Range<usize>);

/// Decoded records of one container, by file offset.
pub(super) type Decoded<T = DecodedContainer> = (u64, Arc<T>);

/// The first and last container of each recent fetch, shared by a `CRAM` file's readers: two
/// readers fetching neighbouring runs of a contig both need their boundary container, and the
/// one that comes second takes it from here. Decoding is deterministic, so where a record came
/// from never changes it.
pub(super) struct ContainerCache<T = DecodedContainer>(Arc<Mutex<VecDeque<Decoded<T>>>>);

impl<T> Clone for ContainerCache<T> {
    fn clone(&self) -> Self {
        Self(Arc::clone(&self.0))
    }
}

impl<T> Default for ContainerCache<T> {
    fn default() -> Self {
        Self(Arc::default())
    }
}

impl<T> std::fmt::Debug for ContainerCache<T> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("ContainerCache").finish_non_exhaustive()
    }
}

impl<T> ContainerCache<T> {
    pub(super) fn get(&self, offset: u64) -> Option<Arc<T>> {
        let cache = self.0.lock().ok()?;
        cache
            .iter()
            .find(|d| d.0 == offset)
            .map(|d| Arc::clone(&d.1))
    }

    pub(super) fn put(&self, (offset, records): &Decoded<T>) {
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

/// The `(major, minor)` format version from the file definition (`CRAM` + two bytes).
pub(super) fn cram_version(path: &Path) -> Result<(u8, u8), IoError> {
    let mut def = [0_u8; 6];
    File::open(path)?.read_exact(&mut def)?;
    let [.., major, minor] = def;
    Ok((major, minor))
}

/// The `CRAM` file, charging every read request to [`crate::io_stats`] as the `BAM` path does.
/// A read never passes `fill_end` (when ahead): a far seek to a sparse container then refills
/// the buffer with that container run's bytes, not a whole buffer of containers never decoded.
struct CountedFile {
    file: File,
    pos: u64,
    fill_end: Option<u64>,
}

impl Read for CountedFile {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let ahead = self.fill_end.and_then(|e| e.checked_sub(self.pos));
        let cap = ahead.filter(|&a| a > 0).map_or(buf.len(), |a| {
            buf.len().min(usize::try_from(a).unwrap_or(usize::MAX))
        });
        let n = self.file.read(buf.get_mut(..cap).unwrap_or_default())?;
        crate::io_stats::add_read(n);
        self.pos += u64::try_from(n).unwrap_or(0);
        Ok(n)
    }
}

impl Seek for CountedFile {
    fn seek(&mut self, pos: SeekFrom) -> std::io::Result<u64> {
        self.pos = self.file.seek(pos)?;
        Ok(self.pos)
    }
}

/// Buffered `CRAM` file whose seeks stay inside the buffer when they can: the next container is
/// usually already buffered, so seeking to it costs no read.
pub(crate) struct SeekBuf {
    inner: BufReader<CountedFile>,
    pos: u64,
    /// Bytes read since [`SeekBuf::start_capture`] (the raw container body for our decoders).
    capture: Option<Vec<u8>>,
}

impl SeekBuf {
    pub(crate) fn open(path: &Path) -> Result<Self, IoError> {
        Ok(Self {
            inner: BufReader::with_capacity(
                READ_BUF_BYTES,
                CountedFile {
                    file: File::open(path)?,
                    pos: 0,
                    fill_end: None,
                },
            ),
            pos: 0,
            capture: None,
        })
    }

    /// File offset buffer refills stop at while ahead of them (`None`: whole buffers).
    pub(crate) fn set_fill_end(&mut self, end: Option<u64>) {
        self.inner.get_mut().fill_end = end;
    }

    /// Starts recording the bytes read, replacing any earlier recording.
    pub(crate) fn start_capture(&mut self) {
        self.capture = Some(Vec::new());
    }

    /// The bytes read since [`SeekBuf::start_capture`]; recording stops.
    pub(crate) fn take_capture(&mut self) -> Vec<u8> {
        self.capture.take().unwrap_or_default()
    }
}

impl Read for SeekBuf {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let n = self.inner.read(buf)?;
        if let Some(c) = &mut self.capture {
            c.extend_from_slice(buf.get(..n).unwrap_or_default());
        }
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

/// For each of the sorted container `offsets`, the file end of its run of back-to-back
/// containers in `offsets` (`None` after the last indexed container): what one read covers.
pub(crate) fn run_ends(starts: &[u64], offsets: &[u64]) -> Vec<Option<u64>> {
    let next = |o: u64| starts.get(starts.partition_point(|&s| s <= o)).copied();
    let (mut ends, mut later, mut carry) = (Vec::with_capacity(offsets.len()), None, None);
    for &o in offsets.iter().rev() {
        let end = next(o);
        // Back to back with the next one: the run ends where that one's run does.
        carry = if end.is_some() && end == later {
            carry
        } else {
            end
        };
        ends.push(carry);
        later = Some(o);
    }
    ends.reverse();
    ends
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
    fn a_planned_far_seek_reads_only_up_to_the_fill_end() -> TestResult {
        let dir = std::env::temp_dir().join(format!("tralala_seekfill_{}", std::process::id()));
        std::fs::create_dir_all(&dir)?;
        let path = dir.join("f.bin");
        let data: Vec<u8> = (0..(READ_BUF_BYTES * 3))
            .map(|i| u8::try_from(i % 253).unwrap_or(0))
            .collect();
        std::fs::write(&path, &data)?;
        let at = u64::try_from(READ_BUF_BYTES * 2)?;
        // Planned: one exact 2.5 kb read; unplanned: a whole buffer.
        for (fill_end, want) in [(Some(at + 2_500), 2_500), (None, READ_BUF_BYTES)] {
            let mut f = SeekBuf::open(&path)?;
            f.set_fill_end(fill_end);
            let before = crate::io_stats::thread_counts()[3];
            f.seek(SeekFrom::Start(at))?;
            let mut got = vec![0_u8; 2_000];
            f.read_exact(&mut got)?;
            let off = usize::try_from(at)?;
            assert_eq!(got, &data[off..off + 2_000]);
            let read = crate::io_stats::thread_counts()[3] - before;
            assert_eq!(read, u64::try_from(want)?, "{fill_end:?}");
        }
        let _ = std::fs::remove_dir_all(&dir);
        Ok(())
    }

    #[test]
    fn contig_reads_match_the_noodles_line_reader() -> TestResult {
        use std::io::Cursor;
        // (bases per line, terminator, contig length): full and partial last lines, CRLF, and
        // files ending with and without a final line end.
        for (bases, eol, len, tail) in [
            (4_usize, "\n", 10_usize, "\n"),
            (4, "\n", 8, "\n"),
            (4, "\r\n", 9, ""),
            (60, "\n", 7, ""),
            (5, "\n", 0, "\n"),
        ] {
            let seq: Vec<u8> = (0..len).map(|i| b"ACGTN"[i % 5]).collect();
            let mut fa = b">x desc\n".to_vec();
            for line in seq.chunks(bases) {
                fa.extend_from_slice(line);
                fa.extend_from_slice(eol.as_bytes());
            }
            fa.truncate(fa.len() - if len > 0 { eol.len() } else { 0 });
            if !tail.is_empty() {
                fa.extend_from_slice(tail.as_bytes());
                fa.extend_from_slice(b">y\nAC\n");
            }
            let width = u64::try_from(bases + eol.len())?;
            let layout = (u64::try_from(bases)?, width);
            let got = read_contig(&mut Cursor::new(&fa), 8, u64::try_from(len)?, layout)?;
            assert_eq!(got, seq, "{bases} {eol:?} {len}");
            let nz = |n: u64| std::num::NonZero::new(n).ok_or("zero");
            let fai = fasta::fai::Index::from(vec![fasta::fai::Record::new(
                "x",
                u64::try_from(len)?,
                8,
                nz(layout.0)?,
                nz(width)?,
            )]);
            let mut noodles = fasta::io::IndexedReader::new(Cursor::new(&fa), fai);
            let rec = noodles.query(&noodles_core::Region::new("x", ..))?;
            assert_eq!(rec.sequence().as_ref(), &seq[..], "{bases} {eol:?} {len}");
        }
        Ok(())
    }

    #[test]
    fn entering_a_contig_drops_only_idle_ones_least_recent_first() -> TestResult {
        let dir = std::env::temp_dir().join(format!("tralala_refcache_{}", std::process::id()));
        std::fs::create_dir_all(&dir)?;
        let fa = dir.join("r.fa");
        std::fs::write(&fa, ">a\nACGT\n")?;
        std::fs::write(dir.join("r.fa.fai"), "a\t4\t3\t4\t5\n")?;
        let mut reference = CramReference::open(&fa)?;
        reference.budget_bp = 250;
        let held = reference.enter(0, 100);
        drop(reference.enter(1, 100));
        assert!(
            Arc::ptr_eq(&held, &reference.enter(0, 100)),
            "a resident contig is reused"
        );
        // 0 is in use, 1 idle: 300 bp held, so entering 2 drops 1 only.
        drop(reference.enter(2, 100));
        assert_eq!(reference.resident_ids(), [0, 2]);
        drop(held);
        drop(reference.enter(3, 100));
        assert_eq!(reference.resident_ids(), [2, 3]);
        reference.clear();
        assert_eq!(reference.resident_ids(), Vec::<usize>::new());
        let _ = std::fs::remove_dir_all(&dir);
        Ok(())
    }

    #[test]
    fn releasing_a_contig_drops_idle_ones_over_budget() -> TestResult {
        let dir = std::env::temp_dir().join(format!("tralala_refrel_{}", std::process::id()));
        std::fs::create_dir_all(&dir)?;
        let fa = dir.join("r.fa");
        std::fs::write(&fa, ">a\nACGT\n")?;
        std::fs::write(dir.join("r.fa.fai"), "a\t4\t3\t4\t5\n")?;
        let mut reference = CramReference::open(&fa)?;
        reference.budget_bp = 250;
        let (first, second) = (reference.enter(0, 100), reference.enter(1, 100));
        let third = reference.enter(2, 100);
        drop((first, second));
        // 300 bp held, 2 in use: releasing drops the least recent idle one only.
        reference.release();
        assert_eq!(reference.resident_ids(), [1, 2]);
        drop(third);
        reference.release();
        assert_eq!(reference.resident_ids(), [1, 2], "within budget");
        // The newest idle contig survives a release over budget.
        let (a, b) = (reference.enter(3, 200), reference.enter(4, 200));
        drop(b);
        reference.release();
        assert_eq!(reference.resident_ids(), [3, 4]);
        drop(a);
        let _ = std::fs::remove_dir_all(&dir);
        Ok(())
    }

    #[test]
    fn a_contig_over_budget_loads_once_across_fetches() -> TestResult {
        let dir = std::env::temp_dir().join(format!("tralala_refbig_{}", std::process::id()));
        std::fs::create_dir_all(&dir)?;
        let fa = dir.join("r.fa");
        std::fs::write(&fa, ">a\nACGT\n")?;
        std::fs::write(dir.join("r.fa.fai"), "a\t4\t3\t4\t5\n")?;
        let mut reference = CramReference::open(&fa)?;
        reference.budget_bp = 2;
        let first = reference.enter(0, 4);
        reference.load(&first, b"a");
        drop(first);
        reference.release();
        let second = reference.enter(0, 4);
        assert!(!second.is_empty(), "still loaded");
        drop(second);
        reference.release();
        assert_eq!(reference.resident_ids(), [0]);
        let _ = std::fs::remove_dir_all(&dir);
        Ok(())
    }

    #[test]
    fn container_cache_keeps_the_newest_once_each() {
        let cache = ContainerCache::default();
        let recs = Arc::new(DecodedContainer::default());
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

    #[test]
    fn back_to_back_containers_share_one_run_end() {
        // Containers 0 and 10 are adjacent, so both read up to 20; 30 is the last indexed one.
        assert_eq!(
            run_ends(&[0, 10, 20, 30], &[0, 10, 30]),
            vec![Some(20), Some(20), None]
        );
    }
}
