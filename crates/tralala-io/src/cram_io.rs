//! Buffered file access, the shared reference cache and the container plan of [`super`].

use std::collections::VecDeque;
use std::fs::File;
use std::io::{BufReader, Read, Seek, SeekFrom};
use std::ops::Range;
use std::path::Path;
use std::sync::{Arc, Mutex};

use noodles_cram as cram;
use noodles_fasta as fasta;
use noodles_sam as sam;
use rustc_hash::FxHashMap;

use crate::IoError;
use crate::bam::{BamContig, BamHeader, encode_bam_header};
use crate::fasta::IndexedFasta;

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

/// Lock-free `pread` `FASTA` adapter behind every repository of a [`CramReference`].
#[derive(Clone)]
struct SharedFasta(Arc<IndexedFasta>);

impl fasta::repository::Adapter for SharedFasta {
    fn get(&mut self, name: &[u8]) -> Option<std::io::Result<fasta::Record>> {
        let Ok(chrom) = std::str::from_utf8(name) else {
            return Some(Err(std::io::Error::new(
                std::io::ErrorKind::InvalidInput,
                "invalid reference sequence name",
            )));
        };
        let Some(len) = self.0.contig_len(chrom) else {
            return Some(Err(std::io::Error::new(
                std::io::ErrorKind::InvalidInput,
                format!("invalid reference sequence name: {chrom}"),
            )));
        };
        let seq = self.0.fetch_raw_window(chrom, 0, len);
        Some(seq.map(|seq| {
            let def = fasta::record::Definition::new(name.to_vec(), None);
            fasta::Record::new(def, fasta::record::Sequence::from(seq))
        }))
    }
}

impl CramReference {
    /// Opens the plain (not `bgzip`) indexed `fasta_path`.
    pub(super) fn open(fasta_path: &Path) -> Result<Self, IoError> {
        if fasta_path
            .extension()
            .is_some_and(|e| e == "gz" || e == "bgz")
        {
            return Err(IoError::InvalidFasta(format!(
                "'{}': a compressed reference is not supported; pass the uncompressed .fa",
                fasta_path.display()
            )));
        }
        let fasta = SharedFasta(Arc::new(IndexedFasta::open(fasta_path)?));
        Ok(Self {
            repo: fasta::Repository::new(fasta.clone()),
            fasta,
            resident: Arc::default(),
            loading: Arc::default(),
            budget_bp: REFERENCE_BUDGET_BP,
        })
    }

    /// The `len` bases of contig `name` from 0-based `start0`, read lock-free via `pread`: a
    /// slice decoded against them holds no whole contig.
    pub(super) fn window(&self, name: &[u8], start0: u64, len: u64) -> std::io::Result<Vec<u8>> {
        let chrom = std::str::from_utf8(name).map_err(|_| {
            std::io::Error::new(
                std::io::ErrorKind::InvalidInput,
                "invalid reference sequence name",
            )
        })?;
        self.fasta.0.fetch_raw_window(chrom, start0, len)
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

    /// The contigs held whose bases are loaded, least recently entered first.
    #[cfg(test)]
    pub(super) fn loaded_ids(&self) -> Vec<usize> {
        self.resident
            .lock()
            .map(|r| r.iter().filter(|c| !c.2.is_empty()).map(|c| c.0).collect())
            .unwrap_or_default()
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

/// `CRAM` 3.0/3.1 EOF container header fields (§9).
const EOF_LENGTH: usize = 15;
const EOF_REF_ID: i32 = -1;
const EOF_START: i32 = 4_542_278;
const EOF_BLOCKS: i32 = 1;
const EOF_CRC32: u32 = 0x4f_d9_bd_05;

fn read_hdr_byte<R: Read>(r: &mut R, out: &mut Vec<u8>) -> std::io::Result<u8> {
    let mut b = [0_u8; 1];
    r.read_exact(&mut b)?;
    out.push(b[0]);
    Ok(b[0])
}

fn read_hdr_itf8<R: Read>(r: &mut R, out: &mut Vec<u8>) -> std::io::Result<i32> {
    let first = read_hdr_byte(r, out)?;
    let extra = (first.leading_ones() as usize).min(4);
    let mut v = if extra >= 4 {
        u32::from(first) & 0x0f
    } else {
        u32::from(first) & (0xff >> (extra + 1))
    };
    for i in 0..extra {
        let b = u32::from(read_hdr_byte(r, out)?);
        v = if i == 3 {
            (v << 4) | (b & 0x0f)
        } else {
            (v << 8) | b
        };
    }
    Ok(v.cast_signed())
}

fn read_hdr_ltf8<R: Read>(r: &mut R, out: &mut Vec<u8>) -> std::io::Result<u64> {
    let first = read_hdr_byte(r, out)?;
    let extra = first.leading_ones() as usize;
    let mut v = u64::from(first) & (0xff_u64 >> (extra + 1).min(8));
    for _ in 0..extra {
        v = (v << 8) | u64::from(read_hdr_byte(r, out)?);
    }
    Ok(v)
}

/// Reads one `CRAM` 3.0/3.1 container directly into a [`RawContainer`] (`None` at the EOF marker),
/// verifying its header CRC32 while allowing `alignment_span == 0` containers that `samtools
/// 1.22.1` writes for sparse/reference-free slices (which `noodles`' container reader rejects).
pub(crate) fn read_raw_container<R: Read>(r: &mut R) -> std::io::Result<Option<RawContainer>> {
    let invalid = |msg: &str| std::io::Error::new(std::io::ErrorKind::InvalidData, msg);
    let mut bytes = Vec::with_capacity(64);
    let mut len_buf = [0_u8; 4];
    r.read_exact(&mut len_buf)?;
    bytes.extend_from_slice(&len_buf);
    let body_len = usize::try_from(i32::from_le_bytes(len_buf))
        .map_err(|_| invalid("negative CRAM container length"))?;
    let ref_id = read_hdr_itf8(r, &mut bytes)?;
    let start = read_hdr_itf8(r, &mut bytes)?;
    let _span = read_hdr_itf8(r, &mut bytes)?;
    let _record_count = read_hdr_itf8(r, &mut bytes)?;
    let _record_counter = read_hdr_ltf8(r, &mut bytes)?;
    let _base_count = read_hdr_ltf8(r, &mut bytes)?;
    let block_count = read_hdr_itf8(r, &mut bytes)?;
    let n_landmarks = usize::try_from(read_hdr_itf8(r, &mut bytes)?)
        .ok()
        .filter(|&n| n <= crate::MAX_INDEX_COUNT)
        .ok_or_else(|| invalid("invalid CRAM landmark count"))?;
    let mut landmarks = Vec::with_capacity(n_landmarks);
    for _ in 0..n_landmarks {
        let pos = usize::try_from(read_hdr_itf8(r, &mut bytes)?)
            .map_err(|_| invalid("negative CRAM slice landmark"))?;
        landmarks.push(pos);
    }
    let mut crc = flate2::Crc::new();
    crc.update(&bytes);
    let actual_crc = crc.sum();
    let mut crc_buf = [0_u8; 4];
    r.read_exact(&mut crc_buf)?;
    bytes.extend_from_slice(&crc_buf);
    let expected_crc = u32::from_le_bytes(crc_buf);
    if actual_crc != expected_crc {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            format!(
                "container header checksum mismatch: expected {expected_crc:08x}, got {actual_crc:08x}"
            ),
        ));
    }
    if body_len == EOF_LENGTH
        && ref_id == EOF_REF_ID
        && start == EOF_START
        && block_count == EOF_BLOCKS
        && actual_crc == EOF_CRC32
    {
        return Ok(None);
    }
    let hdr_len = bytes.len();
    bytes.resize(hdr_len.saturating_add(body_len), 0);
    r.read_exact(&mut bytes[hdr_len..])?;
    Ok(Some(RawContainer::new(bytes, body_len, landmarks)))
}

/// A container's bytes as read. `noodles`' own copy of them is made again only for a container
/// it decodes ([`Self::parse`]).
#[derive(Debug)]
pub(crate) struct RawContainer {
    bytes: Vec<u8>,
    body_at: usize,
    /// Where the slices start in [`Self::body`].
    pub(super) landmarks: Vec<usize>,
}

impl RawContainer {
    /// The container of `bytes`, whose last `body_len` follow its header.
    pub(super) fn new(mut bytes: Vec<u8>, body_len: usize, landmarks: Vec<usize>) -> Self {
        bytes.shrink_to_fit();
        let body_at = bytes.len().saturating_sub(body_len);
        Self {
            bytes,
            body_at,
            landmarks,
        }
    }

    pub(super) fn body(&self) -> &[u8] {
        self.bytes.get(self.body_at..).unwrap_or_default()
    }

    /// The container as `noodles` reads it.
    pub(super) fn parse(&self) -> std::io::Result<cram::io::reader::Container> {
        let mut container = cram::io::reader::Container::default();
        cram::io::Reader::new(self.bytes.as_slice())
            .read_container(&mut container)
            .map_err(explain_extent)?;
        Ok(container)
    }
}

/// Decoded containers kept for the sibling readers, oldest dropped first. More do not help: at 32
/// threads, 64 saved no decode of the sink sweep (two siblings decoding a boundary container at
/// the same moment is what repeats one, and a wait could deadlock stolen tasks) and held 0.3 GB.
const SHARED_CONTAINERS: usize = 8;

/// One decoded container: either our own windowed `CRAM` 3.0/3.1 decode (`Direct`) or
/// `noodles`' fallback re-encoded as raw `BAM` records (`Bam`), each with its contig, its closed
/// 1-based reference span (`None` without a position) and the range of its record body in `bam`.
#[derive(Debug)]
pub(crate) enum DecodedContainer {
    Bam {
        bam: Vec<u8>,
        recs: Vec<DecodedRecord>,
    },
    Direct(crate::cram_lite::LiteRecords),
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
/// A slice of extent 0 may hold reads all the same, so it reaches every interval that ends after
/// its start unless `span_zero_ends` supplies its exact probed max 1-based alignment end.
pub(super) fn container_offsets(
    index: &cram::crai::Index,
    ref_id: usize,
    ivs: &[(u64, u64)],
) -> Vec<u64> {
    container_offsets_bounded(index, ref_id, ivs, None)
}

/// [`container_offsets`] using exact probed max 1-based alignment ends for `span == 0` slices.
pub(super) fn container_offsets_bounded(
    index: &cram::crai::Index,
    ref_id: usize,
    ivs: &[(u64, u64)],
    span_zero_ends: Option<&FxHashMap<(u64, usize), u64>>,
) -> Vec<u64> {
    let mut out: Vec<u64> = Vec::new();
    for r in index {
        let (Some(id), Some(start)) = (r.reference_sequence_id(), r.alignment_start()) else {
            continue;
        };
        if id != ref_id {
            continue;
        }
        let (Ok(start), Ok(span)) = (
            u64::try_from(usize::from(start)),
            u64::try_from(r.alignment_span()),
        ) else {
            continue;
        };
        // Closed 1-based slice span `[start, start + span - 1]` against `[s0 + 1, e]`.
        let end = if span == 0 {
            span_zero_ends
                .and_then(|m| m.get(&(r.offset(), id)).copied())
                .unwrap_or(u64::MAX)
        } else {
            start.saturating_add(span).saturating_sub(1)
        };
        let i = ivs.partition_point(|&(_, e)| e < start);
        let hit = ivs.get(i).is_some_and(|&(s0, _)| s0 < end);
        if hit && out.last() != Some(&r.offset()) {
            out.push(r.offset());
        }
    }
    out
}

/// Probes one `span == 0` container at `offset` using header-only `cram_lite` decoding (no
/// `FASTA` I/O) and returns the exact max closed 1-based alignment end per contig (`0` for any
/// contig in `refs` with no spanned reads). Returns `None` on unsupported codec or I/O error so
/// the caller leaves `u64::MAX` and lets normal fetch fallback/error handling run.
pub(super) fn probe_one_span_zero(
    reader: &mut BufReader<File>,
    offset: u64,
    refs: &[usize],
) -> Option<Vec<(usize, u64)>> {
    reader.seek(SeekFrom::Start(offset)).ok()?;
    let raw = read_raw_container(reader).ok()??;
    let no_ref = |_: usize, _: (u64, u64)| {
        Err(std::io::Error::new(
            std::io::ErrorKind::NotFound,
            "headers probe",
        ))
    };
    let hdrs = crate::cram_lite::decode_container(
        raw.body(),
        &raw.landmarks,
        &no_ref,
        crate::cram_lite::DecodeLevel::Headers,
        None,
    )
    .ok()?;
    let mut max_end: FxHashMap<usize, u64> = refs.iter().map(|&id| (id, 0)).collect();
    for r in &hdrs.recs {
        if let (Some(rid), Some((_, end))) = (r.ref_id, r.span) {
            let entry = max_end.entry(rid).or_insert(0);
            *entry = (*entry).max(end);
        }
    }
    Some(max_end.into_iter().collect())
}

/// Says what a container of extent 0 is, which `noodles` refuses as a number out of range.
pub(super) fn explain_extent(e: std::io::Error) -> std::io::Error {
    let out_of_range = e.get_ref().is_some_and(|inner| {
        inner.is::<std::num::TryFromIntError>()
            || inner.is::<noodles_core::position::TryFromIntError>()
    });
    if !out_of_range {
        return e;
    }
    std::io::Error::new(
        e.kind(),
        "a CRAM container gives no valid reference extent for its reads, as samtools 1.22.1 writes \
         with embed_ref=2 and -T; rewrite the file with 'samtools view -C -T ref.fa' and index it",
    )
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
#[derive(Debug)]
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
#[derive(Debug)]
pub(crate) struct SeekBuf {
    inner: BufReader<CountedFile>,
    pos: u64,
    /// Bytes read since [`SeekBuf::start_capture`] (differential tests only).
    #[cfg(test)]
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
            #[cfg(test)]
            capture: None,
        })
    }

    /// File offset buffer refills stop at while ahead of them (`None`: whole buffers).
    pub(crate) fn set_fill_end(&mut self, end: Option<u64>) {
        self.inner.get_mut().fill_end = end;
    }

    /// Starts recording the bytes read, replacing any earlier recording.
    #[cfg(test)]
    pub(crate) fn start_capture(&mut self) {
        self.capture = Some(Vec::new());
    }

    /// The bytes read since [`SeekBuf::start_capture`]; recording stops.
    #[cfg(test)]
    pub(crate) fn take_capture(&mut self) -> Vec<u8> {
        self.capture.take().unwrap_or_default()
    }
}

impl Read for SeekBuf {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let n = self.inner.read(buf)?;
        #[cfg(test)]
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

pub(super) fn placed_slices(index: &cram::crai::Index) -> (Vec<(usize, u64, u64, u64)>, u64) {
    let mut slices: Vec<(usize, u64, u64, u64)> = index
        .iter()
        .filter_map(|r| {
            let id = r.reference_sequence_id()?;
            let start0 = u64::try_from(usize::from(r.alignment_start()?))
                .ok()?
                .saturating_sub(1);
            let span = u64::try_from(r.alignment_span()).ok()?;
            Some((id, start0, start0.saturating_add(span), r.slice_length()))
        })
        .collect();
    slices.sort_unstable();
    let widest = slices.iter().map(|x| x.2 - x.1).max().unwrap_or(0);
    (slices, widest)
}

pub(super) fn bam_header_from_sam(h: &sam::Header) -> Result<BamHeader, IoError> {
    let mut text = sam::io::Writer::new(Vec::new());
    text.write_header(h)?;
    let sam_text = String::from_utf8_lossy(text.get_ref()).into_owned();
    let contigs: Vec<BamContig> = h
        .reference_sequences()
        .iter()
        .map(|(name, rs)| BamContig {
            name: String::from_utf8_lossy(name).into_owned(),
            len: u64::try_from(rs.length().get()).unwrap_or(0),
        })
        .collect();
    let mut buf = Vec::new();
    encode_bam_header(&mut buf, &sam_text, &contigs)?;
    BamHeader::read_from(&mut buf.as_slice())
}

/// Validates `CRAM >= 3.0` and reads both `sam::Header` and [`BamHeader`] once per file.
pub(super) fn read_cram_headers(
    cram_path: &Path,
    repo: fasta::Repository,
) -> Result<(cram::io::Reader<SeekBuf>, sam::Header, BamHeader), IoError> {
    let version = cram_version(cram_path)?;
    if version < (3, 0) {
        return Err(std::io::Error::other(format!(
            "CRAM version {}.{} is not supported; rewrite the file as 3.0 (samtools view -C)",
            version.0, version.1
        ))
        .into());
    }
    let mut inner = cram::io::reader::Builder::default()
        .set_reference_sequence_repository(repo)
        .build_from_reader(SeekBuf::open(cram_path)?);
    let sam_header = inner.read_header()?;
    let header = bam_header_from_sam(&sam_header)?;
    Ok((inner, sam_header, header))
}

#[cfg(test)]
#[path = "cram_io_tests.rs"]
mod tests;
