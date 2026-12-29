//! Indexed `CRAM` input (`.crai`, design §4.7) adapted to [`BamRecord`].
//!
//! Containers of `CRAM` 3.0 and 3.1 are decoded by our own decoder (`crate::cram_lite`) against
//! the `-f` reference. One that uses a codec or encoding it lacks (bzip2, lzma, the arithmetic
//! coder, fqzcomp, `GAMMA`) is decoded by `noodles-cram` instead, re-encoded as raw `BAM` records
//! and parsed by the decoder of `BAM` input; both give the same records. Corrupt data and a
//! reference that does not match are errors, never a reason to fall back. `CRAI` has no
//! per-contig read counts: sex inference falls back.
//!
//! A fetch is one sorted pass over the `CRAI`: each container overlapping a requested interval
//! is read (through a large buffer) and decoded once, and a reader and its siblings share the
//! decoded reference and boundary containers ([`CramSiblings`]): a contig is read from the
//! `FASTA` once, not once per reader.

use std::hash::{Hash, Hasher};
use std::io::{Seek, SeekFrom};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex, RwLock};

use noodles_cram as cram;
use noodles_sam as sam;
use noodles_sam::alignment::io::Write as _;
use rustc_hash::{FxHashMap, FxHashSet, FxHasher};

use crate::IoError;
use crate::bam::{BamHeader, BamRecord};
use crate::bgzf::VirtualOffset;
use tralala_core::num::u64_to_f64;

#[path = "cram_io.rs"]
pub(crate) mod cram_io;
use crate::lr_session::SeekBufGuard;
#[cfg(test)]
use cram_io::cram_version;
use cram_io::{
    ContainerCache, CramReference, Decoded, DecodedContainer, RawContainer, SeekBuf,
    bam_header_from_sam, container_offsets, container_offsets_bounded, explain_extent,
    placed_slices, read_cram_headers, read_raw_container, run_ends,
};
#[path = "cram_lazy.rs"]
mod cram_lazy;
pub(crate) use cram_lazy::normalized_md5;
use cram_lazy::{LazyContainer, closed_span, slice_blocks, slice_ref_id};

/// Reference bases read ahead to count `NM` over a container's records.
const NM_WINDOW_BP: u64 = 65_536;

/// The `FASTA` window last read to count `NM`: contig, 0-based start and bases.
type NmWindow = Option<(i32, u64, Vec<u8>)>;

/// Indexed `CRAM` reader yielding decoded [`BamRecord`]s.
pub struct CramIndexedReader {
    inner: cram::io::Reader<SeekBuf>,
    sam_header: Arc<sam::Header>,
    pub(crate) shared: CramSiblings,
    /// The last container this reader used: its consecutive runs of one contig share their
    /// boundary container, which is then decoded once.
    last: Option<Decoded>,
    /// The last container a light fetch used ([`Self::fetch_intervals_lite`]).
    last_lazy: Option<Decoded<LazyContainer>>,
    /// The contig repository the current fetch decodes against ([`CramReference::enter`]).
    current: Option<(Arc<noodles_fasta::Repository>, Vec<u8>)>,
    /// Our decoder reads the containers, and `noodles` those with a codec we lack (bzip2, lzma,
    /// ...). `false` in tests only, to compare the two.
    pub(crate) own_codecs: bool,
}

/// Reads only the `CRAM` file header as a [`BamHeader`] (no `.crai` or reference `.fai` I/O).
pub fn read_cram_header(cram_path: &Path) -> Result<BamHeader, IoError> {
    let mut reader = cram::io::reader::Builder::default().build_from_path(cram_path)?;
    let sam_header = reader.read_header()?;
    bam_header_from_sam(&sam_header)
}

/// A `CRAM` file's `CRAI`, read once and shared by its readers.
#[derive(Debug)]
struct CramIndex {
    crai: cram::crai::Index,
    /// Placed `CRAI` slices as `(ref_id, start0, end, slice bytes)`, sorted, and the widest span.
    slices: (Vec<(usize, u64, u64, u64)>, u64),
    /// Distinct `CRAI` container offsets, sorted: where each container ends.
    starts: Vec<u64>,
    /// Whether any placed `CRAI` slice has `alignment_span == 0`.
    has_span_zero: bool,
}

impl CramIndex {
    fn read(cram_path: &Path) -> Result<Self, IoError> {
        let crai = cram::fs::read_associated_index(cram_path)?;
        let slices = placed_slices(&crai);
        let has_span_zero = crai
            .iter()
            .any(|r| r.reference_sequence_id().is_some() && r.alignment_span() == 0);
        let mut starts: Vec<u64> = crai.iter().map(cram::crai::Record::offset).collect();
        starts.sort_unstable();
        starts.dedup();
        Ok(Self {
            crai,
            slices,
            starts,
            has_span_zero,
        })
    }
}

/// Opens more readers of one `CRAM` file that share its index, decoded reference and boundary
/// containers ([`CramIndexedReader::siblings`]).
#[derive(Clone, Debug)]
pub struct CramSiblings {
    path: PathBuf,
    index: Arc<CramIndex>,
    sam_header: Arc<sam::Header>,
    header: Arc<BamHeader>,
    reference: CramReference,
    containers: ContainerCache,
    trailing: Arc<Mutex<Option<Decoded>>>,
    lazy: ContainerCache<LazyContainer>,
    seek_bufs: Arc<Mutex<Vec<SeekBuf>>>,
    shared_edges: Arc<Mutex<Option<FxHashSet<u64>>>>,
    /// Probed exact max 1-based alignment end per `(container_offset, ref_id)` for `span == 0`
    /// slices (`0` when the container holds no spanned records on `ref_id`).
    span_zero_ends: Arc<RwLock<FxHashMap<(u64, usize), u64>>>,
    span_probe_lock: Arc<Mutex<()>>,
}

impl CramSiblings {
    /// Another reader of the file (reusing cached `Arc<sam::Header>` and `Arc<BamHeader>`).
    pub fn open(&self) -> Result<CramIndexedReader, IoError> {
        CramIndexedReader::open_shared(self.clone())
    }

    pub(crate) fn take_seek_buf(&self) -> Result<SeekBufGuard, IoError> {
        SeekBufGuard::checkout(&self.path, &self.seek_bufs)
    }
}

impl std::fmt::Debug for CramIndexedReader {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("CramIndexedReader")
            .field("contigs", &self.shared.header.contigs().len())
            .finish_non_exhaustive()
    }
}

impl CramIndexedReader {
    /// Opens `<cram_path>` with `<cram_path>.crai`, decoding against the indexed `fasta_path`.
    pub fn open(cram_path: &Path, fasta_path: &Path) -> Result<Self, IoError> {
        let reference = CramReference::open(fasta_path)?;
        let (inner, sam_header, header) = read_cram_headers(cram_path, reference.repo.clone())?;
        let shared = CramSiblings {
            path: cram_path.to_owned(),
            index: Arc::new(CramIndex::read(cram_path)?),
            sam_header: Arc::new(sam_header),
            header: Arc::new(header),
            reference,
            containers: ContainerCache::default(),
            trailing: Arc::new(Mutex::new(None)),
            lazy: ContainerCache::default(),
            seek_bufs: Arc::new(Mutex::new(Vec::new())),
            shared_edges: Arc::new(Mutex::new(None)),
            span_zero_ends: Arc::new(RwLock::new(FxHashMap::default())),
            span_probe_lock: Arc::new(Mutex::new(())),
        };
        cram_lazy::cache_cram_index(cram_path, &shared);
        Ok(Self::from_parts(inner, shared))
    }

    /// The opener of more readers of this file, sharing this reader's caches.
    #[must_use]
    pub fn siblings(&self) -> CramSiblings {
        self.shared.clone()
    }

    fn from_parts(inner: cram::io::Reader<SeekBuf>, shared: CramSiblings) -> Self {
        let sam_header = Arc::clone(&shared.sam_header);
        Self {
            inner,
            sam_header,
            shared,
            last: None,
            last_lazy: None,
            current: None,
            own_codecs: true,
        }
    }

    fn open_shared(shared: CramSiblings) -> Result<Self, IoError> {
        let inner = cram::io::reader::Builder::default()
            .set_reference_sequence_repository(shared.reference.repo.clone())
            .build_from_reader(SeekBuf::open(&shared.path)?);
        Ok(Self::from_parts(inner, shared))
    }

    /// Compressed bytes of `[start0, end)` on `ref_id`: each overlapping slice's size times the
    /// share of its span the interval covers (a pileup slice is short, so it counts whole).
    #[must_use]
    pub fn estimate_bytes(&self, ref_id: usize, (start0, end): (u64, u64)) -> f64 {
        let (slices, widest) = &self.shared.index.slices;
        let lo = slices.partition_point(|x| (x.0, x.1) < (ref_id, start0.saturating_sub(*widest)));
        let hi = slices.partition_point(|x| (x.0, x.1) < (ref_id, end));
        let share = |&(_, s, e, bytes): &(usize, u64, u64, u64)| {
            let cover = e.min(end).saturating_sub(s.max(start0));
            u64_to_f64(bytes) * u64_to_f64(cover) / u64_to_f64(e.saturating_sub(s).max(1))
        };
        slices
            .get(lo..hi)
            .unwrap_or_default()
            .iter()
            .map(share)
            .sum()
    }

    /// Marks which container offsets are shared by `>= 2` jobs in a batch so single-job
    /// containers can filter slices/records on decode and skip container-cache pinning.
    pub(crate) fn prepare_jobs(&self, jobs: &[crate::harvest::source::FetchJob]) {
        if self.shared.index.has_span_zero && self.own_codecs {
            let mut limits: FxHashMap<usize, u64> = FxHashMap::default();
            for (ref_id, ivs) in jobs {
                if let Some(max_e) = ivs.iter().map(|&(_, e)| e).max() {
                    let entry = limits.entry(*ref_id).or_insert(0);
                    *entry = (*entry).max(max_e);
                }
            }
            let pairs: Vec<(usize, u64)> = limits.into_iter().collect();
            self.resolve_span_zero(&pairs);
        }
        let mut seen = FxHashSet::default();
        let mut shared = FxHashSet::default();
        for (ref_id, ivs) in jobs {
            let exact = crate::harvest::coalesce_genomic_intervals(ivs, 0);
            for off in self.planned_offsets(*ref_id, &exact) {
                if !seen.insert(off) {
                    shared.insert(off);
                }
            }
        }
        if let Ok(mut slot) = self.shared.shared_edges.lock() {
            *slot = Some(shared);
        }
    }

    /// Clears the batch shared-container set installed by [`Self::prepare_jobs`].
    pub(crate) fn clear_jobs(&self) {
        if let Ok(mut slot) = self.shared.shared_edges.lock() {
            *slot = None;
        }
    }

    pub(super) fn is_edge_container(&self, offset: u64, fallback: bool) -> bool {
        self.shared
            .shared_edges
            .lock()
            .ok()
            .and_then(|g| g.as_ref().map(|s| s.contains(&offset)))
            .unwrap_or(fallback)
    }

    /// Parsed header in the [`BamHeader`] shape every harvest path uses.
    #[must_use]
    pub fn header(&self) -> &BamHeader {
        &self.shared.header
    }

    pub(crate) fn index_starts(&self) -> &[u64] {
        &self.shared.index.starts
    }

    pub(crate) fn has_span_zero(&self) -> bool {
        self.shared.index.has_span_zero
    }

    pub(crate) fn cached_container(&self, offset: u64) -> Option<Arc<DecodedContainer>> {
        if let Ok(slot) = self.shared.trailing.lock()
            && let Some((o, c)) = slot.as_ref()
            && *o == offset
        {
            return Some(Arc::clone(c));
        }
        if let Some((o, c)) = &self.last
            && *o == offset
        {
            return Some(Arc::clone(c));
        }
        self.shared.containers.get(offset)
    }

    pub(crate) fn cache_trailing(&self, offset: u64, decoded: &Arc<DecodedContainer>) {
        if let Ok(mut slot) = self.shared.trailing.lock() {
            *slot = Some((offset, Arc::clone(decoded)));
        }
    }

    /// Fetches all records overlapping any interval on `ref_id`, once each, in file order.
    pub fn fetch_intervals_by_id(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
    ) -> Result<Vec<BamRecord>, IoError> {
        self.fetch_intervals_map(ref_id, intervals, &BamRecord::clone)
    }

    /// [`Self::fetch_intervals_by_id`], keeping `map` of each record instead of the record.
    pub fn fetch_intervals_map<T: Send>(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
        map: &(impl Fn(&BamRecord) -> T + Sync),
    ) -> Result<Vec<T>, IoError> {
        let contig = self
            .shared
            .header
            .contigs()
            .get(ref_id)
            .ok_or_else(|| IoError::MissingContig(format!("ref_id={ref_id}")))?;
        let repo = self.shared.reference.enter(ref_id, contig.len);
        self.current = Some((repo, contig.name.clone().into_bytes()));
        let out = self.fetch_entered(ref_id, intervals, map);
        // Released on every exit, a failed fetch included: only then is the contig idle.
        self.current = None;
        self.shared.reference.release();
        out
    }

    fn fetch_entered<T: Send>(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
        map: &(impl Fn(&BamRecord) -> T + Sync),
    ) -> Result<Vec<T>, IoError> {
        let exact = crate::harvest::coalesce_genomic_intervals(intervals, 0);
        let mut seen = FxHashSet::default();
        let mut out = Vec::new();
        let mut decoded = 0_usize;
        let index = &self.shared.index;
        let offsets = self.planned_offsets(ref_id, &exact);
        let ends = run_ends(&index.starts, &offsets);
        for (i, (&offset, &end)) in offsets.iter().zip(&ends).enumerate() {
            // Only containers shared across jobs need an unfiltered cached decode.
            let edge = self.is_edge_container(offset, i == 0 || i + 1 == offsets.len());
            let want = (!edge).then_some(crate::cram_lite::DecodeFilter::Intervals(
                ref_id, &exact, None,
            ));
            let (container, fresh) = self.use_container((offset, end), edge, want)?;
            decoded += usize::from(fresh);
            // Records of a sorted file in file order: equal to per-interval queries merged.
            let hit = |id: Option<usize>, span: Option<(u64, u64)>| {
                id == Some(ref_id) && span.is_some_and(|s| overlaps_any(s, &exact))
            };
            self.for_each_hit_ref(&container, hit, |_, rec| {
                if seen.insert(rec.virtual_offset) {
                    out.push(map(rec));
                }
                Ok(())
            })?;
        }
        // The containers decoded stand in for the `BAM` path's index chunks.
        crate::io_stats::add_fetch(decoded);
        crate::io_stats::add_records(None, out.len());
        Ok(out)
    }

    /// Calls `f` with each record of `container` whose contig and closed 1-based span `hit`
    /// accepts, reusing a single scratch [`BamRecord`] across all records in the container.
    pub(crate) fn for_each_hit_ref(
        &self,
        container: &DecodedContainer,
        hit: impl Fn(Option<usize>, Option<(u64, u64)>) -> bool,
        mut f: impl FnMut(usize, &BamRecord) -> Result<(), IoError>,
    ) -> Result<(), IoError> {
        let mut nm = NmWindow::default();
        let mut scratch = BamRecord::default();
        match container {
            DecodedContainer::Bam { bam, recs } => {
                for (k, (id, span, body)) in recs.iter().enumerate() {
                    if hit(*id, *span) {
                        let body = bam.get(body.clone()).unwrap_or_default();
                        self.fill_placed_record(body, &mut nm, &mut scratch)?;
                        f(k, &scratch)?;
                    }
                }
            }
            DecodedContainer::Direct(direct) => {
                for (k, r) in direct.recs.iter().enumerate() {
                    if hit(r.ref_id, r.span) {
                        self.fill_direct_full_record(direct, k, &mut nm, &mut scratch)?;
                        f(k, &scratch)?;
                    }
                }
            }
        }
        Ok(())
    }

    /// Calls `f` with each matching record of `container` (owned copy for fallback callers).
    fn for_each_hit(
        &self,
        container: &DecodedContainer,
        hit: impl Fn(Option<usize>, Option<(u64, u64)>) -> bool,
        mut f: impl FnMut(usize, BamRecord) -> Result<(), IoError>,
    ) -> Result<(), IoError> {
        self.for_each_hit_ref(container, hit, |k, rec| f(k, rec.clone()))
    }

    /// Returns the container at `offset` and whether it was decoded now (`false` when reused);
    /// a decode reads at most up to `end`. An `edge` container is decoded whole and cached.
    fn use_container(
        &mut self,
        (offset, end): (u64, Option<u64>),
        edge: bool,
        want: Option<crate::cram_lite::DecodeFilter<'_>>,
    ) -> Result<(Arc<DecodedContainer>, bool), IoError> {
        if let Some((o, c)) = &self.last
            && *o == offset
        {
            return Ok((Arc::clone(c), false));
        }
        self.last = None;
        if let Some(records) = self.shared.containers.get(offset) {
            self.last = Some((offset, Arc::clone(&records)));
            return Ok((records, false));
        }
        self.inner.get_mut().set_fill_end(end);
        self.inner.get_mut().seek(SeekFrom::Start(offset))?;
        let raw = self.read_next_container()?.ok_or_else(no_container)?;
        let decoded = Arc::from(self.decode_full_filtered(&raw, want)?);
        if edge {
            let entry = (offset, Arc::clone(&decoded));
            self.shared.containers.put(&entry);
            self.last = Some(entry);
        }
        Ok((decoded, true))
    }

    /// Reads the container at the file position (`None` at the end of the file).
    fn read_next_container(&mut self) -> Result<Option<RawContainer>, IoError> {
        Ok(read_raw_container(self.inner.get_mut())?)
    }

    /// Decodes every slice of a container read by [`Self::read_next_container`], preferring our
    /// windowed `CRAM` 3.0/3.1 decoder and falling back to `noodles` straight to raw `BAM`.
    fn decode_full(&self, raw: &RawContainer) -> Result<DecodedContainer, IoError> {
        self.decode_full_filtered(raw, None)
    }

    pub(crate) fn decode_full_filtered(
        &self,
        raw: &RawContainer,
        want: Option<crate::cram_lite::DecodeFilter<'_>>,
    ) -> Result<DecodedContainer, IoError> {
        if self.own_codecs
            && let Some(direct) =
                self.decode_cram_lite(raw, crate::cram_lite::DecodeLevel::Full, want)?
        {
            return Ok(DecodedContainer::Direct(direct));
        }
        let mut recs = Vec::new();
        let header = &*self.sam_header;
        let mut bam = noodles_bam::io::Writer::from(Vec::new());
        self.each_record(raw, |_, rec| {
            let body = bam.get_ref().len() + 4;
            bam.write_alignment_record(header, rec)?;
            let ref_id = sam::alignment::Record::reference_sequence_id(rec, header);
            let span = closed_span(rec)?;
            recs.push((ref_id.transpose()?, span, body..bam.get_ref().len()));
            Ok(())
        })?;
        Ok(DecodedContainer::Bam {
            bam: std::mem::take(bam.get_mut()),
            recs,
        })
    }

    /// Calls `f` with each record's index in the container and its `noodles` decode.
    fn each_record(
        &self,
        raw: &RawContainer,
        mut f: impl FnMut(usize, &cram::Record<'_>) -> Result<(), IoError>,
    ) -> Result<(), IoError> {
        if self.own_codecs {
            crate::cram_blocks::check_container(raw.body(), &raw.landmarks)?;
        }
        let container = raw.parse()?;
        let compression_header = container.compression_header()?;
        let header = &*self.sam_header;
        let mut k = 0;
        for (i, slice) in container.slices().enumerate() {
            let slice = slice.map_err(explain_extent)?;
            let (core, external) = if self.own_codecs {
                slice_blocks(|| slice.decode_blocks(), raw, i)?
            } else {
                slice.decode_blocks()?
            };
            let (slice_repo, entered) = self.slice_repo(raw, i);
            let res = slice
                .records(
                    (*slice_repo).clone(),
                    header,
                    &compression_header,
                    &core,
                    &external,
                )
                .map_err(IoError::from)
                .and_then(|recs| {
                    for rec in recs {
                        f(k, &rec)?;
                        k += 1;
                    }
                    Ok(())
                });
            drop(slice_repo);
            if entered {
                self.shared.reference.release();
            }
            res?;
        }
        Ok(())
    }

    /// Reference repository for one `noodles` slice, resolved by slice `rid` via
    /// `self.shared.reference` (never `self.current`) so multi-contig containers are order-invariant.
    fn slice_repo(&self, raw: &RawContainer, i: usize) -> (Arc<noodles_fasta::Repository>, bool) {
        if let Some(rid) = slice_ref_id(raw, i)
            && let Some(c) = self.shared.header.contigs().get(rid)
        {
            let r = self.shared.reference.enter(rid, c.len);
            self.shared.reference.load(&r, c.name.as_bytes());
            return (r, true);
        }
        (Arc::new(self.shared.reference.repo.clone()), false)
    }

    /// The records at `wanted` indices of a container, decoded as [`Self::decode_full`] does.
    fn decode_records(
        &self,
        raw: &RawContainer,
        wanted: &FxHashSet<usize>,
    ) -> Result<FxHashMap<usize, BamRecord>, IoError> {
        let mut out = FxHashMap::default();
        let mut nm = NmWindow::default();
        let mut bam = noodles_bam::io::Writer::from(Vec::new());
        self.each_record(raw, |k, rec| {
            if wanted.contains(&k) {
                bam.get_mut().clear();
                bam.write_alignment_record(&self.sam_header, rec)?;
                let body = bam.get_ref().get(4..).unwrap_or_default();
                out.insert(k, self.placed_record(body, &mut nm)?);
            }
            Ok(())
        })?;
        Ok(out)
    }

    /// Populates reusable `dst` with full record `k` from a `Direct` container + `NM`.
    fn fill_direct_full_record(
        &self,
        direct: &crate::cram_lite::LiteRecords,
        k: usize,
        window: &mut NmWindow,
        dst: &mut BamRecord,
    ) -> Result<(), IoError> {
        direct.fill_full_record(k, dst)?;
        dst.virtual_offset = synthetic_offset(dst);
        self.fill_missing_nm(dst, window);
        Ok(())
    }

    /// Full record `k` from a `Direct` container, with [`Self::fill_missing_nm`].
    fn direct_full_record(
        &self,
        direct: &crate::cram_lite::LiteRecords,
        k: usize,
        window: &mut NmWindow,
    ) -> Result<BamRecord, IoError> {
        let mut rec = BamRecord::default();
        self.fill_direct_full_record(direct, k, window, &mut rec)?;
        Ok(rec)
    }

    fn fill_placed_record(
        &self,
        body: &[u8],
        window: &mut NmWindow,
        dst: &mut BamRecord,
    ) -> Result<(), IoError> {
        decode_bam_body(body, dst)?;
        self.fill_missing_nm(dst, window);
        Ok(())
    }

    /// [`decode_bam_body`] with [`Self::fill_missing_nm`].
    fn placed_record(&self, body: &[u8], window: &mut NmWindow) -> Result<BamRecord, IoError> {
        let mut rec = BamRecord::default();
        self.fill_placed_record(body, window, &mut rec)?;
        Ok(rec)
    }

    /// Counts the `NM` of a mapped record without one against the `FASTA`: `samtools` stores no
    /// `NM:i` in a `CRAM` by default, and a slice decoded without the `FASTA` (reference-free or
    /// with an embedded, possibly consensus, reference) has no count either.
    fn fill_missing_nm(&self, rec: &mut BamRecord, window: &mut NmWindow) {
        if rec.nm.is_some() || rec.is_unmapped() {
            return;
        }
        let contig = usize::try_from(rec.ref_id).ok();
        let contig = contig.and_then(|id| self.shared.header.contigs().get(id));
        let (Some(contig), Ok(pos0)) = (contig, u64::try_from(rec.pos0)) else {
            return;
        };
        let end = pos0.saturating_add(rec.cigar_ref_len());
        let held = window.as_ref().is_some_and(|(id, first, bases)| {
            *id == rec.ref_id && *first <= pos0 && end <= first.saturating_add(bases.len() as u64)
        });
        if !held {
            let len = (end - pos0).max(NM_WINDOW_BP);
            let len = len.min(contig.len.saturating_sub(pos0));
            let bases = self
                .shared
                .reference
                .window(contig.name.as_bytes(), pos0, len);
            *window = bases.ok().map(|b| (rec.ref_id, pos0, b));
        }
        if let Some((_, first, bases)) = window {
            let saved = rec.pos0;
            rec.pos0 = i32::try_from(pos0 - *first).unwrap_or(i32::MAX);
            rec.nm = rec.reference_edits(bases);
            rec.pos0 = saved;
        }
    }

    /// Streams every unplaced record (no contig), from the containers from the first
    /// unplaced `CRAI` slice to the end of the file (`noodles`' `query_unmapped`), decoded in
    /// parallel container batches while preserving exact file order.
    pub fn for_each_unplaced<F>(&mut self, on_record: F) -> Result<u64, IoError>
    where
        F: FnMut(&BamRecord) -> Result<(), IoError>,
    {
        self.for_each_unplaced_batched(None, on_record)
    }

    /// [`Self::for_each_unplaced`] decoding at `DecodeLevel::Light` and upgrading only records
    /// whose name `whole` accepts to `DecodeLevel::Full`.
    pub(crate) fn for_each_unplaced_lite<F>(
        &mut self,
        whole: &(impl Fn(&[u8]) -> bool + Sync),
        on_record: F,
    ) -> Result<u64, IoError>
    where
        F: FnMut(&BamRecord) -> Result<(), IoError>,
    {
        self.for_each_unplaced_batched(Some(whole), on_record)
    }
}

/// The `CRAI` points at the end of the file or at its end marker: it belongs to another file.
pub(super) fn no_container() -> IoError {
    IoError::InvalidIndex("no container at a .crai offset; re-index the CRAM".to_owned())
}

fn decode_bam_body(body: &[u8], dst: &mut BamRecord) -> Result<(), IoError> {
    dst.decode_from_block(body, VirtualOffset(0))?;
    if dst.is_unmapped() {
        dst.mapq = 0;
    }
    if dst.flag & (0x4 | 0x8) != 0 {
        dst.tlen = 0;
    }
    dst.virtual_offset = synthetic_offset(dst);
    Ok(())
}

#[cfg(test)]
fn bam_from_body(body: &[u8]) -> Result<BamRecord, IoError> {
    let mut out = BamRecord::default();
    decode_bam_body(body, &mut out)?;
    Ok(out)
}

/// The synthetic virtual offset of a decoded record.
fn synthetic_offset(rec: &BamRecord) -> VirtualOffset {
    let mut h = FxHasher::default();
    (rec.ref_id, rec.pos0, rec.flag, &rec.qname).hash(&mut h);
    VirtualOffset(h.finish())
}

/// `noodles` query semantics against sorted disjoint 0-based half-open `ivs`: the closed 1-based
/// alignment span `[start, end]` intersects some `[s0 + 1, e]`.
pub(crate) fn overlaps_any((start, end): (u64, u64), ivs: &[(u64, u64)]) -> bool {
    let i = ivs.partition_point(|&(_, e)| e < start);
    ivs.get(i).is_some_and(|&(s0, _)| s0 < end)
}

#[cfg(test)]
#[path = "cram_tests.rs"]
mod tests;
