//! Light fetches for the sink sweep ([`CramIndexedReader::fetch_intervals_lite`]): a container
//! is decoded once without quality scores or tags (`crate::cram_lite`); `noodles` decodes it
//! again only for the records the caller keeps whole (only those are re-encoded), or wholly when
//! the light decode lacks a codec of it.

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufReader, Seek as _};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex, RwLock};
use std::time::SystemTime;

use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};

use super::cram_io::{ContainerCache, CramReference, probe_one_span_zero, read_cram_headers};
use super::{
    CramIndex, CramIndexedReader, CramSiblings, DecodedContainer, NmWindow, RawContainer,
    container_offsets, container_offsets_bounded, overlaps_any, run_ends, synthetic_offset,
};
use crate::IoError;
use crate::bam::BamRecord;
use crate::cram_lite::{self, DecodeFilter, DecodeLevel, LiteRecords};
use crate::harvest::source::LiteFilter;

#[path = "cram_lazy_unplaced.rs"]
mod unplaced;
pub(crate) use unplaced::normalized_md5;

/// A container read for light fetches: its light records (`None` when only `noodles` decodes
/// it) and, once a fetch needs them, its full decode (no light records) or its records kept
/// whole, by index.
pub(super) struct LazyContainer {
    lite: Option<LiteRecords>,
    raw: RawContainer,
    full: Mutex<Option<Arc<DecodedContainer>>>,
    kept: Mutex<FxHashMap<usize, BamRecord>>,
}

/// Containers one reader holds and decodes at once (memory bound only; the records handed do
/// not depend on it).
const DECODE_BATCH: usize = 4;

/// A container to use: file offset, end of its run of containers, and whether it is a fetch's
/// first or last (`edge`).
type Planned = (u64, Option<u64>, bool);

/// The value in `cell`, made by `init` the first time.
fn once<T>(
    cell: &Mutex<Option<Arc<T>>>,
    init: impl FnOnce() -> Result<T, IoError>,
) -> Result<Arc<T>, IoError> {
    let mut v = cell
        .lock()
        .map_err(|_| IoError::InvalidBam("container lock poisoned".to_owned()))?;
    if let Some(d) = v.as_ref() {
        return Ok(Arc::clone(d));
    }
    let d = Arc::new(init()?);
    *v = Some(Arc::clone(&d));
    Ok(d)
}

/// Collision-free stable offset for a header-only CRAM record (unique per `(container, index)`,
/// invariant across overlapping window fetches even when two fragments share exact coordinates).
fn header_virtual_offset(container_offset: u64, rec_idx: usize) -> crate::bgzf::VirtualOffset {
    use std::hash::{Hash as _, Hasher as _};
    let mut h = rustc_hash::FxHasher::default();
    (container_offset, rec_idx).hash(&mut h);
    crate::bgzf::VirtualOffset(h.finish())
}

/// Cached index + probed `span == 0` bounds for reusing an already-parsed `.crai` in `frag_gc`
/// without pinning any decoded containers or resident `FASTA` contigs.
type CramCacheKey = (PathBuf, u64, Option<SystemTime>);
type CramCacheVal = (
    Arc<CramIndex>,
    Arc<RwLock<FxHashMap<(u64, usize), u64>>>,
    Arc<Mutex<()>>,
);

static CRAM_INDEX_CACHE: Mutex<Vec<(CramCacheKey, CramCacheVal)>> = Mutex::new(Vec::new());

fn cram_cache_key(path: &Path) -> Option<CramCacheKey> {
    let meta = std::fs::metadata(path).ok()?;
    Some((path.to_path_buf(), meta.len(), meta.modified().ok()))
}

pub(super) fn cache_cram_index(path: &Path, shared: &CramSiblings) {
    let Some(key) = cram_cache_key(path) else {
        return;
    };
    let Ok(mut cache) = CRAM_INDEX_CACHE.lock() else {
        return;
    };
    cache.retain(|(k, _)| k.0 != key.0);
    if cache.len() >= 8 {
        cache.remove(0);
    }
    cache.push((
        key,
        (
            Arc::clone(&shared.index),
            Arc::clone(&shared.span_zero_ends),
            Arc::clone(&shared.span_probe_lock),
        ),
    ));
}

fn take_cached_cram_index(path: &Path) -> Option<CramCacheVal> {
    let key = cram_cache_key(path)?;
    let mut cache = CRAM_INDEX_CACHE.lock().ok()?;
    let pos = cache.iter().position(|(k, _)| *k == key)?;
    Some(cache.remove(pos).1)
}

impl CramIndexedReader {
    /// Opens `<cram_path>` reusing (and draining) the parsed `.crai` index and probed
    /// `span == 0` bounds from an earlier [`Self::open`] of the same unchanged file (`frag_gc`),
    /// without pinning resident `FASTA` contigs or changing public `Arc<IndexedFasta>` APIs.
    pub(crate) fn open_reusing(cram_path: &Path, fasta_path: &Path) -> Result<Self, IoError> {
        if let Some((index, span_zero_ends, span_probe_lock)) = take_cached_cram_index(cram_path) {
            let reference = CramReference::open(fasta_path)?;
            let (inner, sam_header, header) = read_cram_headers(cram_path, reference.repo.clone())?;
            return Ok(Self::from_parts(
                inner,
                CramSiblings {
                    path: cram_path.to_owned(),
                    index,
                    sam_header: Arc::new(sam_header),
                    header: Arc::new(header),
                    reference,
                    containers: ContainerCache::default(),
                    trailing: Arc::new(Mutex::new(None)),
                    lazy: ContainerCache::default(),
                    seek_bufs: Arc::new(Mutex::new(Vec::new())),
                    shared_edges: Arc::new(Mutex::new(None)),
                    span_zero_ends,
                    span_probe_lock,
                },
            ));
        }
        Self::open(cram_path, fasta_path)
    }

    /// Header-only fetch (`frag_gc`): decodes container headers + spans without reading the
    /// `FASTA` reference, rebuilding bases, or decompressing quality/name/tag blocks.
    pub fn fetch_intervals_headers<T: Send>(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
        map: &(impl Fn(&BamRecord) -> Option<T> + Sync),
    ) -> Result<Vec<T>, IoError> {
        if !self.own_codecs {
            return self.fetch_intervals_lite(ref_id, intervals, map, &|_| false);
        }
        let exact = crate::harvest::coalesce_genomic_intervals(intervals, 0);
        let mut seen = FxHashSet::default();
        let mut out = Vec::new();
        let index = &self.shared.index;
        let offsets = self.planned_offsets(ref_id, &exact);
        let ends = run_ends(&index.starts, &offsets);
        let plan: Vec<(u64, Option<u64>)> = offsets.into_iter().zip(ends).collect();
        let hit = |id: Option<usize>, span: Option<(u64, u64)>| {
            id == Some(ref_id) && span.is_some_and(|s| overlaps_any(s, &exact))
        };
        let mut decoded = 0_usize;
        for batch in plan.chunks(DECODE_BATCH) {
            let raws = self.read_raw_batch(batch)?;
            decoded += raws.len();
            let mapped: Result<Vec<_>, IoError> = raws
                .par_iter()
                .zip(batch)
                .map(|(raw, &(offset, _))| {
                    self.headers_mapped((offset, raw), (ref_id, &exact, None), hit, map)
                })
                .collect();
            for (voff, item) in mapped?.into_iter().flatten() {
                if seen.insert(voff) {
                    out.push(item);
                }
            }
        }
        crate::io_stats::add_fetch(decoded);
        crate::io_stats::add_records(None, out.len());
        Ok(out)
    }

    fn read_raw_batch(
        &mut self,
        batch: &[(u64, Option<u64>)],
    ) -> Result<Vec<RawContainer>, IoError> {
        let mut raws = Vec::with_capacity(batch.len());
        for &(offset, end) in batch {
            self.inner.get_mut().set_fill_end(end);
            self.inner
                .get_mut()
                .seek(std::io::SeekFrom::Start(offset))?;
            raws.push(
                self.read_next_container()?
                    .ok_or_else(super::no_container)?,
            );
        }
        Ok(raws)
    }

    fn headers_mapped<T>(
        &self,
        (offset, raw): (u64, &RawContainer),
        (ref_id, exact, skip): (usize, &[(u64, u64)], Option<cram_lite::RecordSkip<'_>>),
        hit: impl Fn(Option<usize>, Option<(u64, u64)>) -> bool,
        map: &(impl Fn(&BamRecord) -> Option<T> + Sync),
    ) -> Result<Vec<(crate::bgzf::VirtualOffset, T)>, IoError> {
        let filter = DecodeFilter::Intervals(ref_id, exact, skip);
        if let Some(hdrs) = self.decode_cram_lite(raw, DecodeLevel::Headers, Some(filter))? {
            let mut items = Vec::new();
            let mut scratch = BamRecord::default();
            for (k, r) in hdrs.recs.iter().enumerate() {
                if !hit(r.ref_id, r.span) {
                    continue;
                }
                let Some(()) = hdrs.fill_record(k, &mut scratch) else {
                    return self.headers_fallback(offset, raw, hit, map);
                };
                scratch.virtual_offset = header_virtual_offset(offset, k);
                if let Some(item) = map(&scratch) {
                    items.push((scratch.virtual_offset, item));
                }
            }
            return Ok(items);
        }
        self.headers_fallback(offset, raw, hit, map)
    }

    fn headers_fallback<T>(
        &self,
        offset: u64,
        raw: &RawContainer,
        hit: impl Fn(Option<usize>, Option<(u64, u64)>) -> bool,
        map: &(impl Fn(&BamRecord) -> Option<T> + Sync),
    ) -> Result<Vec<(crate::bgzf::VirtualOffset, T)>, IoError> {
        let mut items = Vec::new();
        let full = self.decode_full(raw)?;
        self.for_each_hit(&full, hit, |k, mut rec| {
            rec.virtual_offset = header_virtual_offset(offset, k);
            if let Some(item) = map(&rec) {
                items.push((rec.virtual_offset, item));
            }
            Ok(())
        })?;
        Ok(items)
    }

    /// [`Self::fetch_intervals_map`] for a caller that needs only the contig, position, flags,
    /// mapping quality, name, `CIGAR`, bases and `dx` tag of a record unless `whole(qname)`:
    /// such records come with no qualities, mate fields or other tags, and a container's
    /// quality and tag blocks are decompressed only for a record kept whole. Records `map`
    /// takes to `None` are dropped.
    pub fn fetch_intervals_lite<T: Send>(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
        map: &(impl Fn(&BamRecord) -> Option<T> + Sync),
        whole: &(impl Fn(&[u8]) -> bool + Sync),
    ) -> Result<Vec<T>, IoError> {
        self.fetch_intervals_lite_filtered(ref_id, intervals, map, LiteFilter::whole_only(whole))
    }

    pub(crate) fn fetch_intervals_lite_filtered<T: Send>(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
        map: &(impl Fn(&BamRecord) -> Option<T> + Sync),
        filter: LiteFilter<'_>,
    ) -> Result<Vec<T>, IoError> {
        let contig = self
            .shared
            .header
            .contigs()
            .get(ref_id)
            .ok_or_else(|| IoError::MissingContig(format!("ref_id={ref_id}")))?;
        let repo = self.shared.reference.enter(ref_id, contig.len);
        self.current = Some((repo, contig.name.clone().into_bytes()));
        let out = self.fetch_lite_entered(ref_id, intervals, map, filter);
        // Released on every exit, a failed fetch included: only then is the contig idle.
        self.current = None;
        self.shared.reference.release();
        out
    }

    fn fetch_lite_entered<T: Send>(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
        map: &(impl Fn(&BamRecord) -> Option<T> + Sync),
        filter: LiteFilter<'_>,
    ) -> Result<Vec<T>, IoError> {
        let exact = crate::harvest::coalesce_genomic_intervals(intervals, 0);
        let mut seen = FxHashSet::default();
        let mut out = Vec::new();
        let mut decoded = 0_usize;
        let index = &self.shared.index;
        let offsets = self.planned_offsets(ref_id, &exact);
        let ends = run_ends(&index.starts, &offsets);
        let n = offsets.len();
        let plan: Vec<Planned> = (offsets.into_iter().zip(ends).enumerate())
            .map(|(i, (offset, end))| {
                (
                    offset,
                    end,
                    self.is_edge_container(offset, i == 0 || i + 1 == n),
                )
            })
            .collect();
        let hit = |id: Option<usize>, span: Option<(u64, u64)>| {
            id == Some(ref_id) && span.is_some_and(|s| overlaps_any(s, &exact))
        };
        let want = DecodeFilter::Intervals(ref_id, &exact, filter.skip);
        for batch in plan.chunks(DECODE_BATCH) {
            let (containers, new) = self.load_lazy(batch, want)?;
            decoded += new;
            // Containers decode and map in parallel; kept items are handed in file order.
            let mapped: Vec<Vec<(crate::bgzf::VirtualOffset, T)>> = containers
                .par_iter()
                .map(|c| self.container_mapped(c, (ref_id, hit), map, filter))
                .collect::<Result<_, IoError>>()?;
            for (voff, item) in mapped.into_iter().flatten() {
                if seen.insert(voff) {
                    out.push(item);
                }
            }
        }
        crate::io_stats::add_fetch(decoded);
        crate::io_stats::add_records(None, out.len());
        Ok(out)
    }

    /// Maps the records of `c` that `hit` accepts, keeping only `Some(item)` without buffering
    /// unkept [`BamRecord`]s.
    fn container_mapped<T>(
        &self,
        c: &LazyContainer,
        (ref_id, hit): (usize, impl Fn(Option<usize>, Option<(u64, u64)>) -> bool),
        map: &(impl Fn(&BamRecord) -> Option<T> + Sync),
        filter: LiteFilter<'_>,
    ) -> Result<Vec<(crate::bgzf::VirtualOffset, T)>, IoError> {
        let mut out = Vec::new();
        let mut push = |rec: &BamRecord| {
            if let Some(item) = map(rec) {
                out.push((rec.virtual_offset, item));
            }
        };
        let Some(lite) = &c.lite else {
            let full = once(&c.full, || self.decode_full(&c.raw))?;
            self.for_each_hit(&full, hit, |_, rec| {
                push(&rec);
                Ok(())
            })?;
            return Ok(out);
        };
        let missing = || IoError::InvalidBam("light record out of range".to_owned());
        let mut scratch = BamRecord::default();
        let mut nm = NmWindow::default();
        for (k, r) in lite.recs.iter().enumerate() {
            if !hit(r.ref_id, r.span) {
                continue;
            }
            if (filter.whole)(lite.name(k)) {
                push(&self.kept_record(c, lite, k, &filter.whole)?);
            } else {
                let skip = filter.drop_skipped
                    && filter.skip.is_some_and(|skip_fn| {
                        r.span
                            .is_some_and(|(s, _)| skip_fn(ref_id, s - 1, r.flag(), lite.name(k)))
                    });
                if !skip {
                    lite.fill_record(k, &mut scratch).ok_or_else(missing)?;
                    scratch.virtual_offset = synthetic_offset(&scratch);
                    self.fill_missing_nm(&mut scratch, &mut nm);
                    push(&scratch);
                }
            }
        }
        Ok(out)
    }

    /// Record `k` of `c` decoded whole. The first such request decodes every record `whole`
    /// keeps (once per container for one `whole`).
    fn kept_record(
        &self,
        c: &LazyContainer,
        lite: &LiteRecords,
        k: usize,
        whole: &impl Fn(&[u8]) -> bool,
    ) -> Result<BamRecord, IoError> {
        let mut kept = c
            .kept
            .lock()
            .map_err(|_| IoError::InvalidBam("container lock poisoned".to_owned()))?;
        if !kept.contains_key(&k) {
            crate::io_stats::add_cram_kept_upgrade();
            let keep: FxHashSet<usize> = (0..lite.recs.len())
                .filter(|&i| i == k || whole(lite.name(i)))
                .collect();
            if let Some(direct) = self.decode_cram_lite(
                &c.raw,
                DecodeLevel::Full,
                Some(DecodeFilter::Indices(&keep)),
            )? {
                let mut nm = NmWindow::default();
                for i in keep {
                    kept.insert(i, self.direct_full_record(&direct, i, &mut nm)?);
                }
            } else {
                kept.extend(self.decode_records(&c.raw, &keep)?);
            }
        }
        kept.get(&k)
            .cloned()
            .ok_or_else(|| IoError::InvalidBam("light record out of range".to_owned()))
    }

    /// The containers of `batch`, in order, and how many were decoded here: the last one this
    /// reader used and those a sibling shares are reused; the others are read in turn and their
    /// light decodes run in parallel. An `edge` container is offered to siblings
    /// ([`Self::use_container`]).
    fn load_lazy(
        &mut self,
        batch: &[Planned],
        filter: DecodeFilter<'_>,
    ) -> Result<(Vec<Arc<LazyContainer>>, usize), IoError> {
        let mut slots = Vec::with_capacity(batch.len());
        for &(offset, end, edge) in batch {
            let reused = match &self.last_lazy {
                Some((o, c)) if *o == offset => Some(Arc::clone(c)),
                _ => self.shared.lazy.get(offset),
            };
            if let Some(c) = reused {
                slots.push(Ok(c));
                continue;
            }
            self.inner.get_mut().set_fill_end(end);
            self.inner
                .get_mut()
                .seek(std::io::SeekFrom::Start(offset))?;
            let raw = self.read_next_container()?;
            slots.push(Err((edge, raw.ok_or_else(super::no_container)?)));
        }
        let new = slots.iter().filter(|s| s.is_err()).count();
        let this = &*self;
        let containers: Vec<Arc<LazyContainer>> = slots
            .into_par_iter()
            .map(|s| {
                s.or_else(|(edge, raw)| {
                    this.lazy_container(raw, (!edge).then_some(filter))
                        .map(Arc::new)
                })
            })
            .collect::<Result<_, IoError>>()?;
        for (&(offset, _, edge), c) in batch.iter().zip(&containers) {
            if edge {
                self.shared.lazy.put(&(offset, Arc::clone(c)));
            }
        }
        self.last_lazy = batch
            .last()
            .filter(|p| p.2)
            .map(|p| p.0)
            .zip(containers.last().cloned());
        Ok((containers, new))
    }

    fn lazy_container(
        &self,
        raw: RawContainer,
        want: Option<DecodeFilter<'_>>,
    ) -> Result<LazyContainer, IoError> {
        crate::io_stats::add_cram_lazy_container();
        let lite = if self.own_codecs {
            self.decode_cram_lite(&raw, DecodeLevel::Light, want)?
        } else {
            None
        };
        Ok(LazyContainer {
            lite,
            raw,
            full: Mutex::new(None),
            kept: Mutex::default(),
        })
    }

    /// Container offsets overlapping sorted disjoint `exact` intervals on `ref_id`, probing
    /// `span == 0` slices once at header-only level so finished upstream containers are skipped.
    pub(crate) fn planned_offsets(&self, ref_id: usize, exact: &[(u64, u64)]) -> Vec<u64> {
        if !self.shared.index.has_span_zero || !self.own_codecs {
            return container_offsets(&self.shared.index.crai, ref_id, exact);
        }
        if let Some(&(_, max_e)) = exact.last() {
            self.resolve_span_zero(&[(ref_id, max_e)]);
        }
        let Ok(ends) = self.shared.span_zero_ends.read() else {
            return container_offsets(&self.shared.index.crai, ref_id, exact);
        };
        container_offsets_bounded(&self.shared.index.crai, ref_id, exact, Some(&ends))
    }

    /// Probes every uncached `span == 0` container upstream of `limits` (`(ref_id, max_end)`)
    /// once in parallel via header-only decode (`DecodeLevel::Headers`, no FASTA I/O) and caches
    /// each container's exact max 1-based alignment end per contig.
    pub(crate) fn resolve_span_zero(&self, limits: &[(usize, u64)]) {
        if !self.shared.index.has_span_zero
            || !self.own_codecs
            || self.missing_span_zero(limits).is_empty()
        {
            return;
        }
        let Ok(_guard) = self.shared.span_probe_lock.lock() else {
            return;
        };
        let missing = self.missing_span_zero(limits);
        if missing.is_empty() {
            return;
        }
        let path = &self.shared.path;
        let probed: Vec<(u64, Vec<(usize, u64)>)> = missing
            .par_iter()
            .map_init(
                || {
                    File::open(path)
                        .ok()
                        .map(|f| BufReader::with_capacity(4096, f))
                },
                |reader, (offset, refs)| {
                    let r = reader.as_mut()?;
                    probe_one_span_zero(r, *offset, refs).map(|ends| (*offset, ends))
                },
            )
            .flatten()
            .collect();
        if let Ok(mut map) = self.shared.span_zero_ends.write() {
            for (offset, ends) in probed {
                for (rid, max_end) in ends {
                    let entry = map.entry((offset, rid)).or_insert(0);
                    *entry = (*entry).max(max_end);
                }
            }
        }
    }

    /// Distinct uncached `span == 0` container offsets upstream of `limits`, with all `span == 0`
    /// contigs present at each container offset so multi-contig containers are probed once.
    fn missing_span_zero(&self, limits: &[(usize, u64)]) -> Vec<(u64, Vec<usize>)> {
        let mut max_by_ref: FxHashMap<usize, u64> = FxHashMap::default();
        for &(rid, max_e) in limits {
            let entry = max_by_ref.entry(rid).or_insert(0);
            *entry = (*entry).max(max_e);
        }
        let Ok(known) = self.shared.span_zero_ends.read() else {
            return Vec::new();
        };
        let mut by_off: BTreeMap<u64, Vec<usize>> = BTreeMap::new();
        let mut need = FxHashSet::default();
        for r in &self.shared.index.crai {
            let (Some(id), Some(start)) = (r.reference_sequence_id(), r.alignment_start()) else {
                continue;
            };
            if r.alignment_span() != 0 {
                continue;
            }
            let Ok(start) = u64::try_from(usize::from(start)) else {
                continue;
            };
            let off = r.offset();
            if max_by_ref.get(&id).is_some_and(|&max_e| start <= max_e)
                && !known.contains_key(&(off, id))
            {
                need.insert(off);
            }
            let refs = by_off.entry(off).or_default();
            if !refs.contains(&id) {
                refs.push(id);
            }
        }
        by_off
            .into_iter()
            .filter(|(off, _)| need.contains(off))
            .collect()
    }

    /// Direct `CRAM` 3.0/3.1 decode of a container (`None` when it uses a codec or encoding only
    /// `noodles` reads): against each slice's own reference span read from the `FASTA`, else (a
    /// read past that span) against the whole contig.
    pub(super) fn decode_cram_lite(
        &self,
        raw: &RawContainer,
        level: DecodeLevel,
        want: Option<DecodeFilter<'_>>,
    ) -> Result<Option<LiteRecords>, IoError> {
        use std::io::{Error, ErrorKind};
        let decode = |contig: cram_lite::Contig<'_>| {
            cram_lite::decode_container_filtered(raw.body(), &raw.landmarks, contig, level, want)
        };
        let missing = || Error::new(ErrorKind::NotFound, "missing reference");
        let window = |id: usize, (start, span): (u64, u64)| {
            let c = self.shared.header.contigs().get(id).ok_or_else(missing)?;
            let start0 = start.saturating_sub(1);
            let len = span.min(c.len.saturating_sub(start0));
            let bases = self
                .shared
                .reference
                .window(c.name.as_bytes(), start0, len)?;
            Ok((Arc::new(bases.into()), start))
        };
        let mut lite = decode(&window);
        if lite
            .as_ref()
            .is_err_and(|e| e.kind() == ErrorKind::NotFound)
        {
            let contig = |id: usize, _: (u64, u64)| {
                let c = self.shared.header.contigs().get(id).ok_or_else(missing)?;
                let name = c.name.as_bytes();
                let repo = self.shared.reference.enter(id, c.len);
                self.shared.reference.load(&repo, name);
                let seq = repo.get(name).ok_or_else(missing)??;
                drop(repo);
                self.shared.reference.release();
                Ok((seq, 1))
            };
            lite = decode(&contig);
        }
        match lite {
            Ok(lite) => Ok(Some(lite)),
            Err(e) if e.kind() == ErrorKind::Unsupported => Ok(None),
            Err(e) => Err(e.into()),
        }
    }
}

/// Single-reference slice contig id parsed from slice `i`'s header block (`None` for unplaced
/// or multi-reference slices).
pub(super) fn slice_ref_id(raw: &RawContainer, i: usize) -> Option<usize> {
    let src = crate::cram_blocks::slice_bytes(raw.body(), &raw.landmarks, i).ok()?;
    let blk = crate::cram_blocks::read_block(&mut crate::rans_nx16::Src(src)).ok()?;
    let hdr = crate::cram_blocks::decode_block(&blk).ok()??;
    usize::try_from(crate::cram_map::SliceHeader::parse(&hdr).ok()?.ref_id).ok()
}

/// Slice `i`'s decoded blocks: our decoders on its raw bytes in the container `raw`, or
/// `noodles`' own decode for a slice with a codec we lack.
pub(super) fn slice_blocks<'c>(
    fallback: impl FnOnce() -> std::io::Result<crate::cram_blocks::SliceBlocks<'c>>,
    raw: &'c RawContainer,
    i: usize,
) -> std::io::Result<crate::cram_blocks::SliceBlocks<'c>> {
    let src = crate::cram_blocks::slice_bytes(raw.body(), &raw.landmarks, i)?;
    crate::cram_blocks::decode_slice(src)?.map_or_else(fallback, Ok)
}

/// The closed 1-based reference span of `rec` as `RecordBuf::alignment_end` computes it: the
/// reference-consuming `CIGAR` length, a record without one ending where it starts.
pub(super) fn closed_span(
    rec: &dyn noodles_sam::alignment::Record,
) -> std::io::Result<Option<(u64, u64)>> {
    let Some(start) = rec.alignment_start().transpose()? else {
        return Ok(None);
    };
    let mut span = 0_usize;
    for op in rec.cigar().iter() {
        let op = op?;
        span += if op.kind().consumes_reference() {
            op.len()
        } else {
            0
        };
    }
    let start = usize::from(start);
    let end = start + span.saturating_sub(1);
    Ok(u64::try_from(start).ok().zip(u64::try_from(end).ok()))
}

#[cfg(test)]
#[path = "cram_lazy_tests.rs"]
mod tests;
