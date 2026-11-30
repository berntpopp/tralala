//! Light fetches for the sink sweep ([`CramIndexedReader::fetch_intervals_lite`]): a container
//! is decoded once without quality scores or tags (`crate::cram_lite`); `noodles` decodes it
//! again only for the records the caller keeps whole (only those are re-encoded), or wholly when
//! the light decode cannot read it.

use std::io::Seek as _;
use std::sync::{Arc, Mutex};

use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};

use super::{
    CramIndexedReader, DecodedContainer, RawContainer, container_offsets, overlaps_any, run_ends,
    synthetic_offset,
};
use crate::IoError;
use crate::bam::BamRecord;
use crate::cram_lite::{self, LiteRecords};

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

impl CramIndexedReader {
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
        let contig = self
            .header
            .contigs()
            .get(ref_id)
            .ok_or_else(|| IoError::MissingContig(format!("ref_id={ref_id}")))?;
        let repo = self.shared.reference.enter(ref_id, contig.len);
        self.current = Some((repo, contig.name.clone().into_bytes()));
        let out = self.fetch_lite_entered(ref_id, intervals, map, whole);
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
        whole: &(impl Fn(&[u8]) -> bool + Sync),
    ) -> Result<Vec<T>, IoError> {
        let exact = crate::harvest::coalesce_genomic_intervals(intervals, 0);
        let mut seen = FxHashSet::default();
        let mut out = crate::bam::MapBatch::new(map);
        let mut decoded = 0_usize;
        let index = &self.shared.index;
        let offsets = container_offsets(&index.crai, ref_id, &exact);
        let ends = run_ends(&index.starts, &offsets);
        let n = offsets.len();
        let plan: Vec<Planned> = (offsets.into_iter().zip(ends).enumerate())
            .map(|(i, (offset, end))| (offset, end, i == 0 || i + 1 == n))
            .collect();
        let hit = |id: Option<usize>, span: Option<(u64, u64)>| {
            id == Some(ref_id) && span.is_some_and(|s| overlaps_any(s, &exact))
        };
        for batch in plan.chunks(DECODE_BATCH) {
            let (containers, new) = self.load_lazy(batch)?;
            decoded += new;
            // Containers decode in parallel; their records are handed in file order.
            let recs: Vec<Vec<BamRecord>> = containers
                .par_iter()
                .map(|c| self.container_records(c, hit, whole))
                .collect::<Result<_, IoError>>()?;
            for rec in recs.iter().flatten() {
                if seen.insert(rec.virtual_offset) {
                    out.push(rec);
                }
            }
        }
        crate::io_stats::add_fetch(decoded);
        let out = out.finish();
        crate::io_stats::add_records(None, out.len());
        Ok(out)
    }

    /// The records of `c` that `hit` accepts, light unless `whole` keeps them whole.
    fn container_records(
        &self,
        c: &LazyContainer,
        hit: impl Fn(Option<usize>, Option<(u64, u64)>) -> bool,
        whole: &impl Fn(&[u8]) -> bool,
    ) -> Result<Vec<BamRecord>, IoError> {
        let mut out = Vec::new();
        let Some(lite) = &c.lite else {
            let full = once(&c.full, || self.decode_full(&c.raw))?;
            for (id, span, body) in &full.recs {
                if hit(*id, *span) {
                    out.push(self.placed_record(full.bam.get(body.clone()).unwrap_or_default())?);
                }
            }
            return Ok(out);
        };
        let missing = || IoError::InvalidBam("light record out of range".to_owned());
        for (k, r) in lite.recs.iter().enumerate() {
            if !hit(r.ref_id, r.span) {
                continue;
            }
            if whole(lite.name(k)) {
                out.push(self.kept_record(c, lite, k, whole)?);
            } else {
                let mut rec = lite.record(k).ok_or_else(missing)?;
                rec.virtual_offset = synthetic_offset(&rec);
                out.push(rec);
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
            let keep = (0..lite.recs.len()).filter(|&i| i == k || whole(lite.name(i)));
            kept.extend(self.decode_records(&c.raw, &keep.collect())?);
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
    ) -> Result<(Vec<Arc<LazyContainer>>, usize), IoError> {
        let mut slots = Vec::with_capacity(batch.len());
        for &(offset, end, _) in batch {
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
            slots.push(Err(raw.ok_or_else(|| {
                IoError::InvalidBam("no container at a CRAI offset".to_owned())
            })?));
        }
        let new = slots.iter().filter(|s| s.is_err()).count();
        let this = &*self;
        let containers: Vec<Arc<LazyContainer>> = slots
            .into_par_iter()
            .map(|s| s.unwrap_or_else(|raw| Arc::new(this.lazy_container(raw))))
            .collect();
        for (&(offset, _, edge), c) in batch.iter().zip(&containers) {
            if edge {
                self.shared.lazy.put(&(offset, Arc::clone(c)));
            }
        }
        self.last_lazy = batch.last().map(|p| p.0).zip(containers.last().cloned());
        Ok((containers, new))
    }

    fn lazy_container(&self, raw: RawContainer) -> LazyContainer {
        LazyContainer {
            lite: self.own_codecs.then(|| self.decode_lite(&raw)).flatten(),
            raw,
            full: Mutex::new(None),
            kept: Mutex::default(),
        }
    }

    /// The light decode of a container (`None` when it cannot read it): against each slice's
    /// own reference span read from the `FASTA`, else (`bgzip` or a read past that span) against
    /// the whole contig, as before.
    fn decode_lite(&self, (container, body): &RawContainer) -> Option<LiteRecords> {
        let (repo, name) = self.current.as_ref()?;
        let landmarks = container.header().landmarks();
        let missing = || std::io::Error::other("missing reference sequence");
        let contig_name = |id: usize| {
            let c = self.header.contigs().get(id).ok_or_else(missing)?;
            Ok::<_, std::io::Error>(c.name.as_bytes())
        };
        let window = |id: usize, (start, span): (u64, u64)| {
            let bases =
                self.shared
                    .reference
                    .window(contig_name(id)?, start.saturating_sub(1), span);
            let bases = bases.ok_or_else(missing)??;
            Ok((Arc::new(bases.into()), start))
        };
        if let Ok(lite) = cram_lite::decode_container(body, landmarks, &window) {
            return Some(lite);
        }
        self.shared.reference.load(repo, name);
        let contig =
            |id: usize, _: (u64, u64)| Ok((repo.get(contig_name(id)?).ok_or_else(missing)??, 1));
        cram_lite::decode_container(body, landmarks, &contig).ok()
    }
}

#[cfg(test)]
#[path = "cram_lazy_tests.rs"]
mod tests;
