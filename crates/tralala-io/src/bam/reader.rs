//! Streaming & indexed `BAM` readers and the binary `BAM\x01` header writer.

use std::fs::File;
use std::io::{BufReader, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};
use std::time::SystemTime;

use super::span_file::{DEFAULT_MERGE_GAP_BYTES, SpanFile};
use super::{
    BamContig, BamHeader, BamRecord, CigarKind, CigarOp, FIXED_RECORD_HEADER_BYTES,
    MAX_BAM_BLOCK_SIZE, le_i32, raw_qname,
};
use crate::bai::BamIndex;
use crate::bgzf::{BgzfReader, VirtualOffset};
use crate::error::IoError;
use crate::harvest::source::LiteFilter;

/// [`BamRecord::reference_end0`] straight from a raw record block's `CIGAR` words. `None` for
/// truncated/invalid blocks and the `CG:B,I` `<l_seq>S<span>N` placeholder (needs a full decode).
pub(super) fn raw_reference_end0(raw: &[u8], pos0: u64) -> Option<u64> {
    let l_read_name = usize::from(*raw.get(8)?);
    let n_cigar = usize::from(u16::from_le_bytes([*raw.get(12)?, *raw.get(13)?]));
    let l_seq = u32::try_from(le_i32(raw.get(..FIXED_RECORD_HEADER_BYTES)?, 16)).ok()?;
    let beg = FIXED_RECORD_HEADER_BYTES + l_read_name;
    let words = raw.get(beg..beg + n_cigar * 4)?;
    let mut span = 0_u64;
    for (i, w) in words.as_chunks::<4>().0.iter().enumerate() {
        let op = CigarOp::from_raw(u32::from_le_bytes(*w)).ok()?;
        let is_clip_lead = i == 0 && op.kind() == CigarKind::SoftClip && op.len() == l_seq;
        if n_cigar == 2 && is_clip_lead && words[4] & 0xF == 3 {
            return None;
        }
        if op.consumes_ref() {
            span += u64::from(op.len());
        }
    }
    Some(pos0 + span.max(1))
}

fn read_next_raw_record<R: Read>(
    bgzf: &mut BgzfReader<R>,
    buf: &mut Vec<u8>,
    require_eof_marker: bool,
) -> Result<Option<VirtualOffset>, IoError> {
    // Past empty blocks first: a record's offset must not depend on how it was reached.
    bgzf.fill_uncompressed_slice()?;
    let voff = bgzf.virtual_offset();
    let Some(block_size) = bgzf.read_u32_le_or_eof()? else {
        if require_eof_marker && !bgzf.saw_eof_marker() {
            return Err(IoError::InvalidBgzf(
                "missing BGZF EOF marker: truncated BAM".to_owned(),
            ));
        }
        return Ok(None);
    };
    if block_size > MAX_BAM_BLOCK_SIZE {
        return Err(IoError::InvalidBam(format!(
            "BAM record block_size {block_size} exceeds maximum {MAX_BAM_BLOCK_SIZE}"
        )));
    }
    let len = block_size as usize;
    if len < FIXED_RECORD_HEADER_BYTES {
        return Err(IoError::InvalidBam(format!(
            "BAM record block ({len}) shorter than 32 bytes"
        )));
    }
    bgzf.read_exact_into(buf, len)?;
    Ok(Some(voff))
}

/// Single-pass linear `BAM` stream reader reusing both `BGZF` and record buffers.
#[derive(Debug)]
pub struct BamStreamReader<R> {
    bgzf: BgzfReader<R>,
    header: BamHeader,
    raw_record_buf: Vec<u8>,
}

impl BamStreamReader<BufReader<File>> {
    /// Opens a `BAM` file from disk for sequential streaming.
    pub fn open(bam_path: impl AsRef<Path>) -> Result<Self, IoError> {
        let file = File::open(bam_path.as_ref())?;
        Self::new(BufReader::new(file))
    }
}

impl<R: Read> BamStreamReader<R> {
    /// Wraps any byte stream containing `BGZF`-compressed `BAM\x01` data.
    pub fn new(inner: R) -> Result<Self, IoError> {
        let mut bgzf = BgzfReader::new(inner);
        let header = BamHeader::read_from(&mut bgzf)?;
        Ok(Self {
            bgzf,
            header,
            raw_record_buf: Vec::with_capacity(1024),
        })
    }

    /// Parsed `BAM` header.
    #[inline]
    #[must_use]
    pub const fn header(&self) -> &BamHeader {
        &self.header
    }

    /// Reads the next record into `record`, returning `Ok(false)` at `EOF`.
    pub fn read_record(&mut self, record: &mut BamRecord) -> Result<bool, IoError> {
        let Some(voff) = read_next_raw_record(&mut self.bgzf, &mut self.raw_record_buf, true)?
        else {
            return Ok(false);
        };
        record.decode_from_block(&self.raw_record_buf, voff)?;
        Ok(true)
    }
}

struct RegionScanSpec<'a> {
    ref_id: usize,
    intervals: &'a [(u64, u64)],
    max_end: u64,
    chunk_beg: VirtualOffset,
    chunk_end: VirtualOffset,
}

struct FetchPlan {
    intervals: Vec<(u64, u64)>,
    max_end: u64,
    chunks: Vec<(VirtualOffset, VirtualOffset)>,
}

#[derive(Clone, Copy)]
enum DecodeMode<'a> {
    Full,
    Lite(LiteFilter<'a>),
    Headers,
}

fn decode_header_or_full(
    raw: &[u8],
    voff: VirtualOffset,
    (p0, raw_end): (u64, Option<u64>),
    scratch: &mut BamRecord,
) -> Result<(), IoError> {
    if let Some(span) = raw_end
        .and_then(|e| u32::try_from(e.saturating_sub(p0)).ok())
        .filter(|&s| s > 0 && s < (1_u32 << 28))
    {
        scratch.decode_header_from_block(raw, voff, span)
    } else {
        scratch.decode_from_block(raw, voff)
    }
}

fn decode_for_mode(
    raw: &[u8],
    voff: VirtualOffset,
    (rid, p0, raw_end): (usize, u64, Option<u64>),
    mode: DecodeMode<'_>,
    scratch: &mut BamRecord,
) -> Result<bool, IoError> {
    match mode {
        DecodeMode::Full => scratch.decode_from_block(raw, voff).map(|()| true),
        DecodeMode::Headers => {
            decode_header_or_full(raw, voff, (p0, raw_end), scratch).map(|()| true)
        }
        DecodeMode::Lite(f) => {
            if let Some(qn) = raw_qname(raw) {
                if (f.whole)(qn) {
                    return scratch.decode_from_block(raw, voff).map(|()| true);
                }
                if let Some(skip) = f.skip
                    && raw.len() >= FIXED_RECORD_HEADER_BYTES
                    && skip(rid, p0, u16::from_le_bytes([raw[14], raw[15]]), qn)
                {
                    if f.drop_skipped {
                        return Ok(false);
                    }
                    return decode_header_or_full(raw, voff, (p0, raw_end), scratch).map(|()| true);
                }
            }
            scratch.decode_lite_from_block(raw, voff).map(|()| true)
        }
    }
}

/// Indexed `BAM` reader supporting coalesced region queries and `O(1)` unplaced `EOF` tail jumps.
#[derive(Debug)]
pub struct BamIndexedReader {
    bgzf: BgzfReader<SpanFile>,
    header: Arc<BamHeader>,
    index: Arc<BamIndex>,
    first_record_offset: VirtualOffset,
    raw_record_buf: Vec<u8>,
    merge_gap_bytes: u64,
    /// Bitwise-or'd into every handed record's virtual offset: keeps records of pooled inputs distinct.
    offset_tag: u64,
    index_note: Option<String>,
    /// Whether fetched records are mapped on the `rayon` pool.
    parallel_map: bool,
}

/// Opens more readers of one `BAM`, which share its parsed header and index.
#[derive(Debug, Clone)]
pub(crate) struct BamSiblings {
    path: PathBuf,
    header: Arc<BamHeader>,
    index: Arc<BamIndex>,
    first_record_offset: VirtualOffset,
    merge_gap_bytes: u64,
    offset_tag: u64,
}

impl BamSiblings {
    pub(crate) fn open(&self) -> Result<BamIndexedReader, IoError> {
        Ok(BamIndexedReader {
            bgzf: BgzfReader::new(SpanFile::new(File::open(&self.path)?)?),
            header: Arc::clone(&self.header),
            index: Arc::clone(&self.index),
            first_record_offset: self.first_record_offset,
            raw_record_buf: Vec::with_capacity(1024),
            merge_gap_bytes: self.merge_gap_bytes,
            offset_tag: self.offset_tag,
            index_note: None,
            parallel_map: true,
        })
    }
}

/// Predicate naming unplaced records that must be decoded whole.
type WholePred<'a> = &'a (dyn Fn(&[u8]) -> bool + Sync);

/// File identity key for reusing a recently parsed index in `frag_gc` without stale hits.
type BamCacheKey = (PathBuf, u64, Option<SystemTime>);

static BAM_INDEX_CACHE: Mutex<Vec<(BamCacheKey, Arc<BamIndex>)>> = Mutex::new(Vec::new());

fn bam_cache_key(path: &Path) -> Option<BamCacheKey> {
    let meta = std::fs::metadata(path).ok()?;
    Some((path.to_path_buf(), meta.len(), meta.modified().ok()))
}

fn cache_bam_index(path: &Path, index: &Arc<BamIndex>) {
    let Some(key) = bam_cache_key(path) else {
        return;
    };
    let Ok(mut cache) = BAM_INDEX_CACHE.lock() else {
        return;
    };
    cache.retain(|(k, _)| k.0 != key.0);
    if cache.len() >= 8 {
        cache.remove(0);
    }
    cache.push((key, Arc::clone(index)));
}

fn take_cached_bam_index(path: &Path) -> Option<Arc<BamIndex>> {
    let key = bam_cache_key(path)?;
    let mut cache = BAM_INDEX_CACHE.lock().ok()?;
    let pos = cache.iter().position(|(k, _)| *k == key)?;
    Some(cache.remove(pos).1)
}

impl BamIndexedReader {
    /// Opens `<bam_path>` and auto-discovers its `.bai` or `.csi` index
    /// ([`BamIndex::open_for_bam`]).
    pub fn open(bam_path: impl AsRef<Path>) -> Result<Self, IoError> {
        let path = bam_path.as_ref();
        let found = crate::bai::usable_index(path)?;
        let file = File::open(path)?;
        let mut reader = Self::from_parts(file, found.index)?;
        let counts = (reader.index.num_refs(), reader.header.contigs().len());
        let note = || crate::bai::contig_note(&found.path, counts);
        reader.index_note = found.note.or_else(note);
        cache_bam_index(path, &reader.index);
        Ok(reader)
    }

    /// Opens `<bam_path>`, reusing (and draining) the parsed [`BamIndex`] from an earlier
    /// [`Self::open`] of the same unchanged file when available (`frag_gc`).
    pub(crate) fn open_reusing(bam_path: impl AsRef<Path>) -> Result<Self, IoError> {
        let path = bam_path.as_ref();
        if let Some(index) = take_cached_bam_index(path) {
            return Self::from_parts(File::open(path)?, index);
        }
        Self::open(path)
    }

    /// Opens `<bam_path>` using an explicit `.bai` or `.csi` `index_path`.
    pub fn open_with_index(
        bam_path: impl AsRef<Path>,
        index_path: impl AsRef<Path>,
    ) -> Result<Self, IoError> {
        let index = BamIndex::open(index_path)?;
        let file = File::open(bam_path.as_ref())?;
        Self::from_parts(file, index)
    }

    /// Builds an indexed reader from an open `BAM` [`File`] and [`BamIndex`] (or shared [`Arc<BamIndex>`]).
    pub fn from_parts(bam_file: File, index: impl Into<Arc<BamIndex>>) -> Result<Self, IoError> {
        let mut bgzf = BgzfReader::new(SpanFile::new(bam_file)?);
        let header = BamHeader::read_from(&mut bgzf)?;
        let first_record_offset = bgzf.virtual_offset();
        Ok(Self {
            bgzf,
            header: Arc::new(header),
            index: index.into(),
            first_record_offset,
            raw_record_buf: Vec::with_capacity(1024),
            merge_gap_bytes: DEFAULT_MERGE_GAP_BYTES,
            offset_tag: 0,
            index_note: None,
            parallel_map: true,
        })
    }

    /// An opener of more readers of this file, which is at `path`.
    pub(crate) fn siblings(&self, path: &Path) -> BamSiblings {
        BamSiblings {
            path: path.to_path_buf(),
            header: Arc::clone(&self.header),
            index: Arc::clone(&self.index),
            first_record_offset: self.first_record_offset,
            merge_gap_bytes: self.merge_gap_bytes,
            offset_tag: self.offset_tag,
        }
    }

    /// Tags the virtual offset of every record this reader hands with `tag` (high bits), so
    /// records of several pooled files never share one (default `0`: the file's own offsets).
    #[must_use]
    pub(crate) const fn with_offset_tag(mut self, tag: u64) -> Self {
        self.offset_tag = tag;
        self
    }

    /// Reads a fetch's index chunks closer than `bytes` compressed bytes in one request
    /// (default `256 KiB`): a request is a round trip on network storage. Output does not
    /// depend on it.
    #[must_use]
    pub const fn with_merge_gap_bytes(mut self, bytes: u64) -> Self {
        self.merge_gap_bytes = bytes;
        self
    }

    /// Enables or disables nested Rayon parallelism and large read-ahead buffers on this reader.
    pub(crate) const fn set_nested_parallel(&mut self, allow: bool) {
        self.bgzf.set_parallel_prefetch(allow);
        self.bgzf.get_mut().set_parallel_read(allow);
        self.parallel_map = allow;
    }

    /// Names the damaged index files [`Self::open`] passed over, if it did.
    #[must_use]
    pub fn index_note(&self) -> Option<&str> {
        self.index_note.as_deref()
    }

    /// Parsed `BAM` header.
    #[inline]
    #[must_use]
    pub fn header(&self) -> &BamHeader {
        &self.header
    }

    /// Parsed `.bai` / `.csi` index.
    #[inline]
    #[must_use]
    pub fn index(&self) -> &BamIndex {
        &self.index
    }

    /// Shared handle to the parsed index, so sibling readers of the same file can be opened
    /// with [`Self::from_parts`] without re-parsing it.
    #[must_use]
    pub fn index_arc(&self) -> Arc<BamIndex> {
        Arc::clone(&self.index)
    }

    /// Fetches all records overlapping `[start0, end)` on `chrom`, deduplicated and sorted
    /// deterministically by record start [`VirtualOffset`] (`Opus I9`).
    #[cfg(any(test, feature = "test-support"))]
    pub fn fetch_region(
        &mut self,
        chrom: &str,
        start0: u64,
        end: u64,
    ) -> Result<Vec<BamRecord>, IoError> {
        let ref_id = self
            .header
            .contig_id(chrom)
            .ok_or_else(|| IoError::MissingContig(chrom.to_owned()))?;
        self.fetch_intervals_by_id(ref_id, &[(start0, end)])
    }

    /// Fetches all records overlapping any interval in `intervals` on `ref_id`, deduplicated
    /// strictly by start [`VirtualOffset`] and sorted in ascending [`VirtualOffset`] order.
    pub fn fetch_intervals_by_id(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
    ) -> Result<Vec<BamRecord>, IoError> {
        self.fetch_intervals_map(ref_id, intervals, &BamRecord::clone)
    }

    /// [`Self::fetch_intervals_by_id`], keeping `map` of each record instead of the record: a
    /// compact `T` keeps a dense pileup from being held decoded.
    pub fn fetch_intervals_map<T: Send>(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
        map: &(impl Fn(&BamRecord) -> T + Sync),
    ) -> Result<Vec<T>, IoError> {
        self.fetch_intervals_filter_map(ref_id, intervals, &|r| Some(map(r)))
    }

    /// [`Self::fetch_intervals_map`] dropping the records `map` takes to `None` as they are
    /// decoded: a dense pileup is never held whole.
    pub(crate) fn fetch_intervals_filter_map<T: Send>(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
        map: &(impl Fn(&BamRecord) -> Option<T> + Sync),
    ) -> Result<Vec<T>, IoError> {
        if ref_id >= self.header.contigs().len() {
            return Err(IoError::MissingContig(format!("ref_id={ref_id}")));
        }
        let plan = self.plan_fetch(ref_id, intervals)?;
        let mut results = super::MapBatch::new(map, self.parallel_map);
        let mut scratch = BamRecord::default();

        for (chunk_beg, chunk_end) in plan.chunks {
            let spec = RegionScanSpec {
                ref_id,
                intervals: &plan.intervals,
                max_end: plan.max_end,
                chunk_beg,
                chunk_end,
            };
            self.scan_chunk(&spec, DecodeMode::Full, &mut scratch, &mut |r| {
                results.push(r);
            })?;
        }
        let results = results.finish();
        crate::io_stats::add_records(None, results.len());
        Ok(results)
    }

    /// Inline light fetch (`sink sweep`): decodes into one reusable `BamRecord` scratch without
    /// `MapBatch` cloning, skipping base qualities and non-`dx`/`NM` aux work unless `whole(qname)`.
    pub(crate) fn fetch_intervals_lite<T: Send>(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
        map: &(impl Fn(&BamRecord) -> Option<T> + Sync),
        filter: LiteFilter<'_>,
    ) -> Result<Vec<T>, IoError> {
        self.fetch_intervals_inline(ref_id, intervals, DecodeMode::Lite(filter), map)
    }

    /// Inline header-only fetch without `MapBatch` cloning: decodes into one reusable
    /// `BamRecord` scratch and keeps only `Some(item)` results (`frag_gc` headers).
    pub(crate) fn fetch_intervals_headers<T: Send>(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
        map: &(impl Fn(&BamRecord) -> Option<T> + Sync),
    ) -> Result<Vec<T>, IoError> {
        self.fetch_intervals_inline(ref_id, intervals, DecodeMode::Headers, map)
    }

    fn fetch_intervals_inline<T: Send>(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
        mode: DecodeMode<'_>,
        map: &(impl Fn(&BamRecord) -> Option<T> + Sync),
    ) -> Result<Vec<T>, IoError> {
        if ref_id >= self.header.contigs().len() {
            return Err(IoError::MissingContig(format!("ref_id={ref_id}")));
        }
        let plan = self.plan_fetch(ref_id, intervals)?;
        let mut results = Vec::new();
        let mut scratch = BamRecord::default();
        for (chunk_beg, chunk_end) in plan.chunks {
            let spec = RegionScanSpec {
                ref_id,
                intervals: &plan.intervals,
                max_end: plan.max_end,
                chunk_beg,
                chunk_end,
            };
            self.scan_chunk(&spec, mode, &mut scratch, &mut |r| {
                results.extend(map(r));
            })?;
        }
        crate::io_stats::add_records(None, results.len());
        Ok(results)
    }

    fn plan_fetch(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
    ) -> Result<FetchPlan, IoError> {
        let intervals = crate::harvest::coalesce_genomic_intervals(intervals, 0);
        let max_end = intervals.last().map_or(0, |&(_, e)| e);
        self.check_index_reach(ref_id, max_end)?;
        let chunks = self.index.fetch_chunks(ref_id, &intervals);
        crate::io_stats::add_fetch(chunks.len());
        self.bgzf
            .get_mut()
            .plan_chunks(&chunks, self.merge_gap_bytes);
        Ok(FetchPlan {
            intervals,
            max_end,
            chunks,
        })
    }

    /// An error for a fetch reaching contig positions the index cannot hold (a `.bai` ends at
    /// 512 Mbp): it would silently find no reads there.
    fn check_index_reach(&self, ref_id: usize, max_end: u64) -> Result<(), IoError> {
        let reach = self.index.max_end();
        let Some(contig) = self.header.contigs().get(ref_id) else {
            return Ok(());
        };
        if max_end.min(contig.len) <= reach {
            return Ok(());
        }
        Err(IoError::InvalidIndex(format!(
            "it ends at {reach} bp, but reads up to {max_end} on '{}' ({} bp) are needed; replace it by a .csi index (samtools index -c)",
            contig.name, contig.len
        )))
    }

    fn scan_chunk(
        &mut self,
        spec: &RegionScanSpec<'_>,
        mode: DecodeMode<'_>,
        scratch: &mut BamRecord,
        keep: &mut impl FnMut(&BamRecord),
    ) -> Result<(), IoError> {
        self.bgzf.seek_virtual(spec.chunk_beg)?;
        self.bgzf.set_prefetch_end(spec.chunk_end.block_offset());
        while self.bgzf.virtual_offset() < spec.chunk_end {
            let Some(rec_voff) =
                read_next_raw_record(&mut self.bgzf, &mut self.raw_record_buf, false)?
            else {
                return Err(IoError::InvalidBgzf(format!(
                    "BGZF EOF at {:?} before index chunk end {:?}: truncated BAM",
                    self.bgzf.virtual_offset(),
                    spec.chunk_end
                )));
            };
            let raw_ref_id = le_i32(&self.raw_record_buf, 0);
            let Ok(rid) = usize::try_from(raw_ref_id) else {
                break;
            };
            if rid > spec.ref_id {
                break;
            }
            if rid < spec.ref_id {
                continue;
            }
            // pos0 == -1 on a placed contig never overlaps (matches `BamRecord::overlaps`).
            let Ok(p0) = u64::try_from(le_i32(&self.raw_record_buf, 4)) else {
                continue;
            };
            if p0 >= spec.max_end {
                break;
            }

            let first = spec.intervals.partition_point(|&(_, e0)| e0 <= p0);
            let Some(&(s0, _)) = spec.intervals.get(first) else {
                continue;
            };
            // Cheap raw-CIGAR end first: skip non-overlapping records without a full decode.
            let raw_end = raw_reference_end0(&self.raw_record_buf, p0);
            if raw_end.is_some_and(|e| e <= s0) {
                continue;
            }
            let voff = VirtualOffset(rec_voff.0 | self.offset_tag);
            if decode_for_mode(
                &self.raw_record_buf,
                voff,
                (rid, p0, raw_end),
                mode,
                scratch,
            )? && scratch.reference_end0() > s0
            {
                keep(scratch);
            }
        }
        Ok(())
    }

    /// Streams all unplaced (`ref_id == -1`) unmapped reads at the `BAM` tail (`Opus C5`),
    /// reusing a single scratch [`BamRecord`] with zero per-record heap allocation.
    pub fn for_each_unplaced<F>(&mut self, mut on_record: F) -> Result<u64, IoError>
    where
        F: FnMut(&BamRecord) -> Result<(), IoError>,
    {
        self.for_each_unplaced_mode(None, &mut on_record)
    }

    /// Streams unplaced (`ref_id == -1`) records using light decoding unless `whole(qname)`
    /// accepts the raw record name at offset 32, in which case the record is decoded whole.
    pub(crate) fn for_each_unplaced_lite<F>(
        &mut self,
        whole: &(impl Fn(&[u8]) -> bool + Sync),
        mut on_record: F,
    ) -> Result<u64, IoError>
    where
        F: FnMut(&BamRecord) -> Result<(), IoError>,
    {
        self.for_each_unplaced_mode(Some(whole), &mut on_record)
    }

    fn for_each_unplaced_mode(
        &mut self,
        whole: Option<WholePred<'_>>,
        on_record: &mut dyn FnMut(&BamRecord) -> Result<(), IoError>,
    ) -> Result<u64, IoError> {
        if self.index.unplaced_count() == Some(0) {
            return Ok(0);
        }
        let start_voff = self
            .index
            .unplaced_start_offset()
            .unwrap_or(self.first_record_offset);
        crate::io_stats::add_fetch(1);
        // One planned span to EOF: 16 MiB buffers read as 4 MiB pieces in parallel.
        self.bgzf.get_mut().plan_to_end(start_voff.block_offset());
        self.bgzf.seek_virtual(start_voff)?;
        self.bgzf.set_prefetch_end(u64::MAX);

        let mut scratch = BamRecord::default();
        let mut visited = 0_u64;
        while let Some(voff) = read_next_raw_record(&mut self.bgzf, &mut self.raw_record_buf, true)?
        {
            if le_i32(&self.raw_record_buf, 0) == -1 {
                let voff = VirtualOffset(voff.0 | self.offset_tag);
                let decode_full = match whole {
                    None => true,
                    Some(w) => raw_qname(&self.raw_record_buf).is_some_and(w),
                };
                if decode_full {
                    scratch.decode_from_block(&self.raw_record_buf, voff)?;
                } else {
                    scratch.decode_lite_from_block(&self.raw_record_buf, voff)?;
                }
                on_record(&scratch)?;
                visited += 1;
            }
        }
        crate::io_stats::add_records(None, usize::try_from(visited).unwrap_or(usize::MAX));
        self.bgzf.get_mut().release_buffer();
        Ok(visited)
    }

    /// Collects all unplaced (`ref_id == -1`) unmapped reads from the `BAM` tail.
    #[cfg(any(test, feature = "test-support"))]
    pub fn fetch_unplaced(&mut self) -> Result<Vec<BamRecord>, IoError> {
        let mut out = Vec::new();
        self.for_each_unplaced(|rec| {
            out.push(rec.clone());
            Ok(())
        })?;
        Ok(out)
    }
}

/// Serializes an uncompressed `BAM\x01` header (`SAM` text + binary reference table) into `out`.
pub fn encode_bam_header<W: Write>(
    out: &mut W,
    sam_text: &str,
    contigs: &[BamContig],
) -> Result<(), IoError> {
    out.write_all(b"BAM\x01")?;
    let l_text = i32::try_from(sam_text.len())
        .map_err(|_| IoError::InvalidBam("SAM header text too large".to_owned()))?;
    out.write_all(&l_text.to_le_bytes())?;
    out.write_all(sam_text.as_bytes())?;

    let n_ref = i32::try_from(contigs.len())
        .map_err(|_| IoError::InvalidBam("too many BAM contigs".to_owned()))?;
    out.write_all(&n_ref.to_le_bytes())?;
    for c in contigs {
        let l_name = u32::try_from(c.name.len() + 1)
            .map_err(|_| IoError::InvalidBam("contig name too long".to_owned()))?;
        let l_ref = u32::try_from(c.len)
            .map_err(|_| IoError::InvalidBam("contig length exceeds u32".to_owned()))?;
        out.write_all(&l_name.to_le_bytes())?;
        out.write_all(c.name.as_bytes())?;
        out.write_all(&[0])?;
        out.write_all(&l_ref.to_le_bytes())?;
    }
    Ok(())
}
