//! `.bai` (`BAI\x01`) and `.csi` (`CSI\x01`) alignment index parsers and chunk coalescer.

use std::io::Read;
use std::path::{Path, PathBuf};

use rustc_hash::FxHashMap;

use crate::bgzf::{BgzfReader, VirtualOffset};
use crate::error::IoError;

/// Standard `BAM` `.bai` `min_shift` (`16 KiB = 2^14` leaf bin & linear tile width).
pub const BAI_MIN_SHIFT: u8 = 14;

/// Standard `BAM` `.bai` octree depth (`5` levels -> max coordinate `512 MiB`).
pub const BAI_DEPTH: u8 = 5;

/// Standard `BAM` `.bai` metadata pseudo-bin ID (`37450`).
pub const BAI_PSEUDO_BIN: u32 = 37_450;

/// Maximum compressed-byte gap merged by [`BamIndex::query_chunks`] (`64 KiB`).
pub const CHUNK_COALESCE_GAP_BYTES: u64 = 65_536;

const MAX_PREALLOC: usize = 1 << 16;

/// Per-reference summary metadata stored in the `.bai` / `.csi` pseudo-bin.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RefMetadata {
    /// Start virtual offset of this reference's coordinate-sorted span.
    pub unmapped_begin: VirtualOffset,
    /// End virtual offset right after the last record assigned to this reference.
    pub unmapped_end: VirtualOffset,
    /// Number of aligned records (`flag & 0x4 == 0`) on this reference.
    pub mapped_count: u64,
    /// Number of unmapped-but-placed records (`flag & 0x4 != 0`) on this reference.
    pub unmapped_count: u64,
}

#[derive(Debug, Clone)]
struct BinEntry {
    loffset: VirtualOffset,
    chunks: Vec<(VirtualOffset, VirtualOffset)>,
}

#[derive(Debug, Clone, Default)]
struct RefIndex {
    bins: FxHashMap<u32, BinEntry>,
    linear_intervals: Vec<VirtualOffset>,
    metadata: Option<RefMetadata>,
}

/// Parsed `.bai` or `.csi` coordinate index for random-access `BAM` queries.
#[derive(Debug, Clone)]
pub struct BamIndex {
    min_shift: u8,
    depth: u8,
    aux: Vec<u8>,
    refs: Vec<RefIndex>,
    unplaced_count: Option<u64>,
}

impl BamIndex {
    /// Parses a binary `.bai` (`BAI\x01`) stream.
    pub fn from_bai_reader<R: Read>(mut reader: R) -> Result<Self, IoError> {
        let mut magic = [0_u8; 4];
        reader
            .read_exact(&mut magic)
            .map_err(|e| IoError::InvalidIndex(format!("failed to read BAI magic header: {e}")))?;
        if &magic != b"BAI\x01" {
            return Err(IoError::InvalidIndex(format!(
                "invalid BAI magic {magic:02x?}"
            )));
        }
        let n_ref = read_nonneg_count(&mut reader, "BAI n_ref")?;
        let mut refs = Vec::with_capacity(n_ref.min(MAX_PREALLOC));
        for _ in 0..n_ref {
            refs.push(parse_bai_ref(&mut reader)?);
        }
        let unplaced_count = read_optional_u64_eof(&mut reader)?;
        Ok(Self {
            min_shift: BAI_MIN_SHIFT,
            depth: BAI_DEPTH,
            aux: Vec::new(),
            refs,
            unplaced_count,
        })
    }

    /// Parses a `BGZF`-compressed `.csi` (`CSI\x01`) stream.
    pub fn from_csi_reader<R: Read>(reader: R) -> Result<Self, IoError> {
        let bgzf = BgzfReader::new(reader);
        Self::from_raw_csi_reader(bgzf)
    }

    /// Parses an already-decompressed `CSI\x01` stream.
    pub fn from_raw_csi_reader<R: Read>(mut reader: R) -> Result<Self, IoError> {
        let mut magic = [0_u8; 4];
        reader
            .read_exact(&mut magic)
            .map_err(|e| IoError::InvalidIndex(format!("failed to read CSI magic header: {e}")))?;
        if &magic != b"CSI\x01" {
            return Err(IoError::InvalidIndex(format!(
                "invalid CSI magic {magic:02x?}"
            )));
        }
        let min_shift_i32 = read_i32_le(&mut reader)?;
        let depth_i32 = read_i32_le(&mut reader)?;
        let min_shift = u8::try_from(min_shift_i32)
            .ok()
            // htslib writes >= 14; tiny shifts make reg2bins enumerate ~10^8 bins per query.
            .filter(|&s| (8..=30).contains(&s))
            .ok_or_else(|| {
                IoError::InvalidIndex(format!("invalid CSI min_shift {min_shift_i32}"))
            })?;
        let depth = u8::try_from(depth_i32)
            .ok()
            .filter(|&d| d <= 10)
            .ok_or_else(|| IoError::InvalidIndex(format!("invalid CSI depth {depth_i32}")))?;
        if u32::from(min_shift) + 3 * u32::from(depth) > 62 {
            return Err(IoError::InvalidIndex(format!(
                "CSI coordinate shift overflow (min_shift={min_shift}, depth={depth})"
            )));
        }

        let l_aux = read_nonneg_count(&mut reader, "CSI l_aux")?;
        let mut aux = Vec::with_capacity(l_aux.min(MAX_PREALLOC));
        (&mut reader).take(l_aux as u64).read_to_end(&mut aux)?;
        if aux.len() != l_aux {
            return Err(IoError::InvalidIndex(
                "unexpected index EOF reading CSI aux header".to_owned(),
            ));
        }

        let pseudo_bin = csi_pseudo_bin(depth);
        let n_ref = read_nonneg_count(&mut reader, "CSI n_ref")?;
        let mut refs = Vec::with_capacity(n_ref.min(MAX_PREALLOC));
        for _ in 0..n_ref {
            refs.push(parse_csi_ref(&mut reader, pseudo_bin)?);
        }
        let unplaced_count = read_optional_u64_eof(&mut reader)?;
        Ok(Self {
            min_shift,
            depth,
            aux,
            refs,
            unplaced_count,
        })
    }

    /// Opens `.bai` or `.csi` from `index_path`, auto-detecting format from the magic header.
    pub fn open(index_path: impl AsRef<Path>) -> Result<Self, IoError> {
        let path = index_path.as_ref();
        // One read of the whole index: parsing through a small buffer was ~1,000 reads per
        // genome-scale `.bai`, each a round trip on network storage.
        let bytes = std::fs::read(path)?;
        let Some(&[h0, h1, h2, h3]) = bytes.first_chunk::<4>() else {
            return Err(IoError::InvalidIndex(format!(
                "failed to read index header from '{}': file shorter than 4 bytes",
                path.display()
            )));
        };
        let head = [h0, h1, h2, h3];
        let reader = bytes.as_slice();
        if &head == b"BAI\x01" {
            Self::from_bai_reader(reader)
        } else if head[0] == 0x1f && head[1] == 0x8b {
            Self::from_csi_reader(reader)
        } else if &head == b"CSI\x01" {
            Self::from_raw_csi_reader(reader)
        } else {
            Err(IoError::InvalidIndex(format!(
                "unrecognized index magic {head:02x?} in '{}'",
                path.display()
            )))
        }
    }

    /// Discovers and opens the first usable of `<bam>.bai`, `<stem>.bai`, `<bam>.csi`, and
    /// `<stem>.csi`.
    ///
    /// # Errors
    /// [`IoError::MissingIndex`] without any; [`IoError::InvalidIndex`] naming every file if all
    /// are damaged or cut off.
    pub fn open_for_bam(bam_path: impl AsRef<Path>) -> Result<Self, IoError> {
        usable_index(bam_path.as_ref()).map(|u| u.index)
    }

    /// Number of indexed reference contigs.
    #[inline]
    #[must_use]
    pub const fn num_refs(&self) -> usize {
        self.refs.len()
    }

    /// Leaf shift parameter (`14` for `.bai`).
    #[inline]
    #[must_use]
    pub const fn min_shift(&self) -> u8 {
        self.min_shift
    }

    /// Binning hierarchy depth (`5` for `.bai`).
    #[inline]
    #[must_use]
    pub const fn depth(&self) -> u8 {
        self.depth
    }

    /// End of the coordinates the index can hold (`512 Mbp` for `.bai`).
    #[inline]
    #[must_use]
    pub const fn max_end(&self) -> u64 {
        1 << (self.min_shift as u32 + 3 * self.depth as u32)
    }

    /// Optional `.csi` auxiliary header bytes (empty for `.bai`).
    #[inline]
    #[must_use]
    pub fn aux(&self) -> &[u8] {
        &self.aux
    }

    /// Returns trailing `n_no_coor` count of unplaced (`ref_id == -1`) reads, if recorded.
    #[inline]
    #[must_use]
    pub const fn unplaced_count(&self) -> Option<u64> {
        self.unplaced_count
    }

    /// Returns pseudo-bin [`RefMetadata`] for `ref_id`, if present.
    #[inline]
    #[must_use]
    pub fn ref_metadata(&self, ref_id: usize) -> Option<&RefMetadata> {
        self.refs.get(ref_id)?.metadata.as_ref()
    }

    /// Plans sorted, coalesced `(chunk_begin, chunk_end)` virtual-offset spans overlapping
    /// 0-based half-open `[start0, end)` on `ref_id`.
    #[cfg(any(test, feature = "test-support"))]
    #[must_use]
    pub fn query_chunks(
        &self,
        ref_id: usize,
        start0: u64,
        end: u64,
    ) -> Vec<(VirtualOffset, VirtualOffset)> {
        self.query_intervals(ref_id, &[(start0, end)])
    }

    /// Plans sorted, coalesced virtual-offset chunks across multiple `[start0, end)` intervals
    /// on `ref_id` (merging gaps `<= 65536` compressed bytes).
    #[must_use]
    pub fn query_intervals(
        &self,
        ref_id: usize,
        intervals: &[(u64, u64)],
    ) -> Vec<(VirtualOffset, VirtualOffset)> {
        self.plan_chunks(ref_id, intervals, |_, _| VirtualOffset(u64::MAX))
    }

    /// [`Self::query_intervals`] for a fetch: each interval's chunks are also cut where the index
    /// proves that every later record starts past the interval ([`offset_past_end`]).
    pub(crate) fn fetch_chunks(
        &self,
        ref_id: usize,
        intervals: &[(u64, u64)],
    ) -> Vec<(VirtualOffset, VirtualOffset)> {
        self.plan_chunks(ref_id, intervals, |ridx, end| {
            offset_past_end(ridx, end, self.min_shift, self.depth)
        })
    }

    fn plan_chunks(
        &self,
        ref_id: usize,
        intervals: &[(u64, u64)],
        max_offset: impl Fn(&RefIndex, u64) -> VirtualOffset,
    ) -> Vec<(VirtualOffset, VirtualOffset)> {
        let Some(ridx) = self.refs.get(ref_id) else {
            return Vec::new();
        };
        let (mut chunks, mut bins) = (Vec::new(), Vec::new());
        for &(start0, end) in intervals.iter().filter(|(s, e)| s < e) {
            let min_off = min_offset_for_start(ridx, start0, self.min_shift, self.depth);
            let max_off = max_offset(ridx, end);
            bins.clear();
            reg2bins_into(start0, end - 1, self.min_shift, self.depth, &mut bins);
            let entries = bins.iter().filter_map(|b| ridx.bins.get(b));
            chunks.extend(
                entries
                    .flat_map(|e| &e.chunks)
                    .map(|&(b, e)| (b.max(min_off), e.min(max_off)))
                    .filter(|(b, e)| b < e),
            );
        }
        coalesce_chunks(chunks, CHUNK_COALESCE_GAP_BYTES)
    }

    /// Computes the exact [`VirtualOffset`] where unplaced (`ref_id == -1`) unmapped reads
    /// begin at the `BAM` tail (`Opus C5`).
    ///
    /// Takes the maximum `unmapped_end` across all references' pseudo-bins, falling back to
    /// the maximum chunk `end` across all references when pseudo-bins are absent.
    #[must_use]
    pub fn unplaced_start_offset(&self) -> Option<VirtualOffset> {
        let max_pseudo = self
            .refs
            .iter()
            .filter_map(|r| r.metadata.map(|m| m.unmapped_end))
            .filter(|v| v.raw() > 0)
            .max();
        let max_chunk = self
            .refs
            .iter()
            .flat_map(|r| r.bins.values())
            .flat_map(|b| b.chunks.iter().map(|&(_, end)| end))
            .filter(|v| v.raw() > 0)
            .max();
        match (max_pseudo, max_chunk) {
            (Some(p), Some(c)) => Some(p.max(c)),
            (Some(p), None) => Some(p),
            (None, Some(c)) => Some(c),
            (None, None) => None,
        }
    }
}

/// Computes the `CSI`/`BAI` metadata pseudo-bin ID `((1 << (3 * depth + 3)) - 1) / 7 + 1`.
#[inline]
#[must_use]
pub const fn csi_pseudo_bin(depth: u8) -> u32 {
    let mut offset = 0_u32;
    let mut lvl = 0_u8;
    while lvl <= depth {
        offset = (offset << 3) + 1;
        lvl += 1;
    }
    offset + 1
}

/// Computes the smallest enclosing `UCSC`/`CSI` bin for 0-based half-open `[start0, end)`.
#[must_use]
pub fn reg2bin(start0: u64, end: u64, min_shift: u8, depth: u8) -> u32 {
    let end_inc = if end > start0 { end - 1 } else { start0 };
    let s = u32::from(min_shift) + 3 * u32::from(depth);
    let max_coord = (1_u64 << s) - 1;
    let beg_c = start0.min(max_coord);
    let end_c = end_inc.min(max_coord);

    let mut t = csi_pseudo_bin(depth) - 1;
    let mut cur_s = u32::from(min_shift);
    let mut lvl = depth;
    loop {
        t = (t - 1) >> 3;
        if (beg_c >> cur_s) == (end_c >> cur_s) {
            #[expect(
                clippy::cast_possible_truncation,
                reason = "clamped below 2^(min_shift + 3*depth), shifted down into bin range < u32::MAX"
            )]
            return t + ((beg_c >> cur_s) as u32);
        }
        if lvl == 0 {
            break;
        }
        lvl -= 1;
        cur_s += 3;
    }
    0
}

/// Populates `out` with all `UCSC`/`CSI` bins overlapping inclusive `[beg, end_inclusive]`.
pub fn reg2bins_into(beg: u64, end_inclusive: u64, min_shift: u8, depth: u8, out: &mut Vec<u32>) {
    let top_shift = u32::from(min_shift) + 3 * u32::from(depth);
    let max_coord = (1_u64 << top_shift) - 1;
    if beg > max_coord {
        return;
    }
    let beg_c = beg;
    let end_c = end_inclusive.min(max_coord);

    let mut t = 0_u32;
    let mut s = top_shift;
    for lvl in 0..=depth {
        #[expect(
            clippy::cast_possible_truncation,
            reason = "coordinates <= max_coord guarantee shifted bin offset fits in u32"
        )]
        let first = t + ((beg_c >> s) as u32);
        #[expect(
            clippy::cast_possible_truncation,
            reason = "coordinates <= max_coord guarantee shifted bin offset fits in u32"
        )]
        let last = t + ((end_c >> s) as u32);
        out.extend(first..=last);
        if lvl < depth {
            t = (t << 3) + 1;
            s -= 3;
        }
    }
}

fn min_offset_for_start(ridx: &RefIndex, start0: u64, min_shift: u8, depth: u8) -> VirtualOffset {
    if ridx.linear_intervals.is_empty() {
        return csi_min_offset(ridx, start0, min_shift, depth);
    }
    usize::try_from(start0 >> u32::from(min_shift))
        .ok()
        .and_then(|tile| ridx.linear_intervals.get(tile).copied())
        .unwrap_or(VirtualOffset(0))
}

fn csi_min_offset(ridx: &RefIndex, start0: u64, min_shift: u8, depth: u8) -> VirtualOffset {
    let top_shift = u32::from(min_shift) + 3 * u32::from(depth);
    if start0 >= (1_u64 << top_shift) {
        return VirtualOffset(0);
    }
    let mut bin = reg2bin(start0, start0 + 1, min_shift, depth);
    loop {
        if let Some(entry) = ridx.bins.get(&bin) {
            return entry.loffset;
        }
        if bin == 0 {
            return VirtualOffset(0);
        }
        bin = (bin - 1) >> 3;
    }
}

/// Start of the first record known to lie wholly past `end`'s tile: the next occupied bin to the
/// right, going up to the parent at each first child (`htslib`'s `max_off`). Records are sorted by
/// start, so all that start before `end` precede it.
fn offset_past_end(ridx: &RefIndex, end: u64, min_shift: u8, depth: u8) -> VirtualOffset {
    let none = VirtualOffset(u64::MAX);
    let next = ((end.saturating_sub(1) >> min_shift) + 1) << min_shift;
    if next >= 1_u64 << (u32::from(min_shift) + 3 * u32::from(depth)) {
        return none;
    }
    let mut bin = reg2bin(next, next + 1, min_shift, depth);
    loop {
        while bin % 8 == 1 {
            bin = (bin - 1) >> 3;
        }
        if bin == 0 {
            return none;
        }
        let entry = ridx.bins.get(&bin);
        if let Some(beg) = entry.and_then(|e| e.chunks.iter().map(|c| c.0).min()) {
            return beg;
        }
        bin += 1;
    }
}

fn coalesce_chunks(
    mut chunks: Vec<(VirtualOffset, VirtualOffset)>,
    max_gap_bytes: u64,
) -> Vec<(VirtualOffset, VirtualOffset)> {
    if chunks.len() <= 1 {
        return chunks;
    }
    chunks.sort_unstable();
    let mut merged: Vec<(VirtualOffset, VirtualOffset)> = Vec::with_capacity(chunks.len());
    for (beg, end) in chunks {
        if let Some((_, prev_end)) = merged.last_mut()
            && (beg <= *prev_end
                || beg.block_offset().saturating_sub(prev_end.block_offset()) <= max_gap_bytes)
        {
            if end > *prev_end {
                *prev_end = end;
            }
            continue;
        }
        merged.push((beg, end));
    }
    merged
}

/// The index a `BAM` is read with.
pub(crate) struct UsableIndex {
    pub(crate) index: BamIndex,
    pub(crate) path: PathBuf,
    /// Names the damaged files passed over, and the one used.
    pub(crate) note: Option<String>,
}

/// The first of [`BamIndex::open_for_bam`]'s files that can be read.
pub(crate) fn usable_index(bam: &Path) -> Result<UsableIndex, IoError> {
    let mut damaged: Vec<String> = Vec::new();
    for path in existing_indexes(bam) {
        match BamIndex::open(&path) {
            Ok(index) => {
                let used = path.display();
                let note = (!damaged.is_empty()).then(|| {
                    let bad = damaged.join("; ");
                    format!("{bad}; used '{used}' instead. {REINDEX}")
                });
                return Ok(UsableIndex { index, path, note });
            }
            Err(e) => damaged.push(damage(&path, e)?),
        }
    }
    if damaged.is_empty() {
        return Err(IoError::MissingIndex(bam.display().to_string()));
    }
    let bad = damaged.join("; ");
    Err(IoError::InvalidIndex(format!("{bad}. {REINDEX}")))
}

/// A warning when an index lists `listed` contigs and its `BAM` `have`: reads can be missed.
pub(crate) fn contig_note(path: &Path, (listed, have): (usize, usize)) -> Option<String> {
    let p = path.display();
    (listed != have).then(|| format!("'{p}' lists {listed} contigs, the BAM {have}: it may be of another file, and reads can be missing. {REINDEX}"))
}

const REINDEX: &str = "Index the BAM again (samtools index)";

/// What is wrong with the content of the index at `path`, by the error `e` of reading it; any
/// other error is handed back.
fn damage(path: &Path, e: IoError) -> Result<String, IoError> {
    use std::io::ErrorKind::{InvalidData, InvalidInput, UnexpectedEof};
    let why = match e {
        IoError::InvalidIndex(why) => why,
        IoError::Io(io) if matches!(io.kind(), InvalidData | InvalidInput | UnexpectedEof) => {
            io.to_string()
        }
        IoError::InvalidBgzf(_) => e.to_string(),
        e => return Err(e),
    };
    let path = path.display();
    Ok(format!("'{path}' is damaged or incomplete ({why})"))
}

/// The index file `bam` is read with, if any can be.
pub(crate) fn index_path(bam: &Path) -> Option<PathBuf> {
    let mut found = existing_indexes(bam);
    if found.len() < 2 {
        return found.pop();
    }
    usable_index(bam).ok().map(|u| u.path)
}

pub(crate) fn existing_indexes(bam: &Path) -> Vec<PathBuf> {
    let mut found: Vec<PathBuf> = candidate_index_paths(bam).into();
    found.retain(|p| p.is_file());
    found.dedup();
    found
}

fn candidate_index_paths(bam: &Path) -> [PathBuf; 4] {
    let mut bam_bai = bam.as_os_str().to_os_string();
    bam_bai.push(".bai");
    let mut bam_csi = bam.as_os_str().to_os_string();
    bam_csi.push(".csi");
    [
        PathBuf::from(bam_bai),
        bam.with_extension("bai"),
        PathBuf::from(bam_csi),
        bam.with_extension("csi"),
    ]
}

fn parse_bai_ref<R: Read>(reader: &mut R) -> Result<RefIndex, IoError> {
    let n_bin = read_nonneg_count(reader, "BAI n_bin")?;
    let mut bins = FxHashMap::default();
    bins.reserve(n_bin.min(MAX_PREALLOC));
    let mut metadata = None;
    for _ in 0..n_bin {
        let bin_id = read_u32_le(reader)?;
        let n_chunk = read_nonneg_count(reader, "BAI n_chunk")?;
        if bin_id == BAI_PSEUDO_BIN && n_chunk == 2 {
            metadata = Some(read_pseudo_metadata(reader)?);
        } else {
            let chunks = read_chunk_vec(reader, n_chunk)?;
            if bin_id != BAI_PSEUDO_BIN {
                bins.entry(bin_id)
                    .or_insert_with(|| BinEntry {
                        loffset: VirtualOffset(0),
                        chunks: Vec::new(),
                    })
                    .chunks
                    .extend(chunks);
            }
        }
    }
    let n_intv = read_nonneg_count(reader, "BAI n_intv")?;
    let mut linear_intervals = Vec::with_capacity(n_intv.min(MAX_PREALLOC));
    for _ in 0..n_intv {
        linear_intervals.push(VirtualOffset(read_u64_le(reader)?));
    }
    Ok(RefIndex {
        bins,
        linear_intervals,
        metadata,
    })
}

fn parse_csi_ref<R: Read>(reader: &mut R, pseudo_bin: u32) -> Result<RefIndex, IoError> {
    let n_bin = read_nonneg_count(reader, "CSI n_bin")?;
    let mut bins = FxHashMap::default();
    bins.reserve(n_bin.min(MAX_PREALLOC));
    let mut metadata = None;
    for _ in 0..n_bin {
        let bin_id = read_u32_le(reader)?;
        let loffset = VirtualOffset(read_u64_le(reader)?);
        let n_chunk = read_nonneg_count(reader, "CSI n_chunk")?;
        if bin_id == pseudo_bin && n_chunk == 2 {
            metadata = Some(read_pseudo_metadata(reader)?);
        } else {
            let chunks = read_chunk_vec(reader, n_chunk)?;
            if bin_id != pseudo_bin {
                let entry = bins.entry(bin_id).or_insert_with(|| BinEntry {
                    loffset,
                    chunks: Vec::new(),
                });
                entry.loffset = entry.loffset.min(loffset);
                entry.chunks.extend(chunks);
            }
        }
    }
    Ok(RefIndex {
        bins,
        linear_intervals: Vec::new(),
        metadata,
    })
}

fn read_pseudo_metadata<R: Read>(reader: &mut R) -> Result<RefMetadata, IoError> {
    let unmapped_begin = VirtualOffset(read_u64_le(reader)?);
    let unmapped_end = VirtualOffset(read_u64_le(reader)?);
    let mapped_count = read_u64_le(reader)?;
    let unmapped_count = read_u64_le(reader)?;
    Ok(RefMetadata {
        unmapped_begin,
        unmapped_end,
        mapped_count,
        unmapped_count,
    })
}

fn read_chunk_vec<R: Read>(
    reader: &mut R,
    n_chunk: usize,
) -> Result<Vec<(VirtualOffset, VirtualOffset)>, IoError> {
    let mut chunks = Vec::with_capacity(n_chunk.min(MAX_PREALLOC));
    for _ in 0..n_chunk {
        let beg = VirtualOffset(read_u64_le(reader)?);
        let end = VirtualOffset(read_u64_le(reader)?);
        chunks.push((beg, end));
    }
    Ok(chunks)
}

fn read_i32_le<R: Read>(reader: &mut R) -> Result<i32, IoError> {
    let mut b = [0_u8; 4];
    reader
        .read_exact(&mut b)
        .map_err(|e| IoError::InvalidIndex(format!("unexpected index EOF reading i32: {e}")))?;
    Ok(i32::from_le_bytes(b))
}

fn read_u32_le<R: Read>(reader: &mut R) -> Result<u32, IoError> {
    let mut b = [0_u8; 4];
    reader
        .read_exact(&mut b)
        .map_err(|e| IoError::InvalidIndex(format!("unexpected index EOF reading u32: {e}")))?;
    Ok(u32::from_le_bytes(b))
}

fn read_u64_le<R: Read>(reader: &mut R) -> Result<u64, IoError> {
    let mut b = [0_u8; 8];
    reader
        .read_exact(&mut b)
        .map_err(|e| IoError::InvalidIndex(format!("unexpected index EOF reading u64: {e}")))?;
    Ok(u64::from_le_bytes(b))
}

fn read_nonneg_count<R: Read>(reader: &mut R, label: &str) -> Result<usize, IoError> {
    let val = read_i32_le(reader)?;
    usize::try_from(val)
        .ok()
        .filter(|&n| n <= crate::MAX_INDEX_COUNT)
        .ok_or_else(|| IoError::InvalidIndex(format!("invalid count {val} for {label}")))
}

fn read_optional_u64_eof<R: Read>(reader: &mut R) -> Result<Option<u64>, IoError> {
    let mut buf = [0_u8; 8];
    match crate::bgzf::read_full_or_eof(reader, &mut buf)? {
        0 => Ok(None),
        8 => Ok(Some(u64::from_le_bytes(buf))),
        got => Err(IoError::InvalidIndex(format!(
            "truncated trailing n_no_coor ({got} bytes)"
        ))),
    }
}

#[cfg(test)]
#[path = "bai_tests.rs"]
mod tests;
