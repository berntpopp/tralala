//! Indexed `FASTA` (`.fai`) parsing, and lock-free `pread` slicing.

use std::fs::File;
use std::io::{BufRead, BufReader};
use std::os::unix::fs::FileExt;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, OnceLock};

use rustc_hash::FxHashMap;
use tralala_core::seq::normalize_base;

use crate::error::IoError;

/// Single contig entry parsed from a `.fai` index line.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FaiRecord {
    /// Reference contig name (`SN`).
    pub name: String,
    /// Total contig sequence length in bases.
    pub len: u64,
    /// Byte offset of the first sequence base in the `FASTA` file.
    pub offset: u64,
    /// Number of sequence bases per full `FASTA` line.
    pub line_bases: u64,
    /// Total bytes per full `FASTA` line (including `\n` or `\r\n`).
    pub line_bytes: u64,
}

/// In-memory `.fai` index preserving exact reference contig order.
#[derive(Debug, Clone)]
pub struct CachedFai {
    records: Vec<FaiRecord>,
    names: Vec<String>,
    by_name: FxHashMap<String, usize>,
}

impl CachedFai {
    /// Parses a `.fai` index from any buffered reader.
    pub fn from_reader<R: BufRead>(reader: R) -> Result<Self, IoError> {
        let mut records = Vec::new();
        let mut names = Vec::new();
        let mut by_name = FxHashMap::default();

        for (line_idx, raw_line) in reader.lines().enumerate() {
            let line = raw_line?;
            let trimmed = line.trim_end_matches(['\r', '\n']);
            if trimmed.is_empty() {
                continue;
            }
            let rec = parse_fai_line(trimmed, line_idx + 1)?;
            if by_name.contains_key(&rec.name) {
                return Err(IoError::InvalidFasta(format!(
                    "duplicate contig '{}' in FAI line {}",
                    rec.name,
                    line_idx + 1
                )));
            }
            let idx = records.len();
            by_name.insert(rec.name.clone(), idx);
            names.push(rec.name.clone());
            records.push(rec);
        }

        if records.is_empty() {
            return Err(IoError::InvalidFasta("empty FAI index".to_owned()));
        }
        Ok(Self {
            records,
            names,
            by_name,
        })
    }

    /// Parses a `.fai` index from an in-memory byte slice.
    pub fn from_bytes(bytes: &[u8]) -> Result<Self, IoError> {
        Self::from_reader(std::io::Cursor::new(bytes))
    }

    /// Opens and parses a `.fai` file from disk.
    pub fn from_path(path: impl AsRef<Path>) -> Result<Self, IoError> {
        let file = File::open(path.as_ref())?;
        Self::from_reader(BufReader::new(file))
    }

    /// Returns contig names in exact `.fai` appearance order.
    #[inline]
    #[must_use]
    pub fn contig_names(&self) -> &[String] {
        &self.names
    }

    /// Returns the length in bases of `name`, if present.
    #[inline]
    #[must_use]
    pub fn contig_len(&self, name: &str) -> Option<u64> {
        let &idx = self.by_name.get(name)?;
        Some(self.records[idx].len)
    }

    /// Returns the 0-based `.fai` contig index of `name`, if present.
    #[inline]
    #[must_use]
    pub fn contig_index(&self, name: &str) -> Option<usize> {
        self.by_name.get(name).copied()
    }

    /// Looks up the full [`FaiRecord`] for `name`.
    #[inline]
    #[must_use]
    pub fn record(&self, name: &str) -> Option<&FaiRecord> {
        let &idx = self.by_name.get(name)?;
        self.records.get(idx)
    }

    /// Returns the 0-based index of `name` in [`Self::records`].
    #[inline]
    pub(crate) fn index_of(&self, name: &str) -> Option<usize> {
        self.by_name.get(name).copied()
    }

    /// Returns all [`FaiRecord`] entries in `.fai` order.
    #[inline]
    #[must_use]
    pub fn records(&self) -> &[FaiRecord] {
        &self.records
    }

    /// Number of indexed contigs.
    #[inline]
    #[must_use]
    pub const fn len(&self) -> usize {
        self.records.len()
    }

    /// Returns `true` if no contigs are present.
    #[inline]
    #[must_use]
    pub const fn is_empty(&self) -> bool {
        self.records.is_empty()
    }
}

fn next_u64_col<'a>(
    cols: &mut impl Iterator<Item = &'a str>,
    field_name: &str,
    line_no: usize,
) -> Result<u64, IoError> {
    let col = cols.next().ok_or_else(|| {
        IoError::InvalidFasta(format!("missing {field_name} at FAI line {line_no}"))
    })?;
    col.parse::<u64>().map_err(|_| {
        IoError::InvalidFasta(format!(
            "invalid {field_name} '{col}' at FAI line {line_no}"
        ))
    })
}

fn parse_fai_line(line: &str, line_no: usize) -> Result<FaiRecord, IoError> {
    let mut cols = line.split('\t');
    let name = cols
        .next()
        .filter(|s| !s.is_empty())
        .ok_or_else(|| IoError::InvalidFasta(format!("missing contig name at FAI line {line_no}")))?
        .to_owned();
    let len = next_u64_col(&mut cols, "len", line_no)?;
    let offset = next_u64_col(&mut cols, "offset", line_no)?;
    let line_bases = next_u64_col(&mut cols, "line_bases", line_no)?;
    let line_bytes = next_u64_col(&mut cols, "line_bytes", line_no)?;
    if cols.next().is_some() {
        return Err(IoError::InvalidFasta(format!(
            "unexpected extra columns at FAI line {line_no}"
        )));
    }
    if len > 0 && (line_bases == 0 || line_bytes <= line_bases) {
        return Err(IoError::InvalidFasta(format!(
            "invalid line geometry line_bases={line_bases}, line_bytes={line_bytes} at FAI line {line_no}"
        )));
    }
    Ok(FaiRecord {
        name,
        len,
        offset,
        line_bases,
        line_bytes,
    })
}

/// Thread-safe indexed `FASTA` reader backed by `pread` (`FileExt::read_exact_at`).
#[derive(Debug)]
pub struct IndexedFasta {
    file: File,
    fai: CachedFai,
    /// Contigs whose `.fai` offset has been verified to follow a `>` header line.
    checked: Vec<AtomicBool>,
    /// `harvest/par_copy.rs`: whether chrY has its `PAR1` and `PAR2`, looked up once each.
    pub(crate) y_par_copy: [OnceLock<bool>; 2],
}

impl IndexedFasta {
    /// Opens `<fasta_path>` along with `<fasta_path>.fai`.
    pub fn open(fasta_path: impl AsRef<Path>) -> Result<Self, IoError> {
        let fasta_ref = fasta_path.as_ref();
        let mut fai_os = fasta_ref.as_os_str().to_os_string();
        fai_os.push(".fai");
        Self::open_with_fai(fasta_ref, PathBuf::from(fai_os))
    }

    /// Opens `<fasta_path>` with an explicit `<fai_path>`.
    pub fn open_with_fai(
        fasta_path: impl AsRef<Path>,
        fai_path: impl AsRef<Path>,
    ) -> Result<Self, IoError> {
        let fai = CachedFai::from_path(fai_path)?;
        let file = File::open(fasta_path.as_ref())?;
        let mut magic = [0_u8; 2];
        if file.read_at(&mut magic, 0)? == 2 && magic == [0x1f, 0x8b] {
            return Err(IoError::InvalidFasta(
                "bgzipped/gzipped FASTA is not directly indexable without .gzi; please pass uncompressed .fa"
                    .to_owned(),
            ));
        }
        let checked = (0..fai.len()).map(|_| AtomicBool::new(false)).collect();
        Ok(Self {
            file,
            fai,
            checked,
            y_par_copy: Default::default(),
        })
    }

    /// Validates contig `idx`'s `.fai` offset once on first access (avoids `N_contigs` startup
    /// `pread`s on cold filesystems).
    fn ensure_checked(&self, idx: usize) -> Result<&FaiRecord, IoError> {
        let rec = &self.fai.records()[idx];
        if !self.checked[idx].load(Ordering::Relaxed) {
            check_offset_follows_header(&self.file, rec)?;
            self.checked[idx].store(true, Ordering::Relaxed);
        }
        Ok(rec)
    }

    /// Borrows the cached `.fai` index.
    #[inline]
    #[must_use]
    pub const fn fai(&self) -> &CachedFai {
        &self.fai
    }

    /// Returns contig names in exact `.fai` order.
    #[inline]
    #[must_use]
    pub fn contig_names(&self) -> &[String] {
        self.fai.contig_names()
    }

    /// Returns the length of `name` in bases, if present.
    #[inline]
    #[must_use]
    pub fn contig_len(&self, name: &str) -> Option<u64> {
        self.fai.contig_len(name)
    }

    /// Fetches `[start0, end)` (clamping `end` to contig length), strips newlines, and
    /// uppercase-normalizes every base via [`normalize_base`].
    pub fn fetch_slice(&self, chrom: &str, start0: u64, end: u64) -> Result<Vec<u8>, IoError> {
        let idx = self
            .fai
            .index_of(chrom)
            .ok_or_else(|| IoError::MissingContig(chrom.to_owned()))?;
        self.fetch_slice_by_idx(idx, start0, end)
    }

    /// Fetches `[start0, end)` on `.fai` contig `idx` as uppercase-normalized bases.
    pub fn fetch_slice_by_idx(
        &self,
        idx: usize,
        start0: u64,
        end: u64,
    ) -> Result<Vec<u8>, IoError> {
        let rec = self.ensure_checked(idx)?;
        if start0 > end || start0 > rec.len {
            return Err(IoError::RangeOutOfBounds {
                contig: rec.name.clone(),
                start0,
                end,
                contig_len: rec.len,
            });
        }
        let clamped_end = end.min(rec.len);
        if start0 == clamped_end {
            return Ok(Vec::new());
        }
        read_fai_slice(&self.file, rec, start0, clamped_end)
    }

    /// Fetches `[start0, end)` on `.fai` contig `idx` into a shared, uppercase-normalized slab.
    pub fn fetch_shared_slice_by_idx(
        &self,
        idx: usize,
        start0: u64,
        end: u64,
    ) -> Result<Arc<[u8]>, IoError> {
        self.fetch_slice_by_idx(idx, start0, end).map(Arc::from)
    }

    /// Fetches `[start0, end)` on `chrom` into a shared, uppercase-normalized slab.
    pub fn fetch_shared_slice(
        &self,
        chrom: &str,
        start0: u64,
        end: u64,
    ) -> Result<Arc<[u8]>, IoError> {
        self.fetch_slice(chrom, start0, end).map(Arc::from)
    }

    /// Lock-free `pread` of exact raw bases `[start0, start0 + len)` on `chrom` (preserving case
    /// for `CRAM` reference `MD5` and reconstruction; fails if out of bounds).
    #[cfg(feature = "cram")]
    pub(crate) fn fetch_raw_window(
        &self,
        chrom: &str,
        start0: u64,
        len: u64,
    ) -> std::io::Result<Vec<u8>> {
        use std::io::{Error, ErrorKind};
        let idx = self.fai.index_of(chrom).ok_or_else(|| {
            Error::new(
                ErrorKind::InvalidInput,
                format!("invalid reference sequence name: {chrom}"),
            )
        })?;
        let rec = self
            .ensure_checked(idx)
            .map_err(|e| Error::new(ErrorKind::InvalidData, e.to_string()))?;
        let Some(end) = start0.checked_add(len).filter(|&e| e <= rec.len) else {
            return Err(Error::from(ErrorKind::InvalidData));
        };
        if len == 0 {
            return Ok(Vec::new());
        }
        let invalid = || Error::from(ErrorKind::InvalidData);
        let expected_len = usize::try_from(len).map_err(|_| invalid())?;
        let byte_start = fai_byte_offset(rec, start0).map_err(|_| invalid())?;
        let byte_last = fai_byte_offset(rec, end - 1).map_err(|_| invalid())?;
        let raw_len = usize::try_from(byte_last - byte_start + 1).map_err(|_| invalid())?;
        let mut raw = vec![0_u8; raw_len];
        self.file.read_exact_at(&mut raw, byte_start)?;
        raw.retain(|&b| b != b'\n' && b != b'\r');
        if raw.len() != expected_len {
            return Err(invalid());
        }
        Ok(raw)
    }
}

#[expect(
    clippy::integer_division,
    reason = "exact FAI coordinate-to-line/column integer arithmetic"
)]
fn fai_byte_offset(rec: &FaiRecord, pos0: u64) -> Result<u64, IoError> {
    let line_idx = pos0 / rec.line_bases;
    let col_idx = pos0 % rec.line_bases;
    line_idx
        .checked_mul(rec.line_bytes)
        .and_then(|v| v.checked_add(rec.offset))
        .and_then(|v| v.checked_add(col_idx))
        .ok_or_else(|| IoError::InvalidFasta("FAI byte offset overflow".to_owned()))
}

/// Header lines longer than this are not checked (see `check_offset_follows_header`).
const MAX_CHECKED_HEADER_BYTES: u64 = 1024;

/// A stale `.fai` (`FASTA` edited after indexing) shows as an offset that does not start the
/// line right after a `>name` header line.
fn check_offset_follows_header(file: &File, rec: &FaiRecord) -> Result<(), IoError> {
    let stale = || {
        IoError::InvalidFasta(format!(
            "FAI offset {} for '{}' does not follow a '>' header line: stale .fai? (re-run samtools faidx)",
            rec.offset, rec.name
        ))
    };
    let win_start = rec.offset.saturating_sub(MAX_CHECKED_HEADER_BYTES);
    let mut buf = vec![0_u8; usize::try_from(rec.offset - win_start).map_err(|_| stale())?];
    file.read_exact_at(&mut buf, win_start)
        .map_err(|_| stale())?;
    let Some((&b'\n', before)) = buf.split_last() else {
        return Err(stale());
    };
    let line_start = match before.iter().rposition(|&b| b == b'\n') {
        Some(i) => i + 1,
        None if win_start == 0 => 0,
        // ponytail: header line longer than the window; accept unchecked.
        None => return Ok(()),
    };
    if before.get(line_start) == Some(&b'>') {
        Ok(())
    } else {
        Err(stale())
    }
}

fn read_fai_slice(
    file: &File,
    rec: &FaiRecord,
    start0: u64,
    clamped_end: u64,
) -> Result<Vec<u8>, IoError> {
    let expected_len = usize::try_from(clamped_end - start0)
        .map_err(|_| IoError::InvalidFasta("requested slice exceeds usize".to_owned()))?;
    let byte_start = fai_byte_offset(rec, start0)?;
    let byte_last = fai_byte_offset(rec, clamped_end - 1)?;
    let raw_len = usize::try_from(byte_last - byte_start + 1)
        .map_err(|_| IoError::InvalidFasta("raw FASTA span exceeds usize".to_owned()))?;

    let mut raw = vec![0_u8; raw_len];
    file.read_exact_at(&mut raw, byte_start)?;

    let mut out = Vec::with_capacity(expected_len);
    for &b in &raw {
        if b == b'>' {
            return Err(IoError::InvalidFasta(format!(
                "slice [{start0}, {clamped_end}) of '{}' runs into a '>' header: stale .fai?",
                rec.name
            )));
        }
        if b != b'\n' && b != b'\r' {
            out.push(normalize_base(b));
        }
    }
    if out.len() != expected_len {
        return Err(IoError::InvalidFasta(format!(
            "expected {expected_len} bases on '{}', decoded {}",
            rec.name,
            out.len()
        )));
    }
    Ok(out)
}

/// Maximum genomic span (in bases) coalesced into one shared `FASTA` contig slab (`4 MiB`).
pub const FASTA_SLAB_MAX_BP: u64 = 4 << 20;

/// Maximum inter-window gap (in bases) bridged when coalescing a shared `FASTA` slab (`128 KiB`).
pub const FASTA_SLAB_MERGE_GAP_BP: u64 = 128 << 10;

/// Coalesced `FASTA` slab covering one or more locus windows on a single contig.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FastaSlabPlan {
    /// 0-based `.fai` contig index.
    pub contig_idx: usize,
    /// 0-based inclusive slab start coordinate.
    pub start0: u64,
    /// 0-based exclusive slab end coordinate.
    pub end0: u64,
    /// `(caller_idx, win_start0, win_end0)` members sliced out of this slab.
    pub members: Vec<(usize, u64, u64)>,
}

/// Sorts `(caller_idx, contig_idx, win_start0, win_end0)` requests by `(contig_idx, win_start0)`
/// and coalesces overlapping or nearby windows into `<= FASTA_SLAB_MAX_BP` contig slabs.
#[must_use]
pub fn plan_fasta_slabs(requests: &[(usize, usize, u64, u64)]) -> Vec<FastaSlabPlan> {
    if requests.is_empty() {
        return Vec::new();
    }
    let mut sorted = requests.to_vec();
    sorted.sort_unstable_by_key(|&(caller_idx, cid, s, e)| (cid, s, e, caller_idx));
    let mut slabs: Vec<FastaSlabPlan> = Vec::new();
    for (caller_idx, cid, s, e) in sorted {
        let can_merge = slabs.last().is_some_and(|cur| {
            cur.contig_idx == cid
                && s <= cur.end0.saturating_add(FASTA_SLAB_MERGE_GAP_BP)
                && e.max(cur.end0).saturating_sub(cur.start0) <= FASTA_SLAB_MAX_BP
        });
        if can_merge && let Some(cur) = slabs.last_mut() {
            cur.end0 = cur.end0.max(e);
            cur.members.push((caller_idx, s, e));
        } else {
            slabs.push(FastaSlabPlan {
                contig_idx: cid,
                start0: s,
                end0: e,
                members: vec![(caller_idx, s, e)],
            });
        }
    }
    slabs
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cached_fai_preserves_exact_contig_order_and_rejects_malformed_lines() {
        let fai_text = b"chr18\t80373285\t7\t60\t61\nchr4\t190214555\t81712850\t60\t61\nchrX\t156040895\t275097655\t60\t61\n";
        let fai = CachedFai::from_bytes(fai_text).unwrap();
        assert_eq!(fai.len(), 3);
        assert!(!fai.is_empty());
        assert_eq!(fai.contig_names(), &["chr18", "chr4", "chrX"]);
        assert_eq!(fai.contig_len("chr4"), Some(190_214_555));
        assert_eq!(fai.contig_index("chrX"), Some(2));
        assert_eq!(fai.contig_len("chrM"), None);

        let dup_fai = b"chr1\t100\t6\t50\t51\nchr1\t200\t114\t50\t51\n";
        assert!(CachedFai::from_bytes(dup_fai).is_err());
        let bad_geom = b"chr1\t100\t6\t50\t50\n";
        assert!(CachedFai::from_bytes(bad_geom).is_err());
    }
}
