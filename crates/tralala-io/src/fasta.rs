//! Indexed `FASTA` (`.fai`) parsing, lock-free `pread` slicing, and reference motif-sink scanning.

use std::fs::File;
use std::io::{BufRead, BufReader};
use std::os::unix::fs::FileExt;
use std::path::{Path, PathBuf};

use rayon::prelude::*;
use rustc_hash::FxHashMap;
use tralala_core::error::CoreError;
use tralala_core::num::u64_to_f64;
use tralala_core::seq::{BitSeq, base_to_2bit, canonical_motif, normalize_base, revcomp_bytes};

use crate::error::IoError;

/// Minimum repeat-base fraction required to classify a reference tract as a motif sink.
pub const MIN_SINK_PURITY: f64 = 0.90;

const SCAN_CHUNK_BP: u64 = 4 * 1024 * 1024;
const SCAN_OVERLAP_BP: u64 = 64 * 1024;
const MAX_INTERRUPTION_GAP_BP: usize = 16;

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

/// Pure or near-pure reference tandem repeat tract (`MAPQ=0` alignment sink).
#[derive(Debug, Clone, PartialEq)]
pub struct MotifSinkRegion {
    /// Reference chromosome / contig name.
    pub chrom: String,
    /// 0-based inclusive start coordinate.
    pub start0: u64,
    /// 0-based exclusive end coordinate.
    pub end: u64,
    /// Canonical motif in uppercase `ACGT`.
    pub canonical_motif: Vec<u8>,
    /// Fraction of repeat-covered bases across `[start0, end)`.
    pub purity: f64,
}

impl MotifSinkRegion {
    /// Span length `end - start0` in base pairs.
    #[inline]
    #[must_use]
    pub const fn len_bp(&self) -> u64 {
        self.end.saturating_sub(self.start0)
    }
}

/// Thread-safe indexed `FASTA` reader backed by `pread` (`FileExt::read_exact_at`).
#[derive(Debug)]
pub struct IndexedFasta {
    file: File,
    fai: CachedFai,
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
        Ok(Self { file, fai })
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
        let rec = self
            .fai
            .record(chrom)
            .ok_or_else(|| IoError::MissingContig(chrom.to_owned()))?;
        if start0 > end || start0 > rec.len {
            return Err(IoError::RangeOutOfBounds {
                contig: chrom.to_owned(),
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

    /// Scans all indexed contigs in parallel for pure/near-pure tandem repeat tracts
    /// (`>= min_tract_bp`, purity `>= 0.90`) matching any of `canonical_motifs`.
    pub fn scan_motif_sinks(
        &self,
        canonical_motifs: &[Vec<u8>],
        min_tract_bp: usize,
    ) -> Result<Vec<MotifSinkRegion>, IoError> {
        if min_tract_bp == 0 {
            return Err(IoError::InvalidFasta(
                "min_tract_bp must be at least 1".to_owned(),
            ));
        }
        if canonical_motifs.is_empty() {
            return Ok(Vec::new());
        }
        let prepared = prepare_motifs(canonical_motifs)?;
        let per_contig: Result<Vec<Vec<MotifSinkRegion>>, IoError> = self
            .fai
            .records()
            .par_iter()
            .map(|rec| self.scan_contig_sinks(rec, &prepared, min_tract_bp))
            .collect();
        Ok(per_contig?.into_iter().flatten().collect())
    }

    fn scan_contig_sinks(
        &self,
        rec: &FaiRecord,
        motifs: &[PreparedMotif],
        min_tract_bp: usize,
    ) -> Result<Vec<MotifSinkRegion>, IoError> {
        if rec.len < min_tract_bp as u64 {
            return Ok(Vec::new());
        }
        let mut all_hits = Vec::new();
        let step = SCAN_CHUNK_BP - SCAN_OVERLAP_BP;
        let mut chunk_start = 0_u64;
        while chunk_start < rec.len {
            let chunk_end = (chunk_start + SCAN_CHUNK_BP).min(rec.len);
            let seq = read_fai_slice(&self.file, rec, chunk_start, chunk_end)?;
            let ctx = SinkScanCtx {
                chrom: &rec.name,
                chunk_start0: chunk_start,
                min_tract_bp,
                period: 1,
            };
            for pm in motifs {
                scan_slice_for_motif(&ctx, &seq, pm, &mut all_hits);
            }
            if chunk_end == rec.len {
                break;
            }
            chunk_start += step;
        }
        Ok(coalesce_sink_hits(all_hits))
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

#[derive(Debug, Clone)]
struct RotationSet {
    period: usize,
    kmer_codes: Vec<u64>,
    raw_rots: Vec<Vec<u8>>,
}

#[derive(Debug, Clone)]
struct PreparedMotif {
    canon: Vec<u8>,
    fwd: RotationSet,
    rev: Option<RotationSet>,
}

fn build_rotation_set(motif: &[u8]) -> RotationSet {
    let period = motif.len();
    let mut raw_rots = Vec::with_capacity(period);
    let mut kmer_codes = Vec::new();
    for r in 0..period {
        let mut rot = Vec::with_capacity(period);
        rot.extend_from_slice(&motif[r..]);
        rot.extend_from_slice(&motif[..r]);
        if !raw_rots.contains(&rot) {
            if period <= 32 {
                let mut code = 0_u64;
                for &b in &rot {
                    code = (code << 2) | u64::from(base_to_2bit(b).unwrap_or(0));
                }
                kmer_codes.push(code);
            }
            raw_rots.push(rot);
        }
    }
    RotationSet {
        period,
        kmer_codes,
        raw_rots,
    }
}

fn prepare_motifs(raw_motifs: &[Vec<u8>]) -> Result<Vec<PreparedMotif>, IoError> {
    let mut canons: Vec<Vec<u8>> = Vec::with_capacity(raw_motifs.len());
    for raw in raw_motifs {
        let canon = canonical_motif(raw);
        if canon.is_empty() || canon.iter().any(|&b| base_to_2bit(b).is_none()) {
            return Err(IoError::Core(CoreError::InvalidSequence(
                "motif sink scanner requires non-empty unambiguous ACGT motifs".to_owned(),
            )));
        }
        if !canons.contains(&canon) {
            canons.push(canon);
        }
    }
    canons.sort();
    Ok(canons
        .into_iter()
        .map(|canon| {
            let fwd = build_rotation_set(&canon);
            let rc = revcomp_bytes(&canon);
            let rev = (!fwd.raw_rots.contains(&rc)).then(|| build_rotation_set(&rc));
            PreparedMotif { canon, fwd, rev }
        })
        .collect())
}

#[derive(Debug, Clone, Copy)]
struct CoveredRun {
    start: usize,
    end: usize,
}

#[derive(Debug, Clone, Copy)]
struct SinkScanCtx<'a> {
    chrom: &'a str,
    chunk_start0: u64,
    min_tract_bp: usize,
    period: usize,
}

fn scan_slice_for_motif(
    ctx: &SinkScanCtx<'_>,
    seq: &[u8],
    pm: &PreparedMotif,
    out: &mut Vec<MotifSinkRegion>,
) {
    let mctx = SinkScanCtx {
        period: pm.fwd.period,
        ..*ctx
    };
    scan_rotation_set(&mctx, seq, &pm.canon, &pm.fwd, out);
    if let Some(rev) = &pm.rev {
        scan_rotation_set(&mctx, seq, &pm.canon, rev, out);
    }
}

fn scan_rotation_set(
    ctx: &SinkScanCtx<'_>,
    seq: &[u8],
    canon: &[u8],
    rots: &RotationSet,
    out: &mut Vec<MotifSinkRegion>,
) {
    if seq.len() < rots.period.max(ctx.min_tract_bp) {
        return;
    }
    let mut cluster: Vec<CoveredRun> = Vec::new();
    let mut push_match = |m_start: usize, m_end: usize, cluster: &mut Vec<CoveredRun>| {
        if let Some(last) = cluster.last_mut() {
            if m_start <= last.end {
                last.end = m_end;
                return;
            }
            if m_start - last.end > MAX_INTERRUPTION_GAP_BP {
                emit_cluster_sinks(ctx, seq, canon, cluster, out);
                cluster.clear();
            }
        }
        cluster.push(CoveredRun {
            start: m_start,
            end: m_end,
        });
    };

    if rots.period <= 32 {
        scan_kmer_rotations(seq, rots, push_match, &mut cluster);
    } else {
        for i in 0..=(seq.len() - rots.period) {
            let win = &seq[i..(i + rots.period)];
            if rots.raw_rots.iter().any(|r| r.as_slice() == win) {
                push_match(i, i + rots.period, &mut cluster);
            }
        }
    }
    if !cluster.is_empty() {
        emit_cluster_sinks(ctx, seq, canon, &cluster, out);
    }
}

fn scan_kmer_rotations(
    seq: &[u8],
    rots: &RotationSet,
    mut push_match: impl FnMut(usize, usize, &mut Vec<CoveredRun>),
    cluster: &mut Vec<CoveredRun>,
) {
    let p = rots.period;
    let mask = if p == 32 {
        u64::MAX
    } else {
        (1_u64 << (2 * p)) - 1
    };
    let mut kmer = 0_u64;
    let mut valid_run = 0_usize;
    for (idx, &b) in seq.iter().enumerate() {
        if let Some(code) = base_to_2bit(b) {
            kmer = ((kmer << 2) | u64::from(code)) & mask;
            valid_run += 1;
            if valid_run >= p && rots.kmer_codes.contains(&kmer) {
                let start = idx + 1 - p;
                push_match(start, idx + 1, cluster);
            }
        } else {
            valid_run = 0;
            kmer = 0;
        }
    }
}

fn has_true_periodicity(slice: &[u8], period: usize) -> bool {
    let bit_seq = BitSeq::from_bases(slice);
    if bit_seq.period_purity(period) < 0.80 {
        return false;
    }
    for div in 1..period {
        if period.is_multiple_of(div) && bit_seq.period_purity(div) >= MIN_SINK_PURITY {
            return false;
        }
    }
    true
}

fn find_farthest_sink_end(
    ctx: &SinkScanCtx<'_>,
    seq: &[u8],
    runs: &[CoveredRun],
    idx: usize,
    candidates: &mut Vec<(usize, usize, u64)>,
) -> Option<(usize, usize, u64)> {
    let min_boundary_run = (2 * ctx.period).min(ctx.min_tract_bp);
    candidates.clear();
    let mut cov_sum = 0_u64;
    for (j, rj) in runs.iter().enumerate().skip(idx) {
        cov_sum += (rj.end - rj.start) as u64;
        if rj.end - rj.start < min_boundary_run {
            continue;
        }
        let span = rj.end - runs[idx].start;
        if span >= ctx.min_tract_bp
            && u64_to_f64(cov_sum) / u64_to_f64(span as u64) >= MIN_SINK_PURITY
        {
            candidates.push((j, span, cov_sum));
        }
    }
    candidates
        .iter()
        .rev()
        .copied()
        .find(|&(j, _, _)| has_true_periodicity(&seq[runs[idx].start..runs[j].end], ctx.period))
}

fn emit_cluster_sinks(
    ctx: &SinkScanCtx<'_>,
    seq: &[u8],
    canon: &[u8],
    runs: &[CoveredRun],
    out: &mut Vec<MotifSinkRegion>,
) {
    let min_boundary_run = (2 * ctx.period).min(ctx.min_tract_bp);
    let mut candidates = Vec::new();
    let mut idx = 0_usize;
    while idx < runs.len() {
        if runs[idx].end - runs[idx].start < min_boundary_run {
            idx += 1;
            continue;
        }
        if let Some((end_j, span, cov)) =
            find_farthest_sink_end(ctx, seq, runs, idx, &mut candidates)
        {
            out.push(MotifSinkRegion {
                chrom: ctx.chrom.to_owned(),
                start0: ctx.chunk_start0 + (runs[idx].start as u64),
                end: chunk_end_coord(ctx.chunk_start0, runs[end_j].end),
                canonical_motif: canon.to_vec(),
                purity: u64_to_f64(cov) / u64_to_f64(span as u64),
            });
            idx = end_j + 1;
        } else {
            idx += 1;
        }
    }
}

#[inline]
const fn chunk_end_coord(chunk_start0: u64, rel_end: usize) -> u64 {
    chunk_start0 + (rel_end as u64)
}

fn coalesce_sink_hits(mut hits: Vec<MotifSinkRegion>) -> Vec<MotifSinkRegion> {
    if hits.len() <= 1 {
        return hits;
    }
    hits.sort_by(|a, b| {
        a.canonical_motif
            .cmp(&b.canonical_motif)
            .then_with(|| a.start0.cmp(&b.start0))
            .then_with(|| b.end.cmp(&a.end))
    });
    let mut merged: Vec<MotifSinkRegion> = Vec::with_capacity(hits.len());
    for hit in hits {
        if let Some(prev) = merged.last_mut()
            && prev.canonical_motif == hit.canonical_motif
            && hit.start0 <= prev.end
        {
            if hit.end > prev.end {
                let prev_cov = prev.purity * u64_to_f64(prev.len_bp());
                let extra_bp = hit.end - prev.end;
                let new_len = hit.end - prev.start0;
                prev.purity =
                    ((prev_cov + hit.purity * u64_to_f64(extra_bp)) / u64_to_f64(new_len)).min(1.0);
                prev.end = hit.end;
            }
            continue;
        }
        merged.push(hit);
    }
    merged.sort_by(|a, b| {
        a.start0
            .cmp(&b.start0)
            .then_with(|| a.end.cmp(&b.end))
            .then_with(|| a.canonical_motif.cmp(&b.canonical_motif))
    });
    merged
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
