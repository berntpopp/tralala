//! Bounded-memory streaming indexer for line-oriented `TRGT` and generic `BED` catalogs (`P5a`).
//!
//! Stores a compact 24-byte `(contig_rank, end_delta, start0, offset, len)` entry per locus
//! (~24 MB for 1M loci instead of ~2.8 GB of compiled `LocusSpec`s), preserving exact `SHA-256`
//! provenance, duplicate-ID validation, `--sex auto` depth probing, and global sort order.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};

use sha2::{Digest, Sha256};
use tralala_core::catalog::{
    ChromClass, Karyotype, LocusSpec, SexInferenceParams, parse_bed_catalog, parse_trgt_catalog,
};
use tralala_core::genotype::GlobalIrrPool;
use tralala_io::fasta::IndexedFasta;
use tralala_io::harvest::{LongReadSession, SinkSweep, resolve_fasta_contig_name};

use super::{
    BatchAccum, BatchEnv, StreamCtx, begin_lr_stream, finish_lr_outputs, locus_sort_key,
    open_lr_session, resolved_batch_size, run_one_chunk, strided_pick,
};
use crate::catalog::SourceFile;
use crate::cli::{CatalogFormat, SexArg};
use crate::emit::CallOutputs;
use crate::provenance::{InputFile, Provenance, RunSources};
use crate::sinks::reference_build;

const READ_COALESCE_GAP_BYTES: u64 = 4_096;
const SEX_PROBE_PER_CLASS: usize = 48;

#[derive(Clone, Copy, Debug)]
struct BedEntry {
    contig_rank: u32,
    end_delta: u32,
    start0: u64,
    offset: u64,
    len: u32,
}

impl BedEntry {
    fn sort_key(self) -> (u32, u64, u64) {
        (self.contig_rank, self.start0.max(1), self.offset)
    }

    fn end(self) -> u64 {
        self.start0.saturating_add(u64::from(self.end_delta))
    }
}

/// Compact indexed handle over a `TRGT` or generic `BED` catalog file.
pub(crate) struct StreamedBedCatalog {
    file: File,
    path: PathBuf,
    format: CatalogFormat,
    source: SourceFile,
    entries: Vec<BedEntry>,
    contig_classes: Vec<ChromClass>,
    chrom_counts: BTreeMap<String, usize>,
    has_sex_chrom: bool,
    total_loci: usize,
    cursor: usize,
}

impl StreamedBedCatalog {
    /// Indexes `path` if it is a line-oriented `TRGT` or generic `BED` catalog.
    /// Returns `Ok(None)` for `Pack`/`Eh`/`.json`/malformed lines so callers use `load_loci`.
    pub(crate) fn try_open(
        path: &Path,
        requested: CatalogFormat,
        fasta: &IndexedFasta,
    ) -> Result<Option<Self>, String> {
        if matches!(requested, CatalogFormat::Pack | CatalogFormat::Eh) {
            return Ok(None);
        }
        let mut file = File::open(path)
            .map_err(|e| format!("failed reading catalog '{}': {e}", path.display()))?;
        let Some(format) = sniff_bed_format(&mut file, path, requested)? else {
            return Ok(None);
        };
        file.seek(SeekFrom::Start(0))
            .map_err(|e| format!("failed seeking catalog '{}': {e}", path.display()))?;
        let Some(mut cat) = scan_bed_file(file, path, format, fasta)? else {
            return Ok(None);
        };
        if !cat
            .entries
            .windows(2)
            .all(|w| w[0].sort_key() <= w[1].sort_key())
        {
            cat.entries.sort_unstable_by_key(|e| e.sort_key());
        }
        Ok(Some(cat))
    }

    pub(crate) fn absent_contigs_note(&self, has_contig: impl Fn(&str) -> bool) -> Option<String> {
        let mut n = 0_usize;
        let mut names = BTreeSet::new();
        for (chrom, &cnt) in &self.chrom_counts {
            if !has_contig(chrom) {
                n += cnt;
                names.insert(chrom.as_str());
            }
        }
        if n == 0 {
            return None;
        }
        let mut shown: Vec<&str> = names.iter().copied().take(5).collect();
        if names.len() > shown.len() {
            shown.push("...");
        }
        Some(format!(
            "{n} of {} loci lie on contigs the alignment header does not list ({}): no reads \
             for them",
            self.total_loci,
            shown.join(", ")
        ))
    }

    pub(crate) fn select_probe_loci(
        &mut self,
        sex_p: &SexInferenceParams,
        need_sex: bool,
    ) -> Result<Vec<LocusSpec>, String> {
        let indices = if need_sex {
            pick_sex_indices(&self.entries, &self.contig_classes, sex_p)
        } else {
            (0..self.entries.len().min(16)).collect()
        };
        if indices.is_empty() {
            return Ok(Vec::new());
        }
        let subset: Vec<BedEntry> = indices.into_iter().map(|i| self.entries[i]).collect();
        self.parse_entries(&subset)
    }

    pub(crate) fn next_batch(
        &mut self,
        batch_size: usize,
        fasta: &IndexedFasta,
    ) -> Result<Option<Vec<LocusSpec>>, String> {
        if self.cursor >= self.entries.len() {
            return Ok(None);
        }
        let mut end = self
            .cursor
            .saturating_add(batch_size.max(1))
            .min(self.entries.len());
        let last_key = (
            self.entries[end - 1].contig_rank,
            self.entries[end - 1].start0.max(1),
        );
        while end < self.entries.len()
            && (
                self.entries[end].contig_rank,
                self.entries[end].start0.max(1),
            ) == last_key
        {
            end += 1;
        }
        let slice = self.entries[self.cursor..end].to_vec();
        self.cursor = end;
        if self.cursor == self.entries.len() {
            self.entries.clear();
            self.entries.shrink_to_fit();
        }
        let mut loci = self.parse_entries(&slice)?;
        loci.sort_by(|a, b| locus_sort_key(a, fasta).cmp(&locus_sort_key(b, fasta)));
        Ok(Some(loci))
    }

    fn parse_entries(&mut self, batch: &[BedEntry]) -> Result<Vec<LocusSpec>, String> {
        let text = read_entries_text(&mut self.file, batch, &self.path)?;
        let res = match self.format {
            CatalogFormat::Trgt => parse_trgt_catalog(&text),
            _ => parse_bed_catalog(&text),
        };
        res.map_err(|e| format!("catalog parse error in '{}': {e}", self.path.display()))
    }
}

fn pick_sex_indices(
    entries: &[BedEntry],
    classes: &[ChromClass],
    sex_p: &SexInferenceParams,
) -> Vec<usize> {
    let (mut auto, mut chr_x) = (Vec::new(), Vec::new());
    for (i, e) in entries.iter().enumerate() {
        let cls = classes
            .get(e.contig_rank as usize)
            .copied()
            .unwrap_or(ChromClass::Autosome);
        match cls {
            ChromClass::Autosome => auto.push(i),
            ChromClass::X if e.start0 >= sex_p.x_par1_end && e.end() <= sex_p.x_par2_start => {
                chr_x.push(i);
            }
            _ => {}
        }
    }
    let mut picked = strided_pick(&auto, SEX_PROBE_PER_CLASS);
    picked.extend(strided_pick(&chr_x, SEX_PROBE_PER_CLASS));
    picked.sort_unstable();
    picked
}

fn sniff_bed_format(
    file: &mut File,
    path: &Path,
    requested: CatalogFormat,
) -> Result<Option<CatalogFormat>, String> {
    let mut head = [0_u8; 4_096];
    let n = file
        .read(&mut head)
        .map_err(|e| format!("failed reading catalog '{}': {e}", path.display()))?;
    let sample = &head[..n];
    if sample.starts_with(&[0x1f, 0x8b]) {
        return Err(format!(
            "catalog '{}' is gzip-compressed: decompress it first (gunzip -k)",
            path.display()
        ));
    }
    if requested != CatalogFormat::Auto {
        return Ok(Some(requested));
    }
    let text = String::from_utf8_lossy(sample);
    let trimmed = text.trim_start();
    if trimmed.starts_with('{')
        || trimmed.starts_with('[')
        || path.extension().and_then(|s| s.to_str()) == Some("json")
    {
        return Ok(None);
    }
    let Some(line) = first_data_line(file, path)? else {
        return Ok(Some(CatalogFormat::Bed));
    };
    Ok(Some(if line.contains("ID=") && line.contains("MOTIFS=") {
        CatalogFormat::Trgt
    } else {
        CatalogFormat::Bed
    }))
}

fn first_data_line(file: &mut File, path: &Path) -> Result<Option<String>, String> {
    file.seek(SeekFrom::Start(0))
        .map_err(|e| format!("failed seeking catalog '{}': {e}", path.display()))?;
    let mut rdr = BufReader::new(&mut *file);
    let mut buf = Vec::new();
    loop {
        buf.clear();
        let n = rdr
            .read_until(b'\n', &mut buf)
            .map_err(|e| format!("failed reading catalog '{}': {e}", path.display()))?;
        if n == 0 {
            return Ok(None);
        }
        let s = std::str::from_utf8(&buf)
            .map_err(|_| format!("catalog '{}' is not a UTF-8 text file", path.display()))?;
        let trimmed = s.trim();
        if !trimmed.is_empty() && !trimmed.starts_with('#') {
            return Ok(Some(trimmed.to_owned()));
        }
    }
}

struct ContigRanks {
    n_fai: u32,
    classes: Vec<ChromClass>,
    absent: BTreeMap<String, u32>,
    last_chrom: String,
    last_rank: u32,
    last_class: ChromClass,
}

impl ContigRanks {
    fn new(fasta: &IndexedFasta) -> Self {
        let names = fasta.contig_names();
        let classes = names
            .iter()
            .map(|n| ChromClass::from_chrom_name(n))
            .collect();
        Self {
            n_fai: u32::try_from(names.len()).unwrap_or(u32::MAX >> 1),
            classes,
            absent: BTreeMap::new(),
            last_chrom: String::new(),
            last_rank: 0,
            last_class: ChromClass::Autosome,
        }
    }

    fn rank_of(&mut self, chrom: &str, fasta: &IndexedFasta) -> (u32, ChromClass) {
        if chrom == self.last_chrom && !self.last_chrom.is_empty() {
            return (self.last_rank, self.last_class);
        }
        let class = ChromClass::from_chrom_name(chrom);
        let fa = resolve_fasta_contig_name(fasta, chrom).unwrap_or(chrom);
        let rank = if let Some(idx) = fasta.fai().contig_index(fa) {
            u32::try_from(idx).unwrap_or(u32::MAX)
        } else if let Some(&r) = self.absent.get(fa) {
            r
        } else {
            let next = self
                .n_fai
                .saturating_add(1)
                .saturating_add(u32::try_from(self.absent.len()).unwrap_or(0));
            self.absent.insert(fa.to_owned(), next);
            next
        };
        self.last_chrom.clear();
        self.last_chrom.push_str(chrom);
        self.last_rank = rank;
        self.last_class = class;
        (rank, class)
    }

    fn finalize(mut self, entries: &mut [BedEntry]) -> Vec<ChromClass> {
        if self.absent.is_empty() {
            return self.classes;
        }
        let mut remap = vec![0_u32; self.absent.len()];
        let base = self.n_fai.saturating_add(1);
        for (alpha_idx, (name, prov_rank)) in self.absent.into_iter().enumerate() {
            let final_rank = base.saturating_add(u32::try_from(alpha_idx).unwrap_or(0));
            if let Some(m) = remap.get_mut(prov_rank.saturating_sub(base) as usize) {
                *m = final_rank;
            }
            if (final_rank as usize) >= self.classes.len() {
                self.classes
                    .resize(final_rank as usize + 1, ChromClass::Autosome);
            }
            self.classes[final_rank as usize] = ChromClass::from_chrom_name(&name);
        }
        for e in entries {
            if let Some(&mapped) = e
                .contig_rank
                .checked_sub(base)
                .and_then(|s| remap.get(s as usize))
            {
                e.contig_rank = mapped;
            }
        }
        self.classes
    }
}

struct ScanState {
    entries: Vec<BedEntry>,
    id_hashes: Vec<(u64, u32)>,
    ranks: ContigRanks,
    chrom_counts: BTreeMap<String, usize>,
    has_sex_chrom: bool,
}

impl ScanState {
    fn push_line(
        &mut self,
        trimmed: &str,
        (format, fasta): (CatalogFormat, &IndexedFasta),
        (line_off, byte_len): (u64, usize),
    ) -> Result<bool, String> {
        let Some((chrom, start0, end)) = parse_bed_coords(trimmed, format) else {
            return Ok(false);
        };
        let Some(len_u32) = u32::try_from(byte_len).ok() else {
            return Ok(false);
        };
        let id = extract_line_id(trimmed, format)?;
        let idx = u32::try_from(self.entries.len()).unwrap_or(u32::MAX);
        self.id_hashes.push((fnv1a_64(id.as_bytes()), idx));
        let (rank, cls) = self.ranks.rank_of(chrom, fasta);
        self.has_sex_chrom |= cls != ChromClass::Autosome;
        *self.chrom_counts.entry(chrom.to_owned()).or_insert(0) += 1;
        self.entries.push(BedEntry {
            contig_rank: rank,
            end_delta: u32::try_from(end.saturating_sub(start0)).unwrap_or(u32::MAX),
            start0,
            offset: line_off,
            len: len_u32,
        });
        Ok(true)
    }
}

fn scan_bed_file(
    file: File,
    path: &Path,
    format: CatalogFormat,
    fasta: &IndexedFasta,
) -> Result<Option<StreamedBedCatalog>, String> {
    let mut rdr = BufReader::with_capacity(64 * 1024, file);
    let (mut hasher, mut buf, mut offset) = (Sha256::new(), Vec::with_capacity(512), 0_u64);
    let mut st = ScanState {
        entries: Vec::new(),
        id_hashes: Vec::new(),
        ranks: ContigRanks::new(fasta),
        chrom_counts: BTreeMap::new(),
        has_sex_chrom: false,
    };
    loop {
        buf.clear();
        let n = rdr
            .read_until(b'\n', &mut buf)
            .map_err(|e| format!("failed reading catalog '{}': {e}", path.display()))?;
        if n == 0 {
            break;
        }
        hasher.update(&buf);
        let line_off = offset;
        offset = offset.saturating_add(n as u64);
        let trimmed = std::str::from_utf8(&buf)
            .map_err(|_| format!("catalog '{}' is not a UTF-8 text file", path.display()))?
            .trim();
        if !is_bed_skip_line(trimmed, format)
            && !st.push_line(trimmed, (format, fasta), (line_off, n))?
        {
            return Ok(None);
        }
    }
    if st.entries.is_empty() {
        return Err("catalog contains 0 loci".to_owned());
    }
    let mut file = rdr.into_inner();
    verify_unique_ids(&mut file, &st.entries, &mut st.id_hashes, format, path)?;
    let contig_classes = st.ranks.finalize(&mut st.entries);
    let total_loci = st.entries.len();
    let source = SourceFile {
        role: "catalog",
        id: None,
        path: path.to_path_buf(),
        size_bytes: offset,
        sha256: digest_hex(&hasher.finalize()),
    };
    Ok(Some(StreamedBedCatalog {
        file,
        path: path.to_path_buf(),
        format,
        source,
        entries: st.entries,
        contig_classes,
        chrom_counts: st.chrom_counts,
        has_sex_chrom: st.has_sex_chrom,
        total_loci,
        cursor: 0,
    }))
}

fn is_bed_skip_line(trimmed: &str, format: CatalogFormat) -> bool {
    trimmed.is_empty()
        || trimmed.starts_with('#')
        || (format != CatalogFormat::Trgt
            && (trimmed.starts_with("track ") || trimmed.starts_with("browser ")))
}

fn parse_bed_coords(line: &str, format: CatalogFormat) -> Option<(&str, u64, u64)> {
    if format != CatalogFormat::Trgt && !line.contains('\t') {
        let mut p = line.split_whitespace();
        let (c, s, e) = (p.next()?, p.next()?.parse().ok()?, p.next()?.parse().ok()?);
        return (!c.is_empty()).then_some((c, s, e));
    }
    let mut p = line.split('\t').take(3);
    let chrom = p.next()?.trim();
    let start0 = p.next()?.trim().parse::<u64>().ok()?;
    let end = p.next()?.trim().parse::<u64>().ok()?;
    (!chrom.is_empty()).then_some((chrom, start0, end))
}

fn digest_hex(bytes: &[u8]) -> String {
    let mut out = String::with_capacity(bytes.len() * 2);
    for &b in bytes {
        let _ = write!(out, "{b:02x}");
    }
    out
}

fn fnv1a_64(bytes: &[u8]) -> u64 {
    let mut h = 0xcbf2_9ce4_8422_2325_u64;
    for &b in bytes {
        h ^= u64::from(b);
        h = h.wrapping_mul(0x0100_0000_01b3);
    }
    h
}

fn extract_line_id(line: &str, format: CatalogFormat) -> Result<String, String> {
    let trimmed = line.trim();
    if format == CatalogFormat::Trgt {
        let mut cols = trimmed.split('\t');
        let (Some(chrom), Some(s), Some(e), Some(info)) =
            (cols.next(), cols.next(), cols.next(), cols.next())
        else {
            return Ok(String::new());
        };
        for kv in info.split(';').map(str::trim) {
            if let Some((k, v)) = kv.split_once('=')
                && k.trim() == "ID"
            {
                return Ok(v.trim().to_owned());
            }
        }
        return Ok(format!("{}_{}_{}", chrom.trim(), s.trim(), e.trim()));
    }
    let parsed = parse_bed_catalog(trimmed).map_err(|e| format!("catalog parse error: {e}"))?;
    Ok(parsed.into_iter().next().map_or_else(String::new, |l| l.id))
}

fn verify_unique_ids(
    file: &mut File,
    entries: &[BedEntry],
    hashes: &mut [(u64, u32)],
    format: CatalogFormat,
    path: &Path,
) -> Result<(), String> {
    hashes.sort_unstable_by_key(|&(h, i)| (h, i));
    let mut pos = 0_usize;
    while pos + 1 < hashes.len() {
        let mut end = pos + 1;
        while end < hashes.len() && hashes[end].0 == hashes[pos].0 {
            end += 1;
        }
        if end - pos > 1 {
            let mut seen = BTreeSet::new();
            for &(_, idx) in &hashes[pos..end] {
                let text = read_entries_text(file, &[entries[idx as usize]], path)?;
                let id = extract_line_id(&text, format)?;
                if !seen.insert(id.clone()) {
                    return Err(format!("duplicate locus ID '{id}' in combined catalog"));
                }
            }
        }
        pos = end;
    }
    Ok(())
}

fn next_coalesced_run(batch: &[BedEntry], order: &[usize], start: usize) -> (usize, u64, u64) {
    let span_start = batch[order[start]].offset;
    let mut span_end = span_start + u64::from(batch[order[start]].len);
    let mut m = start + 1;
    while m < order.len() {
        let e = batch[order[m]];
        if e.offset <= span_end.saturating_add(READ_COALESCE_GAP_BYTES) {
            span_end = span_end.max(e.offset + u64::from(e.len));
            m += 1;
        } else {
            break;
        }
    }
    (m, span_start, span_end)
}

fn read_entries_text(file: &mut File, batch: &[BedEntry], path: &Path) -> Result<String, String> {
    if batch.is_empty() {
        return Ok(String::new());
    }
    let total_bytes: usize = batch.iter().map(|e| e.len as usize + 1).sum();
    let mut out = Vec::with_capacity(total_bytes);
    let mut order: Vec<usize> = (0..batch.len()).collect();
    if !batch.windows(2).all(|w| w[0].offset <= w[1].offset) {
        order.sort_unstable_by_key(|&i| batch[i].offset);
    }
    let mut scratch = Vec::new();
    let mut k = 0_usize;
    while k < order.len() {
        let (m, span_start, span_end) = next_coalesced_run(batch, &order, k);
        let span_len = usize::try_from(span_end - span_start)
            .map_err(|_| format!("catalog '{}' batch span overflow", path.display()))?;
        scratch.resize(span_len, 0);
        file.seek(SeekFrom::Start(span_start))
            .and_then(|_| file.read_exact(&mut scratch))
            .map_err(|e| format!("failed reading catalog '{}': {e}", path.display()))?;
        for &idx in &order[k..m] {
            let e = batch[idx];
            let rel = usize::try_from(e.offset - span_start).unwrap_or(0);
            let slice = &scratch[rel..rel + e.len as usize];
            out.extend_from_slice(slice);
            if !slice.ends_with(b"\n") {
                out.push(b'\n');
            }
        }
        k = m;
    }
    String::from_utf8(out)
        .map_err(|_| format!("catalog '{}' is not a UTF-8 text file", path.display()))
}

/// Streams a pack-free `TRGT`/`BED` catalog directly from disk in `B = 4,096` outer batches
/// (and `64`/`128`-locus read sub-batches) without materializing all `LocusSpec`s in RAM.
pub(crate) fn try_run_lr_streamed_bed<W: Write>(
    env: &BatchEnv<'_>,
    started: u64,
    model_file: &mut Option<InputFile>,
    outputs: &mut Option<CallOutputs>,
    stdout_sink: &mut W,
) -> Result<Option<()>, String> {
    let Some(cat_path) = env.args.catalog.as_deref() else {
        return Ok(None);
    };
    if env.args.packs.is_some() {
        return Ok(None);
    }
    let Some(mut session) = open_lr_session(env)? else {
        return Ok(None);
    };
    let Some(mut bed) = StreamedBedCatalog::try_open(cat_path, env.args.catalog_format, env.fasta)?
    else {
        return Ok(None);
    };
    let (by_depth, has_paired) = probe_streamed_bed(env, &mut session, &mut bed)?;
    if has_paired {
        return Ok(None);
    }
    let reads = crate::headers::read_all(env.args);
    let sources = RunSources {
        catalog: std::slice::from_ref(&bed.source),
        reads: &reads,
        reference_build: reference_build(env.fasta),
        reference_mismatch: &[],
    };
    let mut prov = crate::provenance::begin(env.args, started, &sources, model_file.take())?;
    debug_assert!(GlobalIrrPool::default().counts_by_motif.is_empty());
    let call_outputs = outputs
        .take()
        .ok_or_else(|| "outputs already consumed".to_owned())?;
    execute_bed_stream(
        env,
        (&mut session, &mut bed),
        call_outputs,
        (&mut prov, by_depth),
        stdout_sink,
    )?;
    Ok(Some(()))
}

fn probe_streamed_bed(
    env: &BatchEnv<'_>,
    session: &mut LongReadSession,
    bed: &mut StreamedBedCatalog,
) -> Result<(Option<(Karyotype, f64)>, bool), String> {
    let model = env.short_model;
    let fallback = session.sex_counts.is_none_or(|c| c.infer(&model.sex).1);
    let need_sex = env.args.sex == SexArg::Auto && fallback;
    let probe = bed.select_probe_loci(&model.sex, need_sex)?;
    if probe.is_empty() {
        return Ok((None, false));
    }
    let (by_depth, has_paired) = env
        .pool
        .install(|| {
            session.probe_sex_from_loci(&probe, env.fasta, &model.sex, model.sink_fetch_window_bp)
        })
        .map_err(|e| format!("sex/regime probe harvest failed: {e}"))?;
    Ok((need_sex.then_some(by_depth).flatten(), has_paired))
}

fn execute_bed_stream<W: Write>(
    env: &BatchEnv<'_>,
    (session, bed): (&mut LongReadSession, &mut StreamedBedCatalog),
    call_outputs: CallOutputs,
    (prov, by_depth): (&mut Option<Provenance>, Option<(Karyotype, f64)>),
    stdout_sink: &mut W,
) -> Result<(), String> {
    let absent = bed.absent_contigs_note(|c| session.has_contig(c));
    let (sample, sex_report, cfg, mut stream) = begin_lr_stream(
        env,
        session,
        call_outputs,
        (by_depth, bed.has_sex_chrom, absent),
    )?;
    let sweep = SinkSweep::new(env.sinks, env.short_model, env.args.assay);
    let mismatch = BTreeSet::new();
    let ctx = StreamCtx {
        fasta: env.fasta,
        pool: env.pool,
        sweep: &sweep,
        cfg: &cfg,
        mismatch: &mismatch,
        batch_size: resolved_batch_size(),
    };
    let mut accum = BatchAccum::new(prov.is_some());
    while let Some(chunk) = bed.next_batch(ctx.batch_size, env.fasta)? {
        let (calls, _) = run_one_chunk(session, &chunk, &ctx, &mut accum)?;
        drop(chunk);
        stream.push_batch(&calls)?;
    }
    finish_lr_outputs(
        env,
        (session, stream, &accum),
        prov,
        (&sample, &sex_report, bed.total_loci),
        stdout_sink,
    )
}

#[cfg(test)]
#[path = "bed_stream_tests.rs"]
mod tests;
