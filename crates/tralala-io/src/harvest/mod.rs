//! Unified `BAM` (indexed + stream fallback) and `FASTQ` locus read harvester (`Opus C5, I9, I10`).

mod bait_index;
pub mod bam_convert;
pub mod family;
pub mod fastq_bait;
pub mod frag_gc;
mod locus_spans;
mod motif_table;
mod off_target;
mod par_copy;
mod pending;
mod pooled;
pub mod profile;
mod purity;
mod read_ahead;
mod ref_placed;
pub mod ref_sinks;
pub mod sink;
mod sink_profile;
pub(crate) mod source;
mod stream_rescue;
#[cfg(test)]
mod test_packs;

use std::collections::BTreeSet;
use std::fs::File;
use std::path::Path;
use std::sync::Arc;

use tralala_core::catalog::{ChromClass, Karyotype, LocusSpec, SexInferenceParams};
use tralala_core::genotype::sink_gate::PureIrrParams;
use tralala_core::genotype::{
    AssayMode, GlobalIrrPool, HeldRead, LocusRefContext, ReadBag, ShortModelParams, TechMode,
};

use crate::bam::{BamHeader, BamIndexedReader, BamStreamReader};
use crate::error::IoError;
use crate::fasta::IndexedFasta;
use crate::harvest::source::IndexedAlignments;
use crate::io_stats::{self, IoSource};

pub(crate) use bam_convert::check_bam_contig_lengths;
pub use bam_convert::{
    SexIndexCounts, bam_record_to_raw, canonical_human_contig_id, infer_sex_from_index,
    infer_sex_from_index_with_status, platform_hint_from_header, resolve_bam_contig_id,
    resolve_fasta_contig_name, resolve_loci_with_slabs, resolve_locus_and_context,
    sex_index_counts,
};
pub use fastq_bait::harvest_fastq_files;
use locus_spans::harvest_locus_spans;
pub use pooled::{InputReads, harvest_pooled_loci};
pub use profile::{BamIrrProfile, profile_bam_file, write_profile_tsv};
pub use ref_sinks::SinkTract;
pub use sink::{
    CatalogMotifTable, VntrKmerEntry, best_catalog_motif_purity, coalesce_genomic_intervals,
    compile_catalog_motif_table,
};

/// Complete harvested evidence bundle across a locus catalog ready for parallel genotyping.
#[derive(Debug, Clone)]
pub struct HarvestedDataset {
    /// Sample identifier (`@RG SM:` or file stem).
    pub sample_name: String,
    /// Distinct `@RG SM` names of the (first) input's header: more than one is a mixed file.
    pub header_samples: Vec<String>,
    /// Index read counts for `--sex auto` (`None` for `FASTQ`, `CRAM` and unindexed `BAM`).
    pub sex_counts: Option<SexIndexCounts>,
    /// Sequencing chemistry hint inferred from `BAM` `@RG`/`@PG` headers, if present.
    pub platform_hint: Option<TechMode>,
    /// Reference contig `(name, length)` list for `VCF` `##contig` headers.
    pub contigs: Vec<(String, u64)>,
    /// Resolved `LocusSpec` list (with `ReferenceGap`s populated).
    pub loci: Vec<LocusSpec>,
    /// Clamped per-locus reference flank windows and unpatched `VCF` `REF` alleles.
    pub ref_contexts: Vec<LocusRefContext>,
    /// Per-locus harvested `RawReadRecord` bags (including paralogs and rescued mates).
    pub locus_reads: Vec<ReadBag>,
    /// Sample-wide off-target sink and unplaced `*` `PairedIrr` pool (`Opus C5`).
    pub global_irr_pool: GlobalIrrPool,
    /// Whether the reference sink tracts were fetched: only indexed short-read harvests do.
    pub irr_sinks_used: bool,
    /// What the user should know of this harvest, one line each.
    pub notes: Vec<String>,
}

impl HarvestedDataset {
    /// `--sex auto` karyotype and whether it fell back to `XX` (no or non-WGS index counts).
    #[must_use]
    pub fn infer_sex(&self, p: &SexInferenceParams) -> (Karyotype, bool) {
        self.sex_counts
            .map_or((Karyotype::Xx, true), |c| c.infer(p))
    }

    /// Panel fallback for [`Self::infer_sex`]: see [`infer_sex_from_locus_depth`].
    #[must_use]
    pub fn infer_sex_from_loci(&self, p: &SexInferenceParams) -> Option<(Karyotype, f64)> {
        infer_sex_from_locus_depth(&self.loci, &self.locus_reads, p)
    }
}

/// `XX`/`XY` and the `chrX`/autosome ratio from the median primary-read depth over each
/// harvested locus and its flanks, non-PAR `chrX` against autosomes (#76: panels, where the
/// whole-genome index counts fail); `None` with too few loci carrying reads.
#[must_use]
pub fn infer_sex_from_locus_depth(
    loci: &[LocusSpec],
    bags: &[ReadBag],
    p: &SexInferenceParams,
) -> Option<(Karyotype, f64)> {
    let (mut x, mut auto) = (Vec::new(), Vec::new());
    for (l, bag) in loci.iter().zip(bags) {
        match l.chrom_class {
            ChromClass::Autosome => auto.push(flank_depth(l, bag)),
            ChromClass::X if l.start0 >= p.x_par1_end && l.end <= p.x_par2_start => {
                x.push(flank_depth(l, bag));
            }
            _ => {}
        }
    }
    p.karyotype_from_locus_depth(&mut x, &mut auto)
}

/// Mapped primary reads, neither QC-fail nor duplicate, overlapping `[start0 - flank, end + flank)`: paralog
/// and rescued reads placed elsewhere do not count.
fn flank_depth(l: &LocusSpec, bag: &ReadBag) -> u32 {
    const SKIP: u16 = 0x4 | 0x100 | 0x200 | 0x400 | 0x800;
    let lo = i64::try_from(l.start0.saturating_sub(l.flank_bp)).unwrap_or(i64::MAX);
    let hi = i64::try_from(l.end.saturating_add(l.flank_bp)).unwrap_or(i64::MAX);
    let counts = |r: &&HeldRead| {
        let (pos0, end0) = r.ref_span();
        r.flag() & SKIP == 0 && !r.is_off_target() && pos0 < hi && end0 > lo
    };
    let n = bag.iter().filter(counts).count();
    u32::try_from(n).unwrap_or(u32::MAX)
}

struct PreparedCatalog {
    loci: Vec<LocusSpec>,
    ref_contexts: Vec<LocusRefContext>,
    contigs: Vec<(String, u64)>,
}

fn prepare_loci_and_contigs(
    raw_loci: &[LocusSpec],
    fasta: &IndexedFasta,
    tech_hint: TechMode,
) -> Result<PreparedCatalog, IoError> {
    let (loci, ref_contexts) = resolve_loci_with_slabs(raw_loci, fasta, tech_hint)?;
    let contigs: Vec<(String, u64)> = fasta
        .contig_names()
        .iter()
        .filter_map(|name| fasta.contig_len(name).map(|len| (name.clone(), len)))
        .collect();
    Ok(PreparedCatalog {
        loci,
        ref_contexts,
        contigs,
    })
}

fn fallback_stem_name(path: &Path) -> String {
    let stem = path
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("sample");
    stem.strip_suffix(".fastq")
        .or_else(|| stem.strip_suffix(".fq"))
        .unwrap_or(stem)
        .to_owned()
}

pub(crate) fn resolve_effective_tech(
    tech_hint: TechMode,
    platform_hint: Option<TechMode>,
) -> TechMode {
    if tech_hint == TechMode::Auto {
        platform_hint.unwrap_or(TechMode::Auto)
    } else {
        tech_hint
    }
}

/// What a run on a file without an index goes without.
fn unindexed_note(bam_path: &Path) -> String {
    format!(
        "'{}' has no .bai or .csi index: read in one pass, without reference sink tracts, \
         GC tract survival and index-based sex; 'samtools index' enables them",
        bam_path.display()
    )
}

/// The loci no read can come from: their contig is not in the alignment header.
pub(crate) fn absent_contigs_note(header: &BamHeader, loci: &[LocusSpec]) -> Option<String> {
    let absent = |l: &&LocusSpec| resolve_bam_contig_id(header, &l.chrom).is_none();
    let n = loci.iter().filter(absent).count();
    let contigs: BTreeSet<&str> = loci
        .iter()
        .filter(absent)
        .map(|l| l.chrom.as_str())
        .collect();
    let mut names: Vec<&str> = contigs.iter().copied().take(5).collect();
    if contigs.len() > names.len() {
        names.push("...");
    }
    (n > 0).then(|| {
        format!(
            "{n} of {} loci lie on contigs the alignment header does not list ({}): no reads \
             for them",
            loci.len(),
            names.join(", ")
        )
    })
}

/// Harvests reads for `raw_loci` from `bam_path` (supporting `-` for `stdin`, `.bai`/`.csi`
/// coalesced seeks when indexed (an error if every index file is damaged), reading index chunks closer than `merge_gap` compressed bytes
/// in one request, or single-pass bidirectional-rescue streaming on unindexed `BAM`s).
pub fn harvest_bam_loci(
    bam_path: &Path,
    fasta: &IndexedFasta,
    raw_loci: &[LocusSpec],
    (tech_hint, assay): (TechMode, AssayMode),
    sweep: SinkSweep<'_>,
) -> Result<HarvestedDataset, IoError> {
    let merge_gap = sweep.model.io_merge_gap_bytes;
    if bam_path == Path::new("-") {
        let stream = BamStreamReader::new(std::io::stdin())?;
        return stream_rescue::harvest_bam_stream(
            stream,
            "stdin",
            fasta,
            raw_loci,
            (tech_hint, sweep.model),
        );
    }
    match BamIndexedReader::open(bam_path) {
        Ok(reader) => {
            let mut reader = reader.with_merge_gap_bytes(merge_gap);
            let platform_hint = platform_hint_from_header(reader.header());
            let effective_tech = resolve_effective_tech(tech_hint, platform_hint);
            let prep = prepare_loci_and_contigs(raw_loci, fasta, effective_tech)?;
            check_bam_contig_lengths(reader.header(), &prep.loci, fasta)?;
            // Siblings share the parsed index: only the file handle and header are per reader.
            let index = reader.index_arc();
            let open_sibling = || {
                BamIndexedReader::from_parts(File::open(bam_path)?, Arc::clone(&index))
                    .map(|r| r.with_merge_gap_bytes(merge_gap))
            };
            let note = reader.index_note().map(str::to_owned);
            let mut ds = harvest_indexed_bam(
                bam_path,
                (&mut reader, &open_sibling),
                prep,
                (effective_tech, platform_hint, assay),
                &sweep,
            )?;
            ds.notes.splice(0..0, note);
            Ok(ds)
        }
        Err(IoError::MissingIndex(_)) => {
            let stream = BamStreamReader::open(bam_path)?;
            let fallback = fallback_stem_name(bam_path);
            let mut ds = stream_rescue::harvest_bam_stream(
                stream,
                &fallback,
                fasta,
                raw_loci,
                (tech_hint, sweep.model),
            )?;
            ds.notes.insert(0, unindexed_note(bam_path));
            Ok(ds)
        }
        Err(other) => Err(other),
    }
}

/// What an alignment harvest fetches beyond the loci, and the model settings it does so by.
#[derive(Debug, Clone, Copy)]
pub struct SinkSweep<'a> {
    /// Reference sink tracts to fetch.
    pub sinks: &'a [SinkTract],
    /// The run's model. The harvest reads `max_rescue_windows_per_locus`,
    /// `sink_fetch_window_bp`, `io_merge_gap_bytes`, `min_anchor_bp` (the floor under
    /// `junction_key_bp`), the pure-pair purities, and `sink_gate` as given: for an assay's
    /// gate, build with [`Self::new`].
    pub model: ShortModelParams,
}

impl<'a> SinkSweep<'a> {
    /// The sweep of `sinks` under `model`, its gate set for `assay`.
    #[must_use]
    pub fn new(sinks: &'a [SinkTract], model: &ShortModelParams, assay: AssayMode) -> Self {
        let sink_gate = model.sink_gate.for_assay(assay);
        Self {
            sinks,
            model: ShortModelParams {
                sink_gate,
                ..*model
            },
        }
    }
}

/// Unpaired long reads have no mates to rescue and long-read genotyping ignores
/// `GlobalIrrPool`: no sink sweep, unless junction routing is explicitly enabled.
fn all_unpaired(bags: &[ReadBag]) -> bool {
    bags.iter()
        .all(|b| b.shapes().all(|(flag, _, _)| flag & 0x1 == 0))
}

fn harvest_indexed_bam<R: IndexedAlignments + Send>(
    bam_path: &Path,
    (reader, open_sibling): (&mut R, &(impl Fn() -> Result<R, IoError> + Sync)),
    prep: PreparedCatalog,
    (effective_tech, platform_hint, assay): (TechMode, Option<TechMode>, AssayMode),
    sweep: &SinkSweep<'_>,
) -> Result<HarvestedDataset, IoError> {
    let window_bp = sweep.model.sink_fetch_window_bp;
    let PreparedCatalog {
        loci,
        ref_contexts,
        contigs,
    } = prep;
    let fallback = fallback_stem_name(bam_path);
    let (sample_name, header_samples) = reader.header().samples_or(&fallback);
    let sex_counts = reader.index_sex_counts();
    let absent = absent_contigs_note(reader.header(), &loci);
    tralala_core::phase::mark("index+header+locus prep");
    let mut locus_reads = harvest_locus_spans(
        (&mut *reader, open_sibling),
        &loci,
        effective_tech,
        window_bp,
    )?;
    tralala_core::phase::mark("locus fetch");

    // A long read spans the whole repeat, so bwa's in-repeat pair scatter does not arise; a
    // short-flank long amplicon of an expansion parks on a long-read tract instead.
    let sinks = if effective_tech.is_long_read() {
        let ctx = (loci.as_slice(), ref_contexts.as_slice());
        io_stats::set_source(IoSource::OffTarget);
        let readers = (&mut *reader, open_sibling);
        let cfg = (sweep.sinks, window_bp, assay, sweep.model.min_anchor_bp);
        off_target::recruit_off_target_reads(readers, ctx, &mut locus_reads, cfg)?;
        &[]
    } else {
        sweep.sinks
    };
    tralala_core::phase::mark("off-target recruit");
    let (global_irr_pool, evicted) = if effective_tech.is_long_read()
        && !sweep.model.sink_gate.pure_irr.route_junctions
        && all_unpaired(&locus_reads)
    {
        tralala_core::phase::mark("rescue plan");
        tralala_core::phase::mark("sink sweep");
        tralala_core::phase::mark("unplaced tail");
        (GlobalIrrPool::default(), 0)
    } else {
        sink::harvest_sinks(
            (reader, open_sibling),
            (&loci, &ref_contexts),
            &mut locus_reads,
            &SinkSweep { sinks, ..*sweep },
        )?
    };

    Ok(HarvestedDataset {
        sample_name,
        header_samples,
        sex_counts,
        platform_hint,
        contigs,
        loci,
        ref_contexts,
        locus_reads,
        global_irr_pool,
        irr_sinks_used: !sinks.is_empty(),
        notes: Vec::from_iter(absent.into_iter().chain(pending::eviction_note(evicted))),
    })
}

/// Harvests reads for `raw_loci` from an indexed `CRAM` (`<cram_path>.crai`), decoding against
/// `fasta_path` (the `-f` reference). Sex is not inferred from `CRAI`; pass `--sex`.
#[cfg(feature = "cram")]
pub fn harvest_cram_loci(
    (cram_path, fasta_path): (&Path, &Path),
    fasta: &IndexedFasta,
    raw_loci: &[LocusSpec],
    (tech_hint, assay): (TechMode, AssayMode),
    sweep: SinkSweep<'_>,
) -> Result<HarvestedDataset, IoError> {
    let mut reader = crate::cram::CramIndexedReader::open(cram_path, fasta_path)?;
    // Siblings share the decoded reference and boundary containers.
    let siblings = reader.siblings();
    let open = || siblings.open();
    let platform_hint = platform_hint_from_header(reader.header());
    let effective_tech = resolve_effective_tech(tech_hint, platform_hint);
    let prep = prepare_loci_and_contigs(raw_loci, fasta, effective_tech)?;
    check_bam_contig_lengths(reader.header(), &prep.loci, fasta)?;
    harvest_indexed_bam(
        cram_path,
        (&mut reader, &open),
        prep,
        (effective_tech, platform_hint, assay),
        &sweep,
    )
}

/// Harvests reads for `raw_loci` directly from single/long or paired `FASTQ` files.
pub fn harvest_fastq_loci(
    fastq1: &Path,
    fastq2: Option<&Path>,
    fasta: &IndexedFasta,
    raw_loci: &[LocusSpec],
    (tech_hint, pure_irr): (TechMode, PureIrrParams),
) -> Result<HarvestedDataset, IoError> {
    let prep = prepare_loci_and_contigs(raw_loci, fasta, tech_hint)?;
    let (locus_reads, global_irr_pool, note) =
        harvest_fastq_files(fastq1, fastq2, &prep.loci, &prep.ref_contexts, pure_irr)?;
    Ok(HarvestedDataset {
        sample_name: fallback_stem_name(fastq1),
        header_samples: Vec::new(),
        sex_counts: None,
        platform_hint: None,
        contigs: prep.contigs,
        loci: prep.loci,
        ref_contexts: prep.ref_contexts,
        locus_reads,
        global_irr_pool,
        irr_sinks_used: false,
        notes: note.into_iter().collect(),
    })
}

/// One harvested chunk of long-read loci from [`LongReadSession::harvest_batch`].
#[derive(Debug)]
pub struct LongReadBatch {
    /// Resolved `LocusSpec` list for this chunk.
    pub loci: Vec<LocusSpec>,
    /// Shared-slab `LocusRefContext` list for this chunk.
    pub ref_contexts: Vec<LocusRefContext>,
    /// Per-locus harvested `ReadBag`s for this chunk.
    pub locus_reads: Vec<ReadBag>,
    /// `true` if any harvested read in this chunk carries paired-end `0x1` flag.
    pub has_paired: bool,
}

enum SessionReader {
    Bam {
        reader: Box<BamIndexedReader>,
        path: std::path::PathBuf,
        index: Arc<crate::bai::BamIndex>,
        merge_gap: u64,
    },
    #[cfg(feature = "cram")]
    Cram {
        reader: Box<crate::cram::CramIndexedReader>,
        siblings: crate::cram::CramSiblings,
    },
}

/// Reusable indexed `BAM`/`CRAM` session for 1-pass chunked long-read streaming (`P5a`).
pub struct LongReadSession {
    inner: SessionReader,
    /// Sample identifier (`@RG SM` or file stem).
    pub sample_name: String,
    /// Distinct `@RG SM` names from the alignment header.
    pub header_samples: Vec<String>,
    /// Index read counts for `--sex auto` (`None` on `CRAM`).
    pub sex_counts: Option<SexIndexCounts>,
    /// Sequencing chemistry hint from alignment headers.
    pub platform_hint: Option<TechMode>,
    /// Effective resolved long-read technology.
    pub effective_tech: TechMode,
    /// Optional index note (e.g., `.csi` fallback warning).
    pub index_note: Option<String>,
    /// Reference contigs `(name, len)` in `.fai` order.
    pub contigs: Vec<(String, u64)>,
}

impl std::fmt::Debug for LongReadSession {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("LongReadSession")
            .field("sample_name", &self.sample_name)
            .field("effective_tech", &self.effective_tech)
            .finish_non_exhaustive()
    }
}

fn open_session_reader(
    path: &Path,
    fasta_path: &Path,
    merge_gap: u64,
) -> Result<Option<(SessionReader, Option<String>)>, IoError> {
    if path == Path::new("-") {
        return Ok(None);
    }
    if path
        .extension()
        .is_some_and(|e| e.eq_ignore_ascii_case("cram"))
    {
        #[cfg(feature = "cram")]
        {
            let reader = Box::new(crate::cram::CramIndexedReader::open(path, fasta_path)?);
            let siblings = reader.siblings();
            return Ok(Some((SessionReader::Cram { reader, siblings }, None)));
        }
        #[cfg(not(feature = "cram"))]
        {
            let _ = fasta_path;
            return Ok(None);
        }
    }
    let _ = fasta_path;
    match BamIndexedReader::open(path) {
        Ok(r) => {
            let reader = r.with_merge_gap_bytes(merge_gap);
            let index = reader.index_arc();
            let note = reader.index_note().map(str::to_owned);
            Ok(Some((
                SessionReader::Bam {
                    reader: Box::new(reader),
                    path: path.to_path_buf(),
                    index,
                    merge_gap,
                },
                note,
            )))
        }
        Err(IoError::MissingIndex(_)) => Ok(None),
        Err(e) => Err(e),
    }
}

impl LongReadSession {
    /// Opens an indexed `BAM` or `CRAM` if and only if its resolved technology is long-read;
    /// returns `Ok(None)` for `stdin`, unindexed `BAM`, or non-long-read inputs.
    pub fn try_open(
        path: &Path,
        fasta_path: &Path,
        fasta: &IndexedFasta,
        (tech_hint, merge_gap): (TechMode, u64),
    ) -> Result<Option<Self>, IoError> {
        let Some((inner, index_note)) = open_session_reader(path, fasta_path, merge_gap)? else {
            return Ok(None);
        };
        let (header, sex_counts) = match &inner {
            SessionReader::Bam { reader, .. } => (reader.header(), reader.index_sex_counts()),
            #[cfg(feature = "cram")]
            SessionReader::Cram { reader, .. } => (reader.header(), reader.index_sex_counts()),
        };
        let platform_hint = platform_hint_from_header(header);
        let effective_tech = resolve_effective_tech(tech_hint, platform_hint);
        if !effective_tech.is_long_read() {
            return Ok(None);
        }
        let (sample_name, header_samples) = header.samples_or(&fallback_stem_name(path));
        let contigs = fasta
            .contig_names()
            .iter()
            .filter_map(|n| fasta.contig_len(n).map(|l| (n.clone(), l)))
            .collect();
        Ok(Some(Self {
            inner,
            sample_name,
            header_samples,
            sex_counts,
            platform_hint,
            effective_tech,
            index_note,
            contigs,
        }))
    }

    fn header(&self) -> &BamHeader {
        match &self.inner {
            SessionReader::Bam { reader, .. } => reader.header(),
            #[cfg(feature = "cram")]
            SessionReader::Cram { reader, .. } => reader.header(),
        }
    }

    /// Note listing loci whose contigs are absent from the alignment header, if any.
    #[must_use]
    pub fn absent_contigs_note(&self, loci: &[LocusSpec]) -> Option<String> {
        absent_contigs_note(self.header(), loci)
    }

    /// Probes `<= 96` autosome/`chrX` loci to infer `--sex auto` from locus flank depth (and
    /// detect unexpected paired-end reads) before batch 0 begins.
    pub fn probe_sex_from_loci(
        &mut self,
        probe_loci: &[LocusSpec],
        fasta: &IndexedFasta,
        p: &SexInferenceParams,
        window_bp: u64,
    ) -> Result<(Option<(Karyotype, f64)>, bool), IoError> {
        let (loci, _) = resolve_loci_with_slabs(probe_loci, fasta, self.effective_tech)?;
        check_bam_contig_lengths(self.header(), &loci, fasta)?;
        let bags = self.run_fetch((&loci, None), (AssayMode::Auto, window_bp), None)?;
        Ok((
            infer_sex_from_locus_depth(&loci, &bags, p),
            !all_unpaired(&bags),
        ))
    }

    /// Harvests one chunk of long-read loci using coalesced shared FASTA slabs, skipping
    /// short-read sink sweeps and `GlobalIrrPool` construction.
    pub fn harvest_batch(
        &mut self,
        raw_loci: &[LocusSpec],
        fasta: &IndexedFasta,
        assay: AssayMode,
        sweep: &SinkSweep<'_>,
    ) -> Result<LongReadBatch, IoError> {
        let (loci, ref_contexts) = resolve_loci_with_slabs(raw_loci, fasta, self.effective_tech)?;
        check_bam_contig_lengths(self.header(), &loci, fasta)?;
        let off = sweep
            .sinks
            .iter()
            .any(|t| t.long_read)
            .then_some((sweep.sinks, sweep.model.min_anchor_bp));
        let locus_reads = self.run_fetch(
            (&loci, Some(&ref_contexts)),
            (assay, sweep.model.sink_fetch_window_bp),
            off,
        )?;
        let has_paired = !all_unpaired(&locus_reads);
        Ok(LongReadBatch {
            loci,
            ref_contexts,
            locus_reads,
            has_paired,
        })
    }

    fn run_fetch(
        &mut self,
        (loci, ctxs): (&[LocusSpec], Option<&[LocusRefContext]>),
        (assay, window_bp): (AssayMode, u64),
        off_target: Option<(&[SinkTract], usize)>,
    ) -> Result<Vec<ReadBag>, IoError> {
        let tech = self.effective_tech;
        match &mut self.inner {
            SessionReader::Bam {
                reader,
                path,
                index,
                merge_gap,
            } => {
                let path_ref = path.as_path();
                let open = || {
                    BamIndexedReader::from_parts(File::open(path_ref)?, Arc::clone(index))
                        .map(|r| r.with_merge_gap_bytes(*merge_gap))
                };
                fetch_lr_chunk(
                    (reader.as_mut(), &open),
                    (loci, ctxs),
                    (tech, assay, window_bp),
                    off_target,
                )
            }
            #[cfg(feature = "cram")]
            SessionReader::Cram { reader, siblings } => {
                let open = || siblings.open();
                fetch_lr_chunk(
                    (reader.as_mut(), &open),
                    (loci, ctxs),
                    (tech, assay, window_bp),
                    off_target,
                )
            }
        }
    }
}

fn fetch_lr_chunk<R: IndexedAlignments + Send>(
    readers: (&mut R, &(impl Fn() -> Result<R, IoError> + Sync)),
    (loci, ctxs): (&[LocusSpec], Option<&[LocusRefContext]>),
    (tech, assay, window_bp): (TechMode, AssayMode, u64),
    off_target: Option<(&[SinkTract], usize)>,
) -> Result<Vec<ReadBag>, IoError> {
    let mut bags = harvest_locus_spans((&mut *readers.0, readers.1), loci, tech, window_bp)?;
    if let (Some(ctxs), Some((sinks, anchor_bp))) = (ctxs, off_target) {
        io_stats::set_source(IoSource::OffTarget);
        let cfg = (sinks, window_bp, assay, anchor_bp);
        off_target::recruit_off_target_reads(readers, (loci, ctxs), &mut bags, cfg)?;
    }
    Ok(bags)
}

#[cfg(test)]
mod index_state_tests;
#[cfg(test)]
#[path = "locus_fetch_tests.rs"]
mod locus_fetch_tests;
#[cfg(test)]
mod neighbour_tests;
