//! Subcommand execution engine (`call`, `profile`, `validate-catalog`) with deterministic `Rayon` reduction.

use std::collections::{BTreeMap, BTreeSet, HashSet};
use std::fs::{self, File};
use std::io::{self, BufWriter, Write};
use std::path::Path;

use tralala_core::catalog::{
    ChromClass, Karyotype, LocusSpec, SexInferenceParams, SexReport, load_pack_json,
    merge_pack_overrides, parse_bed_catalog, parse_eh_catalog, parse_trgt_catalog,
};
use tralala_core::genotype::pool_shared;
use tralala_core::genotype::sink_gate::SinkGateParams;
use tralala_core::genotype::{
    GenotypeConfig, HeldLocusInput, LocusCall, ShortModelParams, TechMode,
    genotype_batch_with_irr_deconv,
};
use tralala_core::vcf::{write_json_report_with_sinks, write_tsv_report, write_vcf_filtered};
use tralala_io::fasta::IndexedFasta;
use tralala_io::harvest::{
    HarvestedDataset, SinkTract, harvest_bam_loci, harvest_fastq_loci, profile_bam_file,
    ref_sinks::{
        all_canonical_motifs, degenerate_motif, find_degenerate_tracts, find_period_tracts,
        find_pure_tracts, keep_longest_per_motif, write_sink_bed,
    },
    resolve_locus_and_context, write_profile_tsv,
};

use crate::cli::{
    CallArgs, CatalogFormat, Command, ProfileArgs, SexArg, SinksArgs, ValidateCatalogArgs,
};
use crate::sinks::{drop_unused_long_tracts, harvested_label, select_irr_sinks};

const OUT_BUF_BYTES: usize = 64 * 1024;

/// Executes a parsed [`Command`], streaming default output into `stdout_sink`.
pub fn execute_command<W: Write>(cmd: Command, stdout_sink: &mut W) -> Result<(), String> {
    match cmd {
        Command::Help(text) => writeln!(stdout_sink, "tralala {}\n\n{text}", tralala_core::VERSION)
            .map_err(|e| e.to_string()),
        Command::Version => {
            writeln!(stdout_sink, "tralala {}", tralala_core::VERSION).map_err(|e| e.to_string())
        }
        Command::Call(args) => run_call(&args, stdout_sink),
        Command::Profile(args) => run_profile(&args, stdout_sink),
        Command::ValidateCatalog(args) => run_validate_catalog(&args, stdout_sink),
        Command::Sinks(args) => run_sinks(&args, stdout_sink),
    }
}

fn load_packs_path(path: &Path, build: &str) -> Result<Vec<LocusSpec>, String> {
    if path.is_file() {
        let text = fs::read_to_string(path)
            .map_err(|e| format!("failed reading pack '{}': {e}", path.display()))?;
        let spec = load_pack_json(&text, build)
            .map_err(|e| format!("invalid pack '{}': {e}", path.display()))?;
        return Ok(vec![spec]);
    }
    if !path.is_dir() {
        return Err(format!("packs path '{}' does not exist", path.display()));
    }
    let mut entries: Vec<_> = fs::read_dir(path)
        .map_err(|e| format!("failed reading directory '{}': {e}", path.display()))?
        .collect::<Result<Vec<_>, _>>()
        .map_err(|e| e.to_string())?;
    entries.sort_by_key(fs::DirEntry::file_name);

    let mut candidate_files = Vec::new();
    for entry in entries {
        let p = entry.path();
        if p.is_dir() {
            let nested = p.join("pack.json");
            if nested.is_file() {
                candidate_files.push(nested);
            }
        } else if p.extension().and_then(|s| s.to_str()) == Some("json") {
            candidate_files.push(p);
        }
    }
    if candidate_files.is_empty() {
        return Err(format!("no pack JSON files found in '{}'", path.display()));
    }
    let mut loci = Vec::with_capacity(candidate_files.len());
    for file_path in candidate_files {
        let text = fs::read_to_string(&file_path)
            .map_err(|e| format!("failed reading '{}': {e}", file_path.display()))?;
        match load_pack_json(&text, build) {
            Ok(spec) => loci.push(spec),
            // A directory is a pack set: a pack without this build is skipped, not fatal.
            Err(e) if is_missing_build(&e, build) => {
                let _ = writeln!(
                    io::stderr().lock(),
                    "tralala: note: skipping pack '{}': {e}",
                    file_path.display()
                );
            }
            Err(e) => return Err(format!("invalid pack '{}': {e}", file_path.display())),
        }
    }
    Ok(loci)
}

/// Whether pack loading failed only because the pack has no coordinates on `build`.
// ponytail: matches the pack.rs message; a typed CoreError variant would be sturdier.
fn is_missing_build(err: &tralala_core::error::CoreError, build: &str) -> bool {
    err.to_string().ends_with(&format!("lacks build '{build}'"))
}

fn detect_catalog_format(path: &Path, text: &str, requested: CatalogFormat) -> CatalogFormat {
    if requested != CatalogFormat::Auto {
        return requested;
    }
    let trimmed = text.trim_start();
    if trimmed.starts_with('{') && trimmed.contains("tralala-locus-pack") {
        return CatalogFormat::Pack;
    }
    if trimmed.starts_with('[')
        || trimmed.starts_with('{')
        || path.extension().and_then(|s| s.to_str()) == Some("json")
    {
        return CatalogFormat::Eh;
    }
    let has_trgt_tags = text
        .lines()
        .find(|l| !l.trim().is_empty() && !l.starts_with('#'))
        .is_some_and(|l| l.contains("ID=") && l.contains("MOTIFS="));
    if has_trgt_tags {
        CatalogFormat::Trgt
    } else {
        CatalogFormat::Bed
    }
}

fn load_catalog_file(
    path: &Path,
    fmt: CatalogFormat,
    build: &str,
) -> Result<Vec<LocusSpec>, String> {
    let text = fs::read_to_string(path)
        .map_err(|e| format!("failed reading catalog '{}': {e}", path.display()))?;
    let resolved = detect_catalog_format(path, &text, fmt);
    let res = match resolved {
        CatalogFormat::Pack => load_pack_json(&text, build).map(|s| vec![s]),
        CatalogFormat::Eh => parse_eh_catalog(&text),
        CatalogFormat::Trgt => parse_trgt_catalog(&text),
        CatalogFormat::Bed | CatalogFormat::Auto => parse_bed_catalog(&text),
    };
    res.map_err(|e| format!("catalog parse error in '{}': {e}", path.display()))
}

pub(crate) fn load_combined_catalog(
    packs: Option<&Path>,
    catalog: Option<&Path>,
    fmt: CatalogFormat,
    build: &str,
) -> Result<Vec<LocusSpec>, String> {
    let pack_loci = packs.map(|p| load_packs_path(p, build)).transpose()?;
    let cat_loci = catalog
        .map(|c| load_catalog_file(c, fmt, build))
        .transpose()?;
    // A pack replaces the catalog line for the same locus (#7, #33, design §4.4).
    let all = merge_pack_overrides(pack_loci.unwrap_or_default(), cat_loci.unwrap_or_default())
        .map_err(|e| format!("pack set on build {build}: {e}"))?;
    if all.is_empty() {
        return Err("catalog contains 0 loci".to_owned());
    }
    let mut seen_ids = HashSet::with_capacity(all.len());
    for loc in &all {
        if !seen_ids.insert(loc.id.as_str()) {
            return Err(format!(
                "duplicate locus ID '{}' in combined catalog",
                loc.id
            ));
        }
    }
    Ok(all)
}

/// Worker stack for the Rayon pool, which decodes CRAM. In the fat-LTO release build noodles'
/// rANS-Nx16 decoder inlines three 256 KiB order-1 tables (768 KiB frame) and recurses once
/// for striped streams under a 516 KiB block decoder: ~2.07 MiB, past Rayon's 2 MiB default
/// (CRAM 3.1 striped read names overflowed). 4 MiB is ~2x the measured need; untouched
/// pages are never committed, so the cost is address space only.
const WORKER_STACK_BYTES: usize = 4 << 20;

fn build_pool(threads: usize) -> Result<rayon::ThreadPool, String> {
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads.max(1))
        .stack_size(WORKER_STACK_BYTES)
        .build()
        .map_err(|e| format!("failed building Rayon thread pool: {e}"))
}

fn genotype_dataset_parallel(
    ds: &HarvestedDataset,
    cfg: &GenotypeConfig,
    pool: &rayon::ThreadPool,
) -> Vec<LocusCall> {
    let inputs: Vec<HeldLocusInput<'_>> = (0..ds.loci.len())
        .map(|i| HeldLocusInput {
            locus: &ds.loci[i],
            ref_ctx: &ds.ref_contexts[i],
            reads: &ds.locus_reads[i],
        })
        .collect();

    pool.install(|| genotype_batch_with_irr_deconv(&inputs, cfg, &ds.global_irr_pool))
}

/// With `TRL_DBG` set: the capture efficiency, one stderr line per pooled motif with its pure-pair count, then one per
/// `BAM` I/O source with its fetch and read counters.
fn debug_irr_pool(ds: &HarvestedDataset) {
    if std::env::var_os("TRL_DBG").is_none() {
        return;
    }
    let mut err = io::stderr().lock();
    let eta = ds.global_irr_pool.capture_efficiency;
    let _ = writeln!(err, "tralala: dbg: irr_pool capture_efficiency={eta:.6}");
    for (motif, pairs) in &ds.global_irr_pool.counts_by_motif {
        let _ = writeln!(
            err,
            "tralala: dbg: irr_pool motif={} pairs={pairs}",
            String::from_utf8_lossy(motif)
        );
    }
    for (src, c) in tralala_io::io_stats::snapshot() {
        let _ = writeln!(
            err,
            "tralala: dbg: io source={} intervals={} merged={} widest_bp={} fetches={} chunks={} reads={} bytes={} records={}",
            src.name(),
            c.intervals,
            c.merged,
            c.widest_bp,
            c.fetches,
            c.chunks,
            c.reads,
            c.bytes,
            c.records
        );
    }
}

fn is_cram(path: &Path) -> bool {
    path.extension()
        .is_some_and(|e| e.eq_ignore_ascii_case("cram"))
}

/// `.cram` goes through the `cram` feature's reader; everything else is `BAM` (or `-`).
fn harvest_alignments(
    path: &Path,
    args: &CallArgs,
    fasta: &IndexedFasta,
    raw_loci: &[LocusSpec],
    sinks: (&[SinkTract], usize, u64, u64, SinkGateParams),
) -> Result<HarvestedDataset, String> {
    if is_cram(path) {
        #[cfg(feature = "cram")]
        return tralala_io::harvest::harvest_cram_loci(
            (path, &args.reference),
            fasta,
            raw_loci,
            args.tech,
            (sinks.0, sinks.1, sinks.2, sinks.4),
        )
        .map_err(|e| format!("CRAM harvest failed on '{}': {e}", path.display()));
        #[cfg(not(feature = "cram"))]
        return Err(format!(
            "'{}' is CRAM, but this build has no `cram` feature; rebuild with `--features cram`, or pipe: samtools view -u -T REF x.cram | tralala call -r - ...",
            path.display()
        ));
    }
    harvest_bam_loci(path, fasta, raw_loci, args.tech, sinks)
        .map_err(|e| format!("BAM harvest failed on '{}': {e}", path.display()))
}

/// Sink tracts for `call` (FASTQ input harvests none) and their pre-harvest label.
fn load_irr_sinks(
    args: &CallArgs,
    fasta: &IndexedFasta,
) -> Result<(Vec<SinkTract>, String), String> {
    let chr1_len = fasta.contig_len("chr1").or_else(|| fasta.contig_len("1"));
    let off = if args.no_irr_sinks {
        Some("off")
    } else {
        args.bam.is_none().then_some("off:fastq")
    };
    select_irr_sinks(off, args.irr_sinks.as_deref(), chr1_len)
}

/// Catalogue size above which `call` warns (design §4.10).
const SCALE_WARN_LOCI: usize = 50_000;

/// Short-read model parameters: defaults, overridden by the `--model-params` JSON object.
/// `--model-params` (defaults without it) and, for the `##tralala_model_params=` provenance
/// line, the override file re-serialized compactly with sorted keys.
fn load_model_params(path: Option<&Path>) -> Result<(ShortModelParams, Option<String>), String> {
    let Some(path) = path else {
        return Ok((ShortModelParams::default(), None));
    };
    let text = fs::read_to_string(path)
        .map_err(|e| format!("failed reading --model-params '{}': {e}", path.display()))?;
    let invalid =
        |e: &dyn std::fmt::Display| format!("invalid --model-params '{}': {e}", path.display());
    let params = ShortModelParams::from_json(&text).map_err(|e| invalid(&e))?;
    let value: serde_json::Value = serde_json::from_str(&text).map_err(|e| invalid(&e))?;
    Ok((params, Some(value.to_string())))
}

/// Harvests locus reads from the `BAM` or `FASTQ` input of `args`.
fn harvest_reads(
    args: &CallArgs,
    fasta: &IndexedFasta,
    raw_loci: &[LocusSpec],
    sinks: (&[SinkTract], usize, u64, u64, SinkGateParams),
) -> Result<HarvestedDataset, String> {
    if let Some(ref bam_path) = args.bam {
        harvest_alignments(bam_path, args, fasta, raw_loci, sinks)
    } else if let Some(ref fq1) = args.fastq {
        harvest_fastq_loci(
            fq1,
            args.fastq2.as_deref(),
            fasta,
            raw_loci,
            (args.tech, sinks.4.pure_irr),
        )
        .map_err(|e| format!("FASTQ harvest failed on '{}': {e}", fq1.display()))
    } else {
        Err("missing input reads".to_owned())
    }
}

/// `--sex`, or the harvest's inferred karyotype, with its [`SexReport`]; `--sex auto` notes the
/// inferred karyotype on `stderr`, or a fallback that matters for sex chromosomes.
fn call_sex(sex: SexArg, ds: &HarvestedDataset, p: &SexInferenceParams) -> (Karyotype, SexReport) {
    let (inferred, fallback) = ds.infer_sex(p);
    // Ratios only from whole-genome-like counts: on a panel or window they mean nothing.
    let ratios = ds
        .sex_counts
        .filter(|_| !fallback)
        .and_then(|c| c.auto_ratios());
    let (karyotype, source) = match sex {
        SexArg::Fixed(k) => (k, "user"),
        SexArg::Auto if fallback => (inferred, "fallback"),
        SexArg::Auto => (inferred, "auto"),
    };
    let mut err = io::stderr().lock();
    if source == "auto"
        && let Some((x, y)) = ratios
    {
        let label = karyotype.label();
        let _ = writeln!(
            err,
            "tralala: note: --sex auto: {label} (X/auto {x:.2}, Y/auto {y:.2})"
        );
    }
    if source == "fallback"
        && ds
            .loci
            .iter()
            .any(|l| l.chrom_class != ChromClass::Autosome)
    {
        let _ = writeln!(
            err,
            "tralala: note: --sex auto fell back to XX (insufficient whole-genome index counts); pass --sex XY if male"
        );
    }
    let report = SexReport {
        value: karyotype.label(),
        source,
        x_auto_ratio: ratios.map(|r| r.0),
        y_auto_ratio: ratios.map(|r| r.1),
    };
    (karyotype, report)
}

/// Warns above `SCALE_WARN_LOCI` loci.
fn warn_scale(n_loci: usize) {
    if n_loci > SCALE_WARN_LOCI {
        // ponytail: every locus's reads are held at once; genome-wide batching is issue #11 (v0.3).
        let _ = writeln!(
            io::stderr().lock(),
            "tralala: warning: {n_loci} loci; memory grows with the catalogue above {SCALE_WARN_LOCI}; shard it (README: Large catalogues)"
        );
    }
}

fn run_call<W: Write>(args: &CallArgs, stdout_sink: &mut W) -> Result<(), String> {
    let (short_model, overrides) = load_model_params(args.model_params.as_deref())?;
    let fasta = IndexedFasta::open(&args.reference).map_err(|e| {
        format!(
            "failed opening reference '{}': {e}",
            args.reference.display()
        )
    })?;
    let raw_loci = load_combined_catalog(
        args.packs.as_deref(),
        args.catalog.as_deref(),
        args.catalog_format,
        &args.build,
    )?;
    warn_scale(raw_loci.len());

    let (mut sinks, sinks_label) = load_irr_sinks(args, &fasta)?;
    drop_unused_long_tracts(&mut sinks, args.assay, &short_model);
    let m = &short_model;
    let (rescue_cap, window_bp) = (m.max_rescue_windows_per_locus, m.sink_fetch_window_bp);
    let (gap, gate) = (m.io_merge_gap_bytes, m.sink_gate);
    let pool = build_pool(args.threads)?;
    tralala_core::phase::mark("catalog+fasta+sinks load");
    let fetch = (&sinks[..], rescue_cap, window_bp, gap, gate);
    let ds = pool.install(|| harvest_reads(args, &fasta, &raw_loci, fetch))?;
    debug_irr_pool(&ds);

    let (sex, sex_report) = call_sex(args.sex, &ds, &short_model.sex);
    let effective_tech = if args.tech == TechMode::Auto {
        ds.platform_hint.unwrap_or(TechMode::Auto)
    } else {
        args.tech
    };
    let cfg = GenotypeConfig {
        tech: effective_tech,
        assay: args.assay,
        pcr: args.pcr,
        sex,
        max_long_reads: args.max_long_reads,
        short_model,
    };
    let sample_name = args.sample.as_deref().unwrap_or(&ds.sample_name);
    let calls = genotype_dataset_parallel(&ds, &cfg, &pool);
    let sinks_label = harvested_label(
        sinks_label,
        sinks.iter().filter(|t| !t.long_read).count(),
        ds.irr_sinks_used,
        effective_tech.is_long_read(),
    );
    emit_call_outputs(
        args,
        (sample_name, &sinks_label, &sex_report, overrides.as_deref()),
        (&ds.contigs, &cfg.short_model),
        &calls,
        stdout_sink,
    )?;
    tralala_core::phase::mark("output write");
    Ok(())
}

/// `head` is the sample name, the reference sinks label (`##tralala_sinks=`, `JSON` `irr_sinks`),
/// the sex report (`##tralala_sex=`, `JSON` `sex`) and the `--model-params` overrides
/// (`##tralala_model_params=`, only when given).
fn emit_call_outputs<W: Write>(
    args: &CallArgs,
    head: (&str, &str, &SexReport, Option<&str>),
    (contigs, model): (&[(String, u64)], &ShortModelParams),
    calls: &[LocusCall],
    stdout_sink: &mut W,
) -> Result<(), String> {
    let mut bw = open_output(args.vcf_out.as_deref(), stdout_sink, "VCF")?;
    let (sample_name, sinks_label, sex, overrides) = head;
    let pass_gq = model.pass_gq;
    let mut meta = vec![
        format!("##tralala_sinks={sinks_label}"),
        format!("##tralala_sex=<Value={},Source={}>", sex.value, sex.source),
    ];
    meta.push(format!(
        "##tralala_low_gq_below=<ShortRead={},LongRead={}>",
        pass_gq.low_gq_below_short, pass_gq.low_gq_below_long
    ));
    // Only with the flag on, so a flag-off header stays byte-identical to the one before it.
    let shared = model.sink_gate.pool_shared.enabled;
    meta.extend(shared.then(|| pool_shared::POOL_SHARED_META.to_owned()));
    meta.extend(overrides.map(|j| format!("##tralala_model_params={j}")));
    write_vcf_filtered(&mut bw, (sample_name, &meta), contigs, calls, pass_gq)
        .map_err(|e| e.to_string())?;
    bw.flush().map_err(|e| e.to_string())?;
    drop(bw);

    if let Some(ref json_path) = args.json_out {
        let mut bw = open_output(file_or_stdout(json_path), stdout_sink, "JSON")?;
        let head = (sample_name, Some(sinks_label), Some(sex));
        write_json_report_with_sinks(&mut bw, head, contigs, calls).map_err(|e| e.to_string())?;
        bw.flush().map_err(|e| e.to_string())?;
    }

    if let Some(ref tsv_path) = args.tsv_out {
        let mut bw = open_output(file_or_stdout(tsv_path), stdout_sink, "TSV")?;
        write_tsv_report(&mut bw, sample_name, contigs, calls).map_err(|e| e.to_string())?;
        bw.flush().map_err(|e| e.to_string())?;
    }
    Ok(())
}

/// `-` selects `stdout` (`None`).
fn file_or_stdout(path: &Path) -> Option<&Path> {
    (path.as_os_str() != "-").then_some(path)
}

/// Buffered writer on `path`, or on `stdout_sink` when `path` is `None`.
fn open_output<'a, W: Write>(
    path: Option<&Path>,
    stdout_sink: &'a mut W,
    what: &str,
) -> Result<BufWriter<Box<dyn Write + 'a>>, String> {
    let sink: Box<dyn Write + 'a> = match path {
        Some(p) => Box::new(
            File::create(p)
                .map_err(|e| format!("failed creating {what} '{}': {e}", p.display()))?,
        ),
        None => Box::new(stdout_sink),
    };
    Ok(BufWriter::with_capacity(OUT_BUF_BYTES, sink))
}

/// The catalogue's canonical motifs, sorted (what `tralala sinks` scans for).
pub(crate) fn catalogue_motifs(loci: &[LocusSpec]) -> BTreeSet<Vec<u8>> {
    loci.iter()
        .flat_map(|l| l.canonical_motifs.iter().cloned())
        .collect()
}

/// IUPAC classes of the catalogue loci whose units differ at one position (`(GCN)n`: `CNG`).
pub(crate) fn catalogue_degenerate_motifs(loci: &[LocusSpec]) -> BTreeSet<Vec<u8>> {
    loci.iter()
        .filter_map(|l| degenerate_motif(&l.motifs_ref_oriented))
        .collect()
}

/// Scans every reference contig for pure tracts of the catalogue's motifs (and with
/// `--all-motifs-up-to`, of every short motif), and for mixed-unit tracts of its degenerate
/// classes.
fn run_sinks<W: Write>(args: &SinksArgs, stdout_sink: &mut W) -> Result<(), String> {
    let mut wanted = all_canonical_motifs(args.all_motifs_up_to.unwrap_or(0));
    let mut classes = BTreeSet::new();
    if args.packs.is_some() || args.catalog.is_some() {
        let (p, c) = (args.packs.as_deref(), args.catalog.as_deref());
        let loci = load_combined_catalog(p, c, args.catalog_format, &args.build)?;
        wanted.extend(catalogue_motifs(&loci));
        classes = catalogue_degenerate_motifs(&loci);
    }
    let fasta = IndexedFasta::open(&args.reference)
        .map_err(|e| format!("failed opening FASTA '{}': {e}", args.reference.display()))?;
    let (mut tracts, mut long_tracts, mut mixed) = (Vec::new(), Vec::new(), Vec::new());
    for chrom in fasta.contig_names() {
        let len = fasta.contig_len(chrom).unwrap_or(0);
        let seq = fasta
            .fetch_slice(chrom, 0, len)
            .map_err(|e| format!("FASTA fetch {chrom}: {e}"))?;
        let to_tract = |long_read| {
            move |(start0, end, motif)| SinkTract {
                chrom: chrom.clone(),
                start0,
                end,
                motif,
                long_read,
            }
        };
        tracts.extend(
            find_pure_tracts(&seq, &wanted, args.min_bp)
                .into_iter()
                .map(to_tract(false)),
        );
        long_tracts.extend(
            find_period_tracts(&seq, &wanted, args.long_min_bp)
                .into_iter()
                .map(to_tract(true)),
        );
        mixed.extend(
            find_degenerate_tracts(&seq, &classes, &wanted, args.min_bp)
                .into_iter()
                .map(to_tract(false)),
        );
    }
    let motifs: Vec<_> = wanted
        .union(&classes)
        .map(|m| String::from_utf8_lossy(m))
        .collect();
    let mut bed = format!("#motifs\t{}\n", motifs.join(","));
    let none = BTreeMap::new();
    for (t, n, per) in [
        (tracts, args.max_per_motif, &args.motif_max),
        (long_tracts, args.long_max_per_motif, &none),
        (mixed, args.mixed_max_per_motif, &args.mixed_motif_max),
    ] {
        bed.push_str(&write_sink_bed(&keep_longest_per_motif(t, n, per)));
    }
    match &args.out {
        Some(p) => fs::write(p, bed).map_err(|e| format!("failed writing '{}': {e}", p.display())),
        None => stdout_sink
            .write_all(bed.as_bytes())
            .map_err(|e| e.to_string()),
    }
}

fn run_profile<W: Write>(args: &ProfileArgs, stdout_sink: &mut W) -> Result<(), String> {
    let prof = profile_bam_file(&args.bam)
        .map_err(|e| format!("BAM profiling failed on '{}': {e}", args.bam.display()))?;
    if let Some(ref out_path) = args.out {
        let file = File::create(out_path)
            .map_err(|e| format!("failed creating '{}': {e}", out_path.display()))?;
        let mut bw = BufWriter::with_capacity(OUT_BUF_BYTES, file);
        write_profile_tsv(&mut bw, &prof).map_err(|e| e.to_string())?;
        bw.flush().map_err(|e| e.to_string())
    } else {
        let mut bw = BufWriter::with_capacity(OUT_BUF_BYTES, stdout_sink);
        write_profile_tsv(&mut bw, &prof).map_err(|e| e.to_string())?;
        bw.flush().map_err(|e| e.to_string())
    }
}

fn run_validate_catalog<W: Write>(
    args: &ValidateCatalogArgs,
    stdout_sink: &mut W,
) -> Result<(), String> {
    let loci = load_combined_catalog(
        args.packs.as_deref(),
        args.catalog.as_deref(),
        args.catalog_format,
        &args.build,
    )?;
    let fasta = match &args.reference {
        Some(p) => Some(
            IndexedFasta::open(p)
                .map_err(|e| format!("failed opening reference '{}': {e}", p.display()))?,
        ),
        None => None,
    };
    if let Some(ref fa) = fasta {
        for loc in &loci {
            resolve_locus_and_context(loc, fa, TechMode::ShortRead)
                .map_err(|e| format!("reference validation failed for locus '{}': {e}", loc.id))?;
        }
    }

    if let Some(ref out_path) = args.out {
        let file = File::create(out_path)
            .map_err(|e| format!("failed creating '{}': {e}", out_path.display()))?;
        let mut bw = BufWriter::with_capacity(OUT_BUF_BYTES, file);
        write_catalog_summary(&mut bw, &loci)
    } else {
        let mut bw = BufWriter::with_capacity(OUT_BUF_BYTES, stdout_sink);
        write_catalog_summary(&mut bw, &loci)
    }
}

fn write_catalog_summary<W: Write>(writer: &mut W, loci: &[LocusSpec]) -> Result<(), String> {
    writeln!(
        writer,
        "locus_id\tchrom\tstart0\tend\tbranches\tvariants\tmotifs\tstruc"
    )
    .map_err(|e| e.to_string())?;
    for loc in loci {
        let motifs = loc
            .motifs_ref_oriented
            .iter()
            .map(|m| String::from_utf8_lossy(m).into_owned())
            .collect::<Vec<_>>()
            .join(",");
        writeln!(
            writer,
            "{}\t{}\t{}\t{}\t{}\t{}\t{motifs}\t{}",
            loc.id,
            loc.chrom,
            loc.start0,
            loc.end,
            loc.branches.len(),
            loc.variants.len(),
            loc.struc_summary,
        )
        .map_err(|e| e.to_string())?;
    }
    writer.flush().map_err(|e| e.to_string())
}
