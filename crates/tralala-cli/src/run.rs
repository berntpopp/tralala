//! Subcommand execution engine (`call`, `sinks`) with deterministic `Rayon` reduction.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::io::{self, Write};
use std::path::Path;

use tralala_core::catalog::{
    ChromClass, Karyotype, LocusSpec, SexInferenceParams, SexReport, opposite_strand_note,
};
use tralala_core::genotype::haplotags::{hp_tagged_counts, untagged_note};
use tralala_core::genotype::{
    GenotypeConfig, HeldLocusInput, LocusCall, ShortModelParams, TechMode,
    genotype_batch_with_irr_deconv, reference_mismatch,
};
use tralala_io::fasta::IndexedFasta;
use tralala_io::harvest::{
    HarvestedDataset, SinkSweep, SinkTract, harvest_bam_loci, harvest_fastq_loci,
    ref_sinks::{
        all_canonical_motifs, degenerate_motif, find_degenerate_tracts, find_period_tracts,
        find_pure_tracts, keep_longest_per_motif, write_sink_bed,
    },
};

use crate::build_check::BuildCheck;
use crate::catalog::{load_combined_catalog, warn_opposite_strands};
use crate::cli::{CallArgs, Command, SexArg, SinksArgs};
use crate::emit::{CallOutputs, OutputHead, vcf_meta};
use crate::input_notes::{warn_inputs, warn_no_reads, warn_samples};
use crate::inspect::{run_profile, run_validate_catalog};
use crate::output::{prepare_single, write_single};
use crate::provenance::{InputFile, RunSources, text_input};
use crate::sinks::{
    drop_unused_long_tracts, harvested_label, reference_build, sample_tract_survival,
    select_irr_sinks,
};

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
        Command::Report(args) => crate::report::run_report(&args, stdout_sink),
    }
}

/// Worker stack for the Rayon pool, which decodes CRAM. In the fat-LTO release build noodles'
/// rANS-Nx16 decoder inlines three 256 KiB order-1 tables (768 KiB frame) and recurses once
/// for striped streams under a 516 KiB block decoder: ~2.07 MiB, past Rayon's 2 MiB default
/// (CRAM 3.1 striped read names overflowed). 4 MiB is ~2x the measured need; untouched
/// pages are never committed, so the cost is address space only.
const WORKER_STACK_BYTES: usize = 4 << 20;

/// Worker threads allowed on a machine with fewer cores: some runs oversubscribe on purpose, but
/// thousands of threads only compete for the scheduler (1,000 took 44 s for a 0.25 s run).
const MAX_OVERSUBSCRIBED_THREADS: usize = 64;

/// `threads` cut to the larger of `cores` and [`MAX_OVERSUBSCRIBED_THREADS`].
fn usable_threads(threads: usize, cores: usize) -> usize {
    threads.clamp(1, cores.max(MAX_OVERSUBSCRIBED_THREADS))
}

fn build_pool(threads: usize) -> Result<rayon::ThreadPool, String> {
    let cores = std::thread::available_parallelism().map_or(1, std::num::NonZero::get);
    let used = usable_threads(threads, cores);
    if used < threads {
        let _ = writeln!(
            io::stderr().lock(),
            "tralala: warning: --threads {threads} on {cores} cores: using {used} (the output does not depend on it)"
        );
    }
    rayon::ThreadPoolBuilder::new()
        .num_threads(used)
        .stack_size(WORKER_STACK_BYTES)
        .build()
        .map_err(|e| format!("failed building Rayon thread pool: {e}"))
}

fn genotype_dataset_parallel(
    ds: &HarvestedDataset,
    cfg: &GenotypeConfig,
    pool: &rayon::ThreadPool,
    mismatch: &[String],
) -> Vec<LocusCall> {
    let inputs: Vec<HeldLocusInput<'_>> = (0..ds.loci.len())
        .map(|i| HeldLocusInput {
            locus: &ds.loci[i],
            ref_ctx: &ds.ref_contexts[i],
            reads: &ds.locus_reads[i],
        })
        .collect();

    let mut calls =
        pool.install(|| genotype_batch_with_irr_deconv(&inputs, cfg, &ds.global_irr_pool));
    for call in (calls.iter_mut()).filter(|c| mismatch.contains(&c.locus_id)) {
        reference_mismatch::mark(call);
    }
    calls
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

/// What the harvest shows on `stderr`: no reads at all, catalogue motifs on the other strand, and
/// with `TRL_DBG` the pool and I/O counters.
fn note_harvest(ds: &HarvestedDataset) {
    warn_no_reads(&ds.locus_reads);
    let loci = ds.loci.iter().zip(&ds.ref_contexts);
    warn_opposite_strands(loci.filter_map(|(l, ctx)| opposite_strand_note(l, ctx)));
    debug_irr_pool(ds);
}

pub(crate) fn is_cram(path: &Path) -> bool {
    path.extension()
        .is_some_and(|e| e.eq_ignore_ascii_case("cram"))
}

/// `.cram` goes through the `cram` feature's reader; everything else is `BAM` (or `-`).
fn harvest_alignments(
    path: &Path,
    args: &CallArgs,
    fasta: &IndexedFasta,
    raw_loci: &[LocusSpec],
    sweep: &SinkSweep<'_>,
) -> Result<HarvestedDataset, String> {
    if !args.more_reads.is_empty() {
        return harvest_pooled(args, fasta, raw_loci, sweep);
    }
    if is_cram(path) {
        #[cfg(feature = "cram")]
        return tralala_io::harvest::harvest_cram_loci(
            (path, &args.reference),
            fasta,
            raw_loci,
            (args.tech, args.assay),
            *sweep,
        )
        .map_err(|e| format!("CRAM harvest failed on '{}': {e}", path.display()));
        #[cfg(not(feature = "cram"))]
        return Err(format!(
            "'{}' is CRAM, but this build has no `cram` feature; rebuild with `--features cram`, or pipe: samtools view -u -T REF x.cram | tralala call -r - ...",
            path.display()
        ));
    }
    harvest_bam_loci(path, fasta, raw_loci, (args.tech, args.assay), *sweep)
        .map_err(|e| format!("BAM harvest failed on '{}': {e}", path.display()))
}

/// Every `-r` input, as given.
pub(crate) fn read_paths(args: &CallArgs) -> Vec<std::path::PathBuf> {
    args.bam.iter().chain(&args.more_reads).cloned().collect()
}

/// Several `-r` inputs of one sample, pooled; warns of an input mostly duplicating another.
fn harvest_pooled(
    args: &CallArgs,
    fasta: &IndexedFasta,
    raw_loci: &[LocusSpec],
    sweep: &SinkSweep<'_>,
) -> Result<HarvestedDataset, String> {
    let paths = read_paths(args);
    let inputs = (paths.as_slice(), args.reference.as_path());
    let (ds, counts) = tralala_io::harvest::harvest_pooled_loci(
        inputs,
        fasta,
        raw_loci,
        (args.tech, args.assay),
        *sweep,
    )
    .map_err(|e| format!("harvest failed: {e}"))?;
    let mut err = io::stderr().lock();
    for c in counts.iter().filter(|c| 2 * c.duplicates > c.fetched) {
        let _ = writeln!(
            err,
            "tralala: warning: {} of {} reads fetched from '{}' duplicate another --reads input (the same run twice?); each counts once",
            c.duplicates,
            c.fetched,
            c.path.display()
        );
    }
    Ok(ds)
}

/// `##tralala_inputs=<a.bam,b.bam>`, the sorted basenames of pooled inputs (`None` for one).
fn inputs_line(args: &CallArgs) -> Option<String> {
    if args.more_reads.is_empty() {
        return None;
    }
    let mut names: Vec<String> = read_paths(args)
        .iter()
        .map(|p| {
            p.file_name()
                .unwrap_or(p.as_os_str())
                .to_string_lossy()
                .into_owned()
        })
        .collect();
    names.sort();
    Some(format!("##tralala_inputs=<{}>", names.join(",")))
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

/// The short-read model parameters of a run.
struct ModelParams {
    params: ShortModelParams,
    /// The override file re-serialized compactly with sorted keys (`##tralala_model_params=`).
    overrides: Option<String>,
    /// The override file as read, for the provenance.
    file: Option<InputFile>,
}

/// The defaults, overridden by the `--model-params` `JSON` object if one is given.
fn load_model_params(path: Option<&Path>) -> Result<ModelParams, String> {
    let Some(path) = path else {
        return Ok(ModelParams {
            params: ShortModelParams::default(),
            overrides: None,
            file: None,
        });
    };
    let text = fs::read_to_string(path)
        .map_err(|e| format!("failed reading --model-params '{}': {e}", path.display()))?;
    let invalid =
        |e: &dyn std::fmt::Display| format!("invalid --model-params '{}': {e}", path.display());
    let value: serde_json::Value = serde_json::from_str(&text).map_err(|e| invalid(&e))?;
    // serde would fill the parameters from an array by position.
    if !value.is_object() {
        return Err(invalid(&"want a JSON object of parameter names"));
    }
    Ok(ModelParams {
        params: ShortModelParams::from_json(&text).map_err(|e| invalid(&e))?,
        overrides: Some(value.to_string()),
        file: Some(text_input("model_params", path, &text)),
    })
}

/// Harvests locus reads from the `BAM` or `FASTQ` input of `args`.
fn harvest_reads(
    args: &CallArgs,
    fasta: &IndexedFasta,
    raw_loci: &[LocusSpec],
    sweep: &SinkSweep<'_>,
) -> Result<HarvestedDataset, String> {
    if let Some(ref bam_path) = args.bam {
        warn_inputs(&read_paths(args));
        let ds = harvest_alignments(bam_path, args, fasta, raw_loci, sweep)?;
        let used = args.sample.as_deref().unwrap_or(&ds.sample_name);
        warn_samples(&ds.header_samples, used);
        print_notes(&ds.notes);
        Ok(ds)
    } else if let Some(ref fq1) = args.fastq {
        let ds = harvest_fastq_loci(
            fq1,
            args.fastq2.as_deref(),
            fasta,
            raw_loci,
            (args.tech, sweep.model.sink_gate.pure_irr),
        )
        .map_err(|e| format!("FASTQ harvest failed on '{}': {e}", fq1.display()))?;
        print_notes(&ds.notes);
        Ok(ds)
    } else {
        Err("missing input reads".to_owned())
    }
}

/// `--sex`, or the harvest's inferred karyotype, with its [`SexReport`]; `--sex auto` notes the
/// inferred karyotype on `stderr`, or a fallback that matters for sex chromosomes. When the
/// whole-genome index counts fall back (panels), the harvested loci's flank depth decides.
fn call_sex(sex: SexArg, ds: &HarvestedDataset, p: &SexInferenceParams) -> (Karyotype, SexReport) {
    let (inferred, fallback) = ds.infer_sex(p);
    // Ratios only from whole-genome-like counts: on a panel or window they mean nothing.
    let ratios = ds
        .sex_counts
        .filter(|_| !fallback)
        .and_then(|c| c.auto_ratios());
    let by_depth = (fallback && sex == SexArg::Auto)
        .then(|| ds.infer_sex_from_loci(p))
        .flatten();
    let (karyotype, source, method) = match (sex, by_depth) {
        (SexArg::Fixed(k), _) => (k, "user", None),
        (SexArg::Auto, Some((k, _))) => (k, "auto", Some("locus_depth")),
        (SexArg::Auto, None) if fallback => (inferred, "fallback", None),
        (SexArg::Auto, None) => (inferred, "auto", Some("index_counts")),
    };
    let label = karyotype.label();
    let mut err = io::stderr().lock();
    if let Some((_, r)) = by_depth {
        let _ = writeln!(
            err,
            "tralala: note: --sex auto: {label} from locus depth (X/auto {r:.2}; X0 reads as XY)"
        );
    } else if source == "auto"
        && let Some((x, y)) = ratios
    {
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
            "tralala: note: --sex auto fell back to XX (insufficient whole-genome index counts and locus depth); pass --sex XY if male"
        );
    }
    let report = SexReport {
        value: label,
        source,
        method,
        x_auto_ratio: by_depth.map(|d| d.1).or(ratios.map(|r| r.0)),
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

/// `--tech auto` takes the platform the `BAM` header names, if any.
fn effective_tech(args: &CallArgs, platform_hint: Option<TechMode>) -> TechMode {
    if args.tech == TechMode::Auto {
        platform_hint.unwrap_or(TechMode::Auto)
    } else {
        args.tech
    }
}

/// Opens the indexed reference, with a hint when only its index is missing.
pub(crate) fn open_reference(path: &Path) -> Result<IndexedFasta, String> {
    let mut fai = path.as_os_str().to_os_string();
    fai.push(".fai");
    if path.is_file() && !Path::new(&fai).exists() {
        return Err(format!(
            "reference '{}' has no index '{}': make it with samtools faidx",
            path.display(),
            Path::new(&fai).display()
        ));
    }
    IndexedFasta::open(path)
        .map_err(|e| format!("failed opening reference '{}': {e}", path.display()))
}

/// What a `call` works on, from [`load_loci`].
struct RunLoci {
    loci: Vec<LocusSpec>,
    /// The run record so far, with `--json`.
    prov: Option<crate::provenance::Provenance>,
    /// IDs of the pack loci whose repeat the reference does not hold.
    mismatch: Vec<String>,
}

/// The locus set, the reference checked against its build, and the run record so far.
fn load_loci(
    args: &CallArgs,
    fasta: &IndexedFasta,
    started: u64,
    model_file: Option<InputFile>,
) -> Result<RunLoci, String> {
    let catalog = load_combined_catalog(
        args.packs.as_deref(),
        args.catalog.as_deref(),
        args.catalog_format,
        &args.build,
    )?;
    warn_scale(catalog.loci.len());
    let reads = crate::headers::read_all(args);
    let headers: Vec<_> = reads.iter().filter_map(|r| r.header.as_ref()).collect();
    let check = BuildCheck {
        build: &args.build,
        reference: &args.reference,
        fasta,
        headers: &headers,
    };
    let mismatch = check.run(&catalog)?;
    let sources = RunSources {
        catalog: &catalog.sources,
        reads: &reads,
        reference_build: reference_build(fasta),
        reference_mismatch: &mismatch,
    };
    let prov = crate::provenance::begin(args, started, &sources, model_file)?;
    Ok(RunLoci {
        loci: catalog.loci,
        prov,
        mismatch,
    })
}

fn run_call<W: Write>(args: &CallArgs, stdout_sink: &mut W) -> Result<(), String> {
    let (started, _) = crate::provenance::clock()?;
    let outputs = CallOutputs::prepare(args)?;
    let model = load_model_params(args.model_params.as_deref())?;
    let mut short_model = model.params;
    short_model.read_evidence.enabled |= args.read_evidence;
    let fasta = open_reference(&args.reference)?;
    let run = load_loci(args, &fasta, started, model.file)?;
    let mut prov = run.prov;

    let (mut sinks, sinks_label) = load_irr_sinks(args, &fasta)?;
    drop_unused_long_tracts(&mut sinks, args.assay, &short_model);
    let fetch = SinkSweep::new(&sinks, &short_model, args.assay);
    let pool = build_pool(args.threads)?;
    tralala_core::phase::mark("catalog+fasta+sinks load");
    let ds = pool.install(|| harvest_reads(args, &fasta, &run.loci, &fetch))?;
    note_harvest(&ds);

    let (sex, sex_report) = call_sex(args.sex, &ds, &short_model.sex);
    let effective_tech = effective_tech(args, ds.platform_hint);
    let skip_survival = effective_tech.is_long_read()
        || (effective_tech == TechMode::Auto && reads_look_unpaired_or_long(&ds.locus_reads));
    let (short_model, tract_label) = if skip_survival {
        (short_model, None)
    } else {
        pool.install(|| sample_tract_survival(args, &fasta, &sinks, &short_model))?
    };
    tralala_core::phase::mark("GC tract survival");
    let cfg = GenotypeConfig {
        tech: effective_tech,
        assay: args.assay,
        pcr: args.pcr,
        sex,
        max_long_reads: args.max_long_reads,
        short_model,
    };
    let sample = args.sample.as_deref().unwrap_or(&ds.sample_name);
    let calls = genotype_dataset_parallel(&ds, &cfg, &pool, &run.mismatch);
    let n_sinks = sinks.iter().filter(|t| !t.long_read).count();
    let long_read = effective_tech.is_long_read();
    let sinks_label = harvested_label(sinks_label, n_sinks, ds.irr_sinks_used, long_read);
    if let Some(p) = &mut prov {
        p.finish(sample, &ds, (args.tech, effective_tech), &calls)?;
    }
    let haplotags = note_untagged(&ds, effective_tech, &cfg.short_model, prov.as_mut());
    let head = OutputHead {
        sample,
        sinks_label: &sinks_label,
        sex: &sex_report,
        overrides: model.overrides.as_deref(),
        tract: tract_label.as_deref(),
        haplotags: haplotags.as_deref(),
        mismatch: &run.mismatch,
        provenance: prov.as_ref(),
    };
    let meta = vcf_meta(&head, &cfg.short_model, inputs_line(args));
    let context = (ds.contigs.as_slice(), &cfg.short_model);
    outputs.write((&head, &meta), context, &calls, stdout_sink)?;
    tralala_core::phase::mark("output write");
    Ok(())
}

/// `true` when harvested reads are all unpaired or mostly long (`>= 500` bp), so paired-end
/// `GC` tract survival (`frag_gc`) would collect zero fragments and should be skipped under
/// `--tech auto` (untagged long-read `BAM`s missing `@RG PL:`).
fn reads_look_unpaired_or_long(bags: &[tralala_core::genotype::ReadBag]) -> bool {
    let (mut n, mut paired, mut long) = (0_usize, 0_usize, 0_usize);
    for bag in bags {
        for (flag, len, _) in bag.shapes() {
            n += 1;
            paired += usize::from(flag & 0x1 != 0);
            long += usize::from(len >= 500);
        }
    }
    n > 0 && (paired == 0 || long * 2 >= n)
}

/// Long reads mostly without `HP` tags (`haplotags`, #106): logs the advice, notes it in the
/// `JSON` provenance and returns the `##tralala_haplotags=` line. Calls are unchanged.
fn note_untagged(
    ds: &HarvestedDataset,
    tech: TechMode,
    model: &ShortModelParams,
    prov: Option<&mut crate::provenance::Provenance>,
) -> Option<String> {
    let counts = hp_tagged_counts(&ds.loci, &ds.locus_reads);
    let note = untagged_note(tech, counts, &model.haplotags)?;
    let _ = writeln!(io::stderr().lock(), "tralala: warning: {}", note.message);
    if let Some(p) = prov {
        p.haplotags = Some(note.message);
    }
    Some(note.meta)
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

/// `sinks`: writes [`sinks_bed`].
fn run_sinks<W: Write>(args: &SinksArgs, stdout_sink: &mut W) -> Result<(), String> {
    let inputs = [
        Some(&args.reference),
        args.packs.as_ref(),
        args.catalog.as_ref(),
    ];
    let out = prepare_single(
        ("--reference, --packs or --catalog", &inputs),
        args.out.as_deref(),
        "BED",
    )?;
    let bed = sinks_bed(args)?;
    write_single(out, stdout_sink, |w| {
        w.write_all(bed.as_bytes()).map_err(|e| e.to_string())
    })
}

/// Scans every reference contig for pure tracts of the catalogue's motifs (and with
/// `--all-motifs-up-to`, of every short motif), and for mixed-unit tracts of its degenerate
/// classes.
fn sinks_bed(args: &SinksArgs) -> Result<String, String> {
    let mut wanted = all_canonical_motifs(args.all_motifs_up_to.unwrap_or(0));
    let mut classes = BTreeSet::new();
    if args.packs.is_some() || args.catalog.is_some() {
        let (p, c) = (args.packs.as_deref(), args.catalog.as_deref());
        let loci = load_combined_catalog(p, c, args.catalog_format, &args.build)?.loci;
        wanted.extend(catalogue_motifs(&loci));
        classes = catalogue_degenerate_motifs(&loci);
    }
    let fasta = open_reference(&args.reference)?;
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
    Ok(bed)
}

/// One `tralala: note:` line on `stderr` each.
pub(crate) fn print_notes(notes: &[String]) {
    let mut err = io::stderr().lock();
    for note in notes {
        let _ = writeln!(err, "tralala: note: {note}");
    }
}

#[cfg(test)]
mod tests {
    use super::{load_model_params, usable_threads};

    #[test]
    fn threads_are_cut_only_far_above_the_cores() {
        assert_eq!(usable_threads(1, 4), 1);
        assert_eq!(
            usable_threads(64, 4),
            64,
            "moderate oversubscription is kept"
        );
        assert_eq!(usable_threads(1_000, 4), 64);
        assert_eq!(usable_threads(128, 128), 128);
        assert_eq!(usable_threads(100_000, 128), 128);
        assert_eq!(usable_threads(0, 4), 1);
    }

    #[test]
    fn model_params_must_be_a_json_object() {
        let f = std::env::temp_dir().join(format!("tralala_mp_{}.json", std::process::id()));
        let load = |text: &str| {
            std::fs::write(&f, text).unwrap();
            load_model_params(Some(&f)).map(|m| m.overrides.unwrap())
        };
        assert_eq!(
            load(r#"{ "mosaic_min_reads": 2 }"#).unwrap(),
            r#"{"mosaic_min_reads":2}"#
        );
        for bad in ["[0.9]", "3", "null", "[]"] {
            let err = load(bad).unwrap_err();
            assert!(err.contains("JSON object"), "{bad}: {err}");
        }
        assert!(load(r#"{"no_such_key": 1}"#).is_err());
        let _ = std::fs::remove_file(&f);
    }
}
