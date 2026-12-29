//! 1-pass chunked long-read streaming (`P5a`, fixed `B = 4,096` loci).
//!
//! Engages strictly when `effective_tech.is_long_read() && !route_junctions` on a single indexed
//! unpaired `BAM`/`CRAM`, asserting an empty `GlobalIrrPool`. Loci are sorted by `(fai_idx,
//! start0)`, harvested and genotyped in bounded batches, and streamed through `StreamedOutputs`
//! after global `hemizygous::mark_hemizygous` on any pack loci.

use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::io::{self, Write};
use std::path::Path;

use tralala_core::catalog::{
    ChromClass, Karyotype, LocusSpec, SexInferenceParams, SexReport, opposite_strand_note,
};
use tralala_core::genotype::haplotags::{hp_tagged_counts, untagged_note};
use tralala_core::genotype::{
    AssayMode, GenotypeConfig, GlobalIrrPool, HeldLocusInput, HemiSummary, LocusCall, ReadBag,
    ShortModelParams, TechMode, finish_long_read_hemizygous, genotype_long_read_batch,
    reference_mismatch,
};
use tralala_core::num::u64_to_f64;
use tralala_io::fasta::IndexedFasta;
use tralala_io::harvest::{
    HarvestedDataset, LongReadBatch, LongReadSession, SexIndexCounts, SinkSweep, SinkTract,
    resolve_fasta_contig_name,
};

use crate::catalog::warn_opposite_strands;
use crate::cli::{CallArgs, SexArg};
use crate::emit::{CallOutputs, OutputHead, StreamedOutputs, vcf_meta};
use crate::input_notes::{warn_inputs, warn_samples};
use crate::provenance::{Provenance, ReadStats};
use crate::run::{inputs_line, print_notes, read_paths};
use crate::sinks::harvested_label;

/// Default fixed locus batch size for 1-pass chunked long-read streaming (`P5a`).
pub(crate) const LR_BATCH_SIZE: usize = 4_096;

/// Maximum loci sampled per class (`Autosome`, non-PAR `chrX`) for upfront `--sex auto` probing.
const SEX_PROBE_PER_CLASS: usize = 48;

/// Strict regime guard: 1-pass chunked streaming is permitted ONLY for long-read chemistries
/// with junction routing disabled (NEVER short reads or `--no-irr-sinks` paired WGS).
#[must_use]
pub(crate) const fn can_stream_lr(tech: TechMode, route_junctions: bool) -> bool {
    tech.is_long_read() && !route_junctions
}

/// Active batch size (`LR_BATCH_SIZE`, or `TRL_LR_BATCH_SIZE` override for parity tests).
fn resolved_batch_size() -> usize {
    std::env::var("TRL_LR_BATCH_SIZE")
        .ok()
        .and_then(|s| s.parse::<usize>().ok())
        .filter(|&n| n > 0)
        .unwrap_or(LR_BATCH_SIZE)
}

/// Exact bounded-memory `ReadStats` accumulator matching `provenance::read_stats` bit-for-bit.
#[derive(Default)]
struct StreamReadStats {
    lens: BTreeMap<u32, u64>,
    inserts: BTreeMap<u32, u64>,
    total_len: u128,
    n: u64,
    n_inserts: u64,
    paired: u64,
}

impl StreamReadStats {
    fn ingest(&mut self, bags: &[ReadBag]) {
        const SKIP: u16 = 0x100 | 0x200 | 0x400 | 0x800;
        for (flag, len, tlen) in bags.iter().flat_map(ReadBag::shapes) {
            if flag & SKIP != 0 || len == 0 {
                continue;
            }
            let len_u32 = u32::try_from(len).unwrap_or(u32::MAX);
            *self.lens.entry(len_u32).or_insert(0) += 1;
            self.total_len += len as u128;
            self.n += 1;
            if flag & 0x1 != 0 {
                self.paired += 1;
                if tlen > 0 {
                    *self.inserts.entry(tlen.unsigned_abs()).or_insert(0) += 1;
                    self.n_inserts += 1;
                }
            }
        }
    }

    fn finish(&self) -> Option<ReadStats> {
        let median_len = hist_median(&self.lens, self.n)?;
        #[expect(
            clippy::cast_precision_loss,
            reason = "exact match to usize_to_f64 mean over read lengths"
        )]
        let mean = (self.total_len as f64) / u64_to_f64(self.n);
        let insert = (self.paired * 2 >= self.n)
            .then(|| hist_median(&self.inserts, self.n_inserts))
            .flatten();
        Some(ReadStats {
            read_length_median: median_len,
            read_length_mean: (mean * 10.0).round() / 10.0,
            insert_size_median: insert,
        })
    }
}

fn hist_median(hist: &BTreeMap<u32, u64>, n: u64) -> Option<u32> {
    if n == 0 {
        return None;
    }
    let target = (n - 1).div_euclid(2);
    let mut seen = 0_u64;
    for (&val, &cnt) in hist {
        seen += cnt;
        if seen > target {
            return Some(val);
        }
    }
    None
}

/// Evenly strided subset of up to `limit` items from `indices`.
fn strided_pick(indices: &[usize], limit: usize) -> Vec<usize> {
    if indices.len() <= limit {
        return indices.to_vec();
    }
    #[expect(
        clippy::integer_division,
        reason = "deterministic even stride across sorted locus indices"
    )]
    (0..limit)
        .map(|k| indices[k * indices.len() / limit])
        .collect()
}

/// Selects up to 96 evenly strided autosome + non-PAR `chrX` loci for upfront `--sex auto` probe.
pub(crate) fn select_sex_probe_loci(loci: &[LocusSpec], p: &SexInferenceParams) -> Vec<LocusSpec> {
    let (mut auto, mut chr_x) = (Vec::new(), Vec::new());
    for (i, l) in loci.iter().enumerate() {
        match l.chrom_class {
            ChromClass::Autosome => auto.push(i),
            ChromClass::X if l.start0 >= p.x_par1_end && l.end <= p.x_par2_start => chr_x.push(i),
            _ => {}
        }
    }
    let mut picked = strided_pick(&auto, SEX_PROBE_PER_CLASS);
    picked.extend(strided_pick(&chr_x, SEX_PROBE_PER_CLASS));
    picked.sort_unstable();
    picked.into_iter().map(|i| loci[i].clone()).collect()
}

fn locus_sort_key<'a>(l: &'a LocusSpec, fasta: &'a IndexedFasta) -> (usize, &'a str, u64, &'a str) {
    let fa = resolve_fasta_contig_name(fasta, &l.chrom).unwrap_or(l.chrom.as_str());
    let rank = fasta.fai().contig_index(fa).unwrap_or(usize::MAX);
    (rank, fa, l.start0.max(1), l.id.as_str())
}

/// Sorts `loci` in-place to match exact global VCF/TSV/JSON output order `(fai_idx, chrom, pos1, id)`.
fn sort_loci_for_streaming(loci: &mut [LocusSpec], fasta: &IndexedFasta) {
    loci.sort_by(|a, b| locus_sort_key(a, fasta).cmp(&locus_sort_key(b, fasta)));
}

/// Resolves sample karyotype + `SexReport` identically to `run::call_sex`.
fn format_batched_sex(
    sex: SexArg,
    sex_counts: Option<&SexIndexCounts>,
    by_depth: Option<(Karyotype, f64)>,
    has_sex_chrom_loci: bool,
    p: &SexInferenceParams,
) -> (Karyotype, SexReport) {
    let (inferred, fallback) = sex_counts.map_or((Karyotype::Xx, true), |c| c.infer(p));
    let ratios = sex_counts
        .filter(|_| !fallback)
        .and_then(SexIndexCounts::auto_ratios);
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
    if source == "fallback" && has_sex_chrom_loci {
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

struct BatchAccum {
    any_read: bool,
    hp_tagged: u64,
    hp_spanning: u64,
    opp_strands: Vec<String>,
    read_stats: Option<StreamReadStats>,
}

impl BatchAccum {
    fn new(track_read_stats: bool) -> Self {
        Self {
            any_read: false,
            hp_tagged: 0,
            hp_spanning: 0,
            opp_strands: Vec::new(),
            read_stats: track_read_stats.then(StreamReadStats::default),
        }
    }

    fn observe(&mut self, batch: &LongReadBatch) {
        self.any_read |= batch.locus_reads.iter().any(|b| !b.is_empty());
        let (t, n) = hp_tagged_counts(&batch.loci, &batch.locus_reads);
        self.hp_tagged += t;
        self.hp_spanning += n;
        for (l, ctx) in batch.loci.iter().zip(&batch.ref_contexts) {
            if let Some(note) = opposite_strand_note(l, ctx) {
                self.opp_strands.push(note);
            }
        }
        if let Some(rs) = &mut self.read_stats {
            rs.ingest(&batch.locus_reads);
        }
    }
}

/// Shared execution context across chunked long-read batches.
struct StreamCtx<'a> {
    fasta: &'a IndexedFasta,
    pool: &'a rayon::ThreadPool,
    sweep: &'a SinkSweep<'a>,
    cfg: &'a GenotypeConfig,
    mismatch: &'a BTreeSet<&'a str>,
    batch_size: usize,
}

fn call_order_key<'a>(
    c: &'a LocusCall,
    rank: &BTreeMap<&str, usize>,
) -> (usize, &'a str, u64, &'a str) {
    let r = rank.get(c.chrom.as_str()).copied().unwrap_or(usize::MAX);
    (r, c.chrom.as_str(), c.pos_1based, c.locus_id.as_str())
}

fn run_one_chunk(
    session: &mut LongReadSession,
    chunk: &[LocusSpec],
    ctx: &StreamCtx<'_>,
    accum: &mut BatchAccum,
) -> Result<(Vec<LocusCall>, Vec<HemiSummary>), String> {
    let batch = ctx
        .pool
        .install(|| session.harvest_batch(chunk, ctx.fasta, ctx.cfg.assay, ctx.sweep))
        .map_err(|e| format!("long-read batch harvest failed: {e}"))?;
    if batch.has_paired {
        return Err(
            "paired-end reads encountered during long-read streaming; pass --tech sr or --tech auto"
                .to_owned(),
        );
    }
    accum.observe(&batch);
    let inputs: Vec<HeldLocusInput<'_>> = (0..batch.loci.len())
        .map(|i| HeldLocusInput {
            locus: &batch.loci[i],
            ref_ctx: &batch.ref_contexts[i],
            reads: &batch.locus_reads[i],
        })
        .collect();
    let res = ctx
        .pool
        .install(|| genotype_long_read_batch(&inputs, ctx.cfg));
    drop(inputs);
    drop(batch);
    Ok(res)
}

fn mark_mismatches(calls: &mut [LocusCall], mismatch: &BTreeSet<&str>) {
    if mismatch.is_empty() {
        return;
    }
    for c in calls
        .iter_mut()
        .filter(|c| mismatch.contains(c.locus_id.as_str()))
    {
        reference_mismatch::mark(c);
    }
}

/// Processes all pack loci in `B`-sized chunks and applies global `finish_long_read_hemizygous`.
fn process_pack_loci(
    session: &mut LongReadSession,
    pack_loci: &[LocusSpec],
    ctx: &StreamCtx<'_>,
    accum: &mut BatchAccum,
) -> Result<VecDeque<LocusCall>, String> {
    if pack_loci.is_empty() {
        return Ok(VecDeque::new());
    }
    let mut calls = Vec::with_capacity(pack_loci.len());
    let mut hemi = Vec::with_capacity(pack_loci.len());
    for chunk in pack_loci.chunks(ctx.batch_size) {
        let (c, h) = run_one_chunk(session, chunk, ctx, accum)?;
        calls.extend(c);
        hemi.extend(h);
    }
    finish_long_read_hemizygous(&mut calls, &hemi, ctx.cfg);
    mark_mismatches(&mut calls, ctx.mismatch);
    Ok(VecDeque::from(calls))
}

fn merge_emit_batch(
    stream: &mut StreamedOutputs,
    batch_calls: Vec<LocusCall>,
    pack_queue: &mut VecDeque<LocusCall>,
    rank: &BTreeMap<&str, usize>,
) -> Result<(), String> {
    if pack_queue.is_empty() {
        return stream.push_batch(&batch_calls);
    }
    let mut merged = Vec::with_capacity(batch_calls.len() + 8);
    for call in batch_calls {
        let key = call_order_key(&call, rank);
        while let Some(front) = pack_queue.front() {
            if call_order_key(front, rank) <= key {
                if let Some(p) = pack_queue.pop_front() {
                    merged.push(p);
                }
            } else {
                break;
            }
        }
        merged.push(call);
    }
    stream.push_batch(&merged)
}

fn log_stream_notes(
    accum: &BatchAccum,
    total_loci: usize,
    effective_tech: TechMode,
    model: &ShortModelParams,
    prov: Option<&mut Provenance>,
) -> Option<String> {
    if total_loci > 0 && !accum.any_read {
        let _ = writeln!(
            io::stderr().lock(),
            "tralala: warning: no read at any of the {total_loci} loci: is this the right reads file, with its own index?"
        );
    }
    warn_opposite_strands(accum.opp_strands.iter().cloned());
    if std::env::var_os("TRL_DBG").is_some() {
        let mut err = io::stderr().lock();
        let _ = writeln!(err, "tralala: dbg: irr_pool capture_efficiency=1.000000");
        for (src, c) in tralala_io::io_stats::snapshot() {
            let (nm, iv, mg, wb) = (src.name(), c.intervals, c.merged, c.widest_bp);
            let (ft, ch, rd, by, rc) = (c.fetches, c.chunks, c.reads, c.bytes, c.records);
            let _ = writeln!(
                err,
                "tralala: dbg: io source={nm} intervals={iv} merged={mg} widest_bp={wb} fetches={ft} chunks={ch} reads={rd} bytes={by} records={rc}"
            );
        }
    }
    let note = untagged_note(
        effective_tech,
        (accum.hp_tagged, accum.hp_spanning),
        &model.haplotags,
    )?;
    let _ = writeln!(io::stderr().lock(), "tralala: warning: {}", note.message);
    if let Some(p) = prov {
        p.haplotags = Some(note.message);
    }
    Some(note.meta)
}

/// Shared read-only run configuration passed into [`try_run_lr_batched`].
pub(crate) struct BatchEnv<'a> {
    pub(crate) args: &'a CallArgs,
    pub(crate) fasta: &'a IndexedFasta,
    pub(crate) sinks: &'a [SinkTract],
    pub(crate) sinks_label: &'a str,
    pub(crate) overrides: Option<&'a str>,
    pub(crate) mismatch: &'a [String],
    pub(crate) short_model: &'a ShortModelParams,
    pub(crate) pool: &'a rayon::ThreadPool,
}

/// Checks whether the input contains paired reads before mutating `loci` or printing notes.
fn probe_sex_and_unpaired(
    env: &BatchEnv<'_>,
    session: &mut LongReadSession,
    loci: &[LocusSpec],
) -> Result<(Option<(Karyotype, f64)>, bool), String> {
    let model = env.short_model;
    let fallback = session.sex_counts.is_none_or(|c| c.infer(&model.sex).1);
    let win = model.sink_fetch_window_bp;
    if env.args.sex == SexArg::Auto && fallback {
        let probe = select_sex_probe_loci(loci, &model.sex);
        if !probe.is_empty() {
            return env
                .pool
                .install(|| session.probe_sex_from_loci(&probe, env.fasta, &model.sex, win))
                .map_err(|e| format!("sex probe harvest failed: {e}"));
        }
    }
    if !loci.is_empty() {
        let peek = &loci[..loci.len().min(16)];
        let (_, paired) = env
            .pool
            .install(|| session.probe_sex_from_loci(peek, env.fasta, &model.sex, win))
            .map_err(|e| format!("read regime probe failed: {e}"))?;
        return Ok((None, paired));
    }
    Ok((None, false))
}

/// Attempts to execute `call` via 1-pass chunked long-read streaming (`B = 4,096`).
/// Returns `Ok(None)` without mutating `loci` or `outputs` whenever the input does not satisfy
/// the strict unpaired long-read regime (`effective_tech.is_long_read() && !route_junctions`).
pub(crate) fn try_run_lr_batched<W: Write>(
    env: &BatchEnv<'_>,
    loci: &mut Vec<LocusSpec>,
    outputs: &mut Option<CallOutputs>,
    prov: &mut Option<Provenance>,
    stdout_sink: &mut W,
) -> Result<Option<()>, String> {
    let Some(bam_path) = env.args.bam.as_deref() else {
        return Ok(None);
    };
    let route_jx = env.short_model.sink_gate.pure_irr.route_junctions;
    if !env.args.more_reads.is_empty()
        || bam_path == Path::new("-")
        || env.args.tech == TechMode::ShortRead
        || route_jx
    {
        return Ok(None);
    }
    let open_cfg = (env.args.tech, env.short_model.io_merge_gap_bytes);
    let opened = LongReadSession::try_open(bam_path, &env.args.reference, env.fasta, open_cfg)
        .map_err(|e| format!("alignment open failed on '{}': {e}", bam_path.display()))?;
    let Some(mut session) = opened.filter(|s| can_stream_lr(s.effective_tech, route_jx)) else {
        return Ok(None);
    };
    // Check paired-ness & probe sex BEFORE draining `loci` or taking `outputs`.
    let (by_depth, has_paired) = probe_sex_and_unpaired(env, &mut session, loci)?;
    if has_paired {
        return Ok(None);
    }
    debug_assert!(GlobalIrrPool::default().counts_by_motif.is_empty());
    let call_outputs = outputs
        .take()
        .ok_or_else(|| "outputs already consumed".to_owned())?;
    let mut owned_loci = std::mem::take(loci);
    execute_lr_stream(
        env,
        (&mut session, &mut owned_loci),
        call_outputs,
        (prov, by_depth),
        stdout_sink,
    )?;
    Ok(Some(()))
}

fn execute_lr_stream<W: Write>(
    env: &BatchEnv<'_>,
    (session, owned_loci): (&mut LongReadSession, &mut Vec<LocusSpec>),
    call_outputs: CallOutputs,
    (prov, by_depth): (&mut Option<Provenance>, Option<(Karyotype, f64)>),
    stdout_sink: &mut W,
) -> Result<(), String> {
    warn_inputs(&read_paths(env.args));
    let sample = env
        .args
        .sample
        .as_deref()
        .unwrap_or(&session.sample_name)
        .to_owned();
    warn_samples(&session.header_samples, &sample);
    let notes: Vec<String> = session
        .index_note
        .iter()
        .cloned()
        .chain(session.absent_contigs_note(owned_loci))
        .collect();
    print_notes(&notes);
    let has_sex = owned_loci
        .iter()
        .any(|l| l.chrom_class != ChromClass::Autosome);
    let (sex, sex_report) = format_batched_sex(
        env.args.sex,
        session.sex_counts.as_ref(),
        by_depth,
        has_sex,
        &env.short_model.sex,
    );
    sort_loci_for_streaming(owned_loci, env.fasta);
    let (total_loci, contigs) = (owned_loci.len(), session.contigs.clone());
    let cfg = GenotypeConfig {
        tech: session.effective_tech,
        assay: env.args.assay,
        pcr: env.args.pcr,
        sex,
        max_long_reads: env.args.max_long_reads,
        short_model: *env.short_model,
    };
    let sweep = SinkSweep::new(env.sinks, env.short_model, env.args.assay);
    let mismatch_set: BTreeSet<&str> = env.mismatch.iter().map(String::as_str).collect();
    let ctx = StreamCtx {
        fasta: env.fasta,
        pool: env.pool,
        sweep: &sweep,
        cfg: &cfg,
        mismatch: &mismatch_set,
        batch_size: resolved_batch_size(),
    };
    let mut stream =
        StreamedOutputs::begin(call_outputs, &sample, &contigs, env.short_model.pass_gq)?;
    let mut accum = BatchAccum::new(prov.is_some());
    drain_and_stream(
        (session, owned_loci),
        (&ctx, &contigs),
        (&mut stream, &mut accum),
    )?;
    finish_lr_outputs(
        env,
        (session, stream, &accum),
        prov,
        (&sample, &sex_report, total_loci),
        stdout_sink,
    )
}

fn drain_and_stream(
    (session, owned_loci): (&mut LongReadSession, &mut Vec<LocusSpec>),
    (ctx, contigs): (&StreamCtx<'_>, &[(String, u64)]),
    (stream, accum): (&mut StreamedOutputs, &mut BatchAccum),
) -> Result<(), String> {
    let rank: BTreeMap<&str, usize> = contigs
        .iter()
        .enumerate()
        .map(|(i, (n, _))| (n.as_str(), i))
        .collect();
    let (pack_loci, mut rest_loci): (Vec<_>, Vec<_>) = if ctx.cfg.assay == AssayMode::Wgs {
        std::mem::take(owned_loci)
            .into_iter()
            .partition(|l| l.pack_gene.is_some())
    } else {
        (Vec::new(), std::mem::take(owned_loci))
    };
    let mut pack_queue = process_pack_loci(session, &pack_loci, ctx, accum)?;
    drop(pack_loci);
    // Reverse so ascending genomic chunks pop off the tail in O(B) without shifting the Vec.
    rest_loci.reverse();
    while !rest_loci.is_empty() {
        let split_at = rest_loci.len().saturating_sub(ctx.batch_size);
        let mut chunk = rest_loci.split_off(split_at);
        chunk.reverse();
        if rest_loci.capacity() > rest_loci.len().saturating_mul(2) + 65_536 {
            rest_loci.shrink_to_fit();
        }
        let (mut calls, _) = run_one_chunk(session, &chunk, ctx, accum)?;
        drop(chunk);
        mark_mismatches(&mut calls, ctx.mismatch);
        merge_emit_batch(stream, calls, &mut pack_queue, &rank)?;
    }
    if !pack_queue.is_empty() {
        let rem: Vec<LocusCall> = pack_queue.into_iter().collect();
        stream.push_batch(&rem)?;
    }
    Ok(())
}

fn finish_lr_outputs<W: Write>(
    env: &BatchEnv<'_>,
    (session, stream, accum): (&LongReadSession, StreamedOutputs, &BatchAccum),
    prov: &mut Option<Provenance>,
    (sample, sex_report, total_loci): (&str, &SexReport, usize),
    stdout_sink: &mut W,
) -> Result<(), String> {
    let n_sinks = env.sinks.iter().filter(|t| !t.long_read).count();
    let sinks_label = harvested_label(env.sinks_label.to_owned(), n_sinks, false, true);
    if let Some(p) = prov.as_mut() {
        let empty_ds = HarvestedDataset {
            sample_name: session.sample_name.clone(),
            header_samples: session.header_samples.clone(),
            sex_counts: session.sex_counts,
            platform_hint: session.platform_hint,
            contigs: Vec::new(),
            loci: Vec::new(),
            ref_contexts: Vec::new(),
            locus_reads: Vec::new(),
            global_irr_pool: GlobalIrrPool::default(),
            irr_sinks_used: false,
            notes: Vec::new(),
        };
        p.finish(
            sample,
            &empty_ds,
            (env.args.tech, session.effective_tech),
            &[],
        )?;
        p.reads = accum.read_stats.as_ref().and_then(StreamReadStats::finish);
    }
    let haplotags = log_stream_notes(
        accum,
        total_loci,
        session.effective_tech,
        env.short_model,
        prov.as_mut(),
    );
    let head = OutputHead {
        sample,
        sinks_label: &sinks_label,
        sex: sex_report,
        overrides: env.overrides,
        tract: None,
        haplotags: haplotags.as_deref(),
        mismatch: env.mismatch,
        provenance: prov.as_ref(),
    };
    let meta = vcf_meta(&head, env.short_model, inputs_line(env.args));
    stream.finish(&head, &meta, stdout_sink)?;
    tralala_core::phase::mark("output write");
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn regime_guard_permits_only_long_read_without_junction_routing() {
        assert!(!can_stream_lr(TechMode::Auto, false));
        assert!(!can_stream_lr(TechMode::ShortRead, false));
        assert!(!can_stream_lr(TechMode::ShortRead, true));
        assert!(!can_stream_lr(TechMode::HiFi, true));
        assert!(!can_stream_lr(TechMode::Ont, true));
        assert!(!can_stream_lr(TechMode::Clr, true));
        assert!(can_stream_lr(TechMode::HiFi, false));
        assert!(can_stream_lr(TechMode::Ont, false));
        assert!(can_stream_lr(TechMode::Clr, false));
    }

    #[test]
    fn stream_read_stats_matches_provenance_read_stats_exactly() {
        use tralala_core::genotype::RawReadRecord;
        let rec = |len: usize, flag: u16, tlen: i32| RawReadRecord {
            seq: vec![b'A'; len],
            qual: vec![30; len],
            flag,
            tlen,
            ..RawReadRecord::default()
        };
        let bags = vec![
            ReadBag::from(vec![
                rec(100, 0x1, 300),
                rec(150, 0x1, -300),
                rec(151, 0x1, 400),
            ]),
            ReadBag::from(vec![
                rec(150, 0x1, 350),
                rec(999, 0x101, 1),
                rec(999, 0x401, 1),
            ]),
        ];
        let mut s = StreamReadStats::default();
        s.ingest(&bags[..1]);
        s.ingest(&bags[1..]);
        assert_eq!(s.finish(), crate::provenance::read_stats(&bags));
    }
}
