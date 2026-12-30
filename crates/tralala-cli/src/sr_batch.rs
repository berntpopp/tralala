//! Exact lock-`eta`-first 2-pass streaming short-read orchestration (`P1` redesigned, `#56`/`#11` P5b).
//!
//! Pass 1 locks every global parameter (`RescuePlan`, `withheld_pairs`, global `harvest_sinks`
//! `eta` and `GlobalIrrPool`, `--sex auto`, and `sample_tract_survival`) BEFORE solving any locus.
//! Pass 2 streams fixed batches (`B = 4,096`, sub-batch `256`, configurable via
//! `TRL_SR_BATCH_SIZE`), immediately finalizing quiescent loci (`weights.is_empty()`) with the
//! locked `eta` and dropping their `ReadBag`s while retaining compact state ONLY for pool
//! participants (~1–5%), then resolves shared-pool deconvolution, merges in original catalog
//! order, and runs global `mark_hemizygous` + `catalog_mc`.

use std::io::{self, Write};
use std::path::Path;

use tralala_core::catalog::{ChromClass, LocusSpec, opposite_strand_note};
use tralala_core::genotype::haplotags::{hp_tagged_counts, untagged_note};
use tralala_core::genotype::{
    GenotypeConfig, GlobalIrrPool, HemiSummary, LocusCall, LocusRefContext, ReadBag,
    ShortModelParams, SrDeconvState, TechMode, reference_mismatch,
};
use tralala_io::harvest::sink::sr_session::{ShortReadSession, SrPass1Result};
use tralala_io::harvest::{HarvestedDataset, SinkSweep};

use crate::catalog::warn_opposite_strands;
use crate::cli::SexArg;
use crate::emit::{CallOutputs, OutputHead, StreamReadStats, vcf_meta};
use crate::input_notes::{warn_inputs, warn_samples};
use crate::provenance::Provenance;
use crate::run::batch::{BatchEnv, format_batched_sex};
use crate::run::{inputs_line, print_notes, read_paths};
use crate::sinks::{harvested_label, sample_tract_survival};

/// Default outer locus batch size for 2-pass streaming short-read calling.
pub(crate) const SR_BATCH_SIZE: usize = 4_096;
/// Maximum `ReadBag`s held simultaneously in a Pass-1 or Pass-2 sub-batch.
const SR_READ_SUBBATCH: usize = 256;

/// Active SR batch size (`SR_BATCH_SIZE`, or `TRL_SR_BATCH_SIZE` override).
/// Returns `None` when `TRL_SR_BATCH_SIZE` is set to `usize::MAX` (forces monolithic path).
pub(crate) fn resolved_sr_batch_size() -> Option<usize> {
    match std::env::var("TRL_SR_BATCH_SIZE").ok() {
        Some(val) => match val.trim().parse::<usize>().ok() {
            Some(usize::MAX) => None,
            Some(n) if n > 0 => Some(n),
            _ => Some(SR_BATCH_SIZE),
        },
        None => Some(SR_BATCH_SIZE),
    }
}

struct SrPass2Accum {
    any_read: bool,
    hp_tagged: u64,
    hp_spanning: u64,
    opp_strands: Vec<String>,
    read_stats: Option<StreamReadStats>,
}

impl SrPass2Accum {
    fn new(track_read_stats: bool) -> Self {
        Self {
            any_read: false,
            hp_tagged: 0,
            hp_spanning: 0,
            opp_strands: Vec::new(),
            read_stats: track_read_stats.then(StreamReadStats::default),
        }
    }

    fn observe(&mut self, loci: &[LocusSpec], ctxs: &[LocusRefContext], bags: &[ReadBag]) {
        self.any_read |= bags.iter().any(|b| !b.is_empty());
        let (t, n) = hp_tagged_counts(loci, bags);
        self.hp_tagged += t;
        self.hp_spanning += n;
        for (l, ctx) in loci.iter().zip(ctxs) {
            if let Some(note) = opposite_strand_note(l, ctx) {
                self.opp_strands.push(note);
            }
        }
        if let Some(rs) = &mut self.read_stats {
            rs.ingest(bags);
        }
    }
}

fn open_sr_session(
    env: &BatchEnv<'_>,
    loci: &[LocusSpec],
) -> Result<Option<(ShortReadSession, usize)>, String> {
    let Some(batch_size) = resolved_sr_batch_size() else {
        return Ok(None);
    };
    let Some(bam_path) = env.args.bam.as_deref() else {
        return Ok(None);
    };
    let route_jx = env.short_model.sink_gate.pure_irr.route_junctions;
    if !env.args.more_reads.is_empty() || bam_path == Path::new("-") || route_jx || loci.is_empty()
    {
        return Ok(None);
    }
    let open_cfg = (env.args.tech, env.short_model.io_merge_gap_bytes);
    let opened = ShortReadSession::try_open(bam_path, &env.args.reference, env.fasta, open_cfg)
        .map_err(|e| format!("alignment open failed on '{}': {e}", bam_path.display()))?;
    Ok(opened.map(|s| (s, batch_size)))
}

/// Attempts to execute `call` via exact lock-`eta`-first 2-pass short-read streaming.
/// Returns `Ok(None)` without consuming `outputs` when the run should use the monolithic path.
pub(crate) fn try_run_sr_batched<W: Write>(
    env: &BatchEnv<'_>,
    loci: &[LocusSpec],
    outputs: &mut Option<CallOutputs>,
    prov: &mut Option<Provenance>,
    stdout_sink: &mut W,
) -> Result<Option<()>, String> {
    let Some((mut session, batch_size)) = open_sr_session(env, loci)? else {
        return Ok(None);
    };
    let call_outputs = outputs
        .take()
        .ok_or_else(|| "outputs already consumed".to_owned())?;
    execute_sr_stream(
        env,
        (&mut session, loci, batch_size),
        (call_outputs, prov),
        stdout_sink,
    )?;
    Ok(Some(()))
}

fn execute_sr_stream<W: Write>(
    env: &BatchEnv<'_>,
    (session, loci, batch_size): (&mut ShortReadSession, &[LocusSpec], usize),
    (call_outputs, prov): (CallOutputs, &mut Option<Provenance>),
    stdout_sink: &mut W,
) -> Result<(), String> {
    let sample = env
        .args
        .sample
        .as_deref()
        .unwrap_or(&session.sample_name)
        .to_owned();
    warn_inputs(&read_paths(env.args));
    warn_samples(&session.header_samples, &sample);
    let fetch = SinkSweep::new(env.sinks, env.short_model, env.args.assay);
    let sub_n = batch_size.clamp(1, SR_READ_SUBBATCH);
    let mut pass1 = env
        .pool
        .install(|| {
            session.lock_global_pool_and_rescue(
                loci,
                env.fasta,
                &fetch,
                (&env.short_model.sex, sub_n),
            )
        })
        .map_err(|e| format!("short-read pass-1 harvest failed: {e}"))?;
    let notes: Vec<String> = session
        .index_note
        .iter()
        .cloned()
        .chain(session.absent_contigs_note(loci))
        .chain(pass1.eviction_note.take())
        .collect();
    print_notes(&notes);

    let (cfg, sex_report, tract_label) = lock_global_cfg(env, session, loci, &pass1)?;
    let (calls, accum) = run_pass2(
        env,
        (session, loci),
        (&cfg, &mut pass1),
        (batch_size, sub_n, prov.is_some()),
    )?;
    finish_sr_outputs(
        (env, session),
        (&sample, &sex_report, tract_label.as_deref()),
        (&cfg, &pass1.global_irr_pool, &calls, &accum),
        (call_outputs, prov),
        stdout_sink,
    )
}

fn lock_global_cfg(
    env: &BatchEnv<'_>,
    session: &ShortReadSession,
    loci: &[LocusSpec],
    pass1: &SrPass1Result,
) -> Result<
    (
        GenotypeConfig,
        tralala_core::catalog::SexReport,
        Option<String>,
    ),
    String,
> {
    let sex_p = &env.short_model.sex;
    let fallback = session.sex_counts.is_none_or(|c| c.infer(sex_p).1);
    let by_depth = (fallback && env.args.sex == SexArg::Auto)
        .then_some(pass1.sex_by_depth)
        .flatten();
    let has_sex = loci.iter().any(|l| l.chrom_class != ChromClass::Autosome);
    let (sex, sex_report) = format_batched_sex(
        env.args.sex,
        session.sex_counts.as_ref(),
        by_depth,
        has_sex,
        sex_p,
    );
    let skip_survival = session.effective_tech.is_long_read()
        || (session.effective_tech == TechMode::Auto && pass1.reads_look_unpaired_or_long);
    let (short_model, tract_label) = if skip_survival {
        (*env.short_model, None)
    } else {
        env.pool
            .install(|| sample_tract_survival(env.args, env.fasta, env.sinks, env.short_model))?
    };
    tralala_core::phase::mark("GC tract survival");
    let cfg = GenotypeConfig {
        tech: session.effective_tech,
        assay: env.args.assay,
        pcr: env.args.pcr,
        sex,
        max_long_reads: env.args.max_long_reads,
        short_model,
    };
    Ok((cfg, sex_report, tract_label))
}

fn run_pass2(
    env: &BatchEnv<'_>,
    (session, loci): (&mut ShortReadSession, &[LocusSpec]),
    (cfg, pass1): (&GenotypeConfig, &mut SrPass1Result),
    (batch_size, sub_n, track_read_stats): (usize, usize, bool),
) -> Result<(Vec<LocusCall>, SrPass2Accum), String> {
    let locked_eta = pass1.global_irr_pool.capture_efficiency;
    let win = env.short_model.sink_fetch_window_bp;
    let mut deconv = SrDeconvState::new(loci.iter());
    let mut calls: Vec<Option<LocusCall>> = vec![None; loci.len()];
    let mut hemi: Vec<HemiSummary> = Vec::with_capacity(loci.len());
    let mut accum = SrPass2Accum::new(track_read_stats);
    for chunk_start in (0..loci.len()).step_by(batch_size) {
        let chunk_end = chunk_start.saturating_add(batch_size).min(loci.len());
        for base in (chunk_start..chunk_end).step_by(sub_n) {
            let end = base.saturating_add(sub_n).min(chunk_end);
            let (sub_loci, sub_ctxs, sub_bags) = env
                .pool
                .install(|| {
                    session.resolve_and_harvest_subbatch(
                        (&loci[base..end], base),
                        env.fasta,
                        win,
                        &mut pass1.rescued_by_locus,
                    )
                })
                .map_err(|e| format!("short-read pass-2 harvest failed: {e}"))?;
            accum.observe(&sub_loci, &sub_ctxs, &sub_bags);
            let items: Vec<_> = sub_loci
                .into_iter()
                .zip(sub_ctxs)
                .zip(sub_bags)
                .map(|((l, c), b)| (l, c, b))
                .collect();
            let out = env
                .pool
                .install(|| deconv.process_owned_subbatch(base, items, cfg, locked_eta));
            for (offset, c) in out.calls.into_iter().enumerate() {
                calls[base + offset] = c;
            }
            hemi.extend(out.hemi);
        }
    }
    let mut final_calls = env
        .pool
        .install(|| deconv.finish_all(calls, &hemi, cfg, &pass1.global_irr_pool));
    for call in final_calls
        .iter_mut()
        .filter(|c| env.mismatch.contains(&c.locus_id))
    {
        reference_mismatch::mark(call);
    }
    Ok((final_calls, accum))
}

fn log_sr_notes(
    accum: &SrPass2Accum,
    total_loci: usize,
    pool: &GlobalIrrPool,
    (tech, model): (TechMode, &ShortModelParams),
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
        let _ = writeln!(
            err,
            "tralala: dbg: irr_pool capture_efficiency={:.6}",
            pool.capture_efficiency
        );
        for (motif, pairs) in &pool.counts_by_motif {
            let _ = writeln!(
                err,
                "tralala: dbg: irr_pool motif={} pairs={pairs}",
                String::from_utf8_lossy(motif)
            );
        }
        for (src, c) in tralala_io::io_stats::snapshot() {
            let (nm, iv, mg, wb) = (src.name(), c.intervals, c.merged, c.widest_bp);
            let (ft, ch, rd, by, rc) = (c.fetches, c.chunks, c.reads, c.bytes, c.records);
            let _ = writeln!(
                err,
                "tralala: dbg: io source={nm} intervals={iv} merged={mg} widest_bp={wb} fetches={ft} chunks={ch} reads={rd} bytes={by} records={rc}"
            );
        }
    }
    let note = untagged_note(tech, (accum.hp_tagged, accum.hp_spanning), &model.haplotags)?;
    let _ = writeln!(io::stderr().lock(), "tralala: warning: {}", note.message);
    if let Some(p) = prov {
        p.haplotags = Some(note.message);
    }
    Some(note.meta)
}

fn finish_sr_outputs<W: Write>(
    (env, session): (&BatchEnv<'_>, &ShortReadSession),
    (sample, sex_report, tract_label): (&str, &tralala_core::catalog::SexReport, Option<&str>),
    (cfg, irr_pool, calls, accum): (&GenotypeConfig, &GlobalIrrPool, &[LocusCall], &SrPass2Accum),
    (outputs, prov): (CallOutputs, &mut Option<Provenance>),
    stdout_sink: &mut W,
) -> Result<(), String> {
    let n_sinks = env.sinks.iter().filter(|t| !t.long_read).count();
    let sinks_label = harvested_label(
        env.sinks_label.to_owned(),
        n_sinks,
        !env.sinks.is_empty(),
        false,
    );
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
            global_irr_pool: irr_pool.clone(),
            irr_sinks_used: !env.sinks.is_empty(),
            notes: Vec::new(),
        };
        p.finish(
            sample,
            &empty_ds,
            (env.args.tech, session.effective_tech),
            calls,
        )?;
        p.reads = accum.read_stats.as_ref().and_then(StreamReadStats::finish);
    }
    let haplotags = log_sr_notes(
        accum,
        calls.len(),
        irr_pool,
        (session.effective_tech, &cfg.short_model),
        prov.as_mut(),
    );
    let head = OutputHead {
        sample,
        sinks_label: &sinks_label,
        sex: sex_report,
        overrides: env.overrides,
        tract: tract_label,
        haplotags: haplotags.as_deref(),
        mismatch: env.mismatch,
        provenance: prov.as_ref(),
    };
    let meta = vcf_meta(&head, &cfg.short_model, inputs_line(env.args));
    let context = (session.contigs.as_slice(), &cfg.short_model);
    outputs.write((&head, &meta), context, calls, stdout_sink)?;
    tralala_core::phase::mark("output write");
    Ok(())
}
