//! Unified `BAM` (indexed + stream fallback) and `FASTQ` locus read harvester (`Opus C5, I9, I10`).

pub mod bam_convert;
pub mod fastq_bait;
pub mod profile;
pub mod sink;

use std::collections::BTreeMap;
use std::path::Path;

use rustc_hash::{FxHashMap, FxHashSet};
use tralala_core::catalog::{Karyotype, LocusSpec};
use tralala_core::genotype::{GlobalIrrPool, LocusRefContext, RawReadRecord, TechMode};

use crate::bam::{BamHeader, BamIndexedReader, BamRecord, BamStreamReader};
use crate::bgzf::VirtualOffset;
use crate::error::IoError;
use crate::fasta::IndexedFasta;

pub use bam_convert::{bam_record_to_raw, infer_sex_from_index, resolve_locus_and_context};
pub use fastq_bait::harvest_fastq_files;
pub use profile::{BamIrrProfile, profile_bam_file, write_profile_tsv};
pub use sink::{
    best_catalog_motif_purity, coalesce_genomic_intervals, compile_catalog_motif_table,
};

const SHORT_HARVEST_PAD_BP: u64 = 2_500;
const AUTO_HARVEST_PAD_BP: u64 = 5_000;
const REGION_MERGE_GAP_BP: u64 = 4_096;

/// Complete harvested evidence bundle across a locus catalog ready for parallel genotyping.
#[derive(Debug, Clone)]
pub struct HarvestedDataset {
    /// Sample identifier (`@RG SM:` or file stem).
    pub sample_name: String,
    /// Auto-inferred sample karyotype (`XX` default for `FASTQ` or single-autosome `BAM`).
    pub inferred_sex: Karyotype,
    /// Reference contig `(name, length)` list for `VCF` `##contig` headers.
    pub contigs: Vec<(String, u64)>,
    /// Resolved `LocusSpec` list (with `ReferenceGap`s populated).
    pub loci: Vec<LocusSpec>,
    /// Clamped per-locus reference flank windows and unpatched `VCF` `REF` alleles.
    pub ref_contexts: Vec<LocusRefContext>,
    /// Per-locus harvested `RawReadRecord` bags (including paralogs and rescued mates).
    pub locus_reads: Vec<Vec<RawReadRecord>>,
    /// Sample-wide off-target sink and unplaced `*` `PairedIrr` pool (`Opus C5`).
    pub global_irr_pool: GlobalIrrPool,
}

#[derive(Clone, Copy)]
struct TargetSpan {
    locus_idx: usize,
    start0: u64,
    end: u64,
}

fn harvest_pad_bp(locus: &LocusSpec, tech_hint: TechMode) -> u64 {
    match tech_hint {
        TechMode::ShortRead => locus.flank_bp.clamp(1_500, SHORT_HARVEST_PAD_BP),
        TechMode::Auto | TechMode::HiFi | TechMode::Ont | TechMode::Clr => locus
            .flank_bp
            .clamp(SHORT_HARVEST_PAD_BP, AUTO_HARVEST_PAD_BP),
    }
}

fn build_contig_target_spans(
    header: &BamHeader,
    loci: &[LocusSpec],
    tech_hint: TechMode,
) -> BTreeMap<usize, Vec<TargetSpan>> {
    let mut by_ref: BTreeMap<usize, Vec<TargetSpan>> = BTreeMap::new();
    for (loc_idx, loc) in loci.iter().enumerate() {
        let pad = harvest_pad_bp(loc, tech_hint);
        if let Some(ref_id) = header.contig_id(&loc.chrom) {
            let max_len = header.contigs()[ref_id].len;
            by_ref.entry(ref_id).or_default().push(TargetSpan {
                locus_idx: loc_idx,
                start0: loc.start0.saturating_sub(pad),
                end: loc.end.saturating_add(pad).min(max_len).max(loc.start0 + 1),
            });
        }
        for par in &loc.paralogs {
            if let Some(p_id) = header.contig_id(&par.chrom) {
                let max_len = header.contigs()[p_id].len;
                by_ref.entry(p_id).or_default().push(TargetSpan {
                    locus_idx: loc_idx,
                    start0: par.start0.saturating_sub(500),
                    end: par.end.saturating_add(500).min(max_len).max(par.start0 + 1),
                });
            }
        }
    }
    by_ref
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
    let mut loci = Vec::with_capacity(raw_loci.len());
    let mut ref_contexts = Vec::with_capacity(raw_loci.len());
    for spec in raw_loci {
        let (res, ctx) = resolve_locus_and_context(spec, fasta, tech_hint)?;
        loci.push(res);
        ref_contexts.push(ctx);
    }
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

/// Harvests reads for `raw_loci` from `bam_path` (using `.bai`/`.csi` coalesced seeks when present,
/// or falling back transparently to single-pass streaming on unindexed `BAM`s).
pub fn harvest_bam_loci(
    bam_path: &Path,
    fasta: &IndexedFasta,
    raw_loci: &[LocusSpec],
    tech_hint: TechMode,
) -> Result<HarvestedDataset, IoError> {
    let prep = prepare_loci_and_contigs(raw_loci, fasta, tech_hint)?;
    match BamIndexedReader::open(bam_path) {
        Ok(mut reader) => harvest_indexed_bam(bam_path, &mut reader, prep),
        Err(IoError::InvalidIndex(_)) => harvest_unindexed_bam_stream(bam_path, prep, tech_hint),
        Err(other) => Err(other),
    }
}

fn harvest_indexed_bam(
    bam_path: &Path,
    reader: &mut BamIndexedReader,
    prep: PreparedCatalog,
) -> Result<HarvestedDataset, IoError> {
    let PreparedCatalog {
        loci,
        ref_contexts,
        contigs,
    } = prep;
    let sample_name = reader
        .header()
        .sample_name()
        .map_or_else(|| fallback_stem_name(bam_path), str::to_owned);
    let inferred_sex = infer_sex_from_index(reader.header(), reader.index());
    let spans_by_ref = build_contig_target_spans(reader.header(), &loci, TechMode::Auto);
    let mut locus_reads = vec![Vec::new(); loci.len()];
    let mut seen_per_locus: Vec<FxHashSet<VirtualOffset>> = vec![FxHashSet::default(); loci.len()];

    for (&ref_id, spans) in &spans_by_ref {
        let raw_ivs: Vec<(u64, u64)> = spans.iter().map(|s| (s.start0, s.end)).collect();
        let merged = coalesce_genomic_intervals(&raw_ivs, REGION_MERGE_GAP_BP);
        if merged.is_empty() {
            continue;
        }
        let fetched = reader.fetch_intervals_by_id(ref_id, &merged)?;
        for rec in &fetched {
            let raw = bam_record_to_raw(rec);
            for sp in spans {
                if rec.overlaps(ref_id, sp.start0, sp.end)
                    && seen_per_locus[sp.locus_idx].insert(rec.virtual_offset)
                {
                    locus_reads[sp.locus_idx].push(raw.clone());
                }
            }
        }
    }

    let global_irr_pool = sink::rescue_mates_and_harvest_sinks(reader, &loci, &mut locus_reads)?;

    Ok(HarvestedDataset {
        sample_name,
        inferred_sex,
        contigs,
        loci,
        ref_contexts,
        locus_reads,
        global_irr_pool,
    })
}

fn harvest_unindexed_bam_stream(
    bam_path: &Path,
    prep: PreparedCatalog,
    tech_hint: TechMode,
) -> Result<HarvestedDataset, IoError> {
    let PreparedCatalog {
        loci,
        ref_contexts,
        contigs,
    } = prep;
    let mut stream = BamStreamReader::open(bam_path)?;
    let sample_name = stream
        .header()
        .sample_name()
        .map_or_else(|| fallback_stem_name(bam_path), str::to_owned);
    let spans_by_ref = build_contig_target_spans(stream.header(), &loci, tech_hint);
    let motif_table = compile_catalog_motif_table(&loci);

    let mut locus_reads = vec![Vec::new(); loci.len()];
    let mut non_target_irrs: FxHashMap<Vec<u8>, RawReadRecord> = FxHashMap::default();
    let mut irr_candidates = Vec::new();
    let mut rec = BamRecord::default();

    while stream.read_record(&mut rec)? {
        let mut matched_locus = false;
        if let Ok(rid) = usize::try_from(rec.ref_id)
            && let Some(spans) = spans_by_ref.get(&rid)
        {
            for sp in spans {
                if rec.overlaps(rid, sp.start0, sp.end) {
                    locus_reads[sp.locus_idx].push(bam_record_to_raw(&rec));
                    matched_locus = true;
                }
            }
        }
        if !matched_locus && (rec.flag & (0x100 | 0x200 | 0x800)) == 0 && (rec.flag & 0x1) != 0 {
            collect_stream_irr(
                &rec,
                &motif_table,
                &mut non_target_irrs,
                &mut irr_candidates,
            );
        }
    }

    let mut counts_by_motif = BTreeMap::new();
    sink::commit_deduped_irr_candidates(irr_candidates, &mut counts_by_motif);

    Ok(HarvestedDataset {
        sample_name,
        inferred_sex: Karyotype::Xx,
        contigs,
        loci,
        ref_contexts,
        locus_reads,
        global_irr_pool: GlobalIrrPool {
            counts_by_motif,
            capture_efficiency: 1.0,
        },
    })
}

fn collect_stream_irr(
    rec: &BamRecord,
    motif_table: &[(Vec<u8>, Vec<u8>, Vec<u8>)],
    pending: &mut FxHashMap<Vec<u8>, RawReadRecord>,
    irr_candidates: &mut Vec<sink::IrrPairCandidate>,
) {
    let Some((cm, pur)) = best_catalog_motif_purity(&rec.seq, motif_table) else {
        return;
    };
    if pur < 0.85 {
        return;
    }
    let raw = bam_record_to_raw(rec);
    let mate_bit = raw.flag & 0xC0;
    if let Some(prev) = pending.remove(&raw.qname)
        && (prev.flag & 0xC0) != mate_bit
        && let Some((cm_prev, pur_prev)) = best_catalog_motif_purity(&prev.seq, motif_table)
        && pur_prev >= 0.85
        && cm_prev == cm
    {
        irr_candidates.push(sink::IrrPairCandidate {
            motif: cm.to_vec(),
            coords: prev.illumina_coords.or(raw.illumina_coords),
            qual_score: prev.mean_qual() + raw.mean_qual(),
        });
    } else {
        pending.insert(raw.qname.clone(), raw);
    }
}

/// Harvests reads for `raw_loci` directly from single/long or paired `FASTQ` files.
pub fn harvest_fastq_loci(
    fastq1: &Path,
    fastq2: Option<&Path>,
    fasta: &IndexedFasta,
    raw_loci: &[LocusSpec],
    tech_hint: TechMode,
) -> Result<HarvestedDataset, IoError> {
    let prep = prepare_loci_and_contigs(raw_loci, fasta, tech_hint)?;
    let (locus_reads, global_irr_pool) =
        harvest_fastq_files(fastq1, fastq2, &prep.loci, &prep.ref_contexts)?;
    Ok(HarvestedDataset {
        sample_name: fallback_stem_name(fastq1),
        inferred_sex: Karyotype::Xx,
        contigs: prep.contigs,
        loci: prep.loci,
        ref_contexts: prep.ref_contexts,
        locus_reads,
        global_irr_pool,
    })
}
