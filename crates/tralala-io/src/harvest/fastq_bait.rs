//! Alignment-free `FASTQ` `k`-mer baiting and lightweight local flank placement (`Opus` `FASTQ` mode).

use std::collections::BTreeMap;
use std::path::Path;

use rayon::prelude::*;
use rustc_hash::FxHashMap;
use tralala_core::catalog::LocusSpec;
use tralala_core::genotype::sink_gate::PureIrrParams;
use tralala_core::genotype::{
    GlobalIrrPool, HeldRead, LocusRefContext, RawReadRecord, ReadBag, TechMode,
};
use tralala_core::seq::{for_each_canonical_kmer, revcomp_bytes};

use crate::error::IoError;
use crate::fasta::IndexedFasta;
use crate::fastq::{FastqBatch, FastqReader, FastqRecordView, PairedFastqBatch, PairedFastqReader};
use crate::harvest::bait_index::{BAIT_K, GlobalFastqBaitIndex, build_global_fastq_index};
use crate::harvest::read_ahead::{BATCH_BASES, BATCH_READS, for_each_batch};
use crate::harvest::sink::{
    CatalogMotifTable, best_catalog_motif_purity, compile_catalog_motif_table, count_irr_pair,
    pair_pure_irr,
};
use crate::harvest::{
    HarvestedDataset, fallback_stem_name, prepare_loci_and_contigs, resolve_effective_tech,
};

/// Reads or pairs per parallel task: each task sets up a stamp per locus.
const MIN_SCORED_PER_TASK: usize = 512;

struct CandidateScratch {
    stamps: Vec<u32>,
    epoch: u32,
    hits: Vec<usize>,
}

impl CandidateScratch {
    fn new(num_loci: usize) -> Self {
        Self {
            stamps: vec![0; num_loci],
            epoch: 0,
            hits: Vec::new(),
        }
    }

    fn next_epoch(&mut self) {
        self.epoch = self.epoch.wrapping_add(1);
        if self.epoch == 0 {
            self.stamps.fill(0);
            self.epoch = 1;
        }
        self.hits.clear();
    }

    fn mark_seq(&mut self, seq: &[u8], index: &GlobalFastqBaitIndex) {
        if seq.len() < BAIT_K || index.kmers.is_empty() {
            return;
        }
        let ep = self.epoch;
        for_each_canonical_kmer(seq, BAIT_K, |_, kmer, _| {
            let Some(loc_list) = index.routing(kmer) else {
                return;
            };
            for e in loc_list {
                let idx = e.locus as usize;
                if self.stamps[idx] != ep {
                    self.stamps[idx] = ep;
                    self.hits.push(idx);
                }
            }
        });
    }

    fn sorted_hits(&mut self) -> &[usize] {
        if self.hits.len() > 1 {
            self.hits.sort_unstable();
        }
        &self.hits
    }
}

fn infer_flank_placement(
    seq: &[u8],
    index: &GlobalFastqBaitIndex,
    locus: usize,
) -> Option<(i64, bool)> {
    let mut votes: FxHashMap<(i64, bool), u16> = FxHashMap::default();
    let r_len_i = i64::try_from(seq.len()).unwrap_or(0);

    for_each_canonical_kmer(seq, BAIT_K, |q_off, kmer, q_rc| {
        let Some((ref_pos, ref_rc)) = index.placement(kmer, locus) else {
            return;
        };
        let read_is_rc = q_rc != ref_rc;
        let q_i = i64::try_from(q_off).unwrap_or(0);
        let k_i = i64::try_from(BAIT_K).unwrap_or(21);
        let start0 = if read_is_rc {
            ref_pos - (r_len_i - q_i - k_i)
        } else {
            ref_pos - q_i
        };
        *votes.entry((start0, read_is_rc)).or_insert(0) += 1;
    });

    votes
        .into_iter()
        .filter(|&(_, cnt)| cnt >= 2)
        .max_by_key(|&((pos, rc), cnt)| (cnt, std::cmp::Reverse(pos), rc))
        .map(|(placement, _)| placement)
}

fn fastq_view_to_raw(
    view: FastqRecordView<'_>,
    base_flag: u16,
    (index, locus): (&GlobalFastqBaitIndex, usize),
) -> RawReadRecord {
    if let Some((pos0, is_rc)) = infer_flank_placement(view.seq, index, locus)
        && pos0 >= 0
    {
        let seq = if is_rc {
            revcomp_bytes(view.seq)
        } else {
            view.seq.to_vec()
        };
        let mut qual = view.qual.to_vec();
        if is_rc {
            qual.reverse();
        }
        let len_u32 = u32::try_from(seq.len()).unwrap_or(0);
        let end0 = pos0 + i64::from(len_u32.max(1));
        let flag = (base_flag & !0x4) | if is_rc { 0x10 } else { 0 };
        return RawReadRecord {
            qname: view.qname.to_vec(),
            seq,
            qual,
            ref_id: 0,
            pos0,
            end0,
            mapq: 60,
            flag,
            next_ref_id: -1,
            next_pos0: -1,
            tlen: 0,
            cigar_ops: vec![len_u32 << 4],
            ..RawReadRecord::default()
        };
    }

    RawReadRecord {
        qname: view.qname.to_vec(),
        seq: view.seq.to_vec(),
        qual: view.qual.to_vec(),
        ref_id: -1,
        pos0: -1,
        end0: -1,
        mapq: 0,
        flag: base_flag | 0x4,
        next_ref_id: -1,
        next_pos0: -1,
        tlen: 0,
        ..RawReadRecord::default()
    }
}

fn link_paired_raw_records(r1: &mut RawReadRecord, r2: &mut RawReadRecord, locus: &LocusSpec) {
    match (!r1.is_unmapped(), !r2.is_unmapped()) {
        (true, true) => {
            r1.next_ref_id = 0;
            r1.next_pos0 = r2.pos0;
            r2.next_ref_id = 0;
            r2.next_pos0 = r1.pos0;
            if r2.is_reverse() {
                r1.flag |= 0x20;
            }
            if r1.is_reverse() {
                r2.flag |= 0x20;
            }
            if r1.is_reverse() != r2.is_reverse() {
                let left = r1.pos0.min(r2.pos0);
                let right = r1.end0.max(r2.end0);
                let same_flank = right <= i64::try_from(locus.start0).unwrap_or(0)
                    || left >= i64::try_from(locus.end).unwrap_or(i64::MAX);
                let span = i32::try_from(right - left).unwrap_or(0);
                if (same_flank || span <= 5_000) && span > 0 {
                    r1.flag |= 0x2;
                    r2.flag |= 0x2;
                    r1.tlen = if r1.pos0 <= r2.pos0 { span } else { -span };
                    r2.tlen = -r1.tlen;
                }
            }
        }
        (true, false) => {
            r1.flag |= 0x8;
            r1.next_ref_id = 0;
            r1.next_pos0 = r1.pos0;
            r2.ref_id = 0;
            r2.pos0 = r1.pos0;
            r2.end0 = r1.pos0 + 1;
            r2.next_ref_id = 0;
            r2.next_pos0 = r1.pos0;
        }
        (false, true) => {
            r2.flag |= 0x8;
            r2.next_ref_id = 0;
            r2.next_pos0 = r2.pos0;
            r1.ref_id = 0;
            r1.pos0 = r2.pos0;
            r1.end0 = r2.pos0 + 1;
            r1.next_ref_id = 0;
            r1.next_pos0 = r2.pos0;
        }
        (false, false) => {
            r1.flag |= 0x8;
            r2.flag |= 0x8;
        }
    }
}

struct PairedFastqEnv<'a> {
    loci: &'a [LocusSpec],
    index: &'a GlobalFastqBaitIndex,
    motif_table: &'a CatalogMotifTable,
}

/// Harvests reads for `raw_loci` directly from single/long or paired `FASTQ` files.
pub fn harvest_fastq_loci(
    fastq1: &Path,
    fastq2: Option<&Path>,
    fasta: &IndexedFasta,
    raw_loci: &[LocusSpec],
    (tech_hint, pure_irr): (TechMode, PureIrrParams),
) -> Result<HarvestedDataset, IoError> {
    let platform_hint = fastq2.map(|_| TechMode::ShortRead);
    let effective_tech = resolve_effective_tech(tech_hint, platform_hint);
    let prep = prepare_loci_and_contigs(raw_loci, fasta, effective_tech)?;
    let (locus_reads, global_irr_pool, note) =
        harvest_fastq_files(fastq1, fastq2, &prep.loci, &prep.ref_contexts, pure_irr)?;
    Ok(HarvestedDataset {
        sample_name: fallback_stem_name(fastq1),
        header_samples: Vec::new(),
        sex_counts: None,
        platform_hint,
        contigs: prep.contigs,
        loci: prep.loci,
        ref_contexts: prep.ref_contexts,
        locus_reads,
        global_irr_pool,
        irr_sinks_used: false,
        notes: note.into_iter().collect(),
    })
}

/// Harvests single-end or long-read `FASTQ` (`--fastq`) or paired-end `FASTQ` (`--fastq` + `--fastq2`)
/// across `loci` using an inverted `21`-mer bait index (`O(read_len)` per read). Also returns a
/// note if both files state the same mate number ([`PairedFastqReader::same_mate_note`]).
pub fn harvest_fastq_files(
    fastq1: &Path,
    fastq2: Option<&Path>,
    loci: &[LocusSpec],
    ref_contexts: &[LocusRefContext],
    pure_irr: PureIrrParams,
) -> Result<(Vec<ReadBag>, GlobalIrrPool, Option<String>), IoError> {
    let index = build_global_fastq_index(loci, ref_contexts)?;
    let motif_table = CatalogMotifTable {
        pure_irr,
        ..compile_catalog_motif_table(loci)
    };
    let mut locus_reads = vec![ReadBag::default(); loci.len()];
    let mut counts_by_motif = BTreeMap::new();

    let env = PairedFastqEnv {
        loci,
        index: &index,
        motif_table: &motif_table,
    };
    let out = (&mut locus_reads[..], &mut counts_by_motif);
    let note = match fastq2 {
        Some(fq2) => harvest_paired_stream((fastq1, fq2), &env, out)?,
        None => harvest_single_stream(fastq1, &env, out).map(|()| None)?,
    };

    let pool = GlobalIrrPool {
        counts_by_motif,
        capture_efficiency: 1.0,
    };
    Ok((locus_reads, pool, note))
}

/// What a read (or read pair) is evidence for.
enum Scored<'a> {
    Nothing,
    /// A pure repeat of this catalogue motif: one sample-wide `IRR` fragment.
    Irr(&'a [u8]),
    /// Its reads placed at each locus whose flank they hit, in locus order.
    Loci(Vec<(usize, HeldRead)>),
}

/// Applies scored batch results in input order.
fn apply_scores(
    scores: Vec<Scored<'_>>,
    (locus_reads, irr_counts): (&mut [ReadBag], &mut BTreeMap<Vec<u8>, u32>),
) {
    for scored in scores {
        match scored {
            Scored::Nothing => {}
            Scored::Irr(motif) => count_irr_pair(irr_counts, motif),
            Scored::Loci(reads) => {
                for (idx, read) in reads {
                    locus_reads[idx].push_held(read);
                }
            }
        }
    }
}

/// Reads batches of single reads with `fill` and adds each read's evidence in input order
/// ([`for_each_batch`]): the thread count changes no output.
fn harvest_batches<'a>(
    env: &PairedFastqEnv<'a>,
    mut fill: impl FnMut(&mut FastqBatch) -> Result<bool, IoError> + Send,
    score: impl Fn(&FastqBatch, usize, &mut CandidateScratch) -> Scored<'a> + Sync,
    (locus_reads, irr_counts): (&mut [ReadBag], &mut BTreeMap<Vec<u8>, u32>),
) -> Result<(), IoError> {
    let read = |batch: &mut FastqBatch| {
        batch.clear();
        while batch.len() < BATCH_READS && batch.bases() < BATCH_BASES {
            if !fill(batch)? {
                return Ok(false);
            }
        }
        Ok(true)
    };
    let score = |batch: &FastqBatch| -> Vec<Scored<'a>> {
        (0..batch.len())
            .into_par_iter()
            .with_min_len(MIN_SCORED_PER_TASK)
            .map_init(
                || CandidateScratch::new(env.loci.len()),
                |scratch, i| score(batch, i, scratch),
            )
            .collect()
    };
    for_each_batch(read, score, |_, scores| {
        apply_scores(scores, (locus_reads, irr_counts));
    })
}

/// Single-end / long reads: flank hits go to their loci; flank-less pure-repeat reads become one
/// global `IRR` fragment each instead of being cloned into every same-motif locus.
fn harvest_single_stream(
    fq: &Path,
    env: &PairedFastqEnv<'_>,
    out: (&mut [ReadBag], &mut BTreeMap<Vec<u8>, u32>),
) -> Result<(), IoError> {
    let mut reader = FastqReader::open(fq)?;
    let fill = |batch: &mut FastqBatch| {
        let read = reader.next_record()?;
        Ok(read.map(|view| batch.push(view)).is_some())
    };
    harvest_batches(env, fill, |b, i, s| score_single(b.get(i), env, s), out)
}

fn score_single<'a>(
    view: FastqRecordView<'_>,
    env: &PairedFastqEnv<'a>,
    scratch: &mut CandidateScratch,
) -> Scored<'a> {
    scratch.next_epoch();
    scratch.mark_seq(view.seq, env.index);
    if scratch.hits.is_empty() {
        return single_pure_irr(view, env).map_or(Scored::Nothing, Scored::Irr);
    }
    let place = |&idx: &usize| {
        let raw = fastq_view_to_raw(view, 0, (env.index, idx));
        (idx, HeldRead::new(raw))
    };
    Scored::Loci(scratch.sorted_hits().iter().map(place).collect())
}

fn single_pure_irr<'a>(view: FastqRecordView<'_>, env: &PairedFastqEnv<'a>) -> Option<&'a [u8]> {
    let mut motif_hit = false;
    for_each_canonical_kmer(view.seq, BAIT_K, |_, kmer, _| {
        motif_hit |= env.index.motif_kmers.contains(&kmer);
    });
    if !motif_hit {
        return None;
    }
    let (cm, pur) = best_catalog_motif_purity(view.seq, env.motif_table)?;
    (pur >= env.motif_table.pure_irr.min_purity).then_some(cm)
}

fn harvest_paired_stream(
    (fq1, fq2): (&Path, &Path),
    env: &PairedFastqEnv<'_>,
    (locus_reads, irr_counts): (&mut [ReadBag], &mut BTreeMap<Vec<u8>, u32>),
) -> Result<Option<String>, IoError> {
    let mut reader = PairedFastqReader::open(fq1, fq2)?;
    let max_pairs = BATCH_READS >> 1;
    let read =
        |batch: &mut PairedFastqBatch| reader.fill_paired_batch(batch, max_pairs, BATCH_BASES);
    let score = |batch: &PairedFastqBatch| -> Vec<Scored<'_>> {
        (0..batch.len())
            .into_par_iter()
            .with_min_len(MIN_SCORED_PER_TASK)
            .map_init(
                || CandidateScratch::new(env.loci.len()),
                |scratch, i| score_pair((batch.r1.get(i), batch.r2.get(i)), env, scratch),
            )
            .collect()
    };
    for_each_batch(read, score, |_, scores| {
        apply_scores(scores, (locus_reads, irr_counts));
    })?;
    Ok(reader.same_mate_note())
}

fn score_pair<'a>(
    (v1, v2): (FastqRecordView<'_>, FastqRecordView<'_>),
    env: &PairedFastqEnv<'a>,
    scratch: &mut CandidateScratch,
) -> Scored<'a> {
    scratch.next_epoch();
    scratch.mark_seq(v1.seq, env.index);
    scratch.mark_seq(v2.seq, env.index);
    let mut reads = Vec::new();
    for &i in scratch.sorted_hits() {
        let mut r1 = fastq_view_to_raw(v1, 0x1 | 0x40, (env.index, i));
        let mut r2 = fastq_view_to_raw(v2, 0x1 | 0x80, (env.index, i));
        if !r1.is_unmapped() || !r2.is_unmapped() {
            link_paired_raw_records(&mut r1, &mut r2, &env.loci[i]);
            reads.extend([(i, HeldRead::new(r1)), (i, HeldRead::new(r2))]);
        }
    }
    if !reads.is_empty() {
        return Scored::Loci(reads);
    }
    pair_pure_irr(v1.seq, v2.seq, env.motif_table).map_or(Scored::Nothing, Scored::Irr)
}

#[cfg(test)]
#[path = "fastq_batch_tests.rs"]
mod batch_tests;
