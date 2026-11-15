//! Alignment-free `FASTQ` `k`-mer baiting and lightweight local flank placement (`Opus` `FASTQ` mode).

use std::collections::BTreeMap;
use std::path::Path;

use rustc_hash::{FxHashMap, FxHashSet};
use tralala_core::catalog::LocusSpec;
use tralala_core::genotype::{GlobalIrrPool, LocusRefContext, RawReadRecord};
use tralala_core::seq::{for_each_canonical_kmer, revcomp_bytes};

use crate::bam::parse_illumina_coords;
use crate::error::IoError;
use crate::fastq::{FastqReader, FastqRecordView, PairedFastqReader};
use crate::harvest::sink::{
    CatalogMotifTable, IrrPairCandidate, PURE_IRR_MIN_PURITY, best_catalog_motif_purity,
    commit_deduped_irr_candidates, compile_catalog_motif_table, pair_pure_irr, parse_casava_tuple,
    slice_mean_qual,
};

const BAIT_K: usize = 21;
const FLANK_BAIT_BP: usize = 1_500;
const MAX_BAIT_DIMER_UNITS: usize = 32;
// ponytail: a flank k-mer shared by > 4 catalog loci (Alu/L1) is treated as non-unique; this only
// approximates genome-wide uniqueness, so switch to a FASTA-wide k-mer count if flank depth inflates.
const MAX_BAIT_LOCI: usize = 4;

struct GlobalFastqBaitIndex {
    /// Flank and fixed-segment `21`-mers only; motif `k`-mers never route a read to a locus.
    kmer_to_loci: FxHashMap<u64, Vec<u32>>,
    /// Catalog motif / dimer `21`-mers gating the pure-repeat global `IRR` check.
    motif_kmers: FxHashSet<u64>,
    flank_kmers: Vec<FxHashMap<u64, Option<(i64, bool)>>>,
}

type FlankSpans = ((usize, usize), (usize, usize));

fn locus_flank_spans(locus: &LocusSpec, ref_ctx: &LocusRefContext) -> FlankSpans {
    let rel_beg = usize::try_from(locus.start0.saturating_sub(ref_ctx.win_start0)).unwrap_or(0);
    let rel_end = usize::try_from(locus.end.saturating_sub(ref_ctx.win_start0))
        .unwrap_or(rel_beg)
        .min(ref_ctx.ref_window.len());
    let left_beg = rel_beg.saturating_sub(FLANK_BAIT_BP);
    let right_end = (rel_end + FLANK_BAIT_BP).min(ref_ctx.ref_window.len());
    ((left_beg, rel_beg), (rel_end, right_end))
}

fn collect_locus_anchor_baits<'a>(
    locus: &'a LocusSpec,
    ref_ctx: &'a LocusRefContext,
    spans: FlankSpans,
) -> Vec<&'a [u8]> {
    let mut bait_seqs: Vec<&[u8]> = Vec::new();
    for (beg, end) in [spans.0, spans.1] {
        if beg < end {
            bait_seqs.push(&ref_ctx.ref_window[beg..end]);
        }
    }
    for branch in &locus.branches {
        for seg in &branch.segments {
            if let tralala_core::catalog::CompiledSegment::Fixed { seq, .. } = seg
                && seq.len() >= BAIT_K
            {
                bait_seqs.push(seq);
            }
        }
    }
    bait_seqs
}

fn collect_locus_motif_baits(locus: &LocusSpec) -> Vec<Vec<u8>> {
    let mut bait_seqs: Vec<Vec<u8>> = Vec::new();
    for motif in &locus.motifs_ref_oriented {
        if !motif.is_empty() {
            let reps = (BAIT_K * 2).div_ceil(motif.len()).max(2);
            bait_seqs.push(motif.repeat(reps));
        }
    }
    if locus.motifs_ref_oriented.len() >= 2 {
        append_motif_dimer_baits(&locus.motifs_ref_oriented, &mut bait_seqs);
    }
    bait_seqs
}

fn append_motif_dimer_baits(motifs: &[Vec<u8>], bait_seqs: &mut Vec<Vec<u8>>) {
    let ext: Vec<Vec<u8>> = motifs
        .iter()
        .filter(|m| !m.is_empty())
        .take(MAX_BAIT_DIMER_UNITS)
        .map(|m| m.repeat(BAIT_K.div_ceil(m.len())))
        .collect();
    for (i, u1) in ext.iter().enumerate() {
        for (j, u2) in ext.iter().enumerate() {
            if i != j {
                let mut dimer = Vec::with_capacity(u1.len() + u2.len());
                dimer.extend_from_slice(u1);
                dimer.extend_from_slice(u2);
                bait_seqs.push(dimer);
            }
        }
    }
}

fn build_global_fastq_index(
    loci: &[LocusSpec],
    ref_contexts: &[LocusRefContext],
) -> Result<GlobalFastqBaitIndex, IoError> {
    let mut kmer_to_loci: FxHashMap<u64, Vec<u32>> = FxHashMap::default();
    let mut motif_kmers: FxHashSet<u64> = FxHashSet::default();
    let mut flank_kmers = Vec::with_capacity(loci.len());

    for (loc_idx, (locus, ref_ctx)) in loci.iter().zip(ref_contexts).enumerate() {
        let loc_u32 = u32::try_from(loc_idx).map_err(|_| {
            IoError::Core(tralala_core::error::CoreError::InvalidCatalog(
                "catalog exceeds u32::MAX loci".to_owned(),
            ))
        })?;
        let spans = locus_flank_spans(locus, ref_ctx);
        for seq in collect_locus_anchor_baits(locus, ref_ctx, spans) {
            for_each_canonical_kmer(seq, BAIT_K, |_, kmer, _| {
                let list = kmer_to_loci.entry(kmer).or_default();
                if list.last() != Some(&loc_u32) {
                    list.push(loc_u32);
                }
            });
        }
        for seq in collect_locus_motif_baits(locus) {
            for_each_canonical_kmer(&seq, BAIT_K, |_, kmer, _| {
                motif_kmers.insert(kmer);
            });
        }
        flank_kmers.push(index_unique_flank_kmers(ref_ctx, spans.0, spans.1));
    }
    kmer_to_loci.retain(|_, list| list.len() <= MAX_BAIT_LOCI);

    Ok(GlobalFastqBaitIndex {
        kmer_to_loci,
        motif_kmers,
        flank_kmers,
    })
}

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

    fn mark_seq(&mut self, seq: &[u8], kmer_to_loci: &FxHashMap<u64, Vec<u32>>) {
        if seq.len() < BAIT_K || kmer_to_loci.is_empty() {
            return;
        }
        let ep = self.epoch;
        for_each_canonical_kmer(seq, BAIT_K, |_, kmer, _| {
            let Some(loc_list) = kmer_to_loci.get(&kmer) else {
                return;
            };
            for &loc_u32 in loc_list {
                let idx = loc_u32 as usize;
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

fn index_unique_flank_kmers(
    ref_ctx: &LocusRefContext,
    left_span: (usize, usize),
    right_span: (usize, usize),
) -> FxHashMap<u64, Option<(i64, bool)>> {
    let mut map: FxHashMap<u64, Option<(i64, bool)>> = FxHashMap::default();
    let win_base = i64::try_from(ref_ctx.win_start0).unwrap_or(0);
    for (beg, end) in [left_span, right_span] {
        if beg >= end || end > ref_ctx.ref_window.len() {
            continue;
        }
        for_each_canonical_kmer(&ref_ctx.ref_window[beg..end], BAIT_K, |off, kmer, is_rc| {
            let g_pos = win_base + i64::try_from(beg + off).unwrap_or(0);
            map.entry(kmer)
                .and_modify(|e| *e = None)
                .or_insert(Some((g_pos, is_rc)));
        });
    }
    map
}

fn infer_flank_placement(
    seq: &[u8],
    flank_kmers: &FxHashMap<u64, Option<(i64, bool)>>,
) -> Option<(i64, bool)> {
    let mut votes: FxHashMap<(i64, bool), u16> = FxHashMap::default();
    let r_len_i = i64::try_from(seq.len()).unwrap_or(0);

    for_each_canonical_kmer(seq, BAIT_K, |q_off, kmer, q_rc| {
        let Some(Some((ref_pos, ref_rc))) = flank_kmers.get(&kmer) else {
            return;
        };
        let read_is_rc = q_rc != *ref_rc;
        let q_i = i64::try_from(q_off).unwrap_or(0);
        let k_i = i64::try_from(BAIT_K).unwrap_or(21);
        let start0 = if read_is_rc {
            *ref_pos - (r_len_i - q_i - k_i)
        } else {
            *ref_pos - q_i
        };
        *votes.entry((start0, read_is_rc)).or_insert(0) += 1;
    });

    votes
        .into_iter()
        .filter(|&(_, cnt)| cnt >= 2)
        .max_by_key(|&(_, cnt)| cnt)
        .map(|(placement, _)| placement)
}

fn fastq_view_to_raw(
    view: FastqRecordView<'_>,
    base_flag: u16,
    flank_kmers: &FxHashMap<u64, Option<(i64, bool)>>,
) -> RawReadRecord {
    let coords = parse_illumina_coords(view.qname).map(|fc| {
        (
            u32::from(fc.lane),
            fc.tile,
            i64::from(fc.x),
            i64::from(fc.y),
        )
    });
    if let Some((pos0, is_rc)) = infer_flank_placement(view.seq, flank_kmers)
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
            illumina_coords: coords,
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
        illumina_coords: coords,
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

/// Harvests single-end or long-read `FASTQ` (`--fastq`) or paired-end `FASTQ` (`--fastq` + `--fastq2`)
/// across `loci` using an inverted `21`-mer bait index (`O(read_len)` per read).
pub fn harvest_fastq_files(
    fastq1: &Path,
    fastq2: Option<&Path>,
    loci: &[LocusSpec],
    ref_contexts: &[LocusRefContext],
) -> Result<(Vec<Vec<RawReadRecord>>, GlobalIrrPool), IoError> {
    let index = build_global_fastq_index(loci, ref_contexts)?;
    let motif_table = compile_catalog_motif_table(loci);
    let mut locus_reads = vec![Vec::new(); loci.len()];
    let mut irr_candidates = Vec::new();

    if let Some(fq2) = fastq2 {
        harvest_paired_stream(
            fastq1,
            fq2,
            &PairedFastqEnv {
                loci,
                index: &index,
                motif_table: &motif_table,
            },
            &mut locus_reads,
            &mut irr_candidates,
        )?;
    } else {
        harvest_single_stream(
            fastq1,
            &PairedFastqEnv {
                loci,
                index: &index,
                motif_table: &motif_table,
            },
            &mut locus_reads,
            &mut irr_candidates,
        )?;
    }

    let mut counts_by_motif = BTreeMap::new();
    commit_deduped_irr_candidates(irr_candidates, &mut counts_by_motif);
    Ok((
        locus_reads,
        GlobalIrrPool {
            counts_by_motif,
            capture_efficiency: 1.0,
        },
    ))
}

/// Single-end / long reads: flank hits go to their loci; flank-less pure-repeat reads become one
/// global `IRR` fragment each instead of being cloned into every same-motif locus.
fn harvest_single_stream(
    fq: &Path,
    env: &PairedFastqEnv<'_>,
    locus_reads: &mut [Vec<RawReadRecord>],
    irr_candidates: &mut Vec<IrrPairCandidate>,
) -> Result<(), IoError> {
    let mut reader = FastqReader::open(fq)?;
    let mut scratch = CandidateScratch::new(env.loci.len());
    while let Some(view) = reader.next_record()? {
        scratch.next_epoch();
        scratch.mark_seq(view.seq, &env.index.kmer_to_loci);
        if scratch.hits.is_empty() {
            irr_candidates.extend(single_pure_irr(view, env));
            continue;
        }
        for &idx in scratch.sorted_hits() {
            locus_reads[idx].push(fastq_view_to_raw(view, 0, &env.index.flank_kmers[idx]));
        }
    }
    Ok(())
}

fn single_pure_irr(
    view: FastqRecordView<'_>,
    env: &PairedFastqEnv<'_>,
) -> Option<IrrPairCandidate> {
    let mut motif_hit = false;
    for_each_canonical_kmer(view.seq, BAIT_K, |_, kmer, _| {
        motif_hit |= env.index.motif_kmers.contains(&kmer);
    });
    if !motif_hit {
        return None;
    }
    let (cm, pur) = best_catalog_motif_purity(view.seq, env.motif_table)?;
    (pur >= PURE_IRR_MIN_PURITY).then(|| IrrPairCandidate {
        qname: view.qname.to_vec(),
        motif: cm.to_vec(),
        coords: parse_casava_tuple(view.qname),
        qual_score: slice_mean_qual(view.qual, view.seq.len()),
    })
}

fn harvest_paired_stream(
    fq1: &Path,
    fq2: &Path,
    env: &PairedFastqEnv<'_>,
    locus_reads: &mut [Vec<RawReadRecord>],
    irr_candidates: &mut Vec<IrrPairCandidate>,
) -> Result<(), IoError> {
    let mut reader = PairedFastqReader::open(fq1, fq2)?;
    let mut scratch = CandidateScratch::new(env.loci.len());

    while let Some((v1, v2)) = reader.next_pair()? {
        if let Some(cand) = pair_pure_irr(
            (v1.qname, v1.seq, v1.qual),
            (v2.qname, v2.seq, v2.qual),
            env.motif_table,
        ) {
            irr_candidates.push(cand);
            continue;
        }

        scratch.next_epoch();
        scratch.mark_seq(v1.seq, &env.index.kmer_to_loci);
        scratch.mark_seq(v2.seq, &env.index.kmer_to_loci);
        for &i in scratch.sorted_hits() {
            let flanks = &env.index.flank_kmers[i];
            let mut r1 = fastq_view_to_raw(v1, 0x1 | 0x40, flanks);
            let mut r2 = fastq_view_to_raw(v2, 0x1 | 0x80, flanks);
            link_paired_raw_records(&mut r1, &mut r2, &env.loci[i]);
            locus_reads[i].push(r1);
            locus_reads[i].push(r2);
        }
    }
    Ok(())
}
