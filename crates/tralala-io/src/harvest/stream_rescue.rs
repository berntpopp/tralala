//! Single-pass `BAM` stream harvester (`stdin` `-r -` and unindexed files) with bidirectional mate rescue.

use std::collections::BTreeMap;
use std::io::Read;

use rayon::prelude::*;
use rustc_hash::FxHashMap;
use tralala_core::catalog::LocusSpec;
use tralala_core::genotype::{
    GlobalIrrPool, HeldRead, LocusRefContext, ReadBag, ShortModelParams, TechMode,
};

use crate::bam::{BamRecord, BamStreamReader};
use crate::error::IoError;
use crate::fasta::IndexedFasta;
use crate::harvest::bam_convert::{bam_record_to_raw, platform_hint_from_header};
use crate::harvest::locus_spans::{
    TargetSpan, build_contig_target_spans, candidate_span_slice, place_at_loci,
};
use crate::harvest::pending::{PassAt, PendingMates, SortedPass, eviction_note};
use crate::harvest::read_ahead::{BATCH_BASES, BATCH_READS, for_each_batch};
use crate::harvest::sink::{
    CatalogMotifTable, HeldLoci, PendingIrrTracker, compile_catalog_motif_table, irr_read_purity,
    pooled_counts,
};
use crate::harvest::{
    HarvestedDataset, absent_contigs_note, check_bam_contig_lengths, prepare_loci_and_contigs,
    resolve_effective_tech,
};

const MATE_LOOKAHEAD_PAD_BP: u64 = 500;

#[inline]
const fn pair_mate_bit(flag: u16) -> u8 {
    if (flag & 0x80) != 0 { 2 } else { 1 }
}

fn mate_points_near_target(
    spans_by_ref: &BTreeMap<usize, Vec<TargetSpan>>,
    next_ref_id: i32,
    next_pos0: i32,
    exclude: &[usize],
) -> bool {
    let Ok(m_ref) = usize::try_from(next_ref_id) else {
        return false;
    };
    let Ok(m_pos) = u64::try_from(next_pos0) else {
        return false;
    };
    let Some(spans) = spans_by_ref.get(&m_ref) else {
        return false;
    };
    let q_beg = m_pos.saturating_sub(MATE_LOOKAHEAD_PAD_BP);
    let q_end = m_pos.saturating_add(MATE_LOOKAHEAD_PAD_BP + 1);
    candidate_span_slice(spans, q_beg, q_end)
        .iter()
        .any(|sp| sp.end > q_beg && !exclude.contains(&sp.locus_idx))
}

/// `rec` for several holders sharing its bytes.
fn hold(rec: &BamRecord) -> HeldRead {
    HeldRead::new(bam_record_to_raw(rec)).shared()
}

#[derive(Default)]
struct LocusMateEntry {
    loci: Vec<(usize, u8)>,
    /// `true` once either mate reached `pure_irr.min_purity` (so `tracker` may query it at EOF).
    has_pure_mate: bool,
}

#[derive(Default)]
struct StreamMateState {
    locus_qnames: FxHashMap<Vec<u8>, LocusMateEntry>,
    /// Off-locus reads whose mate points at a target span, paired with `is_pure`.
    pre_locus_mates: PendingMates<(HeldRead, bool)>,
    matched_buf: Vec<usize>,
}

impl StreamMateState {
    fn on_locus_record(
        &mut self,
        (rec, pass, is_pure): (&BamRecord, Option<PassAt>, bool),
        spans_by_ref: &BTreeMap<usize, Vec<TargetSpan>>,
        locus_reads: &mut [ReadBag],
    ) {
        if (rec.flag & 0x1) == 0 || (rec.flag & (0x100 | 0x200 | 0x800)) != 0 {
            return;
        }
        let bit = pair_mate_bit(rec.flag);
        let pre_mate = self.pre_locus_mates.get(rec.qname.as_slice()).cloned();
        let entry = self.locus_qnames.entry(rec.qname.clone()).or_default();
        entry.has_pure_mate |= is_pure || pre_mate.as_ref().is_some_and(|p| p.1);
        for &loc_idx in &self.matched_buf {
            let slot = if let Some(existing) = entry.loci.iter_mut().find(|e| e.0 == loc_idx) {
                existing
            } else {
                entry.loci.push((loc_idx, 0));
                let last = entry.loci.len() - 1;
                &mut entry.loci[last]
            };
            slot.1 |= bit;
            if let Some((ref pm, _)) = pre_mate {
                let pm_bit = pair_mate_bit(pm.flag());
                if (slot.1 & pm_bit) == 0 {
                    locus_reads[loc_idx].push_held(pm.clone());
                    slot.1 |= pm_bit;
                }
            }
        }
        // Mates in neighbouring loci: hand this read to loci its mate already reached, and buffer it
        // for a target its mate has yet to reach, mirroring the indexed `next_pos0` rescue.
        let mut held: Option<HeldRead> = None;
        for e in entry
            .loci
            .iter_mut()
            .filter(|e| (e.1 & bit) == 0 && !self.matched_buf.contains(&e.0))
        {
            let read = held.get_or_insert_with(|| hold(rec));
            locus_reads[e.0].push_held(read.clone());
            e.1 |= bit;
        }
        let all_done = entry.loci.iter().all(|e| e.1 == 3);
        let retire = all_done && !entry.has_pure_mate;
        if pre_mate.is_some() && all_done {
            self.pre_locus_mates.remove(rec.qname.as_slice());
        } else if pre_mate.is_none()
            && !all_done
            && (rec.flag & 0x8) == 0
            && mate_points_near_target(
                spans_by_ref,
                rec.next_ref_id,
                rec.next_pos0,
                &self.matched_buf,
            )
        {
            let read = held.unwrap_or_else(|| hold(rec));
            self.pre_locus_mates
                .insert(&rec.qname, pass, (read, is_pure));
        }
        if retire {
            self.locus_qnames.remove(rec.qname.as_slice());
        }
    }

    fn on_off_target_record(
        &mut self,
        (rec, pass, is_pure): (&BamRecord, Option<PassAt>, bool),
        spans_by_ref: &BTreeMap<usize, Vec<TargetSpan>>,
        locus_reads: &mut [ReadBag],
    ) {
        if (rec.flag & 0x1) == 0 || (rec.flag & (0x100 | 0x200 | 0x800)) != 0 {
            return;
        }
        let bit = pair_mate_bit(rec.flag);
        if let Some(entry) = self.locus_qnames.get_mut(rec.qname.as_slice()) {
            entry.has_pure_mate |= is_pure;
            let mut held: Option<HeldRead> = None;
            for (loc_idx, mask) in &mut entry.loci {
                if (*mask & bit) == 0 {
                    let read = held.get_or_insert_with(|| hold(rec));
                    locus_reads[*loc_idx].push_held(read.clone());
                    *mask |= bit;
                }
            }
            if !entry.has_pure_mate && entry.loci.iter().all(|e| e.1 == 3) {
                self.locus_qnames.remove(rec.qname.as_slice());
            }
            return;
        }
        let waiting = self.pre_locus_mates.get(&rec.qname);
        if waiting.is_some_and(|(mate, _)| pair_mate_bit(mate.flag()) != bit) {
            // Both mates lie off every locus: neither can reach one any more (#46).
            self.pre_locus_mates.remove(&rec.qname);
            return;
        }
        if (rec.flag & 0x8) == 0
            && mate_points_near_target(spans_by_ref, rec.next_ref_id, rec.next_pos0, &[])
        {
            self.pre_locus_mates
                .insert(&rec.qname, pass, (hold(rec), is_pure));
        }
    }

    /// The loci holding both mates of `qname`.
    fn loci_holding_pair(&self, qname: &[u8]) -> Vec<usize> {
        let entries = self
            .locus_qnames
            .get(qname)
            .into_iter()
            .flat_map(|e| &e.loci);
        entries.filter(|e| e.1 == 3).map(|e| e.0).collect()
    }
}

/// Sequence capacity above which a batch slot is not reused: a long read's buffers would
/// otherwise stay allocated in every slot it ever sat in.
const MAX_REUSED_SEQ: usize = 4_096;

/// Records of one batch, their buffers reused between batches.
#[derive(Default)]
struct RecordBatch {
    slots: Vec<BamRecord>,
    len: usize,
}

impl RecordBatch {
    /// Refills the batch; `false` at the end of the file.
    fn fill<R: Read>(&mut self, stream: &mut BamStreamReader<R>) -> Result<bool, IoError> {
        for slot in &mut self.slots {
            if slot.seq.capacity() > MAX_REUSED_SEQ {
                *slot = BamRecord::default();
            }
        }
        let mut bases = 0;
        self.len = 0;
        while self.len < BATCH_READS && bases < BATCH_BASES {
            if self.len == self.slots.len() {
                self.slots.push(BamRecord::default());
            }
            let rec = &mut self.slots[self.len];
            if !stream.read_record(rec)? {
                return Ok(false);
            }
            bases += rec.seq.len();
            self.len += 1;
        }
        Ok(true)
    }

    fn records(&self) -> &[BamRecord] {
        &self.slots[..self.len]
    }
}

/// What a record is by itself, found on any thread: its copies at the loci it overlaps, and its
/// purity as an in-repeat mate.
struct StreamRead<'a> {
    copies: Vec<(usize, HeldRead)>,
    pur: Option<(&'a [u8], f64)>,
}

struct StreamEnv<'a> {
    loci: &'a [LocusSpec],
    spans_by_ref: &'a BTreeMap<usize, Vec<TargetSpan>>,
    motif_table: &'a CatalogMotifTable,
}

impl<'a> StreamEnv<'a> {
    /// `None` for the unused half of a duplex read.
    fn score(&self, rec: &BamRecord) -> Option<StreamRead<'a>> {
        if rec.duplex_code() == Some(-1) {
            return None;
        }
        let ref_id = usize::try_from(rec.ref_id).ok();
        let spans = ref_id.and_then(|id| self.spans_by_ref.get(&id));
        let copies = spans.map_or_else(Vec::new, |s| place_at_loci(rec, s, self.loci));
        // Only primary mates can make a pair: long reads need no purity scan.
        let mate = rec.flag & (0x100 | 0x200 | 0x800) == 0 && rec.flag & 0xC0 != 0;
        let pur = if mate {
            irr_read_purity(rec, self.motif_table)
        } else {
            None
        };
        Some(StreamRead { copies, pur })
    }
}

/// The evidence gathered so far, record by record in file order.
struct StreamHarvest<'a> {
    env: &'a StreamEnv<'a>,
    pass: SortedPass,
    locus_reads: Vec<ReadBag>,
    mates: StreamMateState,
    tracker: PendingIrrTracker<'a>,
}

impl<'a> StreamHarvest<'a> {
    fn take(&mut self, rec: &BamRecord, read: Option<StreamRead<'a>>) {
        let at = self.pass.advance(rec);
        let Some(StreamRead { copies, pur }) = read else {
            return;
        };
        let (spans, bags) = (self.env.spans_by_ref, &mut self.locus_reads);
        self.mates.matched_buf.clear();
        for (idx, held) in copies {
            self.mates.matched_buf.push(idx);
            bags[idx].push_held(held);
        }
        let min_pur = self.env.motif_table.pure_irr.min_purity;
        let is_pure = pur.is_some_and(|(_, p)| p >= min_pur);
        let matched = !self.mates.matched_buf.is_empty();
        if matched {
            self.mates.on_locus_record((rec, at, is_pure), spans, bags);
        } else {
            self.mates
                .on_off_target_record((rec, at, is_pure), spans, bags);
        }
        self.tracker
            .ingest_bam_record(rec, pur, self.env.motif_table, (matched, at));
    }

    /// The pool, the bags and the number of reads given up at the pending bound.
    fn finish(
        self,
        ref_contexts: &[LocusRefContext],
        model: &ShortModelParams,
    ) -> (GlobalIrrPool, Vec<ReadBag>, u64) {
        let evicted = self.tracker.evicted() + self.mates.pre_locus_mates.evicted();
        let held = HeldLoci {
            loci: self.env.loci,
            ref_contexts,
            bags: &self.locus_reads,
            model,
        };
        let holding = |q: &[u8]| self.mates.loci_holding_pair(q);
        let pool = GlobalIrrPool {
            counts_by_motif: pooled_counts(self.tracker, held, holding),
            ..GlobalIrrPool::default()
        };
        (pool, self.locus_reads, evicted)
    }
}

/// Streams a `BamStreamReader<R>` in a single pass, rescuing bidirectional locus mates and
/// `IRR`s. Records are placed and scored in batches on every thread and taken in file order
/// ([`for_each_batch`]): the thread count changes no output.
pub(crate) fn harvest_bam_stream<R: Read + Send>(
    mut stream: BamStreamReader<R>,
    fallback_sample: &str,
    fasta: &IndexedFasta,
    raw_loci: &[LocusSpec],
    (tech_hint, model): (TechMode, ShortModelParams),
) -> Result<HarvestedDataset, IoError> {
    let platform_hint = platform_hint_from_header(stream.header());
    let effective_tech = resolve_effective_tech(tech_hint, platform_hint);
    let prep = prepare_loci_and_contigs(raw_loci, fasta, effective_tech)?;
    check_bam_contig_lengths(stream.header(), &prep.loci, fasta)?;
    let absent = absent_contigs_note(stream.header(), &prep.loci);
    let (sample_name, header_samples) = stream.header().samples_or(fallback_sample);
    // ponytail: no junction routing on the stream path (unindexed `BAM`): its table keeps
    // `JunctionFlanks::default()`, so a sink pair holding an exact locus junction still pools
    // here (ws-29). Upgrade: build the index from the locus contexts as the indexed sweep does
    // (queued as ws-29b).
    let motif_table = CatalogMotifTable {
        pure_irr: model.sink_gate.pure_irr,
        ..compile_catalog_motif_table(&prep.loci)
    };
    let env = StreamEnv {
        loci: &prep.loci,
        spans_by_ref: &build_contig_target_spans(stream.header(), &prep.loci, effective_tech),
        motif_table: &motif_table,
    };
    let mut harvest = StreamHarvest {
        env: &env,
        pass: SortedPass::new(stream.header()),
        locus_reads: vec![ReadBag::default(); prep.loci.len()],
        mates: StreamMateState::default(),
        tracker: PendingIrrTracker::default(),
    };
    for_each_batch(
        |batch: &mut RecordBatch| batch.fill(&mut stream),
        |batch| -> Vec<_> { batch.records().par_iter().map(|r| env.score(r)).collect() },
        |batch, reads| {
            for (rec, read) in batch.records().iter().zip(reads) {
                harvest.take(rec, read);
            }
        },
    )?;
    let (global_irr_pool, locus_reads, evicted) = harvest.finish(&prep.ref_contexts, &model);
    Ok(HarvestedDataset {
        sample_name,
        header_samples,
        sex_counts: None,
        platform_hint,
        contigs: prep.contigs,
        loci: prep.loci,
        ref_contexts: prep.ref_contexts,
        locus_reads,
        global_irr_pool,
        irr_sinks_used: false,
        notes: absent.into_iter().chain(eviction_note(evicted)).collect(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_pair_beside_a_locus_stops_waiting_once_both_mates_passed() {
        let span = TargetSpan {
            locus_idx: 0,
            start0: 1_000,
            end: 2_000,
            prefix_max_end: 2_000,
            is_paralog: false,
        };
        let spans = BTreeMap::from([(0, vec![span])]);
        let read = |name: &str, flag, pos0, next_pos0| BamRecord {
            qname: name.as_bytes().to_vec(),
            flag,
            ref_id: 0,
            pos0,
            next_ref_id: 0,
            next_pos0,
            ..BamRecord::default()
        };
        let (mut state, mut bags) = (StreamMateState::default(), [ReadBag::default()]);
        // Both start within 500 bp of the span without overlapping it.
        for r in [read("p", 0x41, 600, 700), read("p", 0x81, 700, 600)] {
            state.on_off_target_record((&r, None, false), &spans, &mut bags);
        }
        assert_eq!(state.pre_locus_mates.len(), 0);
        // A mate still to come keeps its read waiting, and gets it at the locus.
        state.on_off_target_record(
            (&read("q", 0x41, 600, 1_100), None, false),
            &spans,
            &mut bags,
        );
        assert_eq!(state.pre_locus_mates.len(), 1);
        state.matched_buf.push(0);
        state.on_locus_record(
            (&read("q", 0x81, 1_100, 600), None, false),
            &spans,
            &mut bags,
        );
        assert_eq!((state.pre_locus_mates.len(), bags[0].len()), (0, 1));
        assert_eq!(state.locus_qnames.len(), 0);
    }

    fn feed_normal_pair(
        state: &mut StreamMateState,
        spans: &BTreeMap<usize, Vec<TargetSpan>>,
        bags: &mut [ReadBag],
        (r1, r2): (&mut BamRecord, &mut BamRecord),
        mode: u32,
    ) {
        match mode {
            0 => {
                state.matched_buf.clear();
                state.matched_buf.push(0);
                state.on_locus_record((r1, None, false), spans, bags);
                state.on_locus_record((r2, None, false), spans, bags);
            }
            1 => {
                state.matched_buf.clear();
                state.matched_buf.push(0);
                state.on_locus_record((r1, None, false), spans, bags);
                state.on_off_target_record((r2, None, false), spans, bags);
            }
            _ => {
                (r1.pos0, r1.next_pos0, r2.pos0, r2.next_pos0) = (600, 1_100, 1_100, 600);
                state.on_off_target_record((r1, None, false), spans, bags);
                state.matched_buf.clear();
                state.matched_buf.push(0);
                state.on_locus_record((r2, None, false), spans, bags);
                (r1.pos0, r1.next_pos0, r2.pos0, r2.next_pos0) = (1_100, 1_400, 1_400, 1_100);
            }
        }
    }

    #[test]
    fn locus_qnames_stays_bounded_over_500k_completed_flank_pairs() {
        let span = TargetSpan {
            locus_idx: 0,
            start0: 1_000,
            end: 2_000,
            prefix_max_end: 2_000,
            is_paralog: false,
        };
        let spans = BTreeMap::from([(0, vec![span])]);
        let (mut state, mut bags) = (StreamMateState::default(), [ReadBag::default()]);
        let mut r1 = BamRecord {
            flag: 0x41,
            ref_id: 0,
            pos0: 1_100,
            next_ref_id: 0,
            next_pos0: 1_400,
            ..BamRecord::default()
        };
        let mut r2 = BamRecord {
            flag: 0x81,
            ref_id: 0,
            pos0: 1_400,
            next_ref_id: 0,
            next_pos0: 1_100,
            ..BamRecord::default()
        };
        let mut peak_qnames = 0_usize;
        for i in 0_u32..500_000 {
            let name = i.to_le_bytes();
            r1.qname.clear();
            r1.qname.extend_from_slice(&name);
            r2.qname.clear();
            r2.qname.extend_from_slice(&name);
            feed_normal_pair(&mut state, &spans, &mut bags, (&mut r1, &mut r2), i % 3);
            peak_qnames = peak_qnames.max(state.locus_qnames.len());
            if i % 8_192 == 0 {
                bags[0] = ReadBag::default();
            }
        }
        assert_eq!(
            (state.locus_qnames.len(), state.pre_locus_mates.len()),
            (0, 0)
        );
        assert!(peak_qnames <= 1, "peak_qnames={peak_qnames}");
        // Pure IRR pair touching the locus must stay retained for `loci_holding_pair`.
        (r1.qname, r2.qname) = (b"pure_pair".to_vec(), b"pure_pair".to_vec());
        state.matched_buf.clear();
        state.matched_buf.push(0);
        state.on_locus_record((&r1, None, true), &spans, &mut bags);
        state.on_off_target_record((&r2, None, true), &spans, &mut bags);
        assert_eq!(state.loci_holding_pair(b"pure_pair"), vec![0]);
    }
}
