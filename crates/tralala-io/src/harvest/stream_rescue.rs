//! Single-pass `BAM` stream harvester (`stdin` `-r -` and unindexed files) with bidirectional mate rescue.

use std::collections::BTreeMap;
use std::io::Read;

use rustc_hash::{FxHashMap, FxHashSet};
use tralala_core::catalog::LocusSpec;
use tralala_core::genotype::{
    GlobalIrrPool, HeldRead, RawReadRecord, ReadBag, ShortModelParams, TechMode,
};

use crate::bam::{BamRecord, BamStreamReader};
use crate::bgzf::VirtualOffset;
use crate::error::IoError;
use crate::fasta::IndexedFasta;
use crate::harvest::bam_convert::{bam_record_to_raw, platform_hint_from_header};
use crate::harvest::pending::{PassAt, PendingMates, SortedPass, eviction_note};
use crate::harvest::sink::{
    CatalogMotifTable, PendingIrrTracker, compile_catalog_motif_table, irr_read_purity,
    pooled_counts,
};
use crate::harvest::{
    HarvestedDataset, PreparedCatalog, TargetSpan, absent_contigs_note, build_contig_target_spans,
    candidate_span_slice, check_bam_contig_lengths, prepare_loci_and_contigs,
    resolve_effective_tech, resolve_locus_cpg_meth,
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
struct StreamMateState {
    locus_qnames: FxHashMap<Vec<u8>, Vec<(usize, u8)>>,
    /// Off-locus reads whose mate points at a target span.
    pre_locus_mates: PendingMates<HeldRead>,
    matched_buf: Vec<usize>,
}

impl StreamMateState {
    fn on_locus_record(
        &mut self,
        (rec, pass): (&BamRecord, Option<PassAt>),
        spans_by_ref: &BTreeMap<usize, Vec<TargetSpan>>,
        locus_reads: &mut [ReadBag],
    ) {
        if (rec.flag & 0x1) == 0 || (rec.flag & (0x100 | 0x200 | 0x800)) != 0 {
            return;
        }
        let bit = pair_mate_bit(rec.flag);
        let pre_mate = self.pre_locus_mates.get(rec.qname.as_slice()).cloned();
        let entries = self.locus_qnames.entry(rec.qname.clone()).or_default();
        for &loc_idx in &self.matched_buf {
            let slot = if let Some(existing) = entries.iter_mut().find(|e| e.0 == loc_idx) {
                existing
            } else {
                entries.push((loc_idx, 0));
                let last = entries.len() - 1;
                &mut entries[last]
            };
            slot.1 |= bit;
            if let Some(ref pm) = pre_mate {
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
        for e in entries
            .iter_mut()
            .filter(|e| (e.1 & bit) == 0 && !self.matched_buf.contains(&e.0))
        {
            let read = held.get_or_insert_with(|| hold(rec));
            locus_reads[e.0].push_held(read.clone());
            e.1 |= bit;
        }
        if pre_mate.is_some() && entries.iter().all(|e| e.1 == 3) {
            self.pre_locus_mates.remove(rec.qname.as_slice());
        } else if pre_mate.is_none()
            && (rec.flag & 0x8) == 0
            && mate_points_near_target(
                spans_by_ref,
                rec.next_ref_id,
                rec.next_pos0,
                &self.matched_buf,
            )
        {
            let read = held.unwrap_or_else(|| hold(rec));
            self.pre_locus_mates.insert(&rec.qname, pass, read);
        }
    }

    fn on_off_target_record(
        &mut self,
        (rec, pass): (&BamRecord, Option<PassAt>),
        spans_by_ref: &BTreeMap<usize, Vec<TargetSpan>>,
        locus_reads: &mut [ReadBag],
    ) {
        if (rec.flag & 0x1) == 0 || (rec.flag & (0x100 | 0x200 | 0x800)) != 0 {
            return;
        }
        let bit = pair_mate_bit(rec.flag);
        if let Some(entries) = self.locus_qnames.get_mut(rec.qname.as_slice()) {
            let mut held: Option<HeldRead> = None;
            for (loc_idx, mask) in entries.iter_mut() {
                if (*mask & bit) == 0 {
                    let read = held.get_or_insert_with(|| hold(rec));
                    locus_reads[*loc_idx].push_held(read.clone());
                    *mask |= bit;
                }
            }
            return;
        }
        let waiting = self.pre_locus_mates.get(&rec.qname);
        if waiting.is_some_and(|mate| pair_mate_bit(mate.flag()) != bit) {
            // Both mates lie off every locus: neither can reach one any more (#46).
            self.pre_locus_mates.remove(&rec.qname);
            return;
        }
        if (rec.flag & 0x8) == 0
            && mate_points_near_target(spans_by_ref, rec.next_ref_id, rec.next_pos0, &[])
        {
            self.pre_locus_mates.insert(&rec.qname, pass, hold(rec));
        }
    }

    /// The loci holding both mates of `qname`.
    fn loci_holding_pair(&self, qname: &[u8]) -> Vec<usize> {
        let entries = self.locus_qnames.get(qname).into_iter().flatten();
        entries.filter(|e| e.1 == 3).map(|e| e.0).collect()
    }
}

fn assign_stream_record(
    rec: &BamRecord,
    spans: &[TargetSpan],
    loci: &[LocusSpec],
    seen_per_locus: &mut [FxHashSet<VirtualOffset>],
    out: (&mut [ReadBag], &mut Vec<usize>),
) -> bool {
    let (locus_reads, matched_buf) = out;
    matched_buf.clear();
    let Ok(rec_beg) = u64::try_from(rec.pos0) else {
        return false;
    };
    let rec_end = rec.reference_end0();
    let cands = candidate_span_slice(spans, rec_beg, rec_end);
    if cands.is_empty() {
        return false;
    }
    let mut raw_opt: Option<RawReadRecord> = None;
    for sp in cands {
        if sp.end > rec_beg {
            if !matched_buf.contains(&sp.locus_idx) {
                matched_buf.push(sp.locus_idx);
            }
            if seen_per_locus[sp.locus_idx].insert(rec.virtual_offset) {
                let mut loc_raw = raw_opt
                    .get_or_insert_with(|| bam_record_to_raw(rec))
                    .clone();
                loc_raw.cpg_meth =
                    resolve_locus_cpg_meth(rec, &loc_raw, &loci[sp.locus_idx], sp.is_paralog);
                locus_reads[sp.locus_idx].push(loc_raw);
            }
        }
    }
    !matched_buf.is_empty()
}

/// Streams a `BamStreamReader<R>` in a single pass, rescuing bidirectional locus mates and `IRR`s.
pub(crate) fn harvest_bam_stream<R: Read>(
    mut stream: BamStreamReader<R>,
    fallback_sample: &str,
    fasta: &IndexedFasta,
    raw_loci: &[LocusSpec],
    (tech_hint, model): (TechMode, ShortModelParams),
) -> Result<HarvestedDataset, IoError> {
    let platform_hint = platform_hint_from_header(stream.header());
    let effective_tech = resolve_effective_tech(tech_hint, platform_hint);
    let PreparedCatalog {
        loci,
        ref_contexts,
        contigs,
    } = prepare_loci_and_contigs(raw_loci, fasta, effective_tech)?;
    check_bam_contig_lengths(stream.header(), &loci, &contigs)?;
    let absent = absent_contigs_note(stream.header(), &loci);
    let sample_name = stream
        .header()
        .sample_name()
        .map_or_else(|| fallback_sample.to_owned(), str::to_owned);
    let spans_by_ref = build_contig_target_spans(stream.header(), &loci, effective_tech);
    // ponytail: no junction routing on the stream path (unindexed `BAM`): its table keeps
    // `JunctionFlanks::default()`, so a sink pair holding an exact locus junction still pools
    // here (ws-29). Upgrade: build the index from the locus contexts as the indexed sweep does
    // (queued as ws-29b).
    let motif_table = CatalogMotifTable {
        pure_irr: model.sink_gate.pure_irr,
        ..compile_catalog_motif_table(&loci)
    };

    let mut locus_reads = vec![ReadBag::default(); loci.len()];
    let mut seen_per_locus: Vec<FxHashSet<VirtualOffset>> = vec![FxHashSet::default(); loci.len()];
    let mut mate_state = StreamMateState::default();
    let mut irr_tracker = PendingIrrTracker::default();
    let mut rec = BamRecord::default();

    let mut pass = SortedPass::new(stream.header());

    while stream.read_record(&mut rec)? {
        let at = pass.advance(&rec);
        if rec.duplex_code() == Some(-1) {
            continue;
        }
        let matched = usize::try_from(rec.ref_id)
            .ok()
            .and_then(|rid| spans_by_ref.get(&rid))
            .is_some_and(|spans| {
                assign_stream_record(
                    &rec,
                    spans,
                    &loci,
                    &mut seen_per_locus,
                    (&mut locus_reads, &mut mate_state.matched_buf),
                )
            });
        if matched {
            mate_state.on_locus_record((&rec, at), &spans_by_ref, &mut locus_reads);
        } else {
            mate_state.on_off_target_record((&rec, at), &spans_by_ref, &mut locus_reads);
        }
        if (rec.flag & (0x100 | 0x200 | 0x800)) == 0 {
            let pur = irr_read_purity(&rec, &motif_table);
            irr_tracker.ingest_bam_record(&rec, pur, &motif_table, (matched, at));
        }
    }

    let evicted = irr_tracker.evicted() + mate_state.pre_locus_mates.evicted();
    let global_irr_pool = GlobalIrrPool {
        counts_by_motif: pooled_counts(irr_tracker, (&loci, &locus_reads, &model), |q| {
            mate_state.loci_holding_pair(q)
        }),
        ..GlobalIrrPool::default()
    };

    Ok(HarvestedDataset {
        sample_name,
        sex_counts: None,
        platform_hint,
        contigs,
        loci,
        ref_contexts,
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
            state.on_off_target_record((&r, None), &spans, &mut bags);
        }
        assert_eq!(state.pre_locus_mates.len(), 0);
        // A mate still to come keeps its read waiting, and gets it at the locus.
        state.on_off_target_record((&read("q", 0x41, 600, 1_100), None), &spans, &mut bags);
        assert_eq!(state.pre_locus_mates.len(), 1);
        state.matched_buf.push(0);
        state.on_locus_record((&read("q", 0x81, 1_100, 600), None), &spans, &mut bags);
        assert_eq!((state.pre_locus_mates.len(), bags[0].len()), (0, 1));
    }
}
