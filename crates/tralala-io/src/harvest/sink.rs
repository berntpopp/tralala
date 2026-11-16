//! Dynamic mate-guided sink harvesting, mate rescue, and `EOF` unplaced `IRR` collection (`Opus C5, M5`).

use crate::harvest::ref_sinks::SinkTract;
use std::collections::{BTreeMap, BTreeSet};

use rustc_hash::{FxHashMap, FxHashSet};
use tralala_core::catalog::{CompiledSegment, LocusSpec};
use tralala_core::genotype::{GlobalIrrPool, RawReadRecord};
use tralala_core::num::usize_to_f64;
use tralala_core::seq::{canonical_motif, for_each_canonical_kmer, revcomp_bytes};

use crate::bam::BamRecord;
use crate::error::IoError;
use crate::harvest::bam_convert::bam_record_to_raw;

const SINK_WINDOW_PAD_BP: u64 = 1_000;
const COALESCE_GAP_BP: u64 = 2_048;
pub(crate) const PURE_IRR_MIN_PURITY: f64 = 0.85;
pub(crate) const ANCHOR_IRR_MIN_PURITY: f64 = 0.80;
pub(crate) const VNTR_KMER_LEN: usize = 12;
const MAX_VNTR_DIMER_UNITS: usize = 64;
pub(crate) const MAX_PENDING_MATES: usize = 262_144;

/// Precompiled multi-unit / long-motif `VNTR` 12-mer set keyed to a locus canonical motif.
#[derive(Debug, Clone)]
pub struct VntrKmerEntry {
    /// Representative canonical motif (`locus.canonical_motifs`) for `GlobalIrrPool` accounting.
    pub canon_motif: Vec<u8>,
    /// Sorted deduplicated 2-bit canonical 12-mers (`u32`) across units and unit-pair dimers.
    pub kmers12: Vec<u32>,
}

/// Precompiled catalog motif table combining cyclic `STR` triples and `VNTR` 12-mer sets.
#[derive(Debug, Clone, Default)]
pub struct CatalogMotifTable {
    /// Deduplicated `(canonical, forward, revcomp)` cyclic motif lookup triples.
    pub cyclic_motifs: Vec<(Vec<u8>, Vec<u8>, Vec<u8>)>,
    /// Multi-unit or `> 12 bp` `VNTR` 12-mer base-coverage entries.
    pub vntr_entries: Vec<VntrKmerEntry>,
    /// Sorted deduplicated union of every `vntr_entries[].kmers12` (exact coverage upper bound).
    pub vntr_union: Vec<u32>,
}

impl CatalogMotifTable {
    /// Returns `true` when neither cyclic motifs nor `VNTR` entries are present.
    #[inline]
    #[must_use]
    pub const fn is_empty(&self) -> bool {
        self.cyclic_motifs.is_empty() && self.vntr_entries.is_empty()
    }
}

/// Inserts `(key, val)` into `map` while capping `map.len()` at `MAX_PENDING_MATES` (`262_144`).
pub(crate) fn insert_bounded_pending<V>(map: &mut FxHashMap<Vec<u8>, V>, key: Vec<u8>, val: V) {
    if map.len() >= MAX_PENDING_MATES
        && !map.contains_key(key.as_slice())
        && let Some(victim) = map.keys().next().cloned()
    {
        map.remove(&victim);
    }
    map.insert(key, val);
}

/// Sorts and merges overlapping or nearby (`<= gap_bp`) half-open intervals `[start0, end)`.
#[must_use]
pub fn coalesce_genomic_intervals(raw: &[(u64, u64)], gap_bp: u64) -> Vec<(u64, u64)> {
    let mut valid: Vec<(u64, u64)> = raw.iter().copied().filter(|&(s, e)| s < e).collect();
    if valid.is_empty() {
        return Vec::new();
    }
    valid.sort_unstable();
    let mut merged = Vec::with_capacity(valid.len());
    let mut cur = valid[0];
    for &(s, e) in &valid[1..] {
        if s <= cur.1.saturating_add(gap_bp) {
            cur.1 = cur.1.max(e);
        } else {
            merged.push(cur);
            cur = (s, e);
        }
    }
    merged.push(cur);
    merged
}

pub use crate::harvest::purity::best_catalog_motif_purity;

fn collect_locus_vntr_units(loc: &LocusSpec) -> (Option<Vec<u8>>, Vec<Vec<u8>>) {
    let min_len = if loc.primary_motif_len >= 3 { 3 } else { 1 };
    let mut rep_canon: Option<Vec<u8>> = None;
    let mut unique = BTreeSet::new();
    let mut ordered = Vec::new();

    for branch in &loc.branches {
        for (seg, &is_counted) in branch.segments.iter().zip(&branch.counted_mask) {
            let seg_units = match seg {
                CompiledSegment::Repeat { units, .. } | CompiledSegment::Array { units, .. } => {
                    units.as_slice()
                }
                _ => continue,
            };
            for u in seg_units {
                if u.seq.len() >= min_len {
                    if rep_canon.is_none() && is_counted {
                        rep_canon = Some(canonical_motif(&u.seq));
                    }
                    if unique.insert(u.seq.clone()) {
                        ordered.push(u.seq.clone());
                    }
                }
            }
        }
    }
    for m in &loc.motifs_ref_oriented {
        if m.len() >= min_len && unique.insert(m.clone()) {
            ordered.push(m.clone());
        }
    }
    append_variant_vntr_units(loc, min_len, &mut unique, &mut ordered);
    let canon = rep_canon.or_else(|| loc.canonical_motifs.first().cloned());
    (canon, ordered)
}

fn append_variant_vntr_units(
    loc: &LocusSpec,
    min_len: usize,
    unique: &mut BTreeSet<Vec<u8>>,
    ordered: &mut Vec<Vec<u8>>,
) {
    let base_count = ordered.len().min(MAX_VNTR_DIMER_UNITS);
    for var in &loc.variants {
        for idx in 0..base_count {
            if ordered.len() >= MAX_VNTR_DIMER_UNITS {
                return;
            }
            if let Ok(mutated) = var.apply_to_unit(&ordered[idx])
                && mutated.len() >= min_len
                && unique.insert(mutated.clone())
            {
                ordered.push(mutated);
            }
        }
    }
}

fn build_locus_vntr_entry(loc: &LocusSpec) -> Option<VntrKmerEntry> {
    let (canon_opt, units) = collect_locus_vntr_units(loc);
    let canon_motif = canon_opt?;
    if loc.primary_motif_len <= 12 && units.len() < 2 {
        return None;
    }
    let ext_units: Vec<Vec<u8>> = units
        .iter()
        .filter(|u| !u.is_empty())
        .map(|u| u.repeat(VNTR_KMER_LEN.div_ceil(u.len())))
        .collect();
    let cap = ext_units.len().min(MAX_VNTR_DIMER_UNITS);
    let mut kmers12 = Vec::new();
    let mut dimer_buf = Vec::new();

    for u1 in &ext_units[..cap] {
        for u2 in &ext_units[..cap] {
            dimer_buf.clear();
            dimer_buf.extend_from_slice(u1);
            dimer_buf.extend_from_slice(u2);
            for_each_canonical_kmer(&dimer_buf, VNTR_KMER_LEN, |_, kmer, _| {
                if let Ok(k32) = u32::try_from(kmer) {
                    kmers12.push(k32);
                }
            });
        }
    }
    kmers12.sort_unstable();
    kmers12.dedup();
    (!kmers12.is_empty()).then_some(VntrKmerEntry {
        canon_motif,
        kmers12,
    })
}

/// Compiles deduplicated cyclic `(canonical, forward, revcomp)` triples and `VNTR` 12-mer tables.
#[must_use]
pub fn compile_catalog_motif_table(loci: &[LocusSpec]) -> CatalogMotifTable {
    let mut canons = BTreeSet::new();
    let mut vntr_by_canon: BTreeMap<Vec<u8>, Vec<u32>> = BTreeMap::new();

    for loc in loci {
        for cm in &loc.canonical_motifs {
            if !cm.is_empty() && cm.len() <= VNTR_KMER_LEN {
                canons.insert(cm.clone());
            }
        }
        if let Some(entry) = build_locus_vntr_entry(loc) {
            vntr_by_canon
                .entry(entry.canon_motif)
                .or_default()
                .extend_from_slice(&entry.kmers12);
        }
    }
    let cyclic_motifs = canons
        .into_iter()
        .map(|cm| {
            let rc = revcomp_bytes(&cm);
            (cm.clone(), cm, rc)
        })
        .collect();
    let vntr_entries = vntr_by_canon
        .into_iter()
        .map(|(canon_motif, mut kmers12)| {
            kmers12.sort_unstable();
            kmers12.dedup();
            VntrKmerEntry {
                canon_motif,
                kmers12,
            }
        })
        .collect::<Vec<_>>();
    let mut vntr_union: Vec<u32> = vntr_entries
        .iter()
        .flat_map(|e| e.kmers12.iter().copied())
        .collect();
    vntr_union.sort_unstable();
    vntr_union.dedup();
    CatalogMotifTable {
        cyclic_motifs,
        vntr_entries,
        vntr_union,
    }
}

#[derive(Debug, Clone)]
pub(crate) struct IrrPairCandidate {
    pub(crate) qname: Vec<u8>,
    pub(crate) motif: Vec<u8>,
}

/// Evaluates a synchronized `(R1, R2)` read pair (`FASTQ` or `BAM`) as a pure `PairedIrr` candidate.
#[must_use]
pub(crate) fn pair_pure_irr(
    r1: (&[u8], &[u8]),
    r2: (&[u8], &[u8]),
    motif_table: &CatalogMotifTable,
) -> Option<IrrPairCandidate> {
    let (qn1, seq1) = r1;
    let (_, seq2) = r2;
    let (cm1, p1) = best_catalog_motif_purity(seq1, motif_table)?;
    if p1 < PURE_IRR_MIN_PURITY {
        return None;
    }
    let (cm2, p2) = best_catalog_motif_purity(seq2, motif_table)?;
    if p2 < PURE_IRR_MIN_PURITY || cm1 != cm2 {
        return None;
    }
    Some(IrrPairCandidate {
        qname: qn1.to_vec(),
        motif: cm1.to_vec(),
    })
}

struct BufferedIrrRead {
    mate_bit: u16,
    seq: Vec<u8>,
}

/// Bounded streaming `IRR` mate reconciler shared by indexed sink sweeps and unindexed `BAM` streams.
#[derive(Default)]
pub(crate) struct PendingIrrTracker {
    pending: FxHashMap<Vec<u8>, BufferedIrrRead>,
    pub(crate) candidates: Vec<IrrPairCandidate>,
}

impl PendingIrrTracker {
    pub(crate) fn ingest_bam_record(&mut self, rec: &BamRecord, motif_table: &CatalogMotifTable) {
        // No `0x400` skip: markdup cannot tell PCR copies of in-repeat pairs (degenerate placements).
        if (rec.flag & (0x100 | 0x200 | 0x800)) != 0
            || (rec.flag & 0x1) == 0
            || rec.duplex_code() == Some(-1)
        {
            return;
        }
        let Some((_, pur)) = best_catalog_motif_purity(&rec.seq, motif_table) else {
            return;
        };
        if pur < PURE_IRR_MIN_PURITY {
            return;
        }
        let mate_bit = rec.flag & 0xC0;
        if let Some(prev) = self.pending.remove(rec.qname.as_slice())
            && prev.mate_bit != mate_bit
            && let Some(cand) =
                pair_pure_irr((&rec.qname, &prev.seq), (&rec.qname, &rec.seq), motif_table)
        {
            self.candidates.push(cand);
            return;
        }
        insert_bounded_pending(
            &mut self.pending,
            rec.qname.clone(),
            BufferedIrrRead {
                mate_bit,
                seq: rec.seq.clone(),
            },
        );
    }
}

/// Tallies `IrrPairCandidate`s by motif. No optical dedup: depth counts optical copies too.
pub(crate) fn commit_irr_candidates(
    candidates: Vec<IrrPairCandidate>,
    counts_by_motif: &mut BTreeMap<Vec<u8>, u32>,
) {
    for cand in candidates {
        *counts_by_motif.entry(cand.motif).or_insert(0) += 1;
    }
}

#[derive(Clone, Copy)]
struct WantedTarget {
    loc_idx: usize,
    want_bit: u16,
    near_boundary: bool,
}

#[derive(Default)]
struct RescuePlan {
    wanted_by_qname: FxHashMap<Vec<u8>, Vec<WantedTarget>>,
    local_paired_qnames: FxHashSet<Vec<u8>>,
    sink_intervals: BTreeMap<usize, Vec<(u64, u64)>>,
    expected_irr_mates: usize,
}

fn build_rescue_plan(
    loci: &[LocusSpec],
    locus_reads: &[Vec<RawReadRecord>],
    limits: (usize, usize),
) -> RescuePlan {
    let mut plan = RescuePlan::default();

    for (loc_idx, (loc, bag)) in loci.iter().zip(locus_reads).enumerate() {
        let mut mask_by_qname: FxHashMap<&[u8], u8> = FxHashMap::default();
        for r in bag {
            if r.is_paired() && !r.is_secondary() && !r.is_supplementary() && !r.is_qc_fail() {
                let bit = if r.is_second_in_pair() { 2 } else { 1 };
                let entry = mask_by_qname.entry(r.qname.as_slice()).or_insert(0);
                *entry |= bit;
                if *entry == 3 {
                    plan.local_paired_qnames.insert(r.qname.clone());
                }
            }
        }
        collect_locus_missing_mates((loc_idx, loc, bag), &mask_by_qname, limits, &mut plan);
    }

    plan
}

fn collect_locus_missing_mates(
    locus_bundle: (usize, &LocusSpec, &[RawReadRecord]),
    mask_by_qname: &FxHashMap<&[u8], u8>,
    (num_refs, max_windows): (usize, usize),
    plan: &mut RescuePlan,
) {
    let (loc_idx, loc, bag) = locus_bundle;
    let mut windows = 0_usize;
    let near_beg = i64::try_from(loc.start0.saturating_sub(650)).unwrap_or(0);
    let near_end = i64::try_from(loc.end.saturating_add(650)).unwrap_or(i64::MAX);
    let mut seen_qname: FxHashSet<&[u8]> = FxHashSet::default();

    for r in bag {
        if !r.is_paired()
            || r.is_unmapped()
            || r.is_secondary()
            || r.is_supplementary()
            || r.is_qc_fail()
        {
            continue;
        }
        if mask_by_qname.get(r.qname.as_slice()).copied().unwrap_or(0) == 3
            || (r.mapq < 10 && windows >= max_windows)
            || !seen_qname.insert(r.qname.as_slice())
        {
            continue;
        }
        let want_bit = if r.is_first_in_pair() { 0x80 } else { 0x40 };
        // Every mate is rescued (as the streaming path does): a paralogous flank leaves the anchor
        // MAPQ 0 while its mate, carrying the long allele, is parked off-locus. Only confident
        // anchors feed the IRR capture-efficiency estimate; the classifier gates IRR anchors itself.
        let near_boundary = r.mapq >= 10 && r.end0 >= near_beg && r.pos0 <= near_end;
        plan.wanted_by_qname
            .entry(r.qname.clone())
            .or_default()
            .push(WantedTarget {
                loc_idx,
                want_bit,
                near_boundary,
            });
        if near_boundary {
            plan.expected_irr_mates += 1;
        }
        if let Ok(m_ref) = usize::try_from(r.next_ref_id)
            && m_ref < num_refs
            && let Ok(m_pos) = u64::try_from(r.next_pos0)
        {
            plan.sink_intervals.entry(m_ref).or_default().push((
                m_pos.saturating_sub(SINK_WINDOW_PAD_BP),
                m_pos.saturating_add(SINK_WINDOW_PAD_BP),
            ));
            windows += 1;
        }
    }
}

/// Fetches the reference tracts of catalogue motifs where bwa parks in-repeat pairs
/// (see [`crate::harvest::ref_sinks`]); tracts of other motifs or unknown contigs are ignored.
fn add_reference_sinks(
    plan: &mut RescuePlan,
    sinks: &[SinkTract],
    motif_table: &CatalogMotifTable,
    header: &crate::bam::BamHeader,
) {
    let wanted: FxHashSet<&[u8]> = motif_table
        .cyclic_motifs
        .iter()
        .map(|m| m.0.as_slice())
        .chain(
            motif_table
                .vntr_entries
                .iter()
                .map(|e| e.canon_motif.as_slice()),
        )
        .collect();
    for t in sinks
        .iter()
        .filter(|t| !t.long_read && wanted.contains(t.motif.as_slice()))
    {
        // FASTA (`1`) and BAM (`chr1`) naming may differ, as for the loci themselves.
        if let Some(id) = crate::harvest::bam_convert::resolve_bam_contig_id(header, &t.chrom) {
            plan.sink_intervals.entry(id).or_default().push((
                t.start0.saturating_sub(SINK_WINDOW_PAD_BP),
                t.end.saturating_add(SINK_WINDOW_PAD_BP),
            ));
        }
    }
}

struct SinkSweepState<'a> {
    motif_table: &'a CatalogMotifTable,
    rescued_keys: FxHashSet<(usize, Vec<u8>, u16)>,
    irr_tracker: PendingIrrTracker,
    recovered_irr_mates: usize,
    recovered_plain_mates: usize,
}

impl SinkSweepState<'_> {
    fn ingest_bam_record(
        &mut self,
        rec: &BamRecord,
        plan: &RescuePlan,
        locus_reads: &mut [Vec<RawReadRecord>],
    ) {
        if (rec.flag & (0x100 | 0x200 | 0x800)) != 0 || rec.duplex_code() == Some(-1) {
            return;
        }
        let mate_bit = rec.flag & 0xC0;
        if let Some(targets) = plan.wanted_by_qname.get(rec.qname.as_slice())
            && self.try_rescue_wanted_mate(rec, mate_bit, targets, locus_reads)
        {
            return;
        }
        if plan.local_paired_qnames.contains(rec.qname.as_slice()) {
            return;
        }
        self.irr_tracker.ingest_bam_record(rec, self.motif_table);
    }

    fn try_rescue_wanted_mate(
        &mut self,
        rec: &BamRecord,
        mate_bit: u16,
        targets: &[WantedTarget],
        locus_reads: &mut [Vec<RawReadRecord>],
    ) -> bool {
        let mut raw_opt: Option<RawReadRecord> = None;
        let mut is_irr_opt: Option<bool> = None;
        let mut matched_any = false;

        for &t in targets {
            if (t.want_bit == 0 || mate_bit == t.want_bit)
                && self
                    .rescued_keys
                    .insert((t.loc_idx, rec.qname.clone(), mate_bit))
            {
                let raw = raw_opt.get_or_insert_with(|| bam_record_to_raw(rec));
                locus_reads[t.loc_idx].push(raw.clone());
                matched_any = true;
                if t.near_boundary {
                    let is_irr = *is_irr_opt.get_or_insert_with(|| {
                        best_catalog_motif_purity(&rec.seq, self.motif_table)
                            .is_some_and(|(_, pur)| pur >= ANCHOR_IRR_MIN_PURITY)
                    });
                    if is_irr {
                        self.recovered_irr_mates += 1;
                    } else {
                        self.recovered_plain_mates += 1;
                    }
                }
            }
        }
        matched_any
    }
}

/// Executes dynamic mate-guided sink chasing and `EOF` unplaced `IRR` sweep on an indexed `BAM`.
pub(crate) fn rescue_mates_and_harvest_sinks(
    reader: &mut impl crate::harvest::source::IndexedAlignments,
    loci: &[LocusSpec],
    locus_reads: &mut [Vec<RawReadRecord>],
    (sinks, max_rescue_windows): (&[SinkTract], usize),
) -> Result<GlobalIrrPool, IoError> {
    let num_refs = reader.header().contigs().len();
    let mut plan = build_rescue_plan(loci, locus_reads, (num_refs, max_rescue_windows));
    let motif_table = compile_catalog_motif_table(loci);
    add_reference_sinks(&mut plan, sinks, &motif_table, reader.header());
    let mut state = SinkSweepState {
        motif_table: &motif_table,
        rescued_keys: FxHashSet::default(),
        irr_tracker: PendingIrrTracker::default(),
        recovered_irr_mates: 0,
        recovered_plain_mates: 0,
    };

    for (ref_id, ivs) in &plan.sink_intervals {
        let merged = coalesce_genomic_intervals(ivs, COALESCE_GAP_BP);
        if merged.is_empty() {
            continue;
        }
        let records = reader.fetch_intervals_by_id(*ref_id, &merged)?;
        for rec in &records {
            state.ingest_bam_record(rec, &plan, locus_reads);
        }
    }

    // Unconditional: aligners leave pure in-repeat pairs unmapped with no anchor pointing at them.
    if !motif_table.is_empty() {
        reader.for_each_unplaced(|rec| {
            state.ingest_bam_record(rec, &plan, locus_reads);
            Ok(())
        })?;
    }

    let mut counts_by_motif = BTreeMap::new();
    commit_irr_candidates(state.irr_tracker.candidates, &mut counts_by_motif);

    let denom_mates = plan
        .expected_irr_mates
        .saturating_sub(state.recovered_plain_mates);
    let capture_efficiency = if denom_mates >= 4 {
        let num = usize_to_f64(state.recovered_irr_mates.min(denom_mates)) + 1.0;
        let den = usize_to_f64(denom_mates) + 1.0;
        (num / den).clamp(0.15, 1.0)
    } else {
        1.0
    };

    Ok(GlobalIrrPool {
        counts_by_motif,
        capture_efficiency,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bounded_pending_map_never_exceeds_max_capacity() {
        let mut map: FxHashMap<Vec<u8>, u32> = FxHashMap::default();
        let total = u32::try_from(MAX_PENDING_MATES + 4_096).unwrap();
        for i in 0..total {
            insert_bounded_pending(&mut map, i.to_le_bytes().to_vec(), i);
        }
        assert_eq!(map.len(), MAX_PENDING_MATES);
        let probe_key = (total - 1).to_le_bytes().to_vec();
        insert_bounded_pending(&mut map, probe_key.clone(), 999);
        assert_eq!(map.len(), MAX_PENDING_MATES);
        assert_eq!(map.get(&probe_key), Some(&999));
    }

    #[test]
    fn sink_sweep_skips_locally_paired_irr_qnames() {
        let cat = "chr1\t1000\t1030\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n";
        let loci = tralala_core::catalog::parse_trgt_catalog(cat).unwrap();
        let irr_seq = b"CAG".repeat(20);
        let mk_raw = |flag| RawReadRecord {
            qname: b"pair_local".to_vec(),
            seq: irr_seq.clone(),
            flag,
            ..RawReadRecord::default()
        };
        let mut locus_reads = vec![vec![mk_raw(0x41), mk_raw(0x91)]];
        let plan = build_rescue_plan(&loci, &locus_reads, (1, usize::MAX));
        assert!(plan.local_paired_qnames.contains(b"pair_local".as_slice()));
        let motif_table = compile_catalog_motif_table(&loci);
        let mut state = SinkSweepState {
            motif_table: &motif_table,
            rescued_keys: FxHashSet::default(),
            irr_tracker: PendingIrrTracker::default(),
            recovered_irr_mates: 0,
            recovered_plain_mates: 0,
        };
        for flag in [0x41_u16, 0x81] {
            let rec = BamRecord {
                qname: b"pair_local".to_vec(),
                seq: irr_seq.clone(),
                qual: vec![37; irr_seq.len()],
                flag,
                ..BamRecord::default()
            };
            state.ingest_bam_record(&rec, &plan, &mut locus_reads);
        }
        assert!(state.irr_tracker.candidates.is_empty());
    }

    #[test]
    fn qc_fail_boundary_reads_are_not_expected_irr_mates() {
        let cat = "chr1\t1000\t1030\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n";
        let loci = tralala_core::catalog::parse_trgt_catalog(cat).unwrap();
        let mk = |qname: &[u8], flag| RawReadRecord {
            qname: qname.to_vec(),
            flag,
            mapq: 60,
            pos0: 900,
            end0: 1_050,
            ..RawReadRecord::default()
        };
        let plan = build_rescue_plan(
            &loci,
            &[vec![mk(b"ok", 0x41), mk(b"qc", 0x241)]],
            (1, usize::MAX),
        );
        assert_eq!(plan.expected_irr_mates, 1);
    }

    #[test]
    fn low_mapq_locus_reads_still_rescue_their_mates() {
        // A paralogous flank gives the anchored mate MAPQ 0 while its repeat-spanning mate sits
        // elsewhere: rescue it (as the streaming path does), but keep it out of capture accounting.
        let cat = "chr1\t1000\t1030\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n";
        let loci = tralala_core::catalog::parse_trgt_catalog(cat).unwrap();
        let r = RawReadRecord {
            qname: b"para".to_vec(),
            flag: 0x41,
            mapq: 0,
            pos0: 900,
            end0: 1_050,
            next_ref_id: 1,
            next_pos0: 50_000,
            ..RawReadRecord::default()
        };
        let plan = build_rescue_plan(&loci, &[vec![r]], (2, usize::MAX));
        assert!(plan.wanted_by_qname.contains_key(b"para".as_slice()));
        assert!(plan.sink_intervals.contains_key(&1));
        assert_eq!(plan.expected_irr_mates, 0);
    }

    #[test]
    fn weak_anchor_rescue_windows_stop_at_the_per_locus_cap() {
        let cat = "chr1\t1000\t1030\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n";
        let loci = tralala_core::catalog::parse_trgt_catalog(cat).unwrap();
        let mk = |q: &str, mapq, mate: i64| RawReadRecord {
            qname: q.as_bytes().to_vec(),
            flag: 0x41,
            mapq,
            pos0: 900,
            end0: 1_050,
            next_ref_id: 1,
            next_pos0: mate,
            ..RawReadRecord::default()
        };
        // Bag order decides: the first two weak anchors fit a cap of 2, the third does not; a
        // confident anchor past the cap still adds its window.
        let bag = vec![
            mk("w1", 0, 10_000),
            mk("w2", 3, 20_000),
            mk("w3", 0, 30_000),
            mk("ok", 60, 40_000),
        ];
        let plan = build_rescue_plan(&loci, &[bag], (2, 2));
        let starts: Vec<u64> = plan.sink_intervals[&1].iter().map(|iv| iv.0).collect();
        assert_eq!(starts, [9_000, 19_000, 39_000]);
        assert!(!plan.wanted_by_qname.contains_key(b"w3".as_slice()));
        assert!(plan.wanted_by_qname.contains_key(b"ok".as_slice()));
    }
}
