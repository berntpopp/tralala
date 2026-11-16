//! Dynamic mate-guided sink harvesting, mate rescue, and `EOF` unplaced `IRR` collection (`Opus C5, M5`).

use crate::harvest::ref_sinks::SinkTract;
use crate::harvest::sink_profile::WindowTally;
use rescue_guard::WindowOrigin;
use std::collections::{BTreeMap, BTreeSet};

use rustc_hash::{FxHashMap, FxHashSet};
use tralala_core::catalog::{CompiledSegment, LocusSpec};
use tralala_core::genotype::sink_gate::SinkGateParams;
use tralala_core::genotype::{GlobalIrrPool, RawReadRecord};
use tralala_core::num::usize_to_f64;
use tralala_core::seq::{canonical_motif, for_each_canonical_kmer, revcomp_bytes};

use crate::bam::BamRecord;
use crate::error::IoError;
use crate::harvest::bam_convert::bam_record_to_raw;
use crate::harvest::source::{IndexedAlignments, contig_runs, fetch_jobs_in_order};
use crate::io_stats::{self, IoSource};

const SINK_WINDOW_PAD_BP: u64 = 1_000;
const COALESCE_GAP_BP: u64 = 2_048;
pub(crate) const PURE_IRR_MIN_PURITY: f64 = 0.85;
pub(crate) const ANCHOR_IRR_MIN_PURITY: f64 = 0.80;
pub(crate) const VNTR_KMER_LEN: usize = 12;
const MAX_VNTR_DIMER_UNITS: usize = 64;
pub(crate) const MAX_PENDING_MATES: usize = 262_144;
/// Unplaced reads scored per parallel batch (memory bound only; output does not depend on it).
const UNPLACED_BATCH: usize = 16_384;
/// Base budget per unplaced batch, so long unaligned reads (HiFi/ONT tails) stay bounded in memory.
const UNPLACED_BATCH_BASES: usize = 32 << 20;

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
    /// Direct-address 12-mer bitset (`kmer12_bitset`) of every `vntr_entries[].kmers12`.
    pub vntr_union: Vec<u64>,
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
pub(crate) use crate::harvest::purity::{irr_read_purities, irr_read_purity};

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
    let vntr_union = kmer12_bitset(vntr_entries.iter().flat_map(|e| e.kmers12.iter().copied()));
    CatalogMotifTable {
        cyclic_motifs,
        vntr_entries,
        vntr_union,
    }
}

/// Direct-address bitset over all `4^12` canonical 12-mers (`2 MiB`); empty when `kmers` is.
pub(crate) fn kmer12_bitset(kmers: impl IntoIterator<Item = u32>) -> Vec<u64> {
    let mut bits = Vec::new();
    for k in kmers {
        if bits.is_empty() {
            bits = vec![0_u64; 1 << (2 * VNTR_KMER_LEN - 6)];
        }
        if let Some(w) = usize::try_from(k >> 6).ok().and_then(|i| bits.get_mut(i)) {
            *w |= 1 << (k & 63);
        }
    }
    bits
}

/// The shared catalog motif of a synchronized `(R1, R2)` read pair (`FASTQ` or `BAM`) when both
/// mates are pure repeat reads of it (a `PairedIrr`).
#[must_use]
pub(crate) fn pair_pure_irr<'a>(
    seq1: &[u8],
    seq2: &[u8],
    motif_table: &'a CatalogMotifTable,
) -> Option<&'a [u8]> {
    let (cm1, p1) = best_catalog_motif_purity(seq1, motif_table)?;
    if p1 < PURE_IRR_MIN_PURITY {
        return None;
    }
    let (cm2, p2) = best_catalog_motif_purity(seq2, motif_table)?;
    if p2 < PURE_IRR_MIN_PURITY || cm1 != cm2 {
        return None;
    }
    Some(cm1)
}

/// A pending pure read keeps only its mate bit and best motif: a pair needs nothing else.
struct BufferedIrrRead<'a> {
    mate_bit: u16,
    motif: &'a [u8],
}

/// Bounded streaming `IRR` mate reconciler shared by indexed sink sweeps and unindexed `BAM` streams.
///
/// Pure pairs are tallied per motif as they meet, so the indexed sweep's memory stays bounded
/// by the pending map however many satellite pairs a sample holds (`HSat2/3`: tens of millions).
/// A [`Self::keeping_qnames`] tracker (the stream path) still holds one qname per pure pair.
#[derive(Default)]
pub(crate) struct PendingIrrTracker<'a> {
    pending: FxHashMap<Vec<u8>, BufferedIrrRead<'a>>,
    counts: BTreeMap<&'a [u8], u32>,
    /// `Some`: every pair's qname is kept instead of counted (the stream path drops pairs it
    /// later sees at a locus).
    pair_qnames: Option<Vec<(Vec<u8>, &'a [u8])>>,
}

impl<'a> PendingIrrTracker<'a> {
    /// A tracker that keeps pair qnames for [`Self::into_counts`] to filter.
    /// ponytail: one `(qname, motif)` per pure pair until EOF, so a satellite motif grows it
    /// with every satellite pair; drop pairs as their qname shows up at a locus if this bites.
    pub(crate) fn keeping_qnames() -> Self {
        Self {
            pair_qnames: Some(Vec::new()),
            ..Self::default()
        }
    }

    /// `pur` is the [`irr_read_purity`] of `rec`, precomputed so batches can score in parallel.
    /// A pair counts when both mates reach `PURE_IRR_MIN_PURITY` on the same motif.
    pub(crate) fn ingest_bam_record(&mut self, rec: &BamRecord, pur: Option<(&'a [u8], f64)>) {
        let Some((motif, _)) = pur.filter(|&(_, p)| p >= PURE_IRR_MIN_PURITY) else {
            return;
        };
        let mate_bit = rec.flag & 0xC0;
        if let Some(prev) = self.pending.remove(rec.qname.as_slice())
            && prev.mate_bit != mate_bit
            && prev.motif == motif
        {
            match &mut self.pair_qnames {
                Some(q) => q.push((rec.qname.clone(), motif)),
                None => *self.counts.entry(motif).or_insert(0) += 1,
            }
            return;
        }
        insert_bounded_pending(
            &mut self.pending,
            rec.qname.clone(),
            BufferedIrrRead { mate_bit, motif },
        );
    }

    /// Pure-pair counts by motif, leaving out kept pairs whose qname `drop_qname` rejects.
    pub(crate) fn into_counts(self, drop_qname: impl Fn(&[u8]) -> bool) -> BTreeMap<Vec<u8>, u32> {
        let mut counts = self.counts;
        for (qname, motif) in self.pair_qnames.into_iter().flatten() {
            if !drop_qname(&qname) {
                *counts.entry(motif).or_insert(0) += 1;
            }
        }
        counts.into_iter().map(|(m, c)| (m.to_vec(), c)).collect()
    }
}

/// Counts one pure pair of `motif`, allocating its key only the first time. No optical dedup:
/// depth counts optical copies too.
pub(crate) fn count_irr_pair(counts: &mut BTreeMap<Vec<u8>, u32>, motif: &[u8]) {
    match counts.get_mut(motif) {
        Some(c) => *c += 1,
        None => {
            counts.insert(motif.to_vec(), 1);
        }
    }
}

#[derive(Clone, Copy)]
struct WantedTarget {
    loc_idx: usize,
    want_bit: u16,
    near_boundary: bool,
    /// Contig and start of the mate window planned for it, if any.
    window: Option<(usize, u64)>,
}

#[derive(Default)]
struct RescuePlan {
    wanted_by_qname: FxHashMap<Vec<u8>, Vec<WantedTarget>>,
    local_paired_qnames: FxHashSet<Vec<u8>>,
    sink_intervals: BTreeMap<usize, Vec<(u64, u64)>>,
    /// Why each `sink_intervals` entry was planned (same order): the rescue guard and the
    /// `TRL_DBG` window profile read it.
    sink_origins: BTreeMap<usize, Vec<WindowOrigin>>,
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
        let window = usize::try_from(r.next_ref_id)
            .ok()
            .filter(|&m_ref| m_ref < num_refs)
            .zip(u64::try_from(r.next_pos0).ok());
        plan.wanted_by_qname
            .entry(r.qname.clone())
            .or_default()
            .push(WantedTarget {
                loc_idx,
                want_bit,
                near_boundary,
                window: window
                    .map(|(m_ref, m_pos)| (m_ref, m_pos.saturating_sub(SINK_WINDOW_PAD_BP))),
            });
        plan.expected_irr_mates += usize::from(near_boundary);
        if let Some((m_ref, m_pos)) = window {
            plan.sink_intervals.entry(m_ref).or_default().push((
                m_pos.saturating_sub(SINK_WINDOW_PAD_BP),
                m_pos.saturating_add(SINK_WINDOW_PAD_BP),
            ));
            let origin = WindowOrigin::Mate(loc_idx);
            plan.sink_origins.entry(m_ref).or_default().push(origin);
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
    for (i, t) in sinks
        .iter()
        .enumerate()
        .filter(|(_, t)| !t.long_read && wanted.contains(t.motif.as_slice()))
    {
        // FASTA (`1`) and BAM (`chr1`) naming may differ, as for the loci themselves.
        if let Some(id) = crate::harvest::bam_convert::resolve_bam_contig_id(header, &t.chrom) {
            plan.sink_intervals.entry(id).or_default().push((
                t.start0.saturating_sub(SINK_WINDOW_PAD_BP),
                t.end.saturating_add(SINK_WINDOW_PAD_BP),
            ));
            plan.sink_origins
                .entry(id)
                .or_default()
                .push(WindowOrigin::Sink(i));
        }
    }
}

struct SinkSweepState<'a> {
    motif_table: &'a CatalogMotifTable,
    rescued_keys: FxHashSet<(usize, Vec<u8>, u16)>,
    irr_tracker: PendingIrrTracker<'a>,
    recovered_irr_mates: usize,
    recovered_plain_mates: usize,
    rescued_mates: usize,
    /// `Some`: only records starting in these per-contig spans feed `irr_tracker`.
    irr_spans: Option<BTreeMap<usize, Vec<(u64, u64)>>>,
}

impl<'a> SinkSweepState<'a> {
    /// Scores `recs` in parallel (`rayon`), then ingests them in order: thread-count invariant.
    /// `on_used` sees each record and whether the sweep used it (profile only).
    fn ingest_batch(
        &mut self,
        recs: &[BamRecord],
        plan: &RescuePlan,
        locus_reads: &mut [Vec<RawReadRecord>],
        mut on_used: impl FnMut(&BamRecord, bool),
    ) {
        // A locally paired qname never reaches the tracker (`ingest_bam_record`), so its purity
        // would go unused.
        let local = |r: &BamRecord| plan.local_paired_qnames.contains(r.qname.as_slice());
        let purs = irr_read_purities(recs, self.motif_table, local);
        for (rec, pur) in recs.iter().zip(purs) {
            on_used(rec, self.ingest_bam_record(rec, pur, plan, locus_reads));
        }
    }

    fn ingest_bam_record(
        &mut self,
        rec: &BamRecord,
        pur: Option<(&'a [u8], f64)>,
        plan: &RescuePlan,
        locus_reads: &mut [Vec<RawReadRecord>],
    ) -> bool {
        if (rec.flag & (0x100 | 0x200 | 0x800)) != 0 || rec.duplex_code() == Some(-1) {
            return false;
        }
        let mate_bit = rec.flag & 0xC0;
        if let Some(targets) = plan.wanted_by_qname.get(rec.qname.as_slice())
            && self.try_rescue_wanted_mate(rec, mate_bit, targets, locus_reads)
        {
            return true;
        }
        if plan.local_paired_qnames.contains(rec.qname.as_slice())
            || self
                .irr_spans
                .as_ref()
                .is_some_and(|s| !rescue_guard::in_spans(s, rec))
        {
            return false;
        }
        self.irr_tracker.ingest_bam_record(rec, pur);
        pur.is_some_and(|(_, p)| p >= PURE_IRR_MIN_PURITY)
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
                self.rescued_mates += 1;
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

/// Fetches each sink contig's records in parallel ([`fetch_jobs_in_order`]) and ingests them
/// strictly in contig order: output equals the serial sweep.
fn sweep_sink_contigs<R: IndexedAlignments + Send>(
    readers: (&mut R, &(impl Fn() -> Result<R, IoError> + Sync), usize),
    window_bp: u64,
    plan: &RescuePlan,
    state: &mut SinkSweepState<'_>,
    (loci, locus_reads, sinks): (&[LocusSpec], &mut [Vec<RawReadRecord>], &[SinkTract]),
) -> Result<(), IoError> {
    let merged = plan
        .sink_intervals
        .iter()
        .map(|(&id, ivs)| (id, coalesce_genomic_intervals(ivs, COALESCE_GAP_BP)));
    let jobs = contig_runs(merged, window_bp);
    let (ivs, why) = (&plan.sink_intervals, &plan.sink_origins);
    let mut wins = WindowTally::new(ivs, why, COALESCE_GAP_BP, readers.0.header());
    let done = fetch_jobs_in_order(readers, &jobs, window_bp, |ref_id, records| {
        state.ingest_batch(records, plan, locus_reads, |rec, used| {
            if let Some(w) = wins.as_mut() {
                w.add(ref_id, rec, used);
            }
        });
    });
    if let Some(w) = &wins {
        w.log(loci, sinks);
    }
    done
}

/// Executes dynamic mate-guided sink chasing and `EOF` unplaced `IRR` sweep on an indexed `BAM`;
/// `open_sibling` opens another reader of the same file (at most `max_readers` in all) for the
/// concurrent sink fetch, which holds at most two windows of `window_bp` merged sink span at once
/// (one being ingested, the next prefetched).
pub(crate) fn rescue_mates_and_harvest_sinks<R: IndexedAlignments + Send>(
    readers: (&mut R, &(impl Fn() -> Result<R, IoError> + Sync), usize),
    loci: &[LocusSpec],
    locus_reads: &mut [Vec<RawReadRecord>],
    (sinks, max_rescue_windows, window_bp, gate): (&[SinkTract], usize, u64, SinkGateParams),
) -> Result<GlobalIrrPool, IoError> {
    let (reader, open_sibling, max_readers) = readers;
    let num_refs = reader.header().contigs().len();
    let mut plan = build_rescue_plan(loci, locus_reads, (num_refs, max_rescue_windows));
    let motif_table = compile_catalog_motif_table(loci);
    let planned = |p: &RescuePlan| p.sink_intervals.values().map(Vec::len).sum::<usize>();
    let rescue_windows = planned(&plan);
    add_reference_sinks(&mut plan, sinks, &motif_table, reader.header());
    rescue_guard::guard_plan(&mut plan, &gate.rescue_guard, &*reader, rescue_windows);
    tralala_core::phase::mark("rescue plan");
    let mut state = SinkSweepState {
        motif_table: &motif_table,
        rescued_keys: FxHashSet::default(),
        irr_tracker: PendingIrrTracker::default(),
        recovered_irr_mates: 0,
        recovered_plain_mates: 0,
        rescued_mates: 0,
        irr_spans: (!gate.irr_from_rescue).then(|| rescue_guard::sink_spans(&plan)),
    };

    sweep_sink_contigs(
        (&mut *reader, open_sibling, max_readers),
        window_bp,
        &plan,
        &mut state,
        (loci, &mut *locus_reads, sinks),
    )?;
    tralala_core::phase::mark("sink sweep");

    // Unconditional: aligners leave pure in-repeat pairs unmapped with no anchor pointing at them.
    if !motif_table.is_empty() {
        io_stats::set_source(IoSource::Unplaced);
        let mut batch = Vec::with_capacity(UNPLACED_BATCH);
        let mut bases = 0_usize;
        reader.for_each_unplaced(|rec| {
            bases += rec.seq.len();
            batch.push(rec.clone());
            if batch.len() == UNPLACED_BATCH || bases >= UNPLACED_BATCH_BASES {
                state.ingest_batch(&batch, &plan, locus_reads, |_, _| ());
                batch.clear();
                bases = 0;
            }
            Ok(())
        })?;
        state.ingest_batch(&batch, &plan, locus_reads, |_, _| ());
    }

    tralala_core::phase::mark("unplaced tail");
    io_stats::add_records(Some(IoSource::MateRescue), state.rescued_mates);
    let counts_by_motif = state.irr_tracker.into_counts(|_| false);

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

#[path = "rescue_guard.rs"]
pub(crate) mod rescue_guard;
#[cfg(test)]
use rescue_guard::apply_rescue_guard;

#[cfg(test)]
#[path = "sink_tests.rs"]
mod tests;
