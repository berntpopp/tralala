//! Dynamic mate-guided sink harvesting, mate rescue, and `EOF` unplaced `IRR` collection (`Opus C5, M5`).

use crate::harvest::ref_sinks::SinkTract;
use crate::harvest::sink_profile::WindowTally;
use std::collections::{BTreeMap, BTreeSet};

use rustc_hash::{FxHashMap, FxHashSet};
use tralala_core::catalog::{CompiledSegment, LocusSpec};
use tralala_core::genotype::sink_gate::PureIrrParams;
use tralala_core::genotype::{
    GlobalIrrPool, LocusRefContext, RawReadRecord, ReadBag, short_unit_tuple_kmers,
};
use tralala_core::seq::{for_each_canonical_kmer, revcomp_bytes};

use crate::bam::BamRecord;
use crate::bgzf::VirtualOffset;
use crate::error::IoError;
use crate::harvest::bam_convert::bam_record_to_raw;
use crate::harvest::source::{
    FetchMode, Fetched, IndexedAlignments, LiteFilter, contig_runs, fetch_jobs_in_order,
};
use crate::io_stats::{self, IoSource};
use rayon::prelude::*;

const SINK_WINDOW_PAD_BP: u64 = 1_000;
const COALESCE_GAP_BP: u64 = 2_048;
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
    /// Sorted deduplicated 2-bit canonical 12-mers (`u32`) across units, unit-pair dimers and,
    /// for 2..=8 short units, every unit tuple (`short_unit_tuple_kmers`).
    pub kmers12: Vec<u32>,
}

/// Precompiled catalog motif table combining cyclic `STR` triples and `VNTR` 12-mer sets.
#[derive(Debug, Clone, Default)]
pub struct CatalogMotifTable {
    /// Deduplicated `(canonical, forward, revcomp)` cyclic motif lookup triples.
    pub(crate) cyclic_motifs: Vec<(Vec<u8>, Vec<u8>, Vec<u8>)>,
    /// Bit `p` (`1..=12`) set iff some cyclic motif has length `p` (`0`: unchecked/all).
    pub(crate) cyclic_period_mask: u16,
    /// Precompiled cyclic motifs grouped by period `p` (`0`: fallback `len > 12`).
    pub(crate) cyclic_by_period: [Vec<crate::harvest::purity::CompiledCyclic>; VNTR_KMER_LEN + 1],
    /// Multi-unit or `> 12 bp` `VNTR` 12-mer base-coverage entries.
    pub vntr_entries: Vec<VntrKmerEntry>,
    /// Direct-address 12-mer bitset (`kmer12_bitset`) of every `vntr_entries[].kmers12`.
    pub vntr_union: Vec<u64>,
    /// 32 KiB word-blocked 2-bit L1 pre-filter over `vntr_union` (empty when unbuilt; exact superset).
    pub(crate) vntr_l1: Vec<u64>,
    /// Sorted motif pair `(a < b)` of one locus with a `VNTR` entry (`(GCN)n`: `AGC`, `CCG`) ->
    /// that entry's canon (first such locus): mates scored by either motif still make one pair.
    pub vntr_pair_canon: BTreeMap<(Vec<u8>, Vec<u8>), Vec<u8>>,
    /// Degenerate unit families: a codon-mix read counts under the family label.
    pub families: Vec<crate::harvest::family::DegenerateFamily>,
    /// Labels whose reads can count under a single-motif locus's motif (`ref_placed::placement_labels`):
    /// single-motif canonical motifs (shipped + loaded, ws-42b r2) and paired multi-unit units (ws-42c).
    pub placement_labels: BTreeSet<Vec<u8>>,
    /// Pure-read tests (`"sink_gate": {"pure_irr"}`); defaults until a caller sets its config.
    pub pure_irr: PureIrrParams,
    /// Locus junction pieces: a pure-scoring read holding one routes its pair to the locus.
    pub(crate) junctions: JunctionFlanks,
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
pub(crate) use crate::harvest::purity::irr_read_purity;

fn collect_locus_vntr_units(loc: &LocusSpec) -> (Option<Vec<u8>>, Vec<Vec<u8>>) {
    let min_len = if loc.primary_motif_len >= 3 { 3 } else { 1 };
    let mut unique = BTreeSet::new();
    let mut ordered = Vec::new();

    for branch in &loc.branches {
        for seg in &branch.segments {
            let seg_units = match seg {
                CompiledSegment::Repeat { units, .. } | CompiledSegment::Array { units, .. } => {
                    units.as_slice()
                }
                _ => continue,
            };
            for u in seg_units {
                if u.seq.len() >= min_len && unique.insert(u.seq.clone()) {
                    ordered.push(u.seq.clone());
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
    // The locus-side label of a unit-k-mer read (`best_irr_motif_purity_with_kmers`): pool pairs
    // must carry it, or the locus weights give them no share (WS-7W, TBX1 `CCG` vs `AGC`).
    let canon = loc.canonical_motifs.first().cloned();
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
    // Mixed codon runs (`(GCN)n` polyalanine) are not unit dimers: a clean pair would miss the pool.
    kmers12.extend(short_unit_tuple_kmers(&units));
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
    let mut vntr_pair_canon = BTreeMap::new();

    for loc in loci {
        for cm in &loc.canonical_motifs {
            if !cm.is_empty() && cm.len() <= VNTR_KMER_LEN {
                canons.insert(cm.clone());
            }
        }
        if let Some(entry) = build_locus_vntr_entry(loc) {
            for (i, a) in loc.canonical_motifs.iter().enumerate() {
                for b in &loc.canonical_motifs[i + 1..] {
                    let key = if a < b { (a, b) } else { (b, a) };
                    vntr_pair_canon
                        .entry((key.0.clone(), key.1.clone()))
                        .or_insert_with(|| entry.canon_motif.clone());
                }
            }
            vntr_by_canon
                .entry(entry.canon_motif)
                .or_default()
                .extend_from_slice(&entry.kmers12);
        }
    }
    let cyclic_motifs: Vec<_> = canons
        .into_iter()
        .map(|cm| (cm.clone(), cm.clone(), revcomp_bytes(&cm)))
        .collect();
    let vntr_entries: Vec<_> = vntr_by_canon
        .into_iter()
        .map(|(canon_motif, mut kmers12)| {
            kmers12.sort_unstable();
            kmers12.dedup();
            VntrKmerEntry {
                canon_motif,
                kmers12,
            }
        })
        .collect();
    let all_kmers = || vntr_entries.iter().flat_map(|e| e.kmers12.iter().copied());
    let single =
        crate::harvest::ref_placed::shipped_single_motifs().chain(loaded_single_motifs(loci));
    let placement_labels = crate::harvest::ref_placed::placement_labels(single, &vntr_pair_canon);
    CatalogMotifTable {
        cyclic_period_mask: crate::harvest::purity::cyclic_period_mask(&cyclic_motifs),
        cyclic_by_period: crate::harvest::purity::compile_cyclic_by_period(&cyclic_motifs),
        cyclic_motifs,
        vntr_union: kmer12_bitset(all_kmers()),
        vntr_l1: crate::harvest::purity::kmer12_l1_filter(all_kmers()),
        vntr_entries,
        vntr_pair_canon,
        families: crate::harvest::family::compile_families(loci),
        placement_labels,
        pure_irr: PureIrrParams::DEFAULT,
        junctions: JunctionFlanks::default(),
    }
}

/// Canonical motifs of the single-motif loci (no `VNTR` entry) of `loci`.
pub(crate) fn loaded_single_motifs(loci: &[LocusSpec]) -> impl Iterator<Item = Vec<u8>> + '_ {
    loci.iter()
        .filter_map(|l| match l.canonical_motifs.as_slice() {
            [m] if build_locus_vntr_entry(l).is_none() => Some(m.clone()),
            _ => None,
        })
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
    if p1 < motif_table.pure_irr.min_purity {
        return None;
    }
    let (cm2, p2) = best_catalog_motif_purity(seq2, motif_table)?;
    if p2 < motif_table.pure_irr.min_purity {
        return None;
    }
    motif_table.pair_motif(cm1, cm2)
}

/// Counts one pure pair of `motif`, allocating its key only the first time. No optical dedup:
/// depth counts optical copies too.
pub(crate) fn count_irr_pair(counts: &mut BTreeMap<Vec<u8>, u32>, motif: &[u8]) {
    if let Some(c) = counts.get_mut(motif) {
        *c += 1;
    } else {
        counts.insert(motif.to_vec(), 1);
    }
}

struct SinkSweepState<'a> {
    motif_table: &'a CatalogMotifTable,
    rescued_keys: FxHashSet<(usize, Vec<u8>, u16)>,
    irr_tracker: PendingIrrTracker<'a>,
    recovered_irr_mates: usize,
    recovered_plain_mates: usize,
    rescued_mates: usize,
    routes: Routes,
    /// `Some`: only records starting in these per-contig spans feed `irr_tracker`.
    irr_spans: Option<&'a IrrSpans>,
}

/// What the sweep keeps of one record, decided as it is decoded ([`sift`]): a
/// pileup's records are never held whole, only wanted mates are.
struct SweepRec<'a> {
    virtual_offset: VirtualOffset,
    pos0: i32,
    end0: u64,
    /// Held even when unused (the `TRL_DBG` window profile counts every record).
    profiled: bool,
    kind: SweepKind<'a>,
}

enum SweepKind<'a> {
    /// Unused by the sweep.
    Skip,
    /// A pure read the `IRR` tracker takes.
    Pure {
        qname: Box<[u8]>,
        mate_bit: u16,
        motif: &'a [u8],
    },
    /// A pure-scoring read holding a locus junction ([`JunctionFlanks::locus_of`]), whole
    /// (fetched via `FetchMode::Full` when `route_junctions` is enabled so qualities and mate
    /// coordinates are preserved on both `BAM` and `CRAM`).
    Junction(Box<BamRecord>, usize),
    /// A record with a wanted qname, whole, with its purity.
    Wanted(Box<(BamRecord, Purity<'a>)>),
}

impl Fetched for SweepRec<'_> {
    fn virtual_offset(&self) -> VirtualOffset {
        self.virtual_offset
    }
    fn reference_end0(&self) -> u64 {
        self.end0
    }
    fn kept(&self) -> bool {
        self.profiled || !matches!(self.kind, SweepKind::Skip)
    }
}

/// The per-contig spans whose records alone feed the `IRR` tracker (`None`: all of them).
type IrrSpans = BTreeMap<usize, Vec<(u64, u64)>>;

/// A read's best catalogue motif and its purity ([`irr_read_purity`]).
type Purity<'a> = Option<(&'a [u8], f64)>;

/// `rec` as [`SinkSweepState::ingest_bam_record`] would use it: read-only, so the reader threads
/// sift in parallel and in-order ingest stays thread-count invariant.
fn sift<'a>(
    rec: &BamRecord,
    plan: &RescuePlan,
    (motif_table, irr_spans): (&'a CatalogMotifTable, Option<&IrrSpans>),
) -> SweepRec<'a> {
    let item = |kind| SweepRec {
        virtual_offset: rec.virtual_offset,
        pos0: rec.pos0,
        end0: rec.reference_end0(),
        profiled: false,
        kind,
    };
    if (rec.flag & (0x100 | 0x200 | 0x800)) != 0 || rec.duplex_code() == Some(-1) {
        return item(SweepKind::Skip);
    }
    // Cheap membership + span checks first: skip purity on rescue-only windows and local pairs.
    let wanted = plan.wanted_by_qname.contains_key(rec.qname.as_slice());
    let local = plan.local_paired_qnames.contains(rec.qname.as_slice());
    let out_of_spans = irr_spans.is_some_and(|s| !rescue_guard::in_spans(s, rec));
    if !wanted && (local || out_of_spans) {
        return item(SweepKind::Skip);
    }
    let pur = if local || out_of_spans {
        None
    } else {
        irr_read_purity(rec, motif_table)
    };
    if wanted {
        return item(SweepKind::Wanted(Box::new((rec.clone(), pur))));
    }
    match pur.filter(|&(_, p)| p >= motif_table.pure_irr.min_purity) {
        Some((motif, _)) => match motif_table.junctions.locus_of(&rec.seq, motif) {
            Some(loc) => item(SweepKind::Junction(Box::new(rec.clone()), loc)),
            None => item(SweepKind::Pure {
                qname: rec.qname.clone().into_boxed_slice(),
                mate_bit: rec.flag & 0xC0,
                motif,
            }),
        },
        None => item(SweepKind::Skip),
    }
}

impl<'a> SinkSweepState<'a> {
    /// Ingests sifted `recs` in order; `on_used` sees each one's start and whether the sweep
    /// used it (profile only).
    fn ingest_sifted(
        &mut self,
        recs: &[SweepRec<'a>],
        plan: &RescuePlan,
        locus_reads: &mut [ReadBag],
        mut on_used: impl FnMut(i32, bool),
    ) {
        for r in recs {
            let used = match &r.kind {
                SweepKind::Skip => false,
                SweepKind::Pure {
                    qname,
                    mate_bit,
                    motif,
                } => {
                    if !self.routes.claims(qname) {
                        self.irr_tracker
                            .ingest_pure(qname, *mate_bit, motif, self.motif_table);
                    }
                    true
                }
                SweepKind::Junction(rec, loc) => {
                    self.routes.take(rec, *loc, &mut self.irr_tracker);
                    true
                }
                SweepKind::Wanted(w) => self.ingest_bam_record(&w.0, w.1, plan, locus_reads),
            };
            on_used(r.pos0, used);
        }
    }

    /// Sifts `recs` in parallel (`rayon`), then ingests them in order: thread-count invariant.
    fn ingest_batch(&mut self, recs: &[BamRecord], plan: &RescuePlan, locus_reads: &mut [ReadBag]) {
        let ctx = (self.motif_table, self.irr_spans);
        let sifted: Vec<SweepRec<'a>> = recs.par_iter().map(|r| sift(r, plan, ctx)).collect();
        self.ingest_sifted(&sifted, plan, locus_reads, |_, _| ());
        self.routes.add_mates(recs);
    }

    /// Ingests the unplaced tail in batches ([`Self::ingest_batch`]).
    fn ingest_unplaced(
        &mut self,
        reader: &mut impl IndexedAlignments,
        plan: &RescuePlan,
        locus_reads: &mut [ReadBag],
    ) -> Result<(), IoError> {
        io_stats::set_source(IoSource::Unplaced);
        let mut batch = Vec::with_capacity(UNPLACED_BATCH);
        let mut bases = 0_usize;
        reader.for_each_unplaced(|rec| {
            bases += rec.seq.len();
            batch.push(rec.clone());
            if batch.len() == UNPLACED_BATCH || bases >= UNPLACED_BATCH_BASES {
                self.ingest_batch(&batch, plan, locus_reads);
                batch.clear();
                bases = 0;
            }
            Ok(())
        })?;
        self.ingest_batch(&batch, plan, locus_reads);
        Ok(())
    }

    fn ingest_bam_record(
        &mut self,
        rec: &BamRecord,
        pur: Option<(&'a [u8], f64)>,
        plan: &RescuePlan,
        locus_reads: &mut [ReadBag],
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
                .is_some_and(|s| !rescue_guard::in_spans(s, rec))
        {
            return false;
        }
        self.irr_tracker
            .ingest_bam_record(rec, pur, self.motif_table);
        pur.is_some_and(|(_, p)| p >= self.motif_table.pure_irr.min_purity)
    }

    fn try_rescue_wanted_mate(
        &mut self,
        rec: &BamRecord,
        mate_bit: u16,
        targets: &[WantedTarget],
        locus_reads: &mut [ReadBag],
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
    readers: (&mut R, &(impl Fn() -> Result<R, IoError> + Sync)),
    window_bp: u64,
    plan: &RescuePlan,
    state: &mut SinkSweepState<'_>,
    (loci, locus_reads, sinks): (&[LocusSpec], &mut [ReadBag], &[SinkTract]),
) -> Result<(), IoError> {
    let merged = plan
        .sink_intervals
        .iter()
        .map(|(&id, ivs)| (id, coalesce_genomic_intervals(ivs, COALESCE_GAP_BP)));
    let jobs = contig_runs(merged, window_bp);
    let (ivs, why) = (&plan.sink_intervals, &plan.sink_origins);
    let mut wins = WindowTally::new(ivs, why, COALESCE_GAP_BP, readers.0.header());
    let ctx = (state.motif_table, state.irr_spans);
    let profiled = wins.is_some();
    let sifter = |rec: &BamRecord| SweepRec {
        profiled,
        ..sift(rec, plan, ctx)
    };
    // `sift` keeps only wanted mates whole; skip body decode for records `sift` drops early.
    // Opt-in `route_junctions` fetches full records so routed reads keep qualities & mate coords.
    let wanted = |qname: &[u8]| plan.wanted_by_qname.contains_key(qname);
    let skip_rec = |rid: usize, pos0: u64, flag: u16, qname: &[u8]| {
        rescue_guard::skip_sweep_body(plan, ctx.1, (rid, pos0, flag, qname))
    };
    let mode = if state.motif_table.pure_irr.route_junctions {
        FetchMode::Full
    } else {
        FetchMode::Lite(LiteFilter {
            whole: &wanted,
            skip: Some(&skip_rec),
            drop_skipped: !profiled,
        })
    };
    let done = fetch_jobs_in_order(
        readers,
        (&jobs, &sifter),
        mode,
        window_bp,
        |ref_id, records| {
            state.ingest_sifted(records, plan, locus_reads, |pos0, used| {
                if let Some(w) = wins.as_mut() {
                    w.add(ref_id, pos0, used);
                }
            });
        },
    );
    if let Some(w) = &wins {
        w.log(loci, sinks);
    }
    done
}

/// Executes dynamic mate-guided sink chasing and `EOF` unplaced `IRR` sweep on an indexed `BAM`;
/// `open_sibling` opens another reader of the same file (up to one per `rayon` worker) for the
/// concurrent sink fetch, which holds at most two windows of `window_bp` merged sink span at once
/// (one being ingested, the next prefetched).
pub(crate) fn rescue_mates_and_harvest_sinks<R: IndexedAlignments + Send>(
    readers: (&mut R, &(impl Fn() -> Result<R, IoError> + Sync)),
    (loci, ref_contexts): (&[LocusSpec], &[LocusRefContext]),
    locus_reads: &mut [ReadBag],
    (sinks, max_rescue_windows, window_bp, gate, anchor_bp): super::SinkSweep<'_>,
) -> Result<GlobalIrrPool, IoError> {
    let (reader, open_sibling) = readers;
    let num_refs = reader.header().contigs().len();
    let mut plan = build_rescue_plan(loci, locus_reads, (num_refs, max_rescue_windows));
    let junctions = if gate.pure_irr.route_junctions {
        let key = anchor_bp.max(gate.pure_irr.junction_key_bp);
        JunctionFlanks::new(
            loci,
            ref_contexts,
            (key, gate.pure_irr.junction_max_piece_bp),
        )
    } else {
        JunctionFlanks::default()
    };
    let motif_table = CatalogMotifTable {
        pure_irr: gate.pure_irr,
        junctions,
        ..compile_catalog_motif_table(loci)
    };
    let rescue_windows = plan.sink_intervals.values().map(Vec::len).sum();
    add_reference_sinks(&mut plan, sinks, &motif_table, reader.header());
    rescue_guard::guard_plan(&mut plan, &gate.rescue_guard, &*reader, rescue_windows);
    tralala_core::phase::mark("rescue plan");
    let irr_spans = (!gate.irr_from_rescue).then(|| rescue_guard::sink_spans(&plan));
    let mut state = SinkSweepState {
        motif_table: &motif_table,
        rescued_keys: FxHashSet::default(),
        irr_tracker: PendingIrrTracker::default(),
        recovered_irr_mates: 0,
        recovered_plain_mates: 0,
        rescued_mates: 0,
        routes: Routes::default(),
        irr_spans: irr_spans.as_ref(),
    };
    let ctx = (loci, &mut *locus_reads, sinks);
    sweep_sink_contigs(
        (&mut *reader, open_sibling),
        window_bp,
        &plan,
        &mut state,
        ctx,
    )?;
    tralala_core::phase::mark("sink sweep");
    if !motif_table.is_empty() {
        state.ingest_unplaced(&mut *reader, &plan, locus_reads)?;
    }
    std::mem::take(&mut state.routes).finish(reader, locus_reads, &mut state.rescued_keys)?;
    tralala_core::phase::mark("unplaced tail");
    io_stats::add_records(Some(IoSource::MateRescue), state.rescued_mates);
    let (rec_irr, rec_plain) = (state.recovered_irr_mates, state.recovered_plain_mates);
    Ok(GlobalIrrPool {
        counts_by_motif: state.irr_tracker.into_counts(|_| false),
        capture_efficiency: rescue_plan::capture_efficiency(&plan, rec_irr, rec_plain),
    })
}

#[path = "junction.rs"]
mod junction;
use junction::{JunctionFlanks, Routes};
#[path = "irr_tracker.rs"]
mod irr_tracker;
pub(crate) use irr_tracker::PendingIrrTracker;
#[path = "rescue_plan.rs"]
mod rescue_plan;
use rescue_plan::{RescuePlan, WantedTarget, add_reference_sinks, build_rescue_plan};
#[path = "rescue_guard.rs"]
pub(crate) mod rescue_guard;
#[cfg(test)]
use rescue_guard::{WindowOrigin, apply_rescue_guard};

#[cfg(test)]
#[path = "sift_tests.rs"]
mod sift_tests;
#[cfg(test)]
#[path = "sink_tests.rs"]
mod tests;
