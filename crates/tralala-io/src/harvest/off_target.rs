//! Long-read off-target recruitment: primary reads aligned to a long-read tract of a locus motif.
//!
//! A long amplicon of an expanded allele with only ~35 bp of genome past the repeat cannot anchor
//! there: minimap2 parks it on the longest degenerate tract of its motif (hg38 DM2 `CCTG`: all
//! 5 kb products on chr17:81809119-81809788, none at chr3). The reads carrying both locus flanks
//! next to the repeat are handed to the locus unplaced and marked `off_target`; the genotyper
//! re-anchors them by sequence and uses them only for an amplicon/Cas9 long-read call.

use std::collections::{BTreeMap, BTreeSet};

use rustc_hash::{FxHashMap, FxHashSet};
use tralala_core::catalog::LocusSpec;
use tralala_core::genotype::calibrate::is_targeted_long_assay;
use tralala_core::genotype::{AssayMode, HeldRead, LocusRefContext, RawReadRecord, ReadBag};
use tralala_core::seq::for_each_canonical_kmer;

use crate::bam::BamRecord;
use crate::bgzf::VirtualOffset;
use crate::error::IoError;
use crate::harvest::bam_convert::{bam_record_to_raw, resolve_bam_contig_id};
use crate::harvest::ref_sinks::SinkTract;
use crate::harvest::sink::coalesce_genomic_intervals;
use crate::harvest::source::{
    FetchMode, Fetched, IndexedAlignments, LiteFilter, contig_runs, fetch_jobs_in_order,
};

/// Fetch pad around a tract: a parked read's alignment may start upstream of it.
const TRACT_PAD_BP: u64 = 1_000;
/// Flank bases next to the repeat whose `FLANK_K`-mers a recruit must carry on both sides
/// (amplicon primers leave ~35 bp of genome).
const FLANK_SPAN_BP: usize = 30;
const FLANK_K: usize = 12;
/// Read-end span scanned for the flank k-mers.
// ponytail: an off-target read with a flank deeper than this is skipped; such a read has the
// flank to align at the locus anyway.
const END_SCAN_BP: usize = 1_000;

/// Canonical flank `FLANK_K`-mer -> `(locus, is_left)` sides it belongs to.
type FlankKmers = FxHashMap<u64, Vec<(usize, bool)>>;

fn kmers_of(seq: &[u8]) -> FxHashSet<u64> {
    let mut set = FxHashSet::default();
    for_each_canonical_kmer(seq, FLANK_K, |_, k, _| {
        set.insert(k);
    });
    set
}

/// Flank k-mers of `loci[idx]`, minus any k-mer of its reference repeat (or of the repeat's
/// own motif run), so a pure in-repeat read never passes.
fn add_locus_flank_kmers(idx: usize, loc: &LocusSpec, ctx: &LocusRefContext, out: &mut FlankKmers) {
    let (left, right) = ctx.flanks(loc);
    let mut repeat_like = kmers_of(&ctx.ref_bases);
    for m in &loc.motifs_ref_oriented {
        repeat_like.extend(kmers_of(&m.repeat(FLANK_K.div_ceil(m.len().max(1)) + 1)));
    }
    let sides = [
        (&left[left.len().saturating_sub(FLANK_SPAN_BP)..], true),
        (&right[..right.len().min(FLANK_SPAN_BP)], false),
    ];
    for (side, is_left) in sides {
        for k in kmers_of(side) {
            if !repeat_like.contains(&k) {
                let v = out.entry(k).or_default();
                if !v.contains(&(idx, is_left)) {
                    v.push((idx, is_left));
                }
            }
        }
    }
}

/// Loci whose read ends carry both of their flanks' k-mers, in locus order.
fn loci_with_both_flanks(seq: &[u8], kmers: &FlankKmers) -> Vec<usize> {
    let mut sides: BTreeMap<usize, [bool; 2]> = BTreeMap::new();
    let ends = if seq.len() > 2 * END_SCAN_BP {
        [&seq[..END_SCAN_BP], &seq[seq.len() - END_SCAN_BP..]]
    } else {
        [seq, &[][..]]
    };
    for end in ends {
        for_each_canonical_kmer(end, FLANK_K, |_, k, _| {
            for &(idx, is_left) in kmers.get(&k).map_or(&[][..], Vec::as_slice) {
                sides.entry(idx).or_default()[usize::from(is_left)] = true;
            }
        });
    }
    sides
        .into_iter()
        .filter_map(|(idx, s)| (s[0] && s[1]).then_some(idx))
        .collect()
}

/// The record unplaced (its alignment is to another locus) and marked `off_target`.
fn to_off_target_raw(rec: &BamRecord) -> RawReadRecord {
    let mut raw = bam_record_to_raw(rec);
    raw.ref_id = -1;
    raw.pos0 = -1;
    raw.end0 = -1;
    raw.mapq = 0;
    raw.flag = (raw.flag | 0x4) & !0x10;
    raw.cigar_ops.clear();
    raw.lead_soft_clip = 0;
    raw.trail_soft_clip = 0;
    raw.hp = None;
    raw.off_target = true;
    raw
}

fn eligible_loci(
    loci: &[LocusSpec],
    locus_reads: &[ReadBag],
    tracts: &[SinkTract],
    assay: AssayMode,
    anchor_bp: usize,
) -> Option<Vec<bool>> {
    if matches!(assay, AssayMode::Wgs | AssayMode::Capture) {
        return None;
    }
    let tract_motifs: FxHashSet<&[u8]> = tracts
        .iter()
        .filter(|t| t.long_read)
        .map(|t| t.motif.as_slice())
        .collect();
    if tract_motifs.is_empty() {
        return None;
    }
    let auto = assay == AssayMode::Auto;
    let eligible: Vec<bool> = (0..loci.len())
        .map(|i| {
            loci[i]
                .canonical_motifs
                .iter()
                .any(|m| tract_motifs.contains(m.as_slice()))
                && (!auto
                    || locus_reads[i].shapes().any(|(f, _, _)| f & 0x1 != 0)
                    || is_targeted_long_assay(&locus_reads[i].heads(), &loci[i], anchor_bp))
        })
        .collect();
    eligible.iter().any(|&ok| ok).then_some(eligible)
}

/// Fetches the `long_read` tracts of the loci's motifs and appends each primary read there that
/// carries both flanks of a locus (and is not already one of its primaries) to that locus.
/// The tracts are fetched over the reader pool and handed in contig order
/// ([`fetch_jobs_in_order`]): equal to one serial fetch per contig at any thread count.
pub(crate) fn recruit_off_target_reads<R: IndexedAlignments + Send>(
    readers: (&mut R, &(impl Fn() -> Result<R, IoError> + Sync)),
    (loci, ref_contexts): (&[LocusSpec], &[LocusRefContext]),
    locus_reads: &mut [ReadBag],
    (tracts, window_bp, assay, anchor_bp): (&[SinkTract], u64, AssayMode, usize),
) -> Result<(), IoError> {
    let Some(eligible) = eligible_loci(loci, locus_reads, tracts, assay, anchor_bp) else {
        return Ok(());
    };
    let mut intervals: BTreeMap<usize, Vec<(u64, u64)>> = BTreeMap::new();
    let mut wanting = BTreeSet::new();
    for t in tracts.iter().filter(|t| t.long_read) {
        let motif_loci: Vec<usize> = (0..loci.len())
            .filter(|&i| eligible[i] && loci[i].canonical_motifs.contains(&t.motif))
            .collect();
        if let Some(id) = resolve_bam_contig_id(readers.0.header(), &t.chrom)
            && !motif_loci.is_empty()
        {
            let iv = (t.start0.saturating_sub(TRACT_PAD_BP), t.end + TRACT_PAD_BP);
            intervals.entry(id).or_default().push(iv);
            wanting.extend(motif_loci);
        }
    }
    let mut kmers = FlankKmers::default();
    for &i in &wanting {
        add_locus_flank_kmers(i, &loci[i], &ref_contexts[i], &mut kmers);
    }
    let merged = (intervals.into_iter())
        .map(|(id, ivs)| (id, coalesce_genomic_intervals(&ivs, TRACT_PAD_BP)));
    let jobs = contig_runs(merged, window_bp);
    let mut seen: Vec<SeenNames> = vec![None; loci.len()];
    if !readers.0.prefers_two_pass_probe() {
        let park = |rec: &BamRecord| Parked::new(rec, &kmers, None);
        return fetch_jobs_in_order(
            readers,
            (&jobs, &park),
            FetchMode::Full,
            window_bp,
            |_, records| push_recruits(&records, locus_reads, &mut seen),
        );
    }
    let (hit_qnames, hit_intervals) = probe_off_target(
        (&mut *readers.0, readers.1),
        &jobs,
        &kmers,
        (locus_reads, &mut seen),
        window_bp,
    )?;
    if hit_qnames.is_empty() {
        return Ok(());
    }
    let merged_hits =
        (hit_intervals.into_iter()).map(|(id, ivs)| (id, coalesce_genomic_intervals(&ivs, 0)));
    let hit_jobs = contig_runs(merged_hits, window_bp);
    let whole = |q: &[u8]| hit_qnames.contains(q);
    let park = |rec: &BamRecord| Parked::new(rec, &kmers, Some(&hit_qnames));
    fetch_jobs_in_order(
        readers,
        (&hit_jobs, &park),
        FetchMode::Lite(LiteFilter::whole_only(&whole)),
        window_bp,
        |_, records| push_recruits(&records, locus_reads, &mut seen),
    )
}

fn push_recruits(records: &[Parked], locus_reads: &mut [ReadBag], seen: &mut [SeenNames]) {
    // Packed once: the copies of a read recruited by several loci share its bytes.
    for (idxs, held) in records.iter().filter_map(|p| p.hit.as_ref()) {
        for &idx in idxs {
            let names = locus_primary_names(&mut seen[idx], &locus_reads[idx]);
            if names.insert(held.qname().to_vec()) {
                locus_reads[idx].push_held(held.clone());
            }
        }
    }
}

type SeenNames = Option<FxHashSet<Vec<u8>>>;

/// Primary qnames already held for a locus (lazily populated only when an off-target hit arrives).
fn locus_primary_names<'a>(slot: &'a mut SeenNames, bag: &ReadBag) -> &'a mut FxHashSet<Vec<u8>> {
    slot.get_or_insert_with(|| {
        let primary = |r: &&RawReadRecord| !r.is_secondary() && !r.is_supplementary();
        bag.heads()
            .iter()
            .filter(primary)
            .map(|r| r.qname.clone())
            .collect()
    })
}

type ProbeHits = (FxHashSet<Vec<u8>>, BTreeMap<usize, Vec<(u64, u64)>>);

/// Pass 1 (light): scans read ends without decoding qualities, `MM`/`ML` tags or whole `CRAM`
/// contigs. Hits already present at every matched locus are skipped so `WGS` avoids Pass 2; any
/// new hit records only its exact alignment interval for Pass 2.
fn probe_off_target<R: IndexedAlignments + Send>(
    readers: (&mut R, &(impl Fn() -> Result<R, IoError> + Sync)),
    jobs: &[crate::harvest::source::FetchJob],
    kmers: &FlankKmers,
    (locus_reads, seen): (&[ReadBag], &mut [SeenNames]),
    window_bp: u64,
) -> Result<ProbeHits, IoError> {
    let probe = |rec: &BamRecord| ParkedProbe::new(rec, kmers);
    let mut hit_qnames: FxHashSet<Vec<u8>> = FxHashSet::default();
    let mut hit_intervals: BTreeMap<usize, Vec<(u64, u64)>> = BTreeMap::new();
    fetch_jobs_in_order(
        readers,
        (jobs, &probe),
        FetchMode::Lite(LiteFilter::whole_only(&|_| false)),
        window_bp,
        |ref_id, probes| {
            for p in &probes {
                let Some((q, idxs, pos0)) = &p.hit else {
                    continue;
                };
                let needed = idxs.iter().any(|&idx| {
                    !locus_primary_names(&mut seen[idx], &locus_reads[idx]).contains(q.as_slice())
                });
                if needed {
                    hit_qnames.insert(q.clone());
                    hit_intervals
                        .entry(ref_id)
                        .or_default()
                        .push((*pos0, p.end0.max(pos0.saturating_add(1))));
                }
            }
        },
    )?;
    Ok((hit_qnames, hit_intervals))
}

/// Pass-1 probe of a fetched record: keeps `(qname, matched loci, pos0)` only on flank hits.
struct ParkedProbe {
    virtual_offset: VirtualOffset,
    end0: u64,
    hit: Option<(Vec<u8>, Vec<usize>, u64)>,
}

impl ParkedProbe {
    fn new(rec: &BamRecord, kmers: &FlankKmers) -> Self {
        let skip = rec.is_secondary()
            || rec.is_supplementary()
            || rec.is_unmapped()
            || rec.seq.is_empty()
            || rec.duplex_code() == Some(-1);
        let idxs = if skip {
            Vec::new()
        } else {
            loci_with_both_flanks(&rec.seq, kmers)
        };
        let pos0 = u64::try_from(rec.pos0).unwrap_or(0);
        Self {
            virtual_offset: rec.virtual_offset,
            end0: rec.reference_end0(),
            hit: (!idxs.is_empty()).then(|| (rec.qname.clone(), idxs, pos0)),
        }
    }
}

impl Fetched for ParkedProbe {
    fn virtual_offset(&self) -> VirtualOffset {
        self.virtual_offset
    }
    fn reference_end0(&self) -> u64 {
        self.end0
    }
    fn kept(&self) -> bool {
        self.hit.is_some()
    }
}

/// What the recruit keeps of one fetched record, decided as it is decoded: its place, and the
/// read itself only when it carries both flanks of a locus. A tract's pileup is never held.
struct Parked {
    virtual_offset: VirtualOffset,
    end0: u64,
    hit: Option<(Vec<usize>, HeldRead)>,
}

impl Parked {
    fn new(rec: &BamRecord, kmers: &FlankKmers, wanted: Option<&FxHashSet<Vec<u8>>>) -> Self {
        let skip = wanted.is_some_and(|w| !w.contains(rec.qname.as_slice()))
            || rec.is_secondary()
            || rec.is_supplementary()
            || rec.is_unmapped()
            || rec.seq.is_empty()
            || rec.duplex_code() == Some(-1);
        let idxs = if skip {
            Vec::new()
        } else {
            loci_with_both_flanks(&rec.seq, kmers)
        };
        Self {
            virtual_offset: rec.virtual_offset,
            end0: rec.reference_end0(),
            hit: (!idxs.is_empty()).then(|| (idxs, HeldRead::new(to_off_target_raw(rec)).shared())),
        }
    }
}

impl Fetched for Parked {
    fn virtual_offset(&self) -> VirtualOffset {
        self.virtual_offset
    }
    fn reference_end0(&self) -> u64 {
        self.end0
    }
    fn kept(&self) -> bool {
        self.hit.is_some()
    }
}

#[cfg(test)]
#[path = "off_target_tests.rs"]
mod tests;
