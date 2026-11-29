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
use tralala_core::genotype::{HeldRead, LocusRefContext, RawReadRecord, ReadBag};
use tralala_core::seq::for_each_canonical_kmer;

use crate::bam::BamRecord;
use crate::bgzf::VirtualOffset;
use crate::error::IoError;
use crate::harvest::bam_convert::{bam_record_to_raw, resolve_bam_contig_id};
use crate::harvest::ref_sinks::SinkTract;
use crate::harvest::sink::coalesce_genomic_intervals;
use crate::harvest::source::{Fetched, IndexedAlignments, contig_runs, fetch_jobs_in_order};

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

/// Fetches the `long_read` tracts of the loci's motifs and appends each primary read there that
/// carries both flanks of a locus (and is not already one of its primaries) to that locus.
/// The tracts are fetched over the reader pool and handed in contig order
/// ([`fetch_jobs_in_order`]): equal to one serial fetch per contig at any thread count.
pub(crate) fn recruit_off_target_reads<R: IndexedAlignments + Send>(
    readers: (&mut R, &(impl Fn() -> Result<R, IoError> + Sync)),
    (loci, ref_contexts): (&[LocusSpec], &[LocusRefContext]),
    locus_reads: &mut [ReadBag],
    (tracts, window_bp): (&[SinkTract], u64),
) -> Result<(), IoError> {
    let mut intervals: BTreeMap<usize, Vec<(u64, u64)>> = BTreeMap::new();
    let mut wanting = BTreeSet::new();
    for t in tracts.iter().filter(|t| t.long_read) {
        let motif_loci: Vec<usize> = (0..loci.len())
            .filter(|&i| loci[i].canonical_motifs.contains(&t.motif))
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
    let park = |rec: &BamRecord| Parked::new(rec, &kmers);
    let mut seen: Vec<Option<FxHashSet<Vec<u8>>>> = vec![None; loci.len()];
    fetch_jobs_in_order(readers, (&jobs, &park), None, window_bp, |_, records| {
        // Packed once: the copies of a read recruited by several loci share its bytes.
        for (idxs, held) in records.iter().filter_map(|p| p.hit.as_ref()) {
            for &idx in idxs {
                // Only a primary holds the sequence the genotyper uses; a supplementary does not.
                let names = seen[idx].get_or_insert_with(|| {
                    let primary = |r: &&RawReadRecord| !r.is_secondary() && !r.is_supplementary();
                    locus_reads[idx]
                        .heads()
                        .iter()
                        .filter(primary)
                        .map(|r| r.qname.clone())
                        .collect()
                });
                if names.insert(held.qname().to_vec()) {
                    locus_reads[idx].push_held(held.clone());
                }
            }
        }
    })
}

/// What the recruit keeps of one fetched record, decided as it is decoded: its place, and the
/// read itself only when it carries both flanks of a locus. A tract's pileup is never held.
struct Parked {
    virtual_offset: VirtualOffset,
    end0: u64,
    hit: Option<(Vec<usize>, HeldRead)>,
}

impl Parked {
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
}

#[cfg(test)]
#[path = "off_target_tests.rs"]
mod tests;
