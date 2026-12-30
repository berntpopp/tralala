//! The spans each locus harvests (its window and its paralogs), and the reads placed in them.

use std::collections::BTreeMap;

use tralala_core::catalog::LocusSpec;
use tralala_core::genotype::{HeldRead, RawReadRecord, ReadBag, TechMode};

use crate::bam::{BamHeader, BamRecord};
use crate::bgzf::VirtualOffset;
use crate::error::IoError;
use crate::harvest::bam_convert::{bam_record_to_held, resolve_bam_contig_id};
use crate::harvest::sink::coalesce_genomic_intervals;
use crate::harvest::source::{
    FetchMode, Fetched, IndexedAlignments, contig_runs, fetch_jobs_in_order,
};
use crate::io_stats::{self, IoSource};

const SHORT_HARVEST_PAD_BP: u64 = 2_500;
const AUTO_HARVEST_PAD_BP: u64 = 5_000;
const REGION_MERGE_GAP_BP: u64 = 4_096;
const CPG_METH_WINDOW_PAD_BP: u64 = 500;

#[derive(Clone, Copy)]
pub(crate) struct TargetSpan {
    pub(crate) locus_idx: usize,
    pub(crate) start0: u64,
    pub(crate) end: u64,
    pub(crate) prefix_max_end: u64,
    pub(crate) is_paralog: bool,
}

fn harvest_pad_bp(locus: &LocusSpec, tech_hint: TechMode) -> u64 {
    match tech_hint {
        TechMode::ShortRead => locus.flank_bp.clamp(1_500, SHORT_HARVEST_PAD_BP),
        TechMode::Auto | TechMode::HiFi | TechMode::Ont | TechMode::Clr => locus
            .flank_bp
            .clamp(SHORT_HARVEST_PAD_BP, AUTO_HARVEST_PAD_BP),
    }
}

pub(super) fn build_contig_target_spans(
    header: &BamHeader,
    loci: &[LocusSpec],
    tech_hint: TechMode,
) -> BTreeMap<usize, Vec<TargetSpan>> {
    let mut by_ref: BTreeMap<usize, Vec<TargetSpan>> = BTreeMap::new();
    for (loc_idx, loc) in loci.iter().enumerate() {
        let pad = harvest_pad_bp(loc, tech_hint);
        if let Some(ref_id) = resolve_bam_contig_id(header, &loc.chrom) {
            let max_len = header.contigs()[ref_id].len;
            by_ref.entry(ref_id).or_default().push(TargetSpan {
                locus_idx: loc_idx,
                start0: loc.start0.saturating_sub(pad),
                end: loc.end.saturating_add(pad).min(max_len).max(loc.start0 + 1),
                prefix_max_end: 0,
                is_paralog: false,
            });
        }
        for par in &loc.paralogs {
            if let Some(p_id) = resolve_bam_contig_id(header, &par.chrom) {
                let max_len = header.contigs()[p_id].len;
                by_ref.entry(p_id).or_default().push(TargetSpan {
                    locus_idx: loc_idx,
                    start0: par.start0.saturating_sub(500),
                    end: par.end.saturating_add(500).min(max_len).max(par.start0 + 1),
                    prefix_max_end: 0,
                    is_paralog: true,
                });
            }
        }
    }
    for spans in by_ref.values_mut() {
        spans.sort_unstable_by_key(|s| (s.start0, s.end, s.locus_idx, s.is_paralog));
        let mut running_max = 0_u64;
        for s in spans {
            running_max = running_max.max(s.end);
            s.prefix_max_end = running_max;
        }
    }
    by_ref
}

pub(super) fn candidate_span_slice(
    spans: &[TargetSpan],
    rec_beg: u64,
    rec_end: u64,
) -> &[TargetSpan] {
    let hi = spans.partition_point(|s| s.start0 < rec_end);
    let lo = spans[..hi].partition_point(|s| s.prefix_max_end <= rec_beg);
    &spans[lo..hi]
}

fn resolve_locus_cpg_meth(rec: &BamRecord, loc: &LocusSpec, is_paralog: bool) -> Option<f32> {
    if is_paralog || rec.mean_cpg_methylation.is_none() {
        return None;
    }
    let win_beg = loc.start0.saturating_sub(CPG_METH_WINDOW_PAD_BP);
    let win_end = loc.end.saturating_add(CPG_METH_WINDOW_PAD_BP);
    let (qb, qe) = RawReadRecord::project_aligned_cigar_to_query(
        i64::from(rec.pos0),
        rec.flag,
        rec.cigar.iter().map(|op| op.raw()),
        rec.seq.len(),
        (win_beg, win_end),
    )?;
    rec.cpg_methylation_in_query_range(qb, qe)
        .map(|(mean_p, _)| mean_p)
}

/// `rec` as each locus whose spans it overlaps holds it, in span order: packed once, the copies
/// sharing its bytes, each with the `CpG` mean of the locus's first such span.
pub(crate) fn place_at_loci(
    rec: &BamRecord,
    spans: &[TargetSpan],
    loci: &[LocusSpec],
) -> Vec<(usize, HeldRead)> {
    let Ok(rec_beg) = u64::try_from(rec.pos0) else {
        return Vec::new();
    };
    let mut hits: Vec<&TargetSpan> = Vec::new();
    for sp in candidate_span_slice(spans, rec_beg, rec.reference_end0()) {
        if sp.end > rec_beg && !hits.iter().any(|h| h.locus_idx == sp.locus_idx) {
            hits.push(sp);
        }
    }
    if hits.is_empty() {
        return Vec::new();
    }
    let cpg = |sp: &&TargetSpan| resolve_locus_cpg_meth(rec, &loci[sp.locus_idx], sp.is_paralog);
    let means: Vec<Option<f32>> = hits.iter().map(cpg).collect();
    let held = bam_record_to_held(rec);
    if let ([sp], [mean]) = (&hits[..], &means[..]) {
        return vec![(sp.locus_idx, held.with_cpg_meth(*mean))];
    }
    let held = held.shared();
    hits.iter()
        .zip(means)
        .map(|(sp, mean)| (sp.locus_idx, held.clone().with_cpg_meth(mean)))
        .collect()
}

/// One fetched record as its loci hold it: packed as it is decoded, so a fetch never holds the
/// whole records, nor any read of the merged gaps between spans.
struct PlacedRead {
    virtual_offset: VirtualOffset,
    end0: u64,
    copies: Vec<(usize, HeldRead)>,
}

impl Fetched for PlacedRead {
    fn virtual_offset(&self) -> VirtualOffset {
        self.virtual_offset
    }
    fn reference_end0(&self) -> u64 {
        self.end0
    }
    fn kept(&self) -> bool {
        !self.copies.is_empty()
    }
}

/// Fetches every locus span, each contig's merged intervals split into runs fetched in parallel
/// and assigned in run order ([`contig_runs`], [`fetch_jobs_in_order`]): equal to one serial
/// fetch per contig, whatever the run split or thread count. The fetch hands each record once
/// (by virtual offset; `CRAM`: by name, flag and start), so a locus holds it once.
pub(super) fn harvest_locus_spans<R: IndexedAlignments + Send>(
    readers: (&mut R, &(impl Fn() -> Result<R, IoError> + Sync)),
    loci: &[LocusSpec],
    effective_tech: TechMode,
    window_bp: u64,
) -> Result<Vec<ReadBag>, IoError> {
    let spans_by_ref = build_contig_target_spans(readers.0.header(), loci, effective_tech);
    io_stats::set_source(IoSource::Locus);
    io_stats::add_intervals(IoSource::Locus, spans_by_ref.values().map(Vec::len).sum());
    let intervals_by_ref: Vec<(usize, Vec<(u64, u64)>)> = spans_by_ref
        .iter()
        .map(|(&ref_id, spans)| (ref_id, spans.iter().map(|s| (s.start0, s.end)).collect()))
        .collect();
    let place_ref = |ref_id: usize, rec: &BamRecord| {
        spans_by_ref
            .get(&ref_id)
            .map_or_else(Vec::new, |spans| place_at_loci(rec, spans, loci))
    };
    if let Some(res) =
        readers
            .0
            .fetch_loci_container_major(&intervals_by_ref, &place_ref, loci.len())
    {
        return res;
    }
    let merged = spans_by_ref.iter().map(|(&ref_id, spans)| {
        let raw_ivs: Vec<(u64, u64)> = spans.iter().map(|s| (s.start0, s.end)).collect();
        (
            ref_id,
            coalesce_genomic_intervals(&raw_ivs, REGION_MERGE_GAP_BP),
        )
    });
    let jobs = contig_runs(merged, window_bp);
    let place = |rec: &BamRecord| {
        let spans = usize::try_from(rec.ref_id)
            .ok()
            .and_then(|id| spans_by_ref.get(&id));
        let copies = match spans {
            Some(spans) if rec.duplex_code() != Some(-1) => place_at_loci(rec, spans, loci),
            _ => Vec::new(),
        };
        PlacedRead {
            virtual_offset: rec.virtual_offset,
            end0: rec.reference_end0(),
            copies,
        }
    };
    let mut locus_reads = vec![ReadBag::default(); loci.len()];
    fetch_jobs_in_order(
        readers,
        (&jobs, &place),
        FetchMode::Full,
        window_bp,
        |_, reads| {
            for (idx, held) in reads.into_iter().flat_map(|r| r.copies) {
                locus_reads[idx].push_held(held);
            }
        },
    )?;
    Ok(locus_reads)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bam::{CigarKind, CigarOp, encode_bam_record};
    use crate::bgzf::VirtualOffset;
    use tralala_core::catalog::parse_trgt_catalog;

    fn decode_with_mm_cigar(
        (pos0, flag): (i32, u16),
        cigar: Vec<CigarOp>,
        seq: Vec<u8>,
        mm: &str,
        ml: &[u8],
    ) -> BamRecord {
        let base = BamRecord {
            ref_id: 0,
            pos0,
            mapq: 60,
            flag,
            next_ref_id: -1,
            next_pos0: -1,
            qname: b"meth_read".to_vec(),
            cigar,
            qual: vec![30; seq.len()],
            seq,
            ..BamRecord::default()
        };
        let mut aux = Vec::new();
        aux.extend_from_slice(b"MMZ");
        aux.extend_from_slice(mm.as_bytes());
        aux.push(0);
        aux.extend_from_slice(b"MLBC");
        aux.extend_from_slice(&u32::try_from(ml.len()).unwrap_or(0).to_le_bytes());
        aux.extend_from_slice(ml);
        let mut raw = Vec::new();
        encode_bam_record(&mut raw, &base, &aux).unwrap();
        let mut dec = BamRecord::default();
        dec.decode_from_block(&raw[4..], VirtualOffset::new(0, 0))
            .unwrap();
        dec
    }

    fn decode_with_mm(pos0: i32, flag: u16, seq: Vec<u8>, mm: &str, ml: &[u8]) -> BamRecord {
        let len = u32::try_from(seq.len()).unwrap_or(0);
        let cigar = vec![CigarOp::new(CigarKind::Match, len).unwrap()];
        decode_with_mm_cigar((pos0, flag), cigar, seq, mm, ml)
    }

    fn fmr1_like_spec() -> LocusSpec {
        parse_trgt_catalog("chrX\t5000\t5030\tID=FMR1;MOTIFS=CGG;STRUC=(CGG)n\n")
            .unwrap()
            .remove(0)
    }

    fn locus_span(is_paralog: bool) -> TargetSpan {
        TargetSpan {
            locus_idx: 0,
            start0: 0,
            end: 10_000,
            prefix_max_end: 10_000,
            is_paralog,
        }
    }

    #[test]
    fn paralog_span_never_falls_back_to_whole_read_methylation() {
        let mut seq = vec![b'A'; 4_000];
        seq[2_010..2_012].copy_from_slice(b"CG");
        seq[2_020..2_022].copy_from_slice(b"CG");
        let rec = decode_with_mm(3_000, 0, seq, "C+m?,0,0;", &[255, 255]);
        assert_eq!(rec.mean_cpg_methylation, Some(1.0));
        let loci = [fmr1_like_spec()];
        let spans = [locus_span(true)];
        let placed = place_at_loci(&rec, &spans, &loci);
        assert_eq!(placed.len(), 1);
        assert_eq!(placed[0].1.decode().cpg_meth, None);
    }

    #[test]
    fn clipped_or_zero_cpg_window_returns_none_not_whole_read_methylation() {
        let loci = [fmr1_like_spec()];
        let spans = [locus_span(false)];
        // Upstream read ending at 3000 misses [4500, 5530) -> projection fails.
        let mut up_seq = vec![b'A'; 1_000];
        up_seq[100..102].copy_from_slice(b"CG");
        let up = decode_with_mm(2_000, 0, up_seq, "C+m?,0;", &[255]);
        assert_eq!(up.mean_cpg_methylation, Some(1.0));
        assert_eq!(
            place_at_loci(&up, &spans, &loci)[0].1.decode().cpg_meth,
            None
        );

        // Downstream read starting at 6000 misses [4500, 5530) -> empty projected window.
        let mut dn_seq = vec![b'A'; 1_000];
        dn_seq[100..102].copy_from_slice(b"CG");
        let dn = decode_with_mm(6_000, 0, dn_seq, "C+m?,0;", &[255]);
        assert_eq!(dn.mean_cpg_methylation, Some(1.0));
        assert_eq!(
            place_at_loci(&dn, &spans, &loci)[0].1.decode().cpg_meth,
            None
        );

        // Spanning read with methylated CpGs in body only (0 CpGs inside [4500, 5530)).
        let mut zero_seq = vec![b'A'; 4_000];
        zero_seq[100..102].copy_from_slice(b"CG");
        zero_seq[3_800..3_802].copy_from_slice(b"CG");
        let zero = decode_with_mm(3_000, 0, zero_seq, "C+m?,0,0;", &[255, 255]);
        assert_eq!(zero.mean_cpg_methylation, Some(1.0));
        assert_eq!(
            place_at_loci(&zero, &spans, &loci)[0].1.decode().cpg_meth,
            None
        );
    }

    #[test]
    fn unmethylated_window_with_methylated_body_returns_zero_on_both_strands() {
        let loci = [fmr1_like_spec()];
        let spans = [locus_span(false)];
        // Read spans 3000..7000; asymmetric body CpGs upstream (3100, 3200 -> 1.0) only,
        // locus window [4500, 5530) CpGs at 5010, 5020 (-> 0.0).
        // On '+' strand, 5'->3' order is [3100, 3200, 5010, 5020] -> [255, 255, 0, 0].
        // On '-' strand, 5'->3' order is [5020, 5010, 3200, 3100] -> [0, 0, 255, 255].
        let mut seq = vec![b'A'; 4_000];
        for off in [100, 200, 2_010, 2_020] {
            seq[off..off + 2].copy_from_slice(b"CG");
        }
        for (flag, ml) in [
            (0_u16, [255_u8, 255, 0, 0]),
            (0x10_u16, [0_u8, 0, 255, 255]),
        ] {
            let rec = decode_with_mm(3_000, flag, seq.clone(), "C+m?,0,0,0,0;", &ml);
            assert!((rec.mean_cpg_methylation.unwrap() - 0.5).abs() < 1e-6);
            let got = place_at_loci(&rec, &spans, &loci)[0].1.decode().cpg_meth;
            assert!(got.is_some_and(|m| m < 1e-6), "flag={flag:#x} got {got:?}");
        }
    }

    #[test]
    fn soft_clipped_disjoint_and_partial_reads_never_project_cpg_meth_onto_clips() {
        let loci = [fmr1_like_spec()];
        let spans = [locus_span(false)];
        let s2500 = CigarOp::new(CigarKind::SoftClip, 2_500).unwrap();
        let m5000 = CigarOp::new(CigarKind::Match, 5_000).unwrap();
        let m1500 = CigarOp::new(CigarKind::Match, 1_500).unwrap();

        // Censored downstream read (2500S 5000M @ 6000) misses [4500, 5530); CpGs in 2500S clip.
        let mut dn_seq = vec![b'A'; 7_500];
        dn_seq[500..502].copy_from_slice(b"CG");
        let dn = decode_with_mm_cigar((6_000, 0), vec![s2500, m5000], dn_seq, "C+m?,0;", &[255]);
        assert_eq!(dn.mean_cpg_methylation, Some(1.0));
        assert_eq!(
            place_at_loci(&dn, &spans, &loci)[0].1.decode().cpg_meth,
            None
        );

        // Censored upstream read (1500M 2500S @ 2000, ends at 3500) misses [4500, 5530); CpGs in 2500S clip.
        let mut up_seq = vec![b'A'; 4_000];
        up_seq[2_000..2_002].copy_from_slice(b"CG");
        let up = decode_with_mm_cigar((2_000, 0), vec![m1500, s2500], up_seq, "C+m?,0;", &[255]);
        assert_eq!(up.mean_cpg_methylation, Some(1.0));
        assert_eq!(
            place_at_loci(&up, &spans, &loci)[0].1.decode().cpg_meth,
            None
        );

        // Partially overlapping read (2500S 5000M @ 5000) has methylated CpG in leading clip and
        // unmethylated CpG in aligned [5000, 5530): must measure ONLY the aligned CpG (0.0).
        let mut part_seq = vec![b'A'; 7_500];
        part_seq[500..502].copy_from_slice(b"CG");
        part_seq[2_600..2_602].copy_from_slice(b"CG");
        let part = decode_with_mm_cigar(
            (5_000, 0),
            vec![s2500, m5000],
            part_seq,
            "C+m?,0,0;",
            &[255, 0],
        );
        let got = place_at_loci(&part, &spans, &loci)[0].1.decode().cpg_meth;
        assert!(got.is_some_and(|m| m < 1e-6), "got {got:?}");
    }
}
