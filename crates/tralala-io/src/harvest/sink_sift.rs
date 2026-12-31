//! Record sifting and reusable unplaced-tail record batches for sink sweeps.

use std::collections::BTreeMap;

use crate::bam::BamRecord;
use crate::bgzf::VirtualOffset;
use crate::harvest::source::Fetched;

use super::{CatalogMotifTable, RescuePlan, irr_read_purity, rescue_guard};

/// What the sweep keeps of one record, decided as it is decoded ([`sift`]): a
/// pileup's records are never held whole, only wanted mates are.
pub(super) struct SweepRec<'a> {
    pub(super) virtual_offset: VirtualOffset,
    pub(super) pos0: i32,
    pub(super) end0: u64,
    /// Held even when unused (the `TRL_DBG` window profile counts every record).
    pub(super) profiled: bool,
    pub(super) kind: SweepKind<'a>,
}

pub(super) enum SweepKind<'a> {
    /// Unused by the sweep.
    Skip,
    /// A pure read the `IRR` tracker takes.
    Pure {
        qname: Box<[u8]>,
        mate_bit: u16,
        motif: &'a [u8],
    },
    /// A pure-scoring read holding a locus junction ([`super::JunctionFlanks::locus_of`]), whole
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
pub(super) type IrrSpans = BTreeMap<usize, Vec<(u64, u64)>>;

/// A read's best catalogue motif and its purity ([`irr_read_purity`]).
pub(super) type Purity<'a> = Option<(&'a [u8], f64)>;

/// `rec` as [`super::SinkSweepState::ingest_bam_record`] would use it: read-only, so the reader threads
/// sift in parallel and in-order ingest stays thread-count invariant.
pub(super) fn sift<'a>(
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

/// Reusable batch of [`BamRecord`] slots: copies incoming records into existing slot buffers
/// instead of allocating/dropping per-record `Vec`s each batch.
pub(super) struct RecordBatch {
    slots: Vec<BamRecord>,
    len: usize,
    bases: usize,
}

impl RecordBatch {
    pub(super) fn with_capacity(cap: usize) -> Self {
        Self {
            slots: Vec::with_capacity(cap),
            len: 0,
            bases: 0,
        }
    }

    pub(super) fn push_copy(&mut self, src: &BamRecord) {
        self.bases += src.seq.len();
        if self.len == self.slots.len() {
            self.slots.push(src.clone());
        } else {
            copy_bam_record(src, &mut self.slots[self.len]);
        }
        self.len += 1;
    }

    pub(super) fn as_slice(&self) -> &[BamRecord] {
        &self.slots[..self.len]
    }
    pub(super) const fn len(&self) -> usize {
        self.len
    }
    pub(super) const fn is_empty(&self) -> bool {
        self.len == 0
    }
    pub(super) const fn bases(&self) -> usize {
        self.bases
    }
    pub(super) fn clear(&mut self) {
        (self.len, self.bases) = (0, 0);
    }
}

fn copy_bam_record(src: &BamRecord, dst: &mut BamRecord) {
    let BamRecord {
        virtual_offset,
        ref_id,
        pos0,
        mapq,
        flag,
        next_ref_id,
        next_pos0,
        tlen,
        qname,
        cigar,
        seq,
        qual,
        hp,
        ps,
        rq,
        has_sa,
        nm,
        dx,
        mean_cpg_methylation,
        cpg_sites,
    } = src;
    (dst.virtual_offset, dst.ref_id, dst.pos0, dst.mapq, dst.flag) =
        (*virtual_offset, *ref_id, *pos0, *mapq, *flag);
    (dst.next_ref_id, dst.next_pos0, dst.tlen) = (*next_ref_id, *next_pos0, *tlen);
    (
        dst.hp,
        dst.ps,
        dst.rq,
        dst.has_sa,
        dst.nm,
        dst.dx,
        dst.mean_cpg_methylation,
    ) = (*hp, *ps, *rq, *has_sa, *nm, *dx, *mean_cpg_methylation);
    dst.qname.clear();
    dst.qname.extend_from_slice(qname);
    dst.cigar.clear();
    dst.cigar.extend_from_slice(cigar);
    dst.seq.clear();
    dst.seq.extend_from_slice(seq);
    dst.qual.clear();
    dst.qual.extend_from_slice(qual);
    dst.cpg_sites.clear();
    dst.cpg_sites.extend_from_slice(cpg_sites);
}

#[cfg(test)]
mod record_batch_tests {
    use super::*;
    use crate::bam::{CigarKind, CigarOp};
    use crate::error::IoError;

    #[test]
    fn record_batch_reuses_slots_and_preserves_every_field() -> Result<(), IoError> {
        let mut batch = RecordBatch::with_capacity(2);
        let r1 = BamRecord {
            virtual_offset: VirtualOffset(42),
            ref_id: -1,
            pos0: -1,
            flag: 0x4D,
            next_ref_id: 2,
            next_pos0: 100,
            tlen: 250,
            qname: b"read_one".to_vec(),
            cigar: vec![CigarOp::new(CigarKind::Match, 10)?],
            seq: b"CAGCAGCAGC".to_vec(),
            qual: vec![37; 10],
            hp: Some(1),
            rq: Some(0.99),
            has_sa: true,
            nm: Some(2),
            dx: Some(-1),
            mean_cpg_methylation: Some(0.5),
            cpg_sites: vec![(1, 200)],
            ..BamRecord::default()
        };
        let r2 = BamRecord {
            virtual_offset: VirtualOffset(99),
            ref_id: -1,
            pos0: -1,
            flag: 0x8D,
            qname: b"r2".to_vec(),
            seq: b"AAAA".to_vec(),
            ..BamRecord::default()
        };
        batch.push_copy(&r1);
        let (ptr_q, ptr_s) = (
            batch.as_slice()[0].qname.as_ptr(),
            batch.as_slice()[0].seq.as_ptr(),
        );
        batch.clear();
        batch.push_copy(&r2);
        assert_eq!(batch.as_slice(), std::slice::from_ref(&r2));
        assert_eq!(batch.as_slice()[0].qname.as_ptr(), ptr_q);
        assert_eq!(batch.as_slice()[0].seq.as_ptr(), ptr_s);
        batch.clear();
        batch.push_copy(&r1);
        assert_eq!(batch.as_slice(), std::slice::from_ref(&r1));
        Ok(())
    }
}
