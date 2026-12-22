//! The bounded pure-pair tracker of the sink sweep (moved out of `sink.rs`).

use std::collections::BTreeMap;

use super::CatalogMotifTable;
use crate::bam::BamRecord;
use crate::harvest::pending::{PassAt, PendingMates};

/// A pending pure read keeps only its mate bit and best motif: a pair needs nothing else.
struct BufferedIrrRead<'a> {
    mate_bit: u16,
    motif: &'a [u8],
    at_locus: bool,
}

/// Bounded streaming `IRR` mate reconciler shared by indexed sink sweeps and unindexed `BAM` streams.
///
/// Pure pairs are tallied per motif as they meet, so the indexed sweep's memory stays bounded
/// by the pending map however many satellite pairs a sample holds (`HSat2/3`: tens of millions).
/// Only a pair with a mate at a locus keeps its qname: whether it counts here is settled once
/// the locus bags are complete ([`super::local_pairs::kept_pairs`]).
#[derive(Default)]
pub(crate) struct PendingIrrTracker<'a> {
    pending: PendingMates<BufferedIrrRead<'a>>,
    counts: BTreeMap<&'a [u8], u32>,
    /// Pairs with a mate `at_locus`, uncounted until [`Self::into_counts`].
    locus_pairs: Vec<(Vec<u8>, &'a [u8])>,
}

impl<'a> PendingIrrTracker<'a> {
    /// `pur` is the [`irr_read_purity`](super::irr_read_purity) of `rec`, precomputed so batches can score in parallel.
    /// A pair counts when both mates reach `pure_irr.min_purity` on one `pair_motif`; `at_locus`:
    /// some locus holds or wants `rec`; `pass` is where a sorted pass over the file meets it.
    pub(crate) fn ingest_bam_record(
        &mut self,
        rec: &BamRecord,
        pur: Option<(&'a [u8], f64)>,
        table: &'a CatalogMotifTable,
        (at_locus, pass): (bool, Option<PassAt>),
    ) {
        if let Some((motif, _)) = pur.filter(|&(_, p)| p >= table.pure_irr.min_purity) {
            let read = BufferedIrrRead {
                mate_bit: rec.flag & 0xC0,
                motif,
                at_locus,
            };
            self.ingest(&rec.qname, read, table, pass);
        }
    }

    /// A pure read (purity at least `pure_irr.min_purity` on `motif`) of no locus.
    pub(crate) fn ingest_pure(
        &mut self,
        qname: &[u8],
        mate_bit: u16,
        motif: &'a [u8],
        table: &'a CatalogMotifTable,
    ) {
        let read = BufferedIrrRead {
            mate_bit,
            motif,
            at_locus: false,
        };
        self.ingest(qname, read, table, None);
    }

    fn ingest(
        &mut self,
        qname: &[u8],
        read: BufferedIrrRead<'a>,
        table: &'a CatalogMotifTable,
        pass: Option<PassAt>,
    ) {
        if let Some(prev) = self.pending.remove(qname)
            && prev.mate_bit != read.mate_bit
            && let Some(motif) = table.pair_motif(prev.motif, read.motif)
        {
            if prev.at_locus || read.at_locus {
                self.locus_pairs.push((qname.to_vec(), motif));
            } else {
                *self.counts.entry(motif).or_insert(0) += 1;
            }
            return;
        }
        self.pending.insert(qname, pass, read);
    }

    /// Drops `qname`'s pending pure mate: its pair is routed to a locus ([`super::junction`]).
    pub(crate) fn forget(&mut self, qname: &[u8]) {
        self.pending.remove(qname);
    }

    /// Reads given up at the pending bound.
    pub(crate) const fn evicted(&self) -> u64 {
        self.pending.evicted()
    }

    /// The names of the pairs with a mate at a locus.
    pub(crate) fn locus_pair_names(&self) -> impl Iterator<Item = &[u8]> {
        self.locus_pairs.iter().map(|(q, _)| q.as_slice())
    }

    /// Pure-pair counts by motif, leaving out pairs at a locus whose qname `drop_qname` takes.
    pub(crate) fn into_counts(self, drop_qname: impl Fn(&[u8]) -> bool) -> BTreeMap<Vec<u8>, u32> {
        let mut counts = self.counts;
        for (qname, motif) in self.locus_pairs {
            if !drop_qname(&qname) {
                *counts.entry(motif).or_insert(0) += 1;
            }
        }
        counts.into_iter().map(|(m, c)| (m.to_vec(), c)).collect()
    }
}
