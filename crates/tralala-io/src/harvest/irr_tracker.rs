//! The bounded pure-pair tracker of the sink sweep (moved out of `sink.rs`).

use std::collections::BTreeMap;

use rustc_hash::FxHashMap;

use super::{CatalogMotifTable, insert_bounded_pending};
use crate::bam::BamRecord;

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

    /// `pur` is the [`irr_read_purity`](super::irr_read_purity) of `rec`, precomputed so batches can score in parallel.
    /// A pair counts when both mates reach `pure_irr.min_purity` on one `pair_motif`.
    pub(crate) fn ingest_bam_record(
        &mut self,
        rec: &BamRecord,
        pur: Option<(&'a [u8], f64)>,
        table: &'a CatalogMotifTable,
    ) {
        if let Some((motif, _)) = pur.filter(|&(_, p)| p >= table.pure_irr.min_purity) {
            self.ingest_pure(&rec.qname, rec.flag & 0xC0, motif, table);
        }
    }

    /// A pure read (purity at least `pure_irr.min_purity` on `motif`).
    pub(crate) fn ingest_pure(
        &mut self,
        qname: &[u8],
        mate_bit: u16,
        motif: &'a [u8],
        table: &'a CatalogMotifTable,
    ) {
        if let Some(prev) = self.pending.remove(qname)
            && prev.mate_bit != mate_bit
            && let Some(motif) = table.pair_motif(prev.motif, motif)
        {
            match &mut self.pair_qnames {
                Some(q) => q.push((qname.to_vec(), motif)),
                None => *self.counts.entry(motif).or_insert(0) += 1,
            }
            return;
        }
        insert_bounded_pending(
            &mut self.pending,
            qname.to_vec(),
            BufferedIrrRead { mate_bit, motif },
        );
    }

    /// Drops `qname`'s pending pure mate: its pair is routed to a locus ([`super::junction`]).
    pub(crate) fn forget(&mut self, qname: &[u8]) {
        self.pending.remove(qname);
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
