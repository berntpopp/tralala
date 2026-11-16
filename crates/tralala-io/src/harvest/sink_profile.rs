//! `TRL_DBG` sink-sweep profile: records decoded per reference sink tract, to find the tracts
//! (and motifs) that dominate the sweep. Off unless `TRL_DBG` is set; never changes output.

use std::collections::BTreeMap;
use std::io::Write;

use crate::bam::{BamHeader, BamRecord};
use crate::harvest::SinkTract;
use crate::harvest::bam_convert::resolve_bam_contig_id;

/// Tracts listed in the profile.
const TOP_TRACTS: usize = 20;

/// Records per sink tract (padded by `pad` bp, as fetched); the rest are rescue-window records.
pub(crate) struct TractTally<'a> {
    sinks: &'a [SinkTract],
    /// Per `BAM` contig: `(padded start, padded end, tract index)` sorted by start.
    by_ref: BTreeMap<usize, Vec<(u64, u64, usize)>>,
    counts: Vec<u64>,
    other: u64,
}

impl<'a> TractTally<'a> {
    /// `None` unless `TRL_DBG` is set.
    pub(crate) fn new(sinks: &'a [SinkTract], header: &BamHeader, pad: u64) -> Option<Self> {
        std::env::var_os("TRL_DBG")?;
        let mut by_ref: BTreeMap<usize, Vec<(u64, u64, usize)>> = BTreeMap::new();
        for (i, t) in sinks.iter().enumerate().filter(|(_, t)| !t.long_read) {
            if let Some(id) = resolve_bam_contig_id(header, &t.chrom) {
                let iv = (t.start0.saturating_sub(pad), t.end.saturating_add(pad), i);
                by_ref.entry(id).or_default().push(iv);
            }
        }
        for v in by_ref.values_mut() {
            v.sort_unstable();
        }
        Some(Self {
            sinks,
            by_ref,
            counts: vec![0; sinks.len()],
            other: 0,
        })
    }

    /// Counts each record in the first padded tract holding its start.
    pub(crate) fn add(&mut self, ref_id: usize, records: &[BamRecord]) {
        let ivs = self.by_ref.get(&ref_id).map_or(&[][..], Vec::as_slice);
        for rec in records {
            let pos = u64::try_from(rec.pos0).unwrap_or(0);
            let hi = ivs.partition_point(|iv| iv.0 <= pos);
            match ivs[..hi].iter().find(|iv| pos < iv.1) {
                Some(iv) => self.counts[iv.2] += 1,
                None => self.other += 1,
            }
        }
    }

    /// One `stderr` line per top tract, per motif, and the totals.
    pub(crate) fn log(&self) {
        let mut err = std::io::stderr().lock();
        let total: u64 = self.counts.iter().sum();
        let _ = writeln!(
            err,
            "tralala: dbg: sink_profile tract_records={total} other_records={}",
            self.other
        );
        let mut order: Vec<usize> = (0..self.counts.len()).collect();
        order.sort_by(|&a, &b| self.counts[b].cmp(&self.counts[a]).then(a.cmp(&b)));
        for &i in order
            .iter()
            .take(TOP_TRACTS)
            .filter(|&&i| self.counts[i] > 0)
        {
            let t = &self.sinks[i];
            let _ = writeln!(
                err,
                "tralala: dbg: sink_profile tract {}:{}-{} motif={} records={}",
                t.chrom,
                t.start0,
                t.end,
                String::from_utf8_lossy(&t.motif),
                self.counts[i]
            );
        }
        let mut by_motif: BTreeMap<&[u8], u64> = BTreeMap::new();
        for (t, &c) in self.sinks.iter().zip(&self.counts) {
            *by_motif.entry(t.motif.as_slice()).or_insert(0) += c;
        }
        for (m, c) in by_motif.into_iter().filter(|&(_, c)| c > 0) {
            let m = String::from_utf8_lossy(m);
            let _ = writeln!(err, "tralala: dbg: sink_profile motif={m} records={c}");
        }
    }
}
