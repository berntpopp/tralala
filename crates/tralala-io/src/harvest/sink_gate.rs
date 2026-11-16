//! `auto` sink-sweep gate: sweep the reference sink tracts only when some locus's own reads
//! show an allele the local reads may not resolve (no extra I/O: locus reads only).

use std::io::Write;

use rayon::prelude::*;
use tralala_core::catalog::LocusSpec;
use tralala_core::genotype::RawReadRecord;
use tralala_core::genotype::sink_gate::{SinkGateParams, SinkSweepMode, locus_irr_purity};
use tralala_core::num::u32_to_f64;

use crate::harvest::sink::{
    CatalogMotifTable, best_catalog_motif_purity, compile_catalog_motif_table,
};

/// Long-allele evidence counted at one locus.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub(crate) struct GateEvidence {
    /// Reads, or soft clips, pure repeat of the locus motifs.
    pub(crate) repeat_reads: u32,
    /// Anchors near the repeat whose mate is unmapped, on another contig or far away.
    pub(crate) away_mates: u32,
    /// Anchors near the repeat.
    pub(crate) anchors: u32,
}

impl GateEvidence {
    pub(crate) fn fires(self, p: &SinkGateParams) -> bool {
        self.repeat_reads >= p.min_evidence_reads
            || (self.away_mates >= p.min_away_mates
                && u32_to_f64(self.away_mates) >= p.min_away_fraction * u32_to_f64(self.anchors))
    }
}

/// Scores a sequence: the harvest's catalog `IRR` purity, or the genotyper's locus `IRR` purity
/// (degenerate motifs), whichever reaches `min_purity`.
fn is_repeat(seq: &[u8], scorers: &Scorers<'_>, p: &SinkGateParams) -> bool {
    best_catalog_motif_purity(seq, &scorers.0).is_some_and(|(_, pur)| pur >= p.min_purity)
        || (scorers.1)(seq) >= p.min_purity
}

type Scorers<'a> = (CatalogMotifTable, Box<dyn Fn(&[u8]) -> f64 + 'a>);

/// Whole read or either soft clip (at least `min_clip_bp`) pure repeat of the locus motifs.
fn has_repeat_piece(r: &RawReadRecord, scorers: &Scorers<'_>, p: &SinkGateParams) -> bool {
    let n = r.seq.len();
    let lead = usize::try_from(r.lead_soft_clip).unwrap_or(0).min(n);
    let trail = usize::try_from(r.trail_soft_clip).unwrap_or(0).min(n);
    let min_clip = usize::try_from(p.min_clip_bp).unwrap_or(usize::MAX);
    is_repeat(&r.seq, scorers, p)
        || (lead >= min_clip && is_repeat(&r.seq[..lead], scorers, p))
        || (trail >= min_clip && is_repeat(&r.seq[n - trail..], scorers, p))
}

fn mate_is_away(r: &RawReadRecord, p: &SinkGateParams) -> bool {
    r.is_mate_unmapped()
        || r.next_ref_id != r.ref_id
        || (r.next_pos0 - r.pos0).abs() > p.away_min_distance_bp
}

/// Evidence of one locus from its harvested reads (primary, non-`QC`-fail only).
pub(crate) fn locus_evidence(
    loc: &LocusSpec,
    bag: &[RawReadRecord],
    p: &SinkGateParams,
) -> GateEvidence {
    let table = compile_catalog_motif_table(std::slice::from_ref(loc));
    let scorers: Scorers<'_> = (table, Box::new(locus_irr_purity(loc)));
    let beg = i64::try_from(loc.start0).unwrap_or(i64::MAX) - p.anchor_window_bp;
    let end = i64::try_from(loc.end)
        .unwrap_or(i64::MAX)
        .saturating_add(p.anchor_window_bp);
    let mut ev = GateEvidence::default();
    for r in bag {
        // Near the repeat only: the harvest pad's other repeats and paralog copies say nothing.
        let near = r.end0 >= beg && r.pos0 <= end;
        if !near || r.is_secondary() || r.is_supplementary() || r.is_qc_fail() {
            continue;
        }
        if has_repeat_piece(r, &scorers, p) {
            ev.repeat_reads += 1;
        }
        if r.is_paired() && !r.is_unmapped() && r.mapq >= 10 {
            ev.anchors += 1;
            ev.away_mates += u32::from(mate_is_away(r, p));
        }
    }
    ev
}

/// Whether the sink sweep runs: `always`, `never`, or `auto` when any locus fires. With
/// `TRL_DBG` set, one `stderr` line per firing locus and one for the decision.
pub(crate) fn sweep_wanted(
    loci: &[LocusSpec],
    locus_reads: &[Vec<RawReadRecord>],
    p: &SinkGateParams,
) -> bool {
    match p.mode {
        SinkSweepMode::Always => return true,
        SinkSweepMode::Never => return false,
        SinkSweepMode::Auto => {}
    }
    let evidence: Vec<GateEvidence> = loci
        .par_iter()
        .zip(locus_reads)
        .map(|(loc, bag)| locus_evidence(loc, bag, p))
        .collect();
    let fired = evidence.iter().filter(|e| e.fires(p)).count();
    if std::env::var_os("TRL_DBG").is_some() {
        let mut err = std::io::stderr().lock();
        for (loc, e) in loci.iter().zip(&evidence).filter(|(_, e)| e.fires(p)) {
            let _ = writeln!(
                err,
                "tralala: dbg: sink_gate fire locus={} repeat_reads={} away_mates={}/{}",
                loc.id, e.repeat_reads, e.away_mates, e.anchors
            );
        }
        let verdict = if fired > 0 { "sweep" } else { "skip" };
        let _ = writeln!(
            err,
            "tralala: dbg: sink_gate auto fired={fired}/{} {verdict}",
            loci.len()
        );
    }
    fired > 0
}

#[cfg(test)]
#[path = "sink_gate_tests.rs"]
mod tests;
