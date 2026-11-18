//! Per-sample in-repeat read-start density `eta` (`"in_repeat_depth"` sub-section of
//! `"sink_gate"`): reads start inside pure tracts at a motif-specific rate relative to their
//! flanks (measured 0.86-1.50 across GC bins and samples), while the expected pure-pair term
//! assumes the flank rate. `eta` is estimated from the sample's own reference sink tracts.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::catalog::LocusSpec;
use crate::num::{u64_to_f64, usize_to_f64};

/// Whether `eta` is estimated.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum InRepeatDepthMode {
    /// `eta = 1` everywhere (the default).
    Off,
    /// Estimated per motif from this sample's sink tracts, shrunk toward its `GC` bin and `1`.
    PerSample,
}

/// The `"in_repeat_depth"` sub-section of `"sink_gate"`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct InRepeatDepthParams {
    /// `off` (default, output-changing pending a benchmark) or `per_sample`.
    pub mode: InRepeatDepthMode,
    /// Flank on each side of a tract whose read starts give the baseline density (`500`; the
    /// sweep fetches 1000 bp around each tract).
    pub flank_bp: u64,
    /// Minimum `MAPQ` of a counted start (`1`: `MAPQ` 0 reads in a tract are other tracts' pairs).
    pub min_mapq: u8,
    /// Pseudo-count, in expected starts, shrinking a motif toward its `GC` bin and a bin toward
    /// `1` (`100`: a 30x sample gives ~0.2 starts/bp, so ~500 bp of tract weighs as much).
    pub prior_starts: f64,
    /// Shortest estimating tract (`30` bp).
    pub min_tract_bp: u64,
    /// Longest estimating tract (`120` bp): shorter than a read, so a read truly starting
    /// inside runs out into the flank and is not pool-pure. Keep it below read length.
    pub max_tract_bp: u64,
    /// Tracts within this many bp of a catalogue locus do not estimate (`1000`: at least an
    /// insert f99, so the locus's own pairs stay out). ponytail: fixed, not the sample's f99.
    pub locus_exclusion_bp: u64,
    /// Reads with at least this many soft-clipped bp do not count (`20`), in tracts and flanks
    /// alike: an expansion's error-laden reads parked in a sink tract are clipped there.
    pub soft_clip_exclude_bp: u32,
    /// Lower clamp of `eta` (`0.5`).
    pub min_eta: f64,
    /// Upper clamp of `eta` (`2.0`).
    pub max_eta: f64,
    /// Motif `GC` bin edges (`[0.5, 0.7, 0.85]`): the fallback pool of a motif with few tracts.
    pub gc_bin_edges: [f64; 3],
}

impl InRepeatDepthParams {
    /// The defaults, `const` for test fixtures.
    pub const DEFAULT: Self = Self {
        mode: InRepeatDepthMode::Off,
        flank_bp: 500,
        min_mapq: 1,
        prior_starts: 100.0,
        min_tract_bp: 30,
        max_tract_bp: 120,
        locus_exclusion_bp: 1_000,
        soft_clip_exclude_bp: 20,
        min_eta: 0.5,
        max_eta: 2.0,
        gc_bin_edges: [0.5, 0.7, 0.85],
    };
}

impl Default for InRepeatDepthParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

/// Read starts inside tracts and in their flanks, and the bp each covers.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct StartTally {
    /// Tracts summed.
    pub tracts: u64,
    /// Starts inside the tracts.
    pub in_starts: u64,
    /// Starts in the flanks.
    pub flank_starts: u64,
    /// Tract bp.
    pub tract_bp: u64,
    /// Flank bp.
    pub flank_bp: u64,
}

impl StartTally {
    /// Adds `o` to `self`.
    pub const fn add(&mut self, o: &Self) {
        self.tracts += o.tracts;
        self.in_starts += o.in_starts;
        self.flank_starts += o.flank_starts;
        self.tract_bp += o.tract_bp;
        self.flank_bp += o.flank_bp;
    }

    /// Starts expected inside the tracts at the flank density.
    fn expected_in(&self) -> f64 {
        if self.flank_bp == 0 {
            return 0.0;
        }
        u64_to_f64(self.flank_starts) * u64_to_f64(self.tract_bp) / u64_to_f64(self.flank_bp)
    }

    /// Observed over expected starts (`None` with nothing expected).
    #[must_use]
    pub fn raw_eta(&self) -> Option<f64> {
        let e = self.expected_in();
        (e > 0.0).then(|| u64_to_f64(self.in_starts) / e)
    }

    /// `(starts + prior * mean) / (expected + prior)`, clamped.
    fn shrunk(&self, mean: f64, p: &InRepeatDepthParams) -> f64 {
        let a = p.prior_starts.max(0.0);
        let den = self.expected_in() + a;
        let eta = if den > 0.0 {
            (u64_to_f64(self.in_starts) + a * mean) / den
        } else {
            mean
        };
        eta.clamp(p.min_eta, p.max_eta)
    }
}

/// One estimate (a motif `motif:<m>` or a `GC` bin `gc:<lo>-<hi>`), for the `TSV` report.
#[derive(Debug, Clone, PartialEq)]
pub struct EtaRow {
    /// `motif:<m>` or `gc:<lo>-<hi>`.
    pub class: String,
    /// Unshrunk `eta` (`None`: no flank starts).
    pub eta_raw: Option<f64>,
    /// The `eta` used.
    pub eta_shrunk: f64,
    /// Evidence behind it.
    pub tally: StartTally,
}

/// `GC` fraction of a motif.
fn gc(motif: &[u8]) -> f64 {
    let n = motif.iter().filter(|b| matches!(b, b'G' | b'C')).count();
    usize_to_f64(n) / usize_to_f64(motif.len().max(1))
}

fn gc_bin(motif: &[u8], edges: &[f64; 3]) -> usize {
    let g = gc(motif);
    edges.iter().take_while(|&&e| g >= e).count()
}

fn bin_label(b: usize, edges: &[f64; 3]) -> String {
    let lo = if b == 0 { 0.0 } else { edges[b - 1] };
    let hi = edges.get(b).copied().unwrap_or(1.0);
    format!("gc:{lo:.2}-{hi:.2}")
}

/// Per-motif `eta`: each `GC` bin's pooled tally shrunk toward `1`, then each motif's shrunk
/// toward its bin. Rows: the bins with tracts, then the motifs.
#[must_use]
pub fn estimate_eta(
    by_motif: &BTreeMap<Vec<u8>, StartTally>,
    p: &InRepeatDepthParams,
) -> (BTreeMap<Vec<u8>, f64>, Vec<EtaRow>) {
    let mut bins = [StartTally::default(); 4];
    for (m, t) in by_motif {
        bins[gc_bin(m, &p.gc_bin_edges)].add(t);
    }
    let bin_eta = bins.map(|t| t.shrunk(1.0, p));
    let mut rows: Vec<EtaRow> = (0..4)
        .filter(|&b| bins[b].tracts > 0)
        .map(|b| EtaRow {
            class: bin_label(b, &p.gc_bin_edges),
            eta_raw: bins[b].raw_eta(),
            eta_shrunk: bin_eta[b],
            tally: bins[b],
        })
        .collect();
    let mut etas = BTreeMap::new();
    for (m, t) in by_motif {
        let eta = t.shrunk(bin_eta[gc_bin(m, &p.gc_bin_edges)], p);
        etas.insert(m.clone(), eta);
        rows.push(EtaRow {
            class: format!("motif:{}", String::from_utf8_lossy(m)),
            eta_raw: t.raw_eta(),
            eta_shrunk: eta,
            tally: *t,
        });
    }
    (etas, rows)
}

/// The `eta` of a locus: that of the motif with the most pooled pairs allocated to it
/// (`alloc`; ties: the smallest motif), else its first canonical motif's; `1` when unestimated.
#[must_use]
pub fn locus_eta(
    etas: &BTreeMap<Vec<u8>, f64>,
    canonical_motifs: &[Vec<u8>],
    alloc: &BTreeMap<Vec<u8>, u32>,
) -> f64 {
    let pooled = alloc
        .iter()
        .filter(|&(_, &c)| c > 0)
        .min_by_key(|&(m, &c)| (std::cmp::Reverse(c), m))
        .map(|(m, _)| m);
    pooled
        .or_else(|| canonical_motifs.first())
        .and_then(|m| etas.get(m))
        .copied()
        .unwrap_or(1.0)
}

/// The pool's clamped capture efficiency and its per-motif in-repeat densities.
pub(crate) type EtaCtx<'a> = (f64, &'a BTreeMap<Vec<u8>, f64>);

/// A locus's capture efficiency times the in-repeat density of its main pooled motif.
pub(crate) fn scaled_eta(
    (eta, irr): EtaCtx<'_>,
    locus: &LocusSpec,
    alloc: &BTreeMap<Vec<u8>, u32>,
) -> f64 {
    eta * locus_eta(irr, &locus.canonical_motifs, alloc)
}

#[cfg(test)]
#[path = "in_repeat_depth_tests.rs"]
mod tests;
