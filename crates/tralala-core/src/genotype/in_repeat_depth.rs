//! In-repeat read-start density `eta` (`"in_repeat_depth"` sub-section of `"sink_gate"`): reads
//! start inside reference repeat tracts at a `GC`-dependent rate relative to their flanks
//! (measured 0.86-1.50 in three 30x genomes), while the expected pure-pair term assumes the
//! flank rate. `gc_bins` multiplies that term by a fixed per-`GC`-bin `eta`.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::catalog::LocusSpec;
use crate::num::usize_to_f64;

/// Whether `eta` applies.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum InRepeatDepthMode {
    /// `eta = 1` everywhere (the default).
    Off,
    /// `eta` of the `GC` bin of the locus's expanding motif's repeat unit.
    GcBins,
}

/// The `"in_repeat_depth"` sub-section of `"sink_gate"`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct InRepeatDepthParams {
    /// `off` (default, output-changing pending a benchmark) or `gc_bins`.
    pub mode: InRepeatDepthMode,
    /// Unit `GC` bin edges (`[0.5, 0.7, 0.85]`), lower-inclusive.
    pub gc_bin_edges: [f64; 3],
    /// `eta` per bin (`[1.35, 1, 1, 1]`): tract/flank start density in HG002, CHM and `NA12878`
    /// was 1.28/1.50/1.28 for `GC` < 0.5; the other bins (0.86-0.99) are within ~1.4 SE of 1.
    pub eta_per_bin: [f64; 4],
}

impl InRepeatDepthParams {
    /// The defaults, `const` for test fixtures.
    pub const DEFAULT: Self = Self {
        mode: InRepeatDepthMode::Off,
        gc_bin_edges: [0.5, 0.7, 0.85],
        eta_per_bin: [1.35, 1.0, 1.0, 1.0],
    };
}

impl Default for InRepeatDepthParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

/// `GC` fraction of a repeat unit.
fn gc(motif: &[u8]) -> f64 {
    let n = motif.iter().filter(|b| matches!(b, b'G' | b'C')).count();
    usize_to_f64(n) / usize_to_f64(motif.len().max(1))
}

/// The `eta` of a locus: that of the `GC` bin of the motif with the most pooled pairs allocated
/// to it (`alloc`; ties: the smallest motif), else of its first canonical motif; `1` when off.
#[must_use]
pub fn locus_eta(
    p: &InRepeatDepthParams,
    canonical_motifs: &[Vec<u8>],
    alloc: &BTreeMap<Vec<u8>, u32>,
) -> f64 {
    if p.mode == InRepeatDepthMode::Off {
        return 1.0;
    }
    let pooled = alloc
        .iter()
        .filter(|&(_, &c)| c > 0)
        .min_by_key(|&(m, &c)| (std::cmp::Reverse(c), m))
        .map(|(m, _)| m);
    pooled
        .or_else(|| canonical_motifs.first())
        .map_or(1.0, |m| {
            let g = gc(m);
            let bin = p.gc_bin_edges.iter().take_while(|&&e| g >= e).count();
            p.eta_per_bin.get(bin).copied().unwrap_or(1.0)
        })
}

/// The pool's clamped capture efficiency and the in-repeat density knob.
pub(crate) type EtaCtx<'a> = (f64, &'a InRepeatDepthParams);

/// A locus's capture efficiency times the in-repeat density of its main pooled motif.
pub(crate) fn scaled_eta(
    (eta, p): EtaCtx<'_>,
    locus: &LocusSpec,
    alloc: &BTreeMap<Vec<u8>, u32>,
) -> f64 {
    eta * locus_eta(p, &locus.canonical_motifs, alloc)
}

#[cfg(test)]
#[path = "in_repeat_depth_tests.rs"]
mod tests;
