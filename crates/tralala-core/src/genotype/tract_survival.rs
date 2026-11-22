//! Per-sample survival of `GC`-rich fragments (ws-36, `"gc_dropout": {"sample_tract"}`).
//!
//! `gc_dropout.tract_efficiency` is one constant for every sample, yet native libraries keep
//! `GC`-rich fragments (sim poolccg: `0.70` oversizes `CCG` loci) and real libraries differ. The
//! sample's own fragments near the `GC`-rich reference sink tracts measure it: in each
//! window around a tract, its fragments whose reference `GC` reaches `high_gc` against those its
//! fragments below `low_gc` predict at the ratio of high- to low-`GC` placements of the sample's
//! fragment lengths over the part of the window its fragments cover. Comparing within a window cancels
//! its depth, so a capture library's off-target windows or a simulated cell without reads there
//! add nothing rather than bias it.

use serde::{Deserialize, Serialize};

use crate::genotype::gc_dropout::GcDropoutParams;
use crate::num::{u32_to_f64, u64_to_f64};

/// The `"gc_dropout": {"sample_tract"}` JSON section.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct SampleTractParams {
    /// Replace the top `tract_efficiency` knot by the sample's estimate at `WGS` loci
    /// (`true`: user decision 2026-11-22; ws-36b gcreal219 realistic arm C9 +2 / FRA2A +6 /
    /// FMR1 +4.5 on 96c16e7). Indexed short-read `BAM`/`CRAM` with sinks only; capture and
    /// amplicon loci, or too little evidence (`min_information`), keep the constant.
    pub enabled: bool,
    /// Least motif `GC` of a reference sink tract whose windows are measured (`0.85`: the
    /// `CCG`/`GGGGCC`/`CCCCGG`-class tracts, 827 of the bundled hg38 sinks).
    pub min_tract_gc: f64,
    /// Window around each tract, each side (`1000` bp: the sink sweep's own pad, so the
    /// fetched blocks are those the sweep already reads).
    pub window_pad_bp: u64,
    /// Least mapping quality of a counted fragment (`20`, as the fragment-`GC` curves of
    /// `fraggc.py` that fitted the sim's `gcbias` hg002/chm curves).
    pub min_mapq: u8,
    /// Longest counted fragment (`1000` bp, as `fraggc.py`).
    pub max_fragment_bp: u32,
    /// Fragment `GC` the survival is measured at (`0.85`: the highest 0.05 bin real 30x WGS
    /// fills near the hg38 `GC`-rich sinks, 264 (HG002) and 406 (CHM1/CHM13) fragments; the 0.90
    /// bin holds 32/62). Applied as the `GC` 1.0 knot: a tract's own fragments are `GC`-richer.
    pub high_gc: f64,
    /// Fragment `GC` below which a fragment is the full-survival reference; fragments and
    /// placements from it to `high_gc` are left out (`0.6`, ws-36c: where the sim's real-survival
    /// curve `[0.6, 1], [0.85, 0.82]` (N140) starts to lose). With all of them as reference
    /// (`low_gc = high_gc`, ws-36b) the fit read 0.82 / 0.894: in the sink windows 92 % of the
    /// placements below 0.85 lie at 0.6-0.85, where that curve keeps 0.894, so sim gaarep (truth
    /// 0.82) read 0.88 (260 `BAM` sweeps; 0.87 on 52 sweeps of the manifests' true fragments).
    /// Fitting a linear loss ramp through 0.6-0.85 instead (0992109) let that band decide the
    /// top: information 191 -> 732, sim gaaslope - gaarep -0.003 (truth ~-0.03), HG002 1.00,
    /// CHM 0.68.
    pub low_gc: f64,
    /// Pseudo-fragments of the prior (the top `tract_efficiency` knot):
    /// `(I * s_mle + a * prior) / (I + a)` with `I` the information of the fit (`0`, no
    /// shrinkage: user decision 2026-11-22; ws-36b gcreal219 realistic arm C9 +2 / FRA2A +6 /
    /// FMR1 +4.5 on 96c16e7, where `50` left C9 +5.5 / FRA2A +13.5 / FMR1 +12).
    pub prior_fragments: f64,
    /// Least information `I = sum q (1 - q)` over the fragments (`q`: a fragment's high-`GC`
    /// placement share at its length) for an estimate (`20`, a fifth of the 30x sim's, so the
    /// ReSeq2 tune cells without reads at the sinks (`I` 0-5) keep the constant).
    pub min_information: f64,
    /// Largest survival the fit may return (`4`: the `tract_efficiency` validation cap).
    pub max_survival: f64,
}

impl Default for SampleTractParams {
    fn default() -> Self {
        Self {
            enabled: true,
            min_tract_gc: 0.85,
            window_pad_bp: 1_000,
            min_mapq: 20,
            max_fragment_bp: 1_000,
            high_gc: 0.85,
            low_gc: 0.6,
            prior_fragments: 0.0,
            min_information: 20.0,
            max_survival: 4.0,
        }
    }
}

impl SampleTractParams {
    /// Validation rules (`GcDropoutParams::rules`).
    pub(super) fn rules(&self) -> [(&'static str, bool); 4] {
        [
            (
                "gc_dropout.sample_tract: low_gc in [0, high_gc]",
                (0.0..=self.high_gc).contains(&self.low_gc),
            ),
            (
                "gc_dropout.sample_tract: min_tract_gc and high_gc in [0, 1]",
                (0.0..=1.0).contains(&self.min_tract_gc) && (0.0..=1.0).contains(&self.high_gc),
            ),
            (
                "gc_dropout.sample_tract: max_fragment_bp >= 1 and max_survival > 0",
                self.max_fragment_bp >= 1 && self.max_survival > 0.0,
            ),
            (
                "gc_dropout.sample_tract: prior_fragments and min_information >= 0",
                self.prior_fragments >= 0.0 && self.min_information >= 0.0,
            ),
        ]
    }

    /// `Some(is high GC)` of a fragment or placement of `gc`, `None` between `low_gc` and
    /// `high_gc` (left out).
    #[must_use]
    pub fn gc_class(&self, gc: f64) -> Option<bool> {
        (gc >= self.high_gc || gc < self.low_gc).then_some(gc >= self.high_gc)
    }
}

/// One measured reference window: its sequence, the tracts inside it (fragments overlapping
/// one are skipped: the sample's tract length is not the reference's) and its fragments.
#[derive(Debug, Clone, Default)]
pub struct FragWindow {
    /// 0-based start of `seq` on its contig.
    pub start0: u64,
    /// Uppercase reference sequence of the window.
    pub seq: Vec<u8>,
    /// Half-open tract intervals inside the window.
    pub tracts: Vec<(u64, u64)>,
    /// Counted fragments `(start0, length)`.
    pub frags: Vec<(u64, u32)>,
}

/// Fragments of the windows, each with its high-`GC` placement share at its own length.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct FragGcTally {
    /// Windows holding a counted fragment.
    pub windows: usize,
    /// Counted fragments `(is high GC, q)`: `q` the high share of the placements of its
    /// length over the covered span of its window, `0 < q < 1` (others carry no information).
    pub fragments: Vec<(bool, f64)>,
}

impl FragGcTally {
    /// Fragments at `GC >= high_gc`.
    #[must_use]
    pub fn observed(&self) -> usize {
        self.fragments.iter().filter(|f| f.0).count()
    }

    /// Fragments at `GC >= high_gc` a library keeping every fragment would hold (`sum q`).
    #[must_use]
    pub fn expected(&self) -> f64 {
        self.fragments.iter().map(|f| f.1).sum()
    }

    /// Fisher information of the survival at 1 (`sum q (1 - q)`).
    #[must_use]
    pub fn information(&self) -> f64 {
        self.fragments.iter().map(|f| f.1 * (1.0 - f.1)).sum()
    }

    /// Maximum-likelihood survival `s` in `(0, max_survival]`: a fragment is high-`GC` with
    /// odds `s q / (1 - q)`. The score `sum y / s - q / (s q + 1 - q)` falls in `s`, so
    /// bisection to float resolution finds its root.
    #[must_use]
    pub fn mle(&self, p: &SampleTractParams) -> f64 {
        let hits = crate::num::usize_to_f64(self.observed());
        let score = |s: f64| -> f64 {
            let expect: f64 = self
                .fragments
                .iter()
                .map(|f| f.1 / s.mul_add(f.1, 1.0 - f.1))
                .sum();
            hits / s - expect
        };
        let (mut lo, mut hi) = (0.0_f64, p.max_survival);
        loop {
            let m = f64::midpoint(lo, hi);
            if m <= lo || m >= hi {
                return hi;
            }
            if score(m) > 0.0 { lo = m } else { hi = m }
        }
    }

    /// Survival shrunk toward `prior`, `(I * s_mle + a * prior) / (I + a)`; `None` below
    /// `min_information` or without information (`0 / 0` at `min_information` `0`).
    #[must_use]
    pub fn survival(&self, prior: f64, p: &SampleTractParams) -> Option<f64> {
        let i = self.information();
        (i > 0.0 && i >= p.min_information)
            .then(|| p.prior_fragments.mul_add(prior, i * self.mle(p)) / (i + p.prior_fragments))
    }
}

/// Prefix sums of `GC` and of unusable (`N` or tract) positions of a window.
fn prefixes(w: &FragWindow) -> (Vec<u32>, Vec<u32>) {
    let n = w.seq.len();
    let (mut gc, mut bad) = (vec![0_u32; n + 1], vec![0_u32; n + 1]);
    for (i, &b) in w.seq.iter().enumerate() {
        let pos = w.start0 + i as u64;
        let in_tract = w.tracts.iter().any(|&(s, e)| pos >= s && pos < e);
        gc[i + 1] = gc[i] + u32::from(matches!(b, b'G' | b'C'));
        bad[i + 1] = bad[i] + u32::from(in_tract || !matches!(b, b'A' | b'C' | b'G' | b'T'));
    }
    (gc, bad)
}

/// `Some(GC)` of the placement `[i, i + len)` in window coordinates, `None` if unusable.
fn placement(pre: &(Vec<u32>, Vec<u32>), i: usize, len: u32) -> Option<f64> {
    let j = i.checked_add(usize::try_from(len).ok()?)?;
    let (gc, bad) = (pre.0.get(j)? - pre.0.get(i)?, pre.1.get(j)? - pre.1.get(i)?);
    (bad == 0 && len > 0).then(|| u32_to_f64(gc) / u32_to_f64(len))
}

/// Placements of length `len` inside `[lo, hi)` (window coordinates): `(counted, high GC)`.
fn placement_counts(
    pre: &(Vec<u32>, Vec<u32>),
    len: u32,
    (lo, hi): (usize, usize),
    p: &SampleTractParams,
) -> (u64, u64) {
    let (mut all, mut high) = (0_u64, 0_u64);
    let Some(last) = usize::try_from(len).ok().and_then(|l| hi.checked_sub(l)) else {
        return (0, 0);
    };
    for i in lo..=last {
        if let Some(h) = placement(pre, i, len).and_then(|gc| p.gc_class(gc)) {
            all += 1;
            high += u64::from(h);
        }
    }
    (all, high)
}

/// Each usable fragment of `w` as `(window start, length, GC class)`.
fn window_frags(
    w: &FragWindow,
    pre: &(Vec<u32>, Vec<u32>),
    p: &SampleTractParams,
) -> Vec<(usize, u32, Option<bool>)> {
    let rel = |s: u64| usize::try_from(s.checked_sub(w.start0)?).ok();
    w.frags
        .iter()
        .filter_map(|&(s, len)| {
            let i = rel(s)?;
            Some((i, len, p.gc_class(placement(pre, i, len)?)))
        })
        .collect()
}

/// The fragments of `windows`, each weighed against the placements of its own length over the
/// part of its window the counted fragments cover: reads near the tract alone (a simulated
/// `background` +-300 bp, a capture bait) are not compared with the uncovered rest, and a
/// window too short for most fragment lengths is not compared with lengths it cannot hold.
#[must_use]
pub fn tally(windows: &[FragWindow], p: &SampleTractParams) -> FragGcTally {
    let mut t = FragGcTally::default();
    for w in windows {
        let pre = prefixes(w);
        let obs = window_frags(w, &pre, p);
        let lo = obs.iter().map(|o| o.0).min().unwrap_or(0);
        let hi = obs.iter().map(|o| o.0 + o.1 as usize).max().unwrap_or(0);
        let mut share = std::collections::BTreeMap::new();
        let before = t.fragments.len();
        // The covered span counts every usable fragment; only classed ones are weighed.
        for &(_, len, high) in &obs {
            let Some(high) = high else { continue };
            let q = *share.entry(len).or_insert_with(|| {
                let (all, h) = placement_counts(&pre, len, (lo, hi), p);
                if all == 0 {
                    0.0
                } else {
                    u64_to_f64(h) / u64_to_f64(all)
                }
            });
            if q > 0.0 && q < 1.0 {
                t.fragments.push((high, q));
            }
        }
        t.windows += usize::from(t.fragments.len() > before);
    }
    t
}

impl GcDropoutParams {
    /// These params as a locus of `assay` uses them: the knots rescaled to
    /// [`Self::sample_survival`] at a `WGS` locus (user decision 2026-11-22), else unchanged.
    #[must_use]
    pub fn for_assay(&self, assay: crate::genotype::types::AssayMode) -> Self {
        match self.sample_survival {
            Some(s) if assay == crate::genotype::types::AssayMode::Wgs => self.with_top_survival(s),
            _ => *self,
        }
    }

    /// These knots with the top one's loss scaled to `survival` (floored at `min_efficiency`):
    /// each knot keeps `1 - (1 - k) (1 - survival) / (1 - k_top)`, so all are `1` at survival `1`
    /// and unchanged at `k_top`. A top knot of `1` has no loss to scale: every knot is then
    /// multiplied by `survival`.
    #[must_use]
    pub fn with_top_survival(&self, survival: f64) -> Self {
        let s = survival.max(self.min_efficiency);
        let mut out = *self;
        let loss = 1.0 - self.tract_efficiency.last().map_or(1.0, |k| k[1]);
        for k in &mut out.tract_efficiency {
            k[1] = if loss.abs() > f64::EPSILON {
                1.0 - (1.0 - k[1]) * (1.0 - s) / loss
            } else {
                k[1] * s
            };
        }
        out
    }
}

#[cfg(test)]
#[path = "tract_survival_tests.rs"]
mod tests;
