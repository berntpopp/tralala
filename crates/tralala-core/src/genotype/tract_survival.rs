//! Per-sample survival of `GC`-rich fragments (ws-36, `"gc_dropout": {"sample_tract"}`).
//!
//! `gc_dropout.tract_efficiency` is one constant for every sample, yet native libraries keep
//! `GC`-rich fragments (sim poolccg: `0.70` oversizes `CCG` loci) and real libraries differ. The
//! sample's own fragments near the `GC`-rich reference sink tracts measure it: in each
//! window around a tract, where its fragments lie against the placements of their lengths over
//! the part of the window its fragments cover (a conditional likelihood), under a survival of 1
//! up to a knee `g0`, linear to a ramp end `r` just below `high_gc` and a top `s` from it; `g0`
//! on a grid, `r` and `s` by maximum likelihood (ws-36c). Comparing within a window cancels its
//! depth, so a capture library's off-target windows or a simulated cell without reads there add
//! nothing rather than bias it.
//!
//! ws-36c: the former fit (a step at `high_gc`, `knee_min_gc = high_gc`, `drop_span_edges`
//! off) read sim gaarep (truth 0.82) 0.88 from its `BAM`s, 0.87 from the manifests' own
//! fragments (`MAPQ`/duplicate/flag filters <= 0.01). Two errors pulled apart: it took every
//! fragment below `high_gc` as surviving in full, while 84-92 % of those placements lie at
//! `GC` 0.6-0.85, which the sim's curve `[0.6, 1], [0.85, 0.82]` (N140) thins to 0.89-0.93 (up);
//! and the fragments that define a window's covered span lie at its ends by construction (down:
//! gcreal219 gcnone, no loss, read 0.96). Local 20-30 `BAM`s per cell: gaarep 0.89 -> 0.82,
//! gaaslope 0.86 -> 0.80 (paired -0.027, the former -0.028), gcnone 0.96 -> 1.00, gcreal 0.88
//! -> 0.83.

use serde::{Deserialize, Serialize};

use crate::genotype::gc_dropout::GcDropoutParams;
use crate::num::{u32_to_f64, u64_to_f64};

/// The `"gc_dropout": {"sample_tract"}` JSON section.
#[expect(
    clippy::struct_excessive_bools,
    reason = "independent serde config switches, each documented with its provenance"
)]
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
    /// Lowest knee `g0` the fit tries (`0.4`: below the sinks' `CpG`-island band; the grid runs
    /// from `high_gc` down in `knee_step_gc`, rounded to the step). `high_gc` keeps only the knee
    /// at `high_gc`: exactly the former step fit (ws-36b).
    pub knee_min_gc: f64,
    /// Step of the knee grid (`0.05`, the `GC` bin width of `fraggc.py`'s curves).
    pub knee_step_gc: f64,
    /// Survivals the fit scans in `(0, max_survival]` before refining the best (`64`: a 0.0625
    /// grid at `max_survival` 4; the likelihood need not be unimodal off the step knee).
    pub scan_points: u32,
    /// Fit the ramp's end `r` (just below `high_gc`) apart from the top `s` (`true`): survival
    /// 1 to the knee, linear to `r`, `s` from `high_gc`. `false` ties `r = s` (a continuous
    /// curve), which lets the far more numerous 0.6-0.85 fragments set the top: sim gaaslope
    /// (top sloped 0.82 -> 0.6 above 0.85) then reads as gaarep (paired -0.004, truth ~-0.03).
    pub free_top: bool,
    /// Newton steps in (ramp end, top) per knee when `free_top` (`16`).
    pub fit_rounds: u32,
    /// Survival resolution of the fit: a search stops when its bracket, a round when both
    /// values, move less (`1e-5`, a tenth of the header's 4 decimals; `sqrt(EPSILON)` took
    /// HG002's 137k fragments 3x the time).
    pub fit_tolerance: f64,
    /// Leave out fragments (and placements) over a sink tract (`false`, ws-36c r4). They are the
    /// window's purest `GC`-rich templates and keep less than mixed sequence of their `GC`:
    /// HG002 survival at `GC` 0.85-0.9 read 0.94 (n 362) with them left out, 0.83 (n 887)
    /// with them; CHM 0.63 / 0.60; gcreal219 gcnone stays 0.99. `true` is the former tally.
    pub skip_tract_fragments: bool,
    /// Sample survival at tract `GC` 1.0 relative to the fitted top (`1.0`, ws-36c r5: flat, as
    /// 7498e80; the sink windows hold too few fragments past `GC` ~0.9 to fit it). Past
    /// `top_slope_gc` a `WGS` locus's efficiency falls linearly to this share of the top. sim
    /// gcfam keeps 0.70 / 0.809 (gchg2) and 0.53 / 0.598 (gcchm); gcreal219 / lowdepthg 1.
    pub top_slope_ratio: f64,
    /// `GC` the top is fitted at, where the slope starts (`0.875`: the centre of the 0.85-0.9
    /// bin that holds nearly all high-`GC` sink fragments).
    pub top_slope_gc: f64,
    /// Leave out the fragments that define a window's covered span, and its first and last
    /// base (`true`). They lie at the span's ends by construction, not by chance: the sim's
    /// background pieces pile fragments at their ends (start 0 / end = piece length 7.6x the
    /// mean), so without this a library keeping every fragment read 0.96 (step) / 0.86 (knee
    /// fit) on gcreal219 gcnone; with it 1.00 / 1.01. `false` with `knee_min_gc = high_gc` is the
    /// former fit (ws-36b).
    pub drop_span_edges: bool,
    /// Pseudo-fragments of the prior (the top `tract_efficiency` knot):
    /// `(I * s_mle + a * prior) / (I + a)` with `I` the information of the fit (`0`, no
    /// shrinkage: user decision 2026-11-22; ws-36b gcreal219 realistic arm C9 +2 / FRA2A +6 /
    /// FMR1 +4.5 on 96c16e7, where `50` left C9 +5.5 / FRA2A +13.5 / FMR1 +12).
    pub prior_fragments: f64,
    /// Least information `I = sum var(a)` at the fitted knee (`a`: a placement's share of the
    /// top's loss; at the step knee `q (1 - q)`, `q` the high-`GC` placement share) for an estimate (`20`, a fifth of the 30x sim's, so the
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
            knee_min_gc: 0.4,
            knee_step_gc: 0.05,
            scan_points: 64,
            free_top: true,
            fit_rounds: 16,
            fit_tolerance: 1e-5,
            drop_span_edges: true,
            skip_tract_fragments: false,
            top_slope_ratio: 1.0,
            top_slope_gc: 0.875,
            prior_fragments: 0.0,
            min_information: 20.0,
            max_survival: 4.0,
        }
    }
}

impl SampleTractParams {
    /// Validation rules (`GcDropoutParams::rules`).
    pub(super) fn rules(&self) -> [(&'static str, bool); 5] {
        [
            (
                "gc_dropout.sample_tract: knee_min_gc in [0, high_gc], knee_step_gc > 0, scan_points >= 2, fit_tolerance > 0",
                (0.0..=self.high_gc).contains(&self.knee_min_gc)
                    && self.knee_step_gc > 0.0
                    && self.scan_points >= 2
                    && self.fit_tolerance > 0.0,
            ),
            (
                "gc_dropout.sample_tract: min_tract_gc and high_gc in [0, 1]",
                (0.0..=1.0).contains(&self.min_tract_gc) && (0.0..=1.0).contains(&self.high_gc),
            ),
            (
                "gc_dropout.sample_tract: top_slope_ratio > 0, top_slope_gc in [0, 1]",
                self.top_slope_ratio > 0.0 && (0.0..=1.0).contains(&self.top_slope_gc),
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

    /// The fitted survival of a template of `gc` below `high_gc` relative to the below-knee
    /// baseline: 1 up to `knee`, linear to `ramp` at `high_gc` (and `ramp` above).
    #[must_use]
    pub fn curve_at(&self, gc: f64, (knee, ramp): (f64, f64)) -> f64 {
        if gc <= knee || self.high_gc <= knee {
            return 1.0;
        }
        (((gc - knee) / (self.high_gc - knee)).min(1.0)).mul_add(ramp - 1.0, 1.0)
    }

    /// The knee grid, from `high_gc` (the step) down to `knee_min_gc`.
    #[must_use]
    pub fn knees(&self) -> Vec<f64> {
        let n = crate::num::f64_to_u32_clamped(
            ((self.high_gc - self.knee_min_gc) / self.knee_step_gc).round(),
        );
        (0..=n)
            .map(|j| f64::from(j).mul_add(-self.knee_step_gc, self.high_gc))
            .collect()
    }

    /// `(ramp share, high)` of a template with `gc` of `len` bases at knee `g0`: from `high_gc`
    /// (compared as counts, as the step fit did) `(0, 1)`; else the share of the ramp's loss,
    /// 0 up to `g0`, linear to 1 at `high_gc`. It keeps `1 - a (1 - r) - h (1 - s)`.
    #[must_use]
    pub fn shares(&self, (gc, len): (u32, u32), g0: f64) -> (f64, f64) {
        let frac = u32_to_f64(gc) / u32_to_f64(len.max(1));
        if u32_to_f64(gc) >= self.high_gc * u32_to_f64(len) {
            (0.0, 1.0)
        } else if frac <= g0 {
            (0.0, 0.0)
        } else {
            ((frac - g0) / (self.high_gc - g0), 0.0)
        }
    }
}

/// One measured reference window: its sequence, the tracts inside it (fragments overlapping
/// one are skipped with `skip_tract_fragments`) and its fragments.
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

/// A counted fragment: its own `(GC, length)` and the mean and variance over the placements of
/// its length in the covered span of its window of the high indicator `h` and, per knee, of the
/// ramp share `a` ([`SampleTractParams::shares`]).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct GcFragment {
    /// `GC` bases and length of the fragment.
    pub gc_len: (u32, u32),
    /// `(mean, variance)` of `h` over the placements.
    pub high: (f64, f64),
    /// `(mean, variance)` of `a` over the placements at each knee of [`FragGcTally::knees`].
    pub at: Vec<(f64, f64)>,
}

/// Fragments of the windows, each against the placements of its own length.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct FragGcTally {
    /// Windows holding a counted fragment.
    pub windows: usize,
    /// The knee grid ([`SampleTractParams::knees`]).
    pub knees: Vec<f64>,
    /// Counted fragments whose placements differ in `h` or in `a` at some knee.
    pub fragments: Vec<GcFragment>,
}

/// The fitted survival curve and its high-`GC` evidence.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct SurvivalFit {
    /// Knee `g0`: survival 1 up to it.
    pub knee: f64,
    /// Survival at the ramp's end, just below `high_gc` (`top` when not `free_top`).
    pub ramp: f64,
    /// Maximum-likelihood top at and above `high_gc`.
    pub top: f64,
    /// Fragments at `GC >= high_gc`.
    pub observed: f64,
    /// Fragments at `GC >= high_gc` a library keeping every fragment would hold (`sum q`).
    pub expected: f64,
    /// Fisher information of the top at 1 (`sum q (1 - q)`, `q` the high placement share).
    pub information: f64,
}

/// The maximum of `f` over `(0, max]`: the best of `n` equal steps, refined by golden-section
/// search between its neighbours to `tol`.
fn argmax(f: impl Fn(f64) -> f64, (max, n, tol): (f64, u32, f64)) -> f64 {
    let n = n.max(2);
    let at = |i: u32| f64::from(i) * max / f64::from(n);
    let best = (1..=n)
        .map(|i| (i, f(at(i))))
        .fold((n, f64::NEG_INFINITY), |b, c| if c.1 > b.1 { c } else { b })
        .0;
    golden(&f, (at(best - 1), at(best + 1).min(max)), tol)
}

/// Golden-section maximum of `f` in `(lo, hi)` to `tol` (one evaluation per step).
fn golden(f: &impl Fn(f64) -> f64, (mut lo, mut hi): (f64, f64), tol: f64) -> f64 {
    let r = (5.0_f64.sqrt() - 1.0) / 2.0;
    let mut x1 = r.mul_add(lo - hi, hi);
    let mut x2 = r.mul_add(hi - lo, lo);
    let (mut f1, mut f2) = (f(x1), f(x2));
    while hi - lo > tol {
        if f1 < f2 {
            lo = x1;
            x1 = x2;
            f1 = f2;
            x2 = r.mul_add(hi - lo, lo);
            f2 = f(x2);
        } else {
            hi = x2;
            x2 = x1;
            f2 = f1;
            x1 = r.mul_add(lo - hi, hi);
            f1 = f(x1);
        }
    }
    f64::midpoint(lo, hi)
}

/// One knee's weighted likelihood terms: fragments at `GC >= high_gc`, grouped ramp shares
/// `(a, weight)`, and grouped non-zero placement means `(a, h, weight)`.
struct KneeTerms {
    hits: f64,
    ramp: Vec<(f64, f64)>,
    place: Vec<(f64, f64, f64)>,
}

impl KneeTerms {
    /// Conditional log-likelihood of the fragments' placements at ramp end `r` and top `s`: a
    /// placement keeps `1 - a (1 - r) - h (1 - s)` of its fragments, so a fragment lies where it
    /// does with that over its placements' mean, per placement.
    fn loglik(&self, (r, s): (f64, f64)) -> f64 {
        let (dr, ds) = (r - 1.0, s - 1.0);
        let own: f64 = self
            .ramp
            .iter()
            .map(|&(a, w)| w * a.mul_add(dr, 1.0).ln())
            .sum();
        let place: f64 = self
            .place
            .iter()
            .map(|&(a, h, w)| w * h.mul_add(ds, a.mul_add(dr, 1.0)).ln())
            .sum();
        self.hits.mul_add(s.ln(), own) - place
    }

    /// Gradient and Hessian of [`Self::loglik`]: `[d/dr, d/ds, d2/dr2, d2/ds2, d2/drds]`.
    fn derivatives(&self, (ramp, top): (f64, f64)) -> [f64; 5] {
        let (dr, ds) = (ramp - 1.0, top - 1.0);
        let mut der = [0.0, self.hits / top, 0.0, -self.hits / (top * top), 0.0];
        for &(share, w) in &self.ramp {
            let xa = share / share.mul_add(dr, 1.0);
            der[0] = w.mul_add(xa, der[0]);
            der[2] = (w * xa).mul_add(-xa, der[2]);
        }
        for &(qa, qh, w) in &self.place {
            let keep = qh.mul_add(ds, qa.mul_add(dr, 1.0));
            let (xa, xh) = (qa / keep, qh / keep);
            let (wxa, wxh) = (w * xa, w * xh);
            der[0] -= wxa;
            der[1] -= wxh;
            der[2] = wxa.mul_add(xa, der[2]);
            der[3] = wxh.mul_add(xh, der[3]);
            der[4] = wxa.mul_add(xh, der[4]);
        }
        der
    }

    /// `(ramp end, top)` of greatest likelihood: the tied curve's (scan and golden section),
    /// then, when `free_top`, up to `fit_rounds` damped Newton steps in both (a gradient step
    /// where the Hessian is not negative definite), each halved until the likelihood rises,
    /// until a step moves less than `fit_tolerance`.
    fn fit(&self, p: &SampleTractParams) -> ((f64, f64), f64) {
        let (max, tol) = (p.max_survival, p.fit_tolerance);
        let tied = argmax(|x| self.loglik((x, x)), (max, p.scan_points, tol));
        let (mut rs, mut ll) = ((tied, tied), self.loglik((tied, tied)));
        for _ in 0..if p.free_top { p.fit_rounds } else { 0 } {
            let [gr, gs, hrr, hss, hrs] = self.derivatives(rs);
            let det = hrr.mul_add(hss, -hrs * hrs);
            let mut step = if hrr < 0.0 && det > 0.0 {
                (
                    hrs.mul_add(gs, -hss * gr) / det,
                    hrs.mul_add(gr, -hrr * gs) / det,
                )
            } else {
                (gr / hrr.abs().max(1.0), gs / hss.abs().max(1.0))
            };
            let mut moved = false;
            while step.0.abs().max(step.1.abs()) > tol {
                let next = (
                    (rs.0 + step.0).clamp(tol, max),
                    (rs.1 + step.1).clamp(tol, max),
                );
                let next_ll = self.loglik(next);
                if next_ll > ll {
                    moved = (next.0 - rs.0).abs().max((next.1 - rs.1).abs()) > tol;
                    (rs, ll) = (next, next_ll);
                    break;
                }
                step = (step.0 / 2.0, step.1 / 2.0);
            }
            if !moved {
                break;
            }
        }
        (rs, ll)
    }
}

impl FragGcTally {
    fn terms(&self, k: usize, p: &SampleTractParams) -> KneeTerms {
        let g0 = self.knees.get(k).copied().unwrap_or(p.high_gc);
        let mut hits = 0.0;
        let mut ramp_w: std::collections::BTreeMap<u64, (f64, f64)> =
            std::collections::BTreeMap::new();
        let mut place_w: std::collections::BTreeMap<(u64, u64), (f64, f64, f64)> =
            std::collections::BTreeMap::new();
        for frag in &self.fragments {
            let (share, high) = p.shares(frag.gc_len, g0);
            hits += high;
            if share > 0.0 {
                ramp_w
                    .entry(share.to_bits())
                    .and_modify(|e| e.1 += 1.0)
                    .or_insert((share, 1.0));
            }
            let mean = frag.at.get(k).map_or(0.0, |m| m.0);
            let h = frag.high.0;
            if mean > 0.0 || h > 0.0 {
                place_w
                    .entry((mean.to_bits(), h.to_bits()))
                    .and_modify(|e| e.2 += 1.0)
                    .or_insert((mean, h, 1.0));
            }
        }
        KneeTerms {
            hits,
            ramp: ramp_w.into_values().collect(),
            place: place_w.into_values().collect(),
        }
    }

    /// The knee, ramp end and top of greatest likelihood (the earliest knee, nearest
    /// `high_gc`, on ties; knees fitted in parallel, chosen in order) and the high-`GC` evidence.
    #[must_use]
    pub fn fit(&self, p: &SampleTractParams) -> SurvivalFit {
        use rayon::prelude::*;
        let fits: Vec<((f64, f64), f64)> = (0..self.knees.len())
            .into_par_iter()
            .map(|k| self.terms(k, p).fit(p))
            .collect();
        let mut best = (f64::NEG_INFINITY, p.high_gc, (1.0, 1.0));
        for (&knee, &(rs, ll)) in self.knees.iter().zip(&fits) {
            if ll > best.0 {
                best = (ll, knee, rs);
            }
        }
        let high = |f: &GcFragment| p.shares(f.gc_len, p.high_gc).1;
        SurvivalFit {
            knee: best.1,
            // At the step knee no fragment lies on the ramp: report it as the top.
            ramp: if best.1 >= p.high_gc {
                best.2.1
            } else {
                best.2.0
            },
            top: best.2.1,
            observed: self.fragments.iter().map(high).sum(),
            expected: self.fragments.iter().map(|f| f.high.0).sum(),
            information: self.fragments.iter().map(|f| f.high.1).sum(),
        }
    }

    /// The fit's top shrunk toward `prior`, `(I * top + a * prior) / (I + a)`; `None` below
    /// `min_information` or without information (`0 / 0` at `min_information` `0`).
    #[must_use]
    pub fn survival(fit: &SurvivalFit, prior: f64, p: &SampleTractParams) -> Option<f64> {
        let i = fit.information;
        (i > 0.0 && i >= p.min_information)
            .then(|| p.prior_fragments.mul_add(prior, i * fit.top) / (i + p.prior_fragments))
    }
}

/// Prefix sums of `GC` and of unusable (`N` or tract) positions of a window.
fn prefixes(w: &FragWindow, skip_tracts: bool) -> (Vec<u32>, Vec<u32>) {
    let n = w.seq.len();
    let (mut gc, mut bad) = (vec![0_u32; n + 1], vec![0_u32; n + 1]);
    for (i, &b) in w.seq.iter().enumerate() {
        let pos = w.start0 + i as u64;
        let in_tract = skip_tracts && w.tracts.iter().any(|&(s, e)| pos >= s && pos < e);
        gc[i + 1] = gc[i] + u32::from(matches!(b, b'G' | b'C'));
        bad[i + 1] = bad[i] + u32::from(in_tract || !matches!(b, b'A' | b'C' | b'G' | b'T'));
    }
    (gc, bad)
}

/// `Some((GC, length))` of the placement `[i, i + len)` in window coordinates, `None` if unusable.
fn placement(pre: &(Vec<u32>, Vec<u32>), i: usize, len: u32) -> Option<(u32, u32)> {
    let j = i.checked_add(usize::try_from(len).ok()?)?;
    let (gc, bad) = (pre.0.get(j)? - pre.0.get(i)?, pre.1.get(j)? - pre.1.get(i)?);
    (bad == 0).then_some((gc, len))
}

/// Running sum, sum of squares, min and max of a share.
#[derive(Clone, Copy)]
struct Moments(f64, f64, f64, f64);

impl Moments {
    const EMPTY: Self = Self(0.0, 0.0, f64::INFINITY, f64::NEG_INFINITY);
    fn add_weighted(self, x: f64, w: f64) -> Self {
        let wx = w * x;
        Self(
            self.0 + wx,
            wx.mul_add(x, self.1),
            self.2.min(x),
            self.3.max(x),
        )
    }
    /// `(mean, variance)` over `n`, variance 0 where every value is one.
    fn mean_var(self, n: f64) -> (f64, f64) {
        let mean = self.0 / n;
        let var = if self.2 < self.3 {
            mean.mul_add(-mean, self.1 / n).max(0.0)
        } else {
            0.0
        };
        (mean, var)
    }
}

/// `(mean, variance)` of `h`, and of `a` at each knee.
type Shares = ((f64, f64), Vec<(f64, f64)>);

/// `(h, per-knee a)` moments over the placements of length `len` inside `[lo, hi)` (window
/// coordinates; `hi - lo - len + 1` starts); `None` where no share varies between placements.
fn placement_shares(
    pre: &(Vec<u32>, Vec<u32>),
    len: u32,
    (lo, hi): (usize, usize),
    (knees, params): (&[f64], &SampleTractParams),
) -> Option<Shares> {
    let win_len = usize::try_from(len).ok()?;
    let last = hi.checked_sub(win_len)?;
    let (gc_pre, bad_pre) = (pre.0.get(..=hi)?, pre.1.get(..=hi)?);
    let mut hist = vec![0_u32; win_len + 1];
    let mut total = 0_u64;
    for i in lo..=last {
        if bad_pre[i + win_len] == bad_pre[i] {
            let gc = (gc_pre[i + win_len] - gc_pre[i]) as usize;
            if let Some(slot) = hist.get_mut(gc) {
                *slot += 1;
                total += 1;
            }
        }
    }
    let (mut high, mut ramp) = (Moments::EMPTY, vec![Moments::EMPTY; knees.len()]);
    let first_knee = knees.first().copied().unwrap_or(0.0);
    for (gc_i, &cnt) in hist.iter().enumerate() {
        if cnt == 0 {
            continue;
        }
        let gc = u32::try_from(gc_i).unwrap_or(len);
        let weight = u32_to_f64(cnt);
        let (_, is_high) = params.shares((gc, len), first_knee);
        high = high.add_weighted(is_high, weight);
        for (mom, &g0) in ramp.iter_mut().zip(knees) {
            let (share, _) = params.shares((gc, len), g0);
            *mom = mom.add_weighted(share, weight);
        }
    }
    let nf = u64_to_f64(total.max(1));
    let (h, at) = (
        high.mean_var(nf),
        ramp.iter().map(|m| m.mean_var(nf)).collect::<Vec<_>>(),
    );
    (h.1 > 0.0 || at.iter().any(|m| m.1 > 0.0)).then_some((h, at))
}

/// Each usable fragment of `w` as `(window start, (GC, length))`.
fn window_frags(w: &FragWindow, pre: &(Vec<u32>, Vec<u32>)) -> Vec<(usize, (u32, u32))> {
    let rel = |s: u64| usize::try_from(s.checked_sub(w.start0)?).ok();
    w.frags
        .iter()
        .filter_map(|&(s, len)| {
            let i = rel(s)?;
            Some((i, placement(pre, i, len)?))
        })
        .collect()
}

/// The fragments of `windows`, each weighed against the placements of its own length over the
/// part of its window the counted fragments cover: reads near the tract alone (a simulated
/// `background` +-300 bp, a capture bait) are not compared with the uncovered rest, and a
/// window too short for most fragment lengths is not compared with lengths it cannot hold.
/// Windows tallied in parallel (Rayon, one task per window) and joined in window order, so
/// the tally is identical at any thread count.
#[must_use]
pub fn tally(windows: &[FragWindow], p: &SampleTractParams) -> FragGcTally {
    use rayon::prelude::*;
    let knees = p.knees();
    let per_window: Vec<Vec<GcFragment>> = windows
        .par_iter()
        .map(|w| window_fragments(w, p, &knees))
        .collect();
    FragGcTally {
        windows: per_window.iter().filter(|f| !f.is_empty()).count(),
        fragments: per_window.into_iter().flatten().collect(),
        knees,
    }
}

/// The counted fragments of one window (see [`tally`]).
fn window_fragments(w: &FragWindow, p: &SampleTractParams, knees: &[f64]) -> Vec<GcFragment> {
    let pre = prefixes(w, p.skip_tract_fragments);
    let obs = window_frags(w, &pre);
    let edge = usize::from(p.drop_span_edges);
    let lo = obs.iter().map(|o| o.0).min().unwrap_or(0) + edge;
    let hi = obs
        .iter()
        .map(|o| o.0 + o.1.1 as usize)
        .max()
        .unwrap_or(0)
        .saturating_sub(edge);
    let mut share = std::collections::BTreeMap::new();
    let mut out = Vec::new();
    for &(_, gc_len) in obs
        .iter()
        .filter(|o| o.0 >= lo && o.0 + o.1.1 as usize <= hi)
    {
        let at = share
            .entry(gc_len.1)
            .or_insert_with(|| placement_shares(&pre, gc_len.1, (lo, hi), (knees, p)));
        if let Some((high, at)) = at {
            out.push(GcFragment {
                gc_len,
                high: *high,
                at: at.clone(),
            });
        }
    }
    out
}

impl GcDropoutParams {
    /// These params at a locus of `assay` whose flank windows average `flank_gc`: at `WGS`, the
    /// sample's top over its fitted survival at the flank's `GC` ([`SampleTractParams::curve_at`]).
    /// A locus's expected pure pairs scale with its own flank depth, not with the below-knee
    /// baseline the top is fitted against (ws-36c r3: HG002 / CHM `C9`, `FMR1`, `FRA2A` flanks at
    /// `GC` 0.52 / 0.57 / 0.68 sit at 1.07-1.12 / 0.84-0.94 of it). Without a curve or flank `GC`,
    /// [`Self::for_assay`].
    #[must_use]
    pub fn for_locus(
        &self,
        assay: crate::genotype::types::AssayMode,
        flank_gc: Option<f64>,
    ) -> Self {
        let rel = match (self.sample_survival, self.sample_curve, flank_gc) {
            (Some(s), Some(curve), Some(gc)) => Some(s / self.sample_tract.curve_at(gc, curve)),
            _ => self.sample_survival,
        };
        Self {
            sample_survival: rel,
            ..*self
        }
        .for_assay(assay)
    }

    /// These params as a locus of `assay` uses them: the knots rescaled to
    /// [`Self::sample_survival`] at a `WGS` locus (user decision 2026-11-22), else unchanged.
    #[must_use]
    pub fn for_assay(&self, assay: crate::genotype::types::AssayMode) -> Self {
        match self.sample_survival {
            Some(s) if assay == crate::genotype::types::AssayMode::Wgs => Self {
                top_slope: Some((
                    self.sample_tract.top_slope_gc,
                    self.sample_tract.top_slope_ratio,
                )),
                ..self.with_top_survival(s)
            },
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
