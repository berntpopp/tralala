//! Sizing an expansion no long read spans from its right-censored reads (`"long_censored"`).

use std::collections::BTreeSet;
use std::ops::Range;

use serde::{Deserialize, Serialize};

use super::{CensoredLongObs, MIN_CENSORED_TAIL_BP, hpd_from_candidates};
use crate::automaton::{DecompScratch, DecompositionResult, UnitSpanRecord};
use crate::catalog::LocusSpec;
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::class_motif::periodicity;
use crate::genotype::fragment_anchor::ReadAnchorHit;
use crate::genotype::long_phase::SpanningLongObs;
use crate::genotype::params::ShortModelParams;
use crate::genotype::read_evidence::{EvidenceKind, ReadEvidence, of_tract};
use crate::genotype::types::{CalledAllele, UnitSpread};
use crate::num::{f64_to_u32_clamped, ln_poisson_pmf, u32_to_f64, usize_to_f64};
use crate::seq::revcomp_bytes;

/// The `"long_censored"` JSON section.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct LongCensoredParams {
    /// Share of the censored tails' mean spacing added past the longest tail (`1.0`). With `n`
    /// read ends spread evenly over an allele of `L` bp, the longest falls `(L - 150) / (n + 1)`
    /// short, so `max + (max - 150) / n` is unbiased (ws-12e: the longest tail called C9orf72
    /// sim expansions 12-51 % short). Since ws-19 it only widens the `CI` upward: a
    /// `LOWER_BOUND_SIZE` `REPCN` never exceeds what the reads show.
    pub gap_scale: f64,
    /// Window (bp) a censored tail is tiled in; it counts only up to the end of the last window
    /// that passes the repeat-purity test, so trailing junk does not size the allele (ws-19,
    /// real ONT C9: ~1.5 kb of GC-rich junk after the repeat). `0` keeps the whole tail.
    pub trim_window_bp: usize,
    /// Step (bp) the last passing window then slides outward by while it still passes, so the
    /// cut follows the repeat's end instead of a window boundary. `0` keeps the boundary.
    pub trim_refine_step_bp: usize,
    /// Share of a window's positions starting a motif k-mer (either strand) it needs to count:
    /// ONT C9 GGGGCC miscalled with one substitution per unit passes the grammar purity window by
    /// window but holds ~1 % motif k-mers (noisy real repeat windows: >= 15 %).
    pub trim_min_motif_kmer_share: f64,
    /// A window also counts as repeat when it is a near-pure tandem repeat of any unit of
    /// 1-[`Self::trim_max_period_bp`] bp: this share of positions repeating at its best period
    /// ([`crate::genotype::class_motif::periodicity`], `0.9` as ws-15's foreign repeat).
    /// Interruption blocks and motif switches (SCA10 `ATCCT`, RFC1 `AAGGG`) hold no locus motif
    /// k-mer; real ONT C9 junk measures <= 0.73 (noisy real repeat passes the share test).
    pub trim_min_periodicity: f64,
    /// Longest period [`Self::trim_min_periodicity`] tries.
    pub trim_max_period_bp: usize,
    /// Chance (`0.35`) that a base past the repeat equals the one a unit before it: what is left
    /// after the window trim ends where the bases stop repeating at the repeat's own rate and
    /// match at this one, unless another near-pure repeat ([`Self::trim_min_periodicity`]) follows.
    /// `0` keeps the window trim's end.
    pub trim_end_junk_match: f64,
    /// That end is the earliest one within this many nats of the most likely (`3`), so that junk
    /// which happens to continue the repeat is not counted.
    pub trim_end_margin_nats: f64,
    /// A unit length whose tract repeats at less than this share (`0.5`) is too noisy to tell from
    /// junk: the window trim's end stays.
    pub trim_end_min_repeat_match: f64,
    /// Highest repeat share assumed (`0.98`): one miscalled base must not end the repeat.
    pub trim_end_max_repeat_match: f64,
    /// Longest periods ([`Self::trim_max_period_bp`]) a repeat behind the first must fill (`3`):
    /// a shorter stretch of junk may look near-pure by chance.
    pub trim_next_min_periods: usize,
    /// Motif k-mer length of the fold-back scan (motif repeated cyclically to this length).
    pub foldback_kmer_bp: usize,
    /// A minor spanning cluster yields to a supported censored expansion as stutter only within
    /// `max(long_small_allele_min_sep_units, this share of the major)` units below the major
    /// (`0.05`; issue #20: 35 with stutter at 30, SCA27B 105 with stutter at 100); farther below
    /// it is an allele (dm1fold 5/500, whose 5 units fold-back-overshooting censored reads erased).
    /// ponytail: inclusive at `long_small_allele_min_sep_units` (issue #20's 35 with stutter at
    /// 30), so a real 25/30 with two overshooting censored reads loses its 25; needs a
    /// minor-share signal to tell apart.
    pub stutter_max_frac: f64,
    /// Units below the shortest expanded spanner (ws-18) the censored expansion's lower bound is
    /// raised to (`1`): each spanner shows at least its own length, less +-1-unit read noise.
    pub spanner_floor_slack_units: u32,
    /// Expanded spanners (ws-18, too few for a phase cluster) that size the expansion themselves
    /// instead of only raising its lower bound (`2`, ws-27: RFC1 1200 spanned by two reads was a
    /// `LOWER_BOUND_SIZE` 1199). One spanner stays a floor (real ONT C9: one at 1228, tails 1374).
    pub spanners_to_size: usize,
    /// Reverse-complement motif k-mers past the forward/reverse change point that mark a
    /// fold-back (the read turning onto the other strand); the tail counts up to that point.
    /// `0` disables the scan.
    pub foldback_min_rev_kmers: usize,
    /// Censored reads past a somatic expansion's spanning median that size it by Kaplan-Meier
    /// from spanning (exact) and censored (lower-bound) reads together (`3`, #80: spanning reads
    /// favour short molecules; sim c9som78c 900 +- 200 called 618). `0` disables.
    pub somatic_km_min_censored_past: usize,
    /// Spanning spread (max - min) as a share of its median that makes an expansion somatic for
    /// the Kaplan-Meier size when its somatic sd is unset (too few reads to estimate it).
    pub somatic_km_min_spread_frac: f64,
    /// Greenwood standard errors of the Kaplan-Meier median's Brookmeyer-Crowley CI (`1.96`).
    pub somatic_km_ci_z: f64,
}

impl LongCensoredParams {
    /// The defaults.
    pub const DEFAULT: Self = Self {
        gap_scale: 1.0,
        trim_window_bp: 300,
        trim_refine_step_bp: 30,
        trim_min_motif_kmer_share: 0.08,
        trim_min_periodicity: 0.9,
        trim_max_period_bp: 12,
        trim_end_junk_match: 0.35,
        trim_end_margin_nats: 3.0,
        trim_end_min_repeat_match: 0.5,
        trim_end_max_repeat_match: 0.98,
        trim_next_min_periods: 3,
        foldback_kmer_bp: 6,
        foldback_min_rev_kmers: 100,
        stutter_max_frac: 0.05,
        spanner_floor_slack_units: 1,
        spanners_to_size: 2,
        somatic_km_min_censored_past: 3,
        somatic_km_min_spread_frac: 0.2,
        somatic_km_ci_z: 1.96,
    };

    /// Validation rules.
    #[must_use]
    pub(crate) fn rules(self) -> [(&'static str, bool); 8] {
        [
            ("long_censored.gap_scale >= 0", self.gap_scale >= 0.0),
            (
                "long_censored.trim_min_motif_kmer_share in [0, 1]",
                (0.0..=1.0).contains(&self.trim_min_motif_kmer_share),
            ),
            (
                "0 <= long_censored.trim_end_junk_match < trim_end_max_repeat_match < 1, trim_end_min_repeat_match in [0, 1], trim_end_margin_nats >= 0",
                (0.0..self.trim_end_max_repeat_match).contains(&self.trim_end_junk_match)
                    && self.trim_end_max_repeat_match < 1.0
                    && (0.0..=1.0).contains(&self.trim_end_min_repeat_match)
                    && self.trim_end_margin_nats >= 0.0,
            ),
            (
                "long_censored.trim_min_periodicity in [0, 1]",
                (0.0..=1.0).contains(&self.trim_min_periodicity),
            ),
            (
                "long_censored.stutter_max_frac in [0, 1]",
                (0.0..=1.0).contains(&self.stutter_max_frac),
            ),
            (
                "long_censored.foldback_kmer_bp in 1..=32",
                (1..=32).contains(&self.foldback_kmer_bp),
            ),
            (
                "long_censored.somatic_km_min_spread_frac >= 0",
                self.somatic_km_min_spread_frac >= 0.0,
            ),
            (
                "long_censored.somatic_km_ci_z > 0",
                self.somatic_km_ci_z > 0.0,
            ),
        ]
    }

    /// Units past the longest tail (`max_bp`, one of `n` tails) the allele most likely ends.
    fn gap_units(self, max_bp: u32, n: usize, unit_bp: u32) -> u32 {
        let spread = (f64::from(max_bp) - usize_to_f64(MIN_CENSORED_TAIL_BP)).max(0.0);
        let gap_bp = self.gap_scale * spread / usize_to_f64(n.max(1));
        f64_to_u32_clamped((gap_bp / u32_to_f64(unit_bp.max(1))).round())
    }
}

/// `exp` joined by expanded spanners of `units` (sorted, non-empty) (ws-18): their spread, and
/// a size at least the shortest of them less [`LongCensoredParams::spanner_floor_slack_units`].
pub(super) fn join_spanners(
    exp: &mut CalledAllele,
    units: &[u32],
    (unit_bp, p): (u32, &ShortModelParams),
) {
    exp.spread = UnitSpread::from_sorted(units);
    // Each spanner shows at least its own length, less read noise: the shortest is the floor.
    let shortest = units.first().copied().unwrap_or(0);
    let floor = shortest.saturating_sub(p.long_censored.spanner_floor_slack_units);
    exp.repcn = exp.repcn.max(floor);
    exp.ci_lo = exp.ci_lo.max(floor);
    exp.ci_hi = exp.ci_hi.max(floor);
    exp.allele_bp = exp.allele_bp.max(floor.saturating_mul(unit_bp));
    exp.motif_counts
        .iter_mut()
        .for_each(|u| *u = (*u).max(floor));
}

/// Sizes a somatic longest allele from its `spanning` and censored
/// reads ([`km::somatic_km_size`], #80), then raises its CI to the second-longest censored read
/// (#78): a read ending in the repeat past the call shows a molecule at least that long (somatic
/// spread, C9orf72); the second-longest, so one stray or fold-back read alone does not widen it.
/// A triploid call then repeats its first allele.
pub(super) fn widen_to_censored(
    alleles: &mut Vec<CalledAllele>,
    (spanning, censored): (&[SpanningLongObs], &[CensoredLongObs]),
    (ploidy, locus, p): (usize, &LocusSpec, &ShortModelParams),
) {
    let mut units: Vec<u32> = censored.iter().map(|c| c.min_units).collect();
    let mut span: Vec<u32> = spanning.iter().map(|o| o.decomp.repcn).collect();
    span.sort_unstable();
    if let Some(a) = alleles.iter_mut().max_by_key(|a| a.repcn) {
        let unit_bp = locus.primary_motif_len;
        km::somatic_km_size(a, (&span, &units), unit_bp, p.long_censored);
    }
    units.sort_unstable_by(|a, b| b.cmp(a));
    if let (Some(&bound), Some(a)) = (units.get(1), alleles.iter_mut().max_by_key(|a| a.repcn)) {
        a.ci_hi = a.ci_hi.max(bound);
    }

    if ploidy == 3
        && let Some(first) = alleles.first().cloned()
    {
        alleles.push(first);
    }
}

/// `minor` is stutter of `major` ([`LongCensoredParams::stutter_max_frac`]).
pub(super) fn is_stutter_of(
    minor: &CalledAllele,
    major: &CalledAllele,
    p: &ShortModelParams,
) -> bool {
    let share = (p.long_censored.stutter_max_frac * u32_to_f64(major.repcn)).ceil();
    let max_gap = f64_to_u32_clamped(share).max(p.long_small_allele_min_sep_units);
    major
        .repcn
        .checked_sub(minor.repcn)
        .is_some_and(|d| d <= max_gap)
}

/// Evidence of a censored tail `t_seq` (a sub-slice of `hit.seq_plus`) of `units`.
pub(super) fn evidence(
    hit: &ReadAnchorHit,
    (t_seq, units, dec): (&[u8], u32, &DecompositionResult),
    (locus, p): (&LocusSpec, &ShortModelParams),
    scratch: &mut DecompScratch,
) -> Option<ReadEvidence> {
    let n = t_seq.len();
    let beg = hit
        .left_end
        .unwrap_or_else(|| hit.right_start.unwrap_or(0).saturating_sub(n));
    let sides = (hit.left_end.is_some(), hit.right_start.is_some());
    let kind = (EvidenceKind::InRepeat, units, dec, &[][..]);
    of_tract(
        kind,
        (hit, (beg, beg + n), sides),
        locus,
        &p.read_evidence,
        scratch,
    )
}

/// Evidence of a spanning read's tract `seq_plus[le..rs]` decomposed as `dec`.
pub(super) fn span_evidence(
    hit: &ReadAnchorHit,
    bounds: (usize, usize),
    (dec, spans): (&DecompositionResult, &[UnitSpanRecord]),
    (locus, p): (&LocusSpec, &ShortModelParams),
    scratch: &mut DecompScratch,
) -> Option<ReadEvidence> {
    let kind = (EvidenceKind::Spanning, dec.repcn, dec, spans);
    of_tract(
        kind,
        (hit, bounds, (true, true)),
        locus,
        &p.read_evidence,
        scratch,
    )
}

impl Default for LongCensoredParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

/// Motif `k`-mer hit at each distance from the junction ([`LongCensoredParams::foldback_kmer_bp`]):
/// the primary motif on the forward or the reverse strand only, another motif k-mer of either
/// strand, or none.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Hit {
    Fwd,
    Rev,
    Motif,
    None,
}

/// Length of a censored `tail` (junction at its start if `at_start`, else at its end) that counts
/// toward the size: up to a fold-back, then up to the end of the last repeat window
/// ([`window_end`]), then up to the repeat's own end in it ([`end::repeat_end`]).
pub(super) fn trimmed_tail_len(
    tail: &[u8],
    at_start: bool,
    motifs: &[Vec<u8>],
    p: LongCensoredParams,
    passes: impl FnMut(Range<usize>) -> bool,
) -> usize {
    let hits = motif_hits(tail, at_start, motifs, p.foldback_kmer_bp);
    let len = foldback_cut(&hits, p).unwrap_or(tail.len());
    let outward = end::Outward {
        tail,
        at_start,
        hits: &hits,
    };
    let len = window_end((&outward, len), p, passes);
    end::repeat_end(&outward, len, motifs.iter().map(Vec::len), p)
}

/// End of the last [`LongCensoredParams::trim_window_bp`] repeat window in the first `len` bases:
/// one holding motif `k`-mers that `passes` (a range of `tail`, the repeat-purity test) accepts,
/// or a near-pure tandem repeat of any unit.
fn window_end(
    (outward, len): (&end::Outward<'_>, usize),
    p: LongCensoredParams,
    mut passes: impl FnMut(Range<usize>) -> bool,
) -> usize {
    let (tail, at_start, hits) = (outward.tail, outward.at_start, outward.hits);
    let n = tail.len();
    let w = p.trim_window_bp;
    if w == 0 || len <= w {
        return len;
    }
    let to_tail = |a: usize, b: usize| if at_start { a..b } else { n - b..n - a };
    // ponytail: this share test does not trim MUC1 junk (60 bp GC-rich VNTR units); untested
    // there, upgrade if a MUC1 censored read overstates.
    let share = |a: usize, b: usize| {
        let k = hits.get(a..b.min(hits.len())).unwrap_or_default();
        usize_to_f64(k.iter().filter(|&&h| h != Hit::None).count()) / usize_to_f64(b - a)
    };
    // A homopolymer stall (poly-G after GGGGCC) is periodic at 1 bp but no repeat window.
    let periodic = |a: usize, b: usize| {
        let w = &tail[to_tail(a, b)];
        periodicity(w, p.trim_max_period_bp) >= p.trim_min_periodicity
            && periodicity(w, 1) < p.trim_min_periodicity
    };
    let mut ok = |a: usize, b: usize| {
        (share(a, b) >= p.trim_min_motif_kmer_share && passes(to_tail(a, b))) || periodic(a, b)
    };
    // Windows in distance from the junction; the last one ends at `len`.
    let mut starts = (0..len - w).step_by(w).chain([len - w]).rev();
    let Some(mut end) = starts.find(|&a| ok(a, a + w)).map(|a| a + w) else {
        return 0;
    };
    let step = p.trim_refine_step_bp;
    while step > 0 && end + step <= len && ok(end + step - w, end + step) {
        end += step;
    }
    if periodic(end - w, end) {
        return end;
    }
    // A window passing by motif share may hold junk past the repeat's last motif k-mer.
    let last_hit = hits
        .get(..end)
        .and_then(|h| h.iter().rposition(|&x| x != Hit::None));
    last_hit.map_or(end, |d| (d + p.foldback_kmer_bp).min(end))
}

/// Cyclic `k`-mers of `motifs`.
fn cyclic_kmers<'a>(motifs: impl Iterator<Item = &'a [u8]>, k: usize) -> BTreeSet<Vec<u8>> {
    motifs
        .filter(|m| !m.is_empty())
        .flat_map(|m| {
            (0..m.len()).map(move |i| {
                (0..k)
                    .map(|j| m[(i + j) % m.len()].to_ascii_uppercase())
                    .collect()
            })
        })
        .collect()
}

/// [`Hit`] of the `k`-mer starting at each distance `d` from the junction, read outward. The
/// strand sets come from every motif (RFC1 folds `AAGGG`, not its primary `AAAAG`) except one
/// whose reverse complement is a rotation of a motif already kept (DM1 `CTG`+`CAG`: `CTG`);
/// k-mers in both sets count for neither strand.
fn motif_hits(tail: &[u8], at_start: bool, motifs: &[Vec<u8>], k: usize) -> Vec<Hit> {
    let n = tail.len();
    let rcs: Vec<Vec<u8>> = motifs.iter().map(|m| revcomp_bytes(m)).collect();
    let is_rotation = |a: &[u8], b: &[u8]| {
        a.len() == b.len()
            && [b, b]
                .concat()
                .windows(a.len())
                .any(|w| w.eq_ignore_ascii_case(a))
    };
    let mut kept: Vec<&[u8]> = Vec::new();
    for (m, rc) in motifs.iter().zip(&rcs) {
        if !kept.iter().any(|k| is_rotation(rc, k)) {
            kept.push(m);
        }
    }
    let kept_rc: Vec<Vec<u8>> = kept.iter().map(|m| revcomp_bytes(m)).collect();
    let fwd = cyclic_kmers(kept.iter().copied(), k);
    let rev = cyclic_kmers(kept_rc.iter().map(Vec::as_slice), k);
    let any = cyclic_kmers(motifs.iter().chain(&rcs).map(Vec::as_slice), k);
    (0..(n + 1).saturating_sub(k))
        .map(|d| {
            let km = if at_start {
                &tail[d..d + k]
            } else {
                &tail[n - d - k..n - d]
            };
            match (fwd.contains(km), rev.contains(km)) {
                (true, false) => Hit::Fwd,
                (false, true) => Hit::Rev,
                _ if any.contains(km) => Hit::Motif,
                _ => Hit::None,
            }
        })
        .collect()
}

/// Distance from the junction where forward motif k-mers stop outnumbering reverse-complement
/// ones (the prefix-sum maximum), if at least `foldback_min_rev_kmers` reverse k-mers lie past it.
fn foldback_cut(hits: &[Hit], p: LongCensoredParams) -> Option<usize> {
    if p.foldback_min_rev_kmers == 0 {
        return None;
    }
    let (mut sum, mut best, mut cut, mut rev_n, mut rev_at_cut) = (0_i64, 0_i64, None, 0, 0);
    for (d, h) in hits.iter().enumerate() {
        match h {
            Hit::Fwd => sum += 1,
            Hit::Rev => (sum, rev_n) = (sum - 1, rev_n + 1),
            Hit::Motif | Hit::None => {}
        }
        if sum > best {
            (best, cut, rev_at_cut) = (sum, Some(d + p.foldback_kmer_bp), rev_n);
        }
    }
    cut.filter(|_| rev_n - rev_at_cut >= p.foldback_min_rev_kmers)
}

/// `(units, ln L)` of the expansion sizes from the longest censored read (`max_u` units,
/// `max_bp` bp) up: no spanning read, and `n` censored reads, at the sample's depth.
fn size_grid(
    (max_u, max_bp, n): (u32, u32, usize),
    unit_bp: u32,
    profile: &SampleProfile,
    ploidy: usize,
) -> (Vec<u32>, Vec<f64>) {
    let r_long = profile.mean_read_len.max(1_000.0);
    let hap_rate = (profile.flank_depth / (r_long * usize_to_f64(ploidy.max(1)))).max(1e-4);
    let hi_u = max_u.saturating_mul(4).min(12_000).max(max_u + 100);
    let step = f64_to_u32_clamped(u32_to_f64(hi_u - max_u) / 200.0).max(1);
    let (mut cands, mut lls) = (Vec::new(), Vec::new());
    let mut u = max_u;
    while u <= hi_u {
        let l_bp = f64::from(u.saturating_mul(unit_bp)).max(f64::from(max_bp));
        let exp_span = hap_rate * (r_long - l_bp - 40.0).max(0.0);
        let eff_trunc = l_bp.min(r_long - 20.0).max(150.0);
        let exp_cens = 2.0 * hap_rate * eff_trunc;
        let ll = ln_poisson_pmf(0, exp_span) + ln_poisson_pmf(n as u64, exp_cens)
            - usize_to_f64(n) * eff_trunc.ln();
        cands.push(u);
        lls.push(ll);
        u += step;
    }
    (cands, lls)
}

/// The expanded allele only `censored` (non-empty) reads see (`LOWER_BOUND_SIZE`): its size is
/// what the reads show, the longest tail (`REPCN` = `CI` low, ws-19); the `CI` reaches up to the
/// size likelihood's 95 % `HPD` and the [`LongCensoredParams::gap_scale`] extrapolation.
pub(super) fn rescue_censored_allele(
    censored: &[CensoredLongObs],
    locus: &LocusSpec,
    profile: &SampleProfile,
    ploidy: usize,
) -> CalledAllele {
    let max_bp = censored.iter().map(|c| c.tail_bp).max().unwrap_or(300);
    let max_u = censored.iter().map(|c| c.min_units).max().unwrap_or(10);
    let u_bp = locus.primary_motif_len.max(1);
    let gap = profile
        .short_model
        .long_censored
        .gap_units(max_bp, censored.len(), u_bp);
    let best_u = max_u.saturating_add(gap);
    let (cands, lls) = size_grid((max_u, max_bp, censored.len()), u_bp, profile, ploidy);
    let (_, ci_hi) = hpd_from_candidates(&cands, &lls, best_u);

    let meth_vals: Vec<f64> = censored
        .iter()
        .filter_map(|c| c.cpg_meth.map(|m| f64::from(m.clamp(0.0, 1.0))))
        .collect();
    let cpg_meth = (!meth_vals.is_empty())
        .then(|| meth_vals.iter().sum::<f64>() / usize_to_f64(meth_vals.len()));
    // No read spans a censored allele: a multi-motif split is unknown (empty), never all-first.
    let mc = if locus.motifs_ref_oriented.len() == 1 {
        vec![max_u]
    } else {
        Vec::new()
    };

    // Modal branch_id across censored reads with deterministic lexicographical tie-break.
    let mut branch_counts: std::collections::BTreeMap<&str, usize> =
        std::collections::BTreeMap::new();
    for c in censored {
        *branch_counts.entry(c.branch_id.as_str()).or_insert(0) += 1;
    }
    let branch_id = branch_counts
        .into_iter()
        .max_by(|(id_a, cnt_a), (id_b, cnt_b)| cnt_a.cmp(cnt_b).then_with(|| id_b.cmp(id_a)))
        .map_or_else(|| censored[0].branch_id.clone(), |(id, _)| id.to_owned());

    CalledAllele {
        repcn: max_u,
        ci_lo: max_u,
        ci_hi: ci_hi.max(best_u),
        allele_bp: max_u.saturating_mul(u_bp),
        motif_counts: mc,
        branch_id,
        alt_seq: None,
        class_resolved: false,
        purity: None,
        somatic_sd: None,
        cpg_meth,
        spread: None,
        km_sized: false,
    }
}

#[path = "long_censored_end.rs"]
mod end;
#[path = "long_censored_foreign.rs"]
pub(super) mod foreign;
#[path = "long_censored_km.rs"]
mod km;

#[cfg(test)]
#[path = "long_censored_tests.rs"]
mod tests;

#[cfg(test)]
#[path = "long_censored_call_tests.rs"]
mod call_tests;
