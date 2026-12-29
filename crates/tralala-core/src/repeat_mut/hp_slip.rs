//! Long-read homopolymer slips: a realistic null for 1-bp indels in runs, and re-placing a
//! slip in a run that crosses a unit boundary onto the side the catalogue names.

use std::collections::{BTreeMap, BTreeSet};

use crate::automaton::{UnitSpanRecord, orient_slice_to_pack};
use crate::catalog::{CompiledSegment, IntraUnitVariant, LocusSpec, UnitDef};
use crate::genotype::long_phase::SpanningLongObs;
use crate::genotype::{ShortModelParams, TechMode};
use crate::num::{f64_to_u32_clamped, ln_binomial_pmf, usize_to_f64};
use crate::repeat_mut::edit_norm::{SpanMutMatch, extract_noisy_span_mutation};
use crate::repeat_mut::long_call::LongMutEvalEnv;

/// Long-read homopolymer-slip null settings (ONT/CLR), from [`ShortModelParams`].
#[derive(Debug, Clone, Copy)]
pub(crate) struct HpNull {
    min_run: u32,
    err: f64,
    min_obs: u32,
    z: f64,
}

impl ShortModelParams {
    /// Homopolymer-slip null settings for long reads; ONT/CLR only.
    pub(crate) fn long_hp_null(&self, tech: TechMode) -> Option<HpNull> {
        matches!(tech, TechMode::Ont | TechMode::Clr).then_some(HpNull {
            min_run: self.mut_long_hp_min_run,
            err: self.mut_long_hp_indel_err,
            min_obs: self.mut_long_hp_insample_min_obs,
            z: self.mut_long_hp_insample_z,
        })
    }
}

/// A slip rate measured in the sample: its share of reads, `z` standard errors up and down.
#[derive(Debug, Clone, Copy)]
pub(super) struct SlipNull {
    pub(super) upper: f64,
    pub(super) lower: f64,
}

/// Highest null share: the tests place a carrier's share at least `0.05` above the null and
/// under `0.99`.
const MAX_NULL: f64 = 0.93;

/// A 1-bp slip in a homopolymer that crosses a unit boundary aligns to either unit; retry it
/// on the neighbour, boundary moved one base, so it lands where the catalogue places it
/// (CEL DEL4 in `...CCCCCC|CC...`, #71).
/// Also preferred over a novel in-unit match when it finds the catalogued edit. Only a slip in
/// the boundary run moves; a unit's own indel elsewhere stays that unit's (#87).
pub(super) fn boundary_shift_match(
    locus: &LocusSpec,
    seg_id: &str,
    units: &[UnitDef],
    span_ctx: (usize, &[UnitSpanRecord], &[u8]),
    max_bg_subs: u8,
) -> Option<(SpanMutMatch, u32)> {
    let (sp_i, spans, slice) = span_ctx;
    let sp = &spans[sp_i];
    let (sb, eb) = (sp.start_byte as usize, sp.end_byte as usize);
    let wt = &units.get(usize::from(sp.local_unit_idx))?.seq;
    let unit_len = wt.len();
    let d = isize::try_from(eb.checked_sub(sb)?).ok()? - isize::try_from(unit_len).ok()?;
    if d.abs() != 1 {
        return None;
    }
    let try_on = |nb: &UnitSpanRecord, (lo, hi): (usize, usize)| {
        (nb.seg_idx == sp.seg_idx).then_some(())?;
        let info = (
            usize::from(nb.local_unit_idx),
            nb.unit_ord_1based,
            slice.get(lo..hi)?,
        );
        extract_noisy_span_mutation(locus, seg_id, units, info, max_bg_subs)
            .map(|m| (m, nb.unit_ord_1based))
    };
    let same_run = |i: usize| i > 0 && slice.get(i).is_some() && slice.get(i) == slice.get(i - 1);
    // An edit inside the unit, not in the boundary run, leaves a mismatch at the run's edge
    // `e - 1` or `e` once the base moves: then it stays this unit's own indel (#87). Other
    // mismatches are read noise.
    let head = wt.iter().take_while(|&&b| Some(&b) == wt.first()).count();
    let tail = wt
        .iter()
        .rev()
        .take_while(|&&b| Some(&b) == wt.last())
        .count();
    let wt_after = |lo: Option<usize>, hi: Option<usize>, e: usize| {
        let s = slice.get(lo?..hi?).filter(|s| s.len() == unit_len)?;
        let edge = e.saturating_sub(1)..(e + 1).min(unit_len);
        edge.into_iter().all(|i| s[i] == wt[i]).then_some(())
    };
    spans
        .get(sp_i + 1)
        .filter(|n| n.start_byte == sp.end_byte && same_run(eb))
        .and_then(|n| {
            let cut = eb.checked_add_signed(-d);
            wt_after(Some(sb), cut, unit_len - tail)?;
            try_on(n, (cut?, n.end_byte as usize))
        })
        .or_else(|| {
            let p = spans.get(sp_i.checked_sub(1)?)?;
            (p.end_byte == sp.start_byte && same_run(sb)).then_some(())?;
            let cut = sb.checked_add_signed(d);
            wt_after(cut, Some(eb), head)?;
            try_on(p, (p.start_byte as usize, cut?))
        })
}

/// In-sample slip nulls by catalogue variant id (see [`insample_hp_null`]).
pub(super) fn insample_hp_nulls<'a>(
    env: &LongMutEvalEnv<'a>,
    max_bg_subs: u8,
) -> BTreeMap<&'a str, SlipNull> {
    let mut nulls = BTreeMap::new();
    let mut open: Option<LocusSpec> = None;
    for (i, v) in insample_hp_variants(env) {
        // The locus with only this variant's positions unrestricted.
        let open = open.get_or_insert_with(|| env.locus.clone());
        let allowed = open.variants[i].allowed_indices.take();
        if let Some(null) = insample_hp_null(env, open, v, max_bg_subs) {
            nulls.insert(v.id.as_str(), null);
        }
        open.variants[i].allowed_indices = allowed;
    }
    nulls
}

/// A bucket's null: its variant's in-sample slip null (only when the matched unit actually lies
/// in a homopolymer run), else the fixed homopolymer share (error slips count only where the rest
/// of the unit reads cleanly, hence `* sens`); never below `p0`.
pub(super) fn bucket_hp_p0(
    env: &LongMutEvalEnv<'_>,
    nulls: &BTreeMap<&str, SlipNull>,
    m: &SpanMutMatch,
    (sens, p0): (f64, f64),
) -> f64 {
    let Some(fixed_err) = hp_indel_null(env, m) else {
        return p0;
    };
    let h = in_sample_null(nulls, m).map_or(fixed_err * sens, |s| s.upper);
    capped(p0, h)
}

/// Lower bound of the in-sample slip null for `m`, or `0.0` when `m` is not a homopolymer edit.
pub(super) fn bucket_in_sample_lower(
    env: &LongMutEvalEnv<'_>,
    nulls: &BTreeMap<&str, SlipNull>,
    m: &SpanMutMatch,
) -> f64 {
    if hp_indel_null(env, m).is_none() {
        return 0.0;
    }
    in_sample_null(nulls, m).map_or(0.0, |s| s.lower)
}

/// Slip null `h`, never below `p0` nor above [`MAX_NULL`].
const fn capped(p0: f64, h: f64) -> f64 {
    p0.max(h).min(MAX_NULL)
}

fn in_sample_null(nulls: &BTreeMap<&str, SlipNull>, m: &SpanMutMatch) -> Option<SlipNull> {
    let id = m.catalog_id.as_deref()?;
    nulls.get(id).copied()
}

/// Whether a hit's matched unit lies in a homopolymer run under the active `hp_null`.
pub(super) fn is_hp_indel(env: &LongMutEvalEnv<'_>, m: &SpanMutMatch) -> bool {
    hp_indel_null(env, m).is_some()
}

/// Whether a bucket's edit is one homopolymer slips imitate (it lies in a homopolymer run).
pub(super) fn bucket_is_hp_slip(
    env: &LongMutEvalEnv<'_>,
    _nulls: &BTreeMap<&str, SlipNull>,
    m: &SpanMutMatch,
) -> bool {
    is_hp_indel(env, m)
}

/// Whether any in-sample slip null is too high for a het carrier to clear `min_ln_bf`.
pub(super) fn hp_underpowered(
    env: &LongMutEvalEnv<'_>,
    nulls: &BTreeMap<&str, SlipNull>,
    (sens, p0): (f64, f64),
    min_ln_bf: f64,
) -> bool {
    let n = env.spanning.len();
    nulls
        .values()
        .any(|s| !het_detectable(n, env.ploidy, sens, capped(p0, s.upper), min_ln_bf))
}

/// The fixed long-read null share for a 1-bp `dup`/`del` of a base inside a homopolymer run of
/// `>= min_run` bp in its wild-type unit: such slips are read errors far above the locus-wide
/// background. The 3'-normalized position names the duplicated or deleted base.
fn hp_indel_null(env: &LongMutEvalEnv<'_>, m: &SpanMutMatch) -> Option<f64> {
    let hp = env.hp_null?;
    if m.net_len.unsigned_abs() != 1 || m.canonical_name.contains("ins") {
        return None;
    }
    let i = usize::try_from(m.pos_1based).ok()?.checked_sub(1)?;
    in_hp_run(env.locus, &m.unit_symbol, i, hp.min_run).then_some(hp.err)
}

fn in_hp_run(locus: &LocusSpec, symbol: &str, i: usize, min_run: u32) -> bool {
    let seq = locus
        .branches
        .iter()
        .flat_map(|b| &b.segments)
        .find_map(|seg| match seg {
            CompiledSegment::Repeat { units, .. } | CompiledSegment::Array { units, .. } => {
                units.iter().find(|u| u.symbol == symbol).map(|u| &u.seq)
            }
            _ => None,
        });
    seq.and_then(|s| circular_run_len(s, i))
        .is_some_and(|run| run >= usize::try_from(min_run).unwrap_or(usize::MAX))
}

/// Catalogued 1-bp homopolymer edits (and their index) restricted to some unit positions: their slip null can be
/// measured in the sample at the positions the catalogue leaves out.
fn insample_hp_variants<'a>(
    env: &LongMutEvalEnv<'a>,
) -> impl Iterator<Item = (usize, &'a IntraUnitVariant)> {
    let min_run = env.hp_null.map(|h| h.min_run);
    (env.locus.variants.iter().enumerate()).filter(move |(_, v)| {
        let (Some(min_run), Some(_), [e]) = (min_run, &v.allowed_indices, v.edits.as_slice())
        else {
            return false;
        };
        let i = usize::try_from(e.start_1based)
            .unwrap_or(0)
            .saturating_sub(1);
        v.net_len.unsigned_abs() == 1
            && v.allowed_units
                .iter()
                .any(|u| in_hp_run(env.locus, u, i, min_run))
    })
}

/// In-sample slip null for `var`: its edit's rate at catalogue-free unit slots, by the length of
/// the homopolymer run across that slot's boundary (slip rates climb with run length), turned
/// into each read's chance of a slip at the allowed slots one `+/-1` window pools, averaged over
/// reads, `z` standard errors up and down. `None` when a needed run length has `< min_obs` slots (#71).
fn insample_hp_null(
    env: &LongMutEvalEnv<'_>,
    open: &LocusSpec,
    var: &IntraUnitVariant,
    max_bg_subs: u8,
) -> Option<SlipNull> {
    let hp = env.hp_null?;
    let allowed = var.allowed_indices.as_deref()?;
    let pooled: Vec<u32> = (allowed.iter())
        .flat_map(|&a| [a.saturating_sub(1), a, a + 1])
        .map(|c| {
            allowed
                .iter()
                .copied()
                .filter(|x| x.abs_diff(c) <= 1)
                .collect::<Vec<_>>()
        })
        .max_by_key(Vec::len)?;
    let (mut by_run, mut at_allowed, mut buf) = (BTreeMap::new(), Vec::new(), Vec::new());
    for o in env.spanning {
        let (covered, slipped) = read_slip_slots(env, open, var, (o, &mut buf), max_bg_subs);
        for (x, &run) in covered.iter().filter(|(x, _)| !allowed.contains(x)) {
            let e: &mut (u32, u32) = by_run.entry(run).or_default();
            *e = (e.0 + u32::from(slipped.contains(x)), e.1 + 1);
        }
        let runs: Option<Vec<usize>> = pooled.iter().map(|a| covered.get(a).copied()).collect();
        at_allowed.extend(runs);
    }
    let rate = |run: &usize| {
        let &(k, n) = by_run.get(run)?;
        (n >= hp.min_obs).then(|| (f64::from(k) / f64::from(n), f64::from(n)))
    };
    let (mut sum, mut n_min, mut reads) = (0.0, f64::INFINITY, 0.0);
    for runs in &at_allowed {
        let rates: Vec<(f64, f64)> = runs.iter().map(rate).collect::<Option<_>>()?;
        sum += 1.0 - rates.iter().map(|(r, _)| 1.0 - r).product::<f64>();
        n_min = rates.iter().map(|r| r.1).fold(n_min, f64::min);
        reads += 1.0;
    }
    (reads > 0.0).then(|| {
        let share = sum / reads;
        let se = (share * (1.0 - share) / (n_min / usize_to_f64(pooled.len()))).sqrt();
        SlipNull {
            upper: share + hp.z * se,
            lower: (share - hp.z * se).max(0.0),
        }
    })
}

/// One read's unit slots that could carry `var`, with the length of the homopolymer run across
/// each slot's 5' boundary (`covered`), and the slots whose span matches it on the unrestricted
/// `open` locus (`slipped`; a boundary-shifted match counts on its neighbour).
fn read_slip_slots(
    env: &LongMutEvalEnv<'_>,
    open: &LocusSpec,
    var: &IntraUnitVariant,
    (o, buf): (&SpanningLongObs, &mut Vec<u8>),
    max_bg_subs: u8,
) -> (BTreeMap<u32, usize>, BTreeSet<u32>) {
    let (mut covered, mut slipped) = (BTreeMap::new(), BTreeSet::new());
    let Some(branch) = env.locus.branches.get(o.decomp.branch_idx) else {
        return (covered, slipped);
    };
    let slice = orient_slice_to_pack(&o.repeat_seq, env.locus.orientation_flip, buf);
    let is_var = |m: &SpanMutMatch| m.catalog_id.as_deref() == Some(var.id.as_str());
    let mut prev: Option<(&UnitSpanRecord, &[u8])> = None;
    for (sp_i, sp) in o.unit_spans.iter().enumerate() {
        let Some(CompiledSegment::Repeat { id, units, .. }) =
            branch.segments.get(usize::from(sp.seg_idx))
        else {
            continue;
        };
        let Some(u) = units.get(usize::from(sp.local_unit_idx)) else {
            continue;
        };
        let tail = prev.filter(|(p, _)| p.end_byte == sp.start_byte && p.seg_idx == sp.seg_idx);
        prev = Some((sp, u.seq.as_slice()));
        if *id != var.segment || !var.allowed_units.contains(&u.symbol) {
            continue;
        }
        covered.insert(sp.unit_ord_1based, boundary_run(tail.map(|t| t.1), &u.seq));
        if sp.edits == 0 {
            continue;
        }
        let obs = slice
            .get(sp.start_byte as usize..sp.end_byte as usize)
            .unwrap_or(&[]);
        let info = (usize::from(sp.local_unit_idx), sp.unit_ord_1based, obs);
        let slot = extract_noisy_span_mutation(open, id, units, info, max_bg_subs)
            .filter(is_var)
            .map(|_| sp.unit_ord_1based)
            .or_else(|| {
                let ctx = (sp_i, o.unit_spans.as_slice(), slice);
                boundary_shift_match(open, id, units, ctx, max_bg_subs)
                    .filter(|(m, _)| is_var(m))
                    .map(|(_, nb)| nb)
            });
        slipped.extend(slot);
    }
    (covered, slipped)
}

/// Homopolymer run across a unit's 5' boundary: its leading run plus the same base trailing the
/// previous wild-type unit (`0` past the array's first unit).
fn boundary_run(prev: Option<&[u8]>, cur: &[u8]) -> usize {
    let Some(&b) = cur.first() else {
        return 0;
    };
    let head = cur.iter().take_while(|&&c| c == b).count();
    head + prev.map_or(0, |p| p.iter().rev().take_while(|&&c| c == b).count())
}

/// Whether a het carrier (its reads at `sens / ploidy` on top of the slips) could clear `min_ln_bf`
/// against slip null `p0` with `n` spanning reads.
fn het_detectable(n: usize, ploidy: usize, sens: f64, p0: f64, min_ln_bf: f64) -> bool {
    let c = sens / usize_to_f64(ploidy.max(1));
    let p1 = (c + p0 * (1.0 - c)).clamp(p0 + 0.02, 0.98);
    let n_u = n as u64;
    let k = f64_to_u32_clamped((usize_to_f64(n) * p1).round());
    let k = u64::from(k).min(n_u);
    ln_binomial_pmf(k, n_u, p1) - ln_binomial_pmf(k, n_u, p0) >= min_ln_bf
}

/// Homopolymer run through `seq[i]`, reading the unit as circular: in a tandem array a unit's
/// tail sits before its head (CEL `...CCCCCC|CC...` is the (C)8 that DEL4 hits).
/// ponytail: assumes the neighbouring unit has this unit's sequence; divergent edge units may
/// count a base or two long or short.
fn circular_run_len(seq: &[u8], i: usize) -> Option<usize> {
    let b = *seq.get(i)?;
    let n = seq.len();
    let right = (1..n).take_while(|k| seq[(i + k) % n] == b).count();
    let left = (1..n - right)
        .take_while(|k| seq[(i + n - k) % n] == b)
        .count();
    Some(left + right + 1)
}

#[cfg(test)]
mod tests {
    use super::{boundary_run, capped, circular_run_len, het_detectable};

    /// A slip null may come out near or above 1 (share plus standard errors): the carrier's
    /// share is then clamped between bounds that must not cross, which panicked from `0.97` on.
    #[test]
    fn a_slip_null_near_one_leaves_room_for_a_carrier() {
        for h in [0.5, 0.93, 0.97, 1.0, 1.4] {
            let p0 = capped(1e-3, h);
            assert!(p0 + 0.05 <= 0.99, "null {h} -> {p0}");
            assert!(!het_detectable(30, 2, 0.9, p0, 6.0) || h <= 0.5, "null {h}");
        }
        assert!(capped(0.12, 0.05) >= 0.12);
    }

    #[test]
    fn boundary_run_joins_the_previous_units_tail() {
        let cel_r = b"CCGTGCCGCCCACGGGTGACTCCGGGGCCCCCC";
        assert_eq!(
            boundary_run(Some(cel_r), cel_r),
            8,
            "R|R: C6 tail + C2 head"
        );
        assert_eq!(
            boundary_run(Some(b"CCGAGACCGCCC"), cel_r),
            5,
            "v1|R: C3 + C2"
        );
        assert_eq!(boundary_run(None, cel_r), 2, "first unit: head only");
        assert_eq!(
            boundary_run(Some(cel_r), b"TGT"),
            1,
            "no shared base: head only"
        );
        assert_eq!(boundary_run(Some(cel_r), b""), 0);
    }

    #[test]
    fn homopolymer_run_wraps_the_unit_boundary() {
        let cel_r = b"CCGTGCCGCCCACGGGTGACTCCGGGGCCCCCC";
        assert_eq!(circular_run_len(cel_r, 1), Some(8), "tail C6 + head C2");
        assert_eq!(circular_run_len(cel_r, 3), Some(1));
        assert_eq!(
            circular_run_len(b"CCCC", 2),
            Some(4),
            "all-C unit counts once"
        );
        assert_eq!(circular_run_len(b"AC", 5), None);
    }
}
