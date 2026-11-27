//! Long-read homopolymer slips: a realistic null for 1-bp indels in runs, and re-placing a
//! slip in a run that crosses a unit boundary onto the side the catalogue names.

use std::collections::{BTreeMap, BTreeSet};

use crate::automaton::{UnitSpanRecord, orient_slice_to_pack};
use crate::catalog::{CompiledSegment, IntraUnitVariant, LocusSpec, UnitDef};
use crate::genotype::long_phase::SpanningLongObs;
use crate::num::{f64_to_u32_clamped, ln_binomial_pmf, usize_to_f64};
use crate::repeat_mut::edit_norm::{SpanMutMatch, extract_noisy_span_mutation};
use crate::repeat_mut::long_call::LongMutEvalEnv;

/// A 1-bp slip in a homopolymer that crosses a unit boundary aligns to either unit; retry it
/// on the neighbour, boundary moved one base, so it lands where the catalogue places it
/// (CEL DEL4 in `...CCCCCC|CC...`, #71).
/// Also preferred over a novel in-unit match when it finds the catalogued edit.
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
    let unit_len = units.get(usize::from(sp.local_unit_idx))?.seq.len();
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
    spans
        .get(sp_i + 1)
        .filter(|n| n.start_byte == sp.end_byte && same_run(eb))
        .and_then(|n| try_on(n, (eb.checked_add_signed(-d)?, n.end_byte as usize)))
        .or_else(|| {
            let p = spans.get(sp_i.checked_sub(1)?)?;
            (p.end_byte == sp.start_byte && same_run(sb)).then_some(())?;
            try_on(p, (p.start_byte as usize, sb.checked_add_signed(d)?))
        })
}

/// In-sample slip nulls by catalogue variant id (see [`insample_hp_null`]).
pub(super) fn insample_hp_nulls<'a>(
    env: &LongMutEvalEnv<'a>,
    max_bg_subs: u8,
) -> BTreeMap<&'a str, f64> {
    insample_hp_variants(env)
        .filter_map(|v| Some((v.id.as_str(), insample_hp_null(env, v, max_bg_subs)?)))
        .collect()
}

/// A bucket's null: its variant's in-sample slip null, else the fixed homopolymer share (error
/// slips count only where the rest of the unit reads cleanly, hence `* sens`); never below `p0`.
pub(super) fn bucket_hp_p0(
    env: &LongMutEvalEnv<'_>,
    nulls: &BTreeMap<&str, f64>,
    m: &SpanMutMatch,
    (sens, p0): (f64, f64),
) -> f64 {
    let in_sample = m
        .catalog_id
        .as_deref()
        .and_then(|id| nulls.get(id).copied());
    in_sample
        .or_else(|| hp_indel_null(env, m).map(|e| e * sens))
        .map_or(p0, |h| p0.max(h))
}

/// Whether any in-sample slip null is too high for a het carrier to clear `min_ln_bf`.
pub(super) fn hp_underpowered(
    env: &LongMutEvalEnv<'_>,
    nulls: &BTreeMap<&str, f64>,
    (sens, p0): (f64, f64),
    min_ln_bf: f64,
) -> bool {
    let n = env.spanning.len();
    nulls
        .values()
        .any(|&h| !het_detectable(n, env.ploidy, sens, p0.max(h), min_ln_bf))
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

/// Catalogued 1-bp homopolymer edits restricted to some unit positions: their slip null can be
/// measured in the sample at the positions the catalogue leaves out.
fn insample_hp_variants<'a>(
    env: &LongMutEvalEnv<'a>,
) -> impl Iterator<Item = &'a IntraUnitVariant> {
    let min_run = env.hp_null.map(|h| h.min_run);
    env.locus.variants.iter().filter(move |v| {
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

/// In-sample slip null for `var`: the read share showing `var`'s edit in a window of `w`
/// adjacent catalogue-free unit slots, `w` being how many allowed slots one `+/-1` window
/// pools, plus `z` standard errors. `None` below `min_obs` read-windows (#71).
fn insample_hp_null(
    env: &LongMutEvalEnv<'_>,
    var: &IntraUnitVariant,
    max_bg_subs: u8,
) -> Option<f64> {
    let hp = env.hp_null?;
    let allowed = var.allowed_indices.as_deref()?;
    let w = allowed
        .iter()
        .flat_map(|&a| [a.saturating_sub(1), a, a + 1])
        .map(|c| allowed.iter().filter(|&&x| x.abs_diff(c) <= 1).count())
        .max()?;
    let w = u32::try_from(w).ok()?;
    let mut open = env.locus.clone();
    open.variants
        .iter_mut()
        .filter(|v| v.id == var.id)
        .for_each(|v| v.allowed_indices = None);
    let (mut num, mut den, mut buf) = (0_u32, 0_u32, Vec::new());
    for o in env.spanning {
        let (covered, slipped) = read_slip_slots(env, &open, var, (o, &mut buf), max_bg_subs);
        let last = covered.last().copied().unwrap_or(0);
        for start in (1..=last).step_by(usize::try_from(w).ok()?) {
            let win = start..start + w;
            if win
                .clone()
                .any(|x| allowed.contains(&x) || !covered.contains(&x))
            {
                continue;
            }
            den += 1;
            num += u32::from(slipped.range(win).next().is_some());
        }
    }
    (den >= hp.min_obs).then(|| {
        let share = f64::from(num) / f64::from(den);
        share + hp.z * (share * (1.0 - share) / f64::from(den)).sqrt()
    })
}

/// One read's unit slots that could carry `var` (`covered`) and those whose span matches it on
/// the unrestricted `open` locus (`slipped`; a boundary-shifted match counts on its neighbour).
fn read_slip_slots(
    env: &LongMutEvalEnv<'_>,
    open: &LocusSpec,
    var: &IntraUnitVariant,
    (o, buf): (&SpanningLongObs, &mut Vec<u8>),
    max_bg_subs: u8,
) -> (BTreeSet<u32>, BTreeSet<u32>) {
    let (mut covered, mut slipped) = (BTreeSet::new(), BTreeSet::new());
    let Some(branch) = env.locus.branches.get(o.decomp.branch_idx) else {
        return (covered, slipped);
    };
    let slice = orient_slice_to_pack(&o.repeat_seq, env.locus.orientation_flip, buf);
    let is_var = |m: &SpanMutMatch| m.catalog_id.as_deref() == Some(var.id.as_str());
    for (sp_i, sp) in o.unit_spans.iter().enumerate() {
        let Some(CompiledSegment::Repeat { id, units, .. }) =
            branch.segments.get(usize::from(sp.seg_idx))
        else {
            continue;
        };
        let Some(u) = units.get(usize::from(sp.local_unit_idx)) else {
            continue;
        };
        if *id != var.segment || !var.allowed_units.contains(&u.symbol) {
            continue;
        }
        covered.insert(sp.unit_ord_1based);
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
    use super::circular_run_len;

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
