//! Long-read homopolymer slips: a realistic null for 1-bp indels in runs, and re-placing a
//! slip in a run that crosses a unit boundary onto the side the catalogue names.

use crate::automaton::UnitSpanRecord;
use crate::catalog::LocusSpec;
use crate::catalog::{CompiledSegment, UnitDef};
use crate::repeat_mut::edit_norm::{SpanMutMatch, extract_noisy_span_mutation};
use crate::repeat_mut::long_call::LongMutEvalEnv;

/// A 1-bp slip in a homopolymer that crosses a unit boundary aligns to either unit; retry it
/// on the neighbour, boundary moved one base, so it lands where the catalogue places it
/// (CEL DEL4 in `...CCCCCC|CC...`, #71).
/// ponytail: tried only after every in-unit match fails; a novel match on the wrong side wins.
pub(super) fn boundary_shift_match(
    locus: &LocusSpec,
    seg_id: &str,
    units: &[UnitDef],
    span_ctx: (usize, &[UnitSpanRecord], &[u8]),
    max_bg_subs: u8,
) -> Option<SpanMutMatch> {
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

/// The long-read null share for a 1-bp `dup`/`del` of a base inside a homopolymer run of
/// `>= min_run` bp in its wild-type unit: such slips are read errors far above the locus-wide
/// background. The 3'-normalized position names the duplicated or deleted base.
pub(super) fn hp_indel_null(env: &LongMutEvalEnv<'_>, m: &SpanMutMatch) -> Option<f64> {
    let (min_run, err) = env.hp_null?;
    if m.net_len.unsigned_abs() != 1 || m.canonical_name.contains("ins") {
        return None;
    }
    let seq = env
        .locus
        .branches
        .iter()
        .flat_map(|b| &b.segments)
        .find_map(|seg| match seg {
            CompiledSegment::Repeat { units, .. } | CompiledSegment::Array { units, .. } => units
                .iter()
                .find(|u| u.symbol == m.unit_symbol)
                .map(|u| &u.seq),
            _ => None,
        })?;
    let i = usize::try_from(m.pos_1based).ok()?.checked_sub(1)?;
    let run = circular_run_len(seq, i)?;
    (run >= usize::try_from(min_run).ok()?).then_some(err)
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
