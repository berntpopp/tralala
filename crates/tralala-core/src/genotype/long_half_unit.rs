//! Half-unit tie credit of a spanning long read's unit count (#92).

use crate::automaton::DecompScratch;
use crate::automaton::decomposer::decompose_spans_for_branch;
use crate::catalog::LocusSpec;
use crate::genotype::long_phase::SpanningLongObs;
use crate::genotype::params::ShortModelParams;
use crate::num::{u32_to_f64, usize_to_f64};

/// The cluster's [`tie_credited_units`], sorted.
pub(super) fn sorted_credited(
    cluster: &[&SpanningLongObs],
    (locus, p): (&LocusSpec, &ShortModelParams),
    scratch: &mut DecompScratch,
) -> Vec<f64> {
    let mut edge: Vec<Option<usize>> = vec![None; locus.branches.len()];
    let mut units: Vec<f64> = (cluster.iter())
        .map(|o| {
            let b = o.decomp.branch_idx;
            let e = match edge.get(b).copied().flatten() {
                Some(e) => e,
                None => tract_leftover(locus, b, scratch),
            };
            if let Some(slot) = edge.get_mut(b) {
                *slot = Some(e);
            }
            tie_credited_units(o, (locus, p, e), scratch)
        })
        .collect();
    units.sort_by(f64::total_cmp);
    units
}

/// Bases of the scratch's reference tract its parse on `branch_idx` leaves over (the edge
/// partial unit of `(GT)34 G`; 0 without a template): every read of that allele has them too.
fn tract_leftover(locus: &LocusSpec, branch_idx: usize, scratch: &mut DecompScratch) -> usize {
    let Some(tmpl) = scratch.edge_template.take() else {
        return 0;
    };
    let len = |m: usize| locus.motifs_ref_oriented.get(m).map_or(0, Vec::len);
    let parsed = decompose_spans_for_branch((locus, branch_idx), (&tmpl, None), false, scratch)
        .map_or(tmpl.len(), |(res, _)| {
            (res.motif_counts.iter().enumerate())
                .map(|(m, &c)| c as usize * len(m))
                .sum()
        });
    let left = tmpl.len().saturating_sub(parsed);
    scratch.edge_template = Some(tmpl);
    left
}

/// The read's unit count plus `long_half_unit_tie_credit` per half-unit tie in its dominant
/// motif's run: a unit of that motif half a unit long, or half a unit unparsed between two of
/// them. There `k` units plus an inserted half cost the same as `k + 1` with a deleted half,
/// and the parse always took `k` (`GOLGA8A` `(CT)190` one short). Only an even motif up to
/// `long_half_unit_max_motif_len` takes it: other leftovers already parse as the right count,
/// and a 3 bp ONT `GC`-run insertion in `GGGGCC` is real (sim `lrp2` C9orf72 833 -> 836).
/// The tract's own `leftover` bases are no tie: a read holding just those (`(GT)9 GGG` parsed
/// `GTG GG` at `(GT)34 G`) keeps its count (#97).
fn tie_credited_units(
    o: &SpanningLongObs,
    (locus, p, leftover): (&LocusSpec, &ShortModelParams, usize),
    scratch: &mut DecompScratch,
) -> f64 {
    let d = &o.decomp;
    let count = u32_to_f64(d.repcn);
    let len = |m: usize| locus.motifs_ref_oriented.get(m).map_or(0, Vec::len);
    let bp = |m: usize| d.motif_counts.get(m).map_or(0, |&c| c as usize * len(m));
    let Some(dom) = (0..d.motif_counts.len()).max_by_key(|&m| bp(m)) else {
        return count;
    };
    let (unit_len, half) = (len(dom), len(dom) >> 1);
    let max_len = p.long_half_unit_max_motif_len as usize;
    if half == 0 || !unit_len.is_multiple_of(2) || unit_len > max_len {
        return count;
    }
    // A tie leaves half a unit unparsed; skip the re-parse when no read base is left over.
    let parsed: usize = (0..d.motif_counts.len()).map(bp).sum();
    if (d.allele_bp as usize) < parsed + half + leftover {
        return count;
    }
    let slice = (o.repeat_seq.as_slice(), Some(o.repeat_qual.as_slice()));
    let Some((res, spans)) =
        decompose_spans_for_branch((locus, d.branch_idx), slice, false, scratch)
    else {
        return count;
    };
    let (mut ties, mut prev_end) = (0_usize, None);
    for (s, &m) in spans.iter().zip(&res.unit_chain) {
        if usize::from(m) != dom {
            prev_end = None;
            continue;
        }
        let span = s.end_byte.saturating_sub(s.start_byte) as usize;
        ties += usize::from(span == unit_len + half);
        if let Some(e) = prev_end {
            ties += usize::from(s.start_byte.saturating_sub(e) as usize == half);
        }
        prev_end = Some(s.end_byte);
    }
    u32_to_f64(res.repcn) + p.long_half_unit_tie_credit * usize_to_f64(ties)
}
