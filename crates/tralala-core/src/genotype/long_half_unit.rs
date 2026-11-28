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
    let mut units: Vec<f64> = (cluster.iter())
        .map(|o| tie_credited_units(o, (locus, p), scratch))
        .collect();
    units.sort_by(f64::total_cmp);
    units
}

/// The read's unit count plus `long_half_unit_tie_credit` per half-unit tie in its dominant
/// motif's run: a unit of that motif half a unit long, or half a unit unparsed between two of
/// them. There `k` units plus an inserted half cost the same as `k + 1` with a deleted half,
/// and the parse always took `k` (`GOLGA8A` `(CT)190` one short). Only an even motif up to
/// `long_half_unit_max_motif_len` takes it: other leftovers already parse as the right count,
/// and a 3 bp ONT `GC`-run insertion in `GGGGCC` is real (sim `lrp2` C9orf72 833 -> 836).
fn tie_credited_units(
    o: &SpanningLongObs,
    (locus, p): (&LocusSpec, &ShortModelParams),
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
    if (d.allele_bp as usize) < parsed + half {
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
