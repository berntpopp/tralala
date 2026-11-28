//! Half-unit tie credit of a spanning long read's unit count (#92).

use crate::catalog::{CompiledSegment, LocusSpec};
use crate::genotype::long_phase::SpanningLongObs;
use crate::num::{u32_to_f64, usize_to_f64};

/// The cluster's [`tie_credited_units`], sorted.
pub(super) fn sorted_credited(cluster: &[&SpanningLongObs], locus: &LocusSpec) -> Vec<f64> {
    let mut units: Vec<f64> = cluster
        .iter()
        .map(|o| tie_credited_units(o, locus))
        .collect();
    units.sort_by(f64::total_cmp);
    units
}

/// The read's unit count plus its unparsed bases in units of its dominant motif, when that
/// motif has even length. One indel of half such a unit (`1` bp in `CT`) ties `k` units plus
/// an inserted half against `k + 1` units with a deleted half; the parse always takes `k`, so
/// every deletion cost a unit and no insertion gained one (`GOLGA8A` `(CT)190` called one
/// short). Odd-length units have no tie, and branches with a choice or a gap keep the count.
fn tie_credited_units(o: &SpanningLongObs, locus: &LocusSpec) -> f64 {
    let d = &o.decomp;
    let count = u32_to_f64(d.repcn);
    let Some(branch) = locus.branches.get(d.branch_idx) else {
        return count;
    };
    let mut fixed_bp = 0_usize;
    for seg in &branch.segments {
        match seg {
            CompiledSegment::Fixed { seq, .. } => fixed_bp += seq.len(),
            CompiledSegment::Repeat { .. } | CompiledSegment::Array { .. } => {}
            _ => return count,
        }
    }
    let motif_bp = |m: usize| {
        let len = locus.motifs_ref_oriented.get(m).map_or(0, Vec::len);
        (d.motif_counts[m] as usize * len, len)
    };
    let units_bp: usize = (0..d.motif_counts.len()).map(|m| motif_bp(m).0).sum();
    let dominant = (0..d.motif_counts.len()).max_by_key(|&m| motif_bp(m).0);
    let unit_len = dominant.map_or(0, |m| motif_bp(m).1);
    if unit_len == 0 || !unit_len.is_multiple_of(2) {
        return count;
    }
    let unparsed = u32_to_f64(d.allele_bp) - usize_to_f64(units_bp + fixed_bp);
    count + unparsed / usize_to_f64(unit_len)
}
