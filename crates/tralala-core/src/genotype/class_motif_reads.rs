//! Which reads, and which of their bases, are evidence of a locus's allele class.

use super::NamedSeq;
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::types::{AssayMode, RawReadRecord};

/// Whether `r` is locus evidence: placed in the window (uniquely, or with its mate there), or
/// an in-repeat read whose mate is there; unplaced pairs (FASTQ baiting) count too. Sink-tract
/// pairs placed elsewhere and `MAPQ` 0 reads of another `AAATG` locus do not.
fn at_locus(r: &RawReadRecord, (lo, hi): (i64, i64)) -> bool {
    let inside = |p: i64| p >= lo && p < hi;
    let placed_here = r.pos0 >= 0 && r.end0 > lo && r.pos0 < hi;
    (r.pos0 < 0 && r.next_pos0 < 0) || (placed_here && r.mapq > 0) || inside(r.next_pos0)
}

/// The bases of `r` over the repeat `span`: a read aligned over the window, over its alignment
/// to the repeat plus the soft clips beside it (the expansion's bases); any other (an in-repeat
/// mate placed elsewhere, an unplaced read) whole. Flank tracts are no class: RFC1's flank holds
/// an imperfect `AAGAG` run, and a long read's far bases other loci's.
fn repeat_part(r: &RawReadRecord, win: (i64, i64), span: (u64, u64)) -> &[u8] {
    let here = r.pos0 >= 0 && r.end0 > win.0 && r.pos0 < win.1;
    let len = r.seq.len();
    let [lead, trail] = [r.lead_soft_clip, r.trail_soft_clip].map(|c| (c as usize).min(len));
    // Aligned wholly beside the repeat: only the clip that reaches into it.
    if here && u64::try_from(r.end0).is_ok_and(|x| x <= span.0) {
        return r.seq.get(len - trail..).unwrap_or(&r.seq);
    }
    if here && u64::try_from(r.pos0).is_ok_and(|x| x >= span.1) {
        return r.seq.get(..lead).unwrap_or(&r.seq);
    }
    let Some((mut b, mut e)) = here
        .then(|| r.project_ref_span_to_query(span.0, span.1))
        .flatten()
    else {
        return &r.seq;
    };
    if u64::try_from(r.pos0).is_ok_and(|p| p >= span.0) {
        (b, e) = (0, e.max(lead));
    }
    if u64::try_from(r.end0).is_ok_and(|x| x <= span.1) {
        (b, e) = (b.min(len.saturating_sub(trail)), len);
    }
    r.seq.get(b..e).unwrap_or(&r.seq)
}

/// `(qname, repeat bases)` ([`repeat_part`]) of the locus-evidence reads of `win` that `assay`
/// keeps ([`SampleProfile::should_retain_read`]): the class rests on the reads the size rests
/// on, so duplicate-flagged Amplicon and Cas9 reads count and WGS ones do not.
pub(super) fn locus_reads(
    (reads, assay): (&[RawReadRecord], AssayMode),
    win: (i64, i64),
    span: (u64, u64),
) -> Vec<NamedSeq<'_>> {
    (reads.iter())
        .filter(|r| SampleProfile::should_retain_read(r, assay) && at_locus(r, win))
        .map(|r| (r.qname.as_slice(), repeat_part(r, win, span)))
        .collect()
}
