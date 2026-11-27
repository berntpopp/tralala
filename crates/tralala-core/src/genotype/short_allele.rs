//! `CalledAllele` assembly of a short-read grid point: enclosing-read consensus, or a template.

use crate::automaton::{
    ConsensusRead, DecompScratch, DecompositionResult, build_motif_guided_consensus,
    decompose_slice_for_branch,
};
use crate::catalog::LocusSpec;
use crate::genotype::branch_calib::near_read_spans;
use crate::genotype::fragment::ClassifiedFragments;
use crate::genotype::params::ShortModelParams;
use crate::genotype::segment_states::evidence_motif_counts;
use crate::genotype::short_grid::ActiveBranch;
use crate::genotype::types::CalledAllele;

/// `want_len`: a joint `(count, bp)` state's `(bp, tolerance)` (`short_joint`): only reads of
/// that length back it, so equal-count alleles of different length keep their own consensus.
fn try_enclosing_consensus_allele(
    locus: &LocusSpec,
    branch: &ActiveBranch,
    (repcn, ci, want_len): (u32, (u32, u32), Option<(u32, u32)>),
    frags: &ClassifiedFragments,
    scratch: &mut DecompScratch,
) -> Option<CalledAllele> {
    let b_idx = branch.branch_idx?;
    let len_ok = |n: usize| {
        want_len.is_none_or(|(w, tol)| u32::try_from(n).is_ok_and(|n| n.abs_diff(w) <= tol))
    };
    let supp: Vec<ConsensusRead<'_>> = frags
        .enclosing
        .iter()
        .filter(|e| {
            e.branch_decomps
                .get(b_idx)
                .and_then(|x| *x)
                // A keyed state is one (count, length): a read one unit off at that length
                // is another allele's (`DM2` 43 / 44 units at 130 bp).
                .is_some_and(|(c_b, _)| c_b.abs_diff(repcn) <= u32::from(want_len.is_none()))
                && len_ok(e.repeat_seq.len())
        })
        .map(|e| ConsensusRead {
            seq_ref_plus: &e.repeat_seq,
            quals_ref_plus: Some(&e.repeat_qual),
        })
        .collect();
    if supp.is_empty() {
        return None;
    }
    let mut build = |c: u32| {
        let cons = build_motif_guided_consensus(locus, b_idx, c, &supp, scratch).ok()?;
        let q = Some(cons.quals_ref_plus.as_slice());
        let dec = decompose_slice_for_branch(locus, b_idx, &cons.seq_ref_plus, q, scratch)?;
        Some((cons, dec))
    };
    // The grid point is a length: an interrupted tract (SCA3 `C(CTG)n..TTGCTGCTTTTG..`) can
    // decompose its 102 bp to 33 units while the geometry puts 34 units at 102 bp, so the
    // consensus whose length matches the point is kept, at the point's count.
    let want_bp = want_len.map(|w| w.0).or_else(|| branch.len_bp(repcn));
    let by_bp = [repcn, repcn.saturating_sub(1), repcn + 1]
        .into_iter()
        .filter_map(&mut build)
        .find(|(_, d)| Some(d.allele_bp) == want_bp);
    // A re-decomposed consensus can tie-break a mixed alphabet away; keep it near its reads.
    let near = |bp: u32| {
        want_len.map_or_else(
            || near_read_spans(frags, (b_idx, repcn), (bp, branch.unit_bp)),
            |_| len_ok(usize::try_from(bp).unwrap_or(usize::MAX)),
        )
    };
    let cons = by_bp
        .or_else(|| build(repcn).filter(|(_, d)| d.repcn == repcn && near(d.allele_bp)))
        .map(|(c, d)| (c.seq_ref_plus, d));
    let read = want_bp.and_then(|bp| best_read((locus, b_idx), &supp, bp, scratch));
    let (seq, dec) = fitter(locus, cons, read)?;
    Some(CalledAllele {
        repcn,
        ci_lo: ci.0.min(repcn),
        ci_hi: ci.1.max(repcn),
        allele_bp: dec.allele_bp,
        motif_counts: dec.motif_counts,
        branch_id: branch.branch_id.clone(),
        alt_seq: Some(seq),
        class_resolved: true,
        purity: Some(dec.purity),
        somatic_sd: None,
        cpg_meth: None,
        spread: None,
        km_sized: false,
    })
}

type Decoded = (Vec<u8>, DecompositionResult);

/// The consensus, unless the read's counts miss fewer of its bases ([`mc_gap`]).
fn fitter(locus: &LocusSpec, cons: Option<Decoded>, read: Option<Decoded>) -> Option<Decoded> {
    match (cons, read) {
        (Some(c), Some(r)) if mc_gap(locus, &r.1) < mc_gap(locus, &c.1) => Some(r),
        (c, r) => c.or(r),
    }
}

/// Bases the motif counts miss: `|Σ count · motif length - allele bp|` (fixed segments included).
pub(crate) fn mc_gap(locus: &LocusSpec, d: &DecompositionResult) -> u32 {
    let lens = locus.motifs_ref_oriented.iter().map(Vec::len);
    let units: usize = d
        .motif_counts
        .iter()
        .zip(lens)
        .map(|(&c, l)| c as usize * l)
        .sum();
    u32::try_from(units).map_or(u32::MAX, |u| u.abs_diff(d.allele_bp))
}

/// The supporting read of exactly `want_bp` whose own decomposition best fits its length (then
/// purest): two reads that split their units differently can mix into a per-slot consensus of
/// another length or of counts that miss bases (sim multi3/ml3 `FAME8_RAI1` 98 bp: 100 bp,
/// then `MC` `21_0_0_0` from the template).
fn best_read(
    (locus, b_idx): (&LocusSpec, usize),
    supp: &[ConsensusRead<'_>],
    want_bp: u32,
    scratch: &mut DecompScratch,
) -> Option<Decoded> {
    let exact = supp
        .iter()
        .filter(|r| r.seq_ref_plus.len() == want_bp as usize);
    exact
        .filter_map(|r| {
            let d = decompose_slice_for_branch(
                locus,
                b_idx,
                r.seq_ref_plus,
                r.quals_ref_plus,
                scratch,
            )?;
            (d.allele_bp == want_bp).then(|| (r.seq_ref_plus.to_vec(), d))
        })
        .min_by(|a, b| {
            (mc_gap(locus, &a.1).cmp(&mc_gap(locus, &b.1))).then(b.1.purity.total_cmp(&a.1.purity))
        })
}

/// Materializes a [`CalledAllele`] (with sequence consensus when supported by enclosing reads).
pub(crate) fn materialize_short_allele(
    locus: &LocusSpec,
    branch: &ActiveBranch,
    target: (u32, (u32, u32), Option<(u32, u32)>),
    (frags, p): (&ClassifiedFragments, &ShortModelParams),
    scratch: &mut DecompScratch,
) -> CalledAllele {
    if let Some(allele) = try_enclosing_consensus_allele(locus, branch, target, frags, scratch) {
        return allele;
    }
    let (repcn, ci, want_len) = target;
    let proj_bp = want_len.map_or_else(
        || branch.len_bp(repcn).unwrap_or(repcn * branch.unit_bp),
        |w| w.0,
    );
    let mut motif_counts = vec![0_u32; locus.motifs_ref_oriented.len()];
    if !motif_counts.is_empty() {
        motif_counts[0] = repcn;
    }
    if let Some(b_idx) = branch.branch_idx
        && let Ok(tmpl) = build_motif_guided_consensus(locus, b_idx, repcn, &[], scratch)
    {
        // Decoded on its own class: `RCPS_EIF4A3` `C` units read as the default's `A` (ws-31).
        let dec = decompose_slice_for_branch(locus, b_idx, &tmpl.seq_ref_plus, None, scratch);
        if let Some(dec) = dec.filter(|d| !d.motif_counts.is_empty()) {
            motif_counts = dec.motif_counts;
        }
    }
    // The template splits a multi-segment total by default, not by reads.
    if let Some(mc) = evidence_motif_counts(locus, branch, frags, repcn, p) {
        motif_counts = mc;
    }

    CalledAllele {
        repcn,
        ci_lo: ci.0.min(repcn),
        ci_hi: ci.1.max(repcn),
        allele_bp: proj_bp,
        motif_counts,
        branch_id: branch.branch_id.clone(),
        alt_seq: None,
        class_resolved: false,
        purity: None,
        somatic_sd: None,
        cpg_meth: None,
        spread: None,
        km_sized: false,
    }
}
