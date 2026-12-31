//! Long-read alleles whose length is not a whole number of units: the cluster consensus snaps
//! them to the reference tract's edge, but the reads and their flanks may agree on another one.

use std::collections::BTreeMap;

use crate::automaton::{DecompScratch, decompose_slice_for_branch};
use crate::catalog::LocusSpec;
use crate::genotype::flank_span::confirmed_lengths;
use crate::genotype::long_phase::SpanningLongObs;
use crate::genotype::mc_split::McSplitParams;
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::CalledAllele;

/// Gives each allele the length and bases its reads show when that length is flank-confirmed
/// ([`confirmed_lengths`]) and less than a unit from the called one; the unit count stands.
/// Only at a locus of one short unit length, where a part unit is not another motif.
pub(super) fn keep_part_units(
    alleles: &mut [CalledAllele],
    spanning: &[SpanningLongObs],
    (locus, p): (&LocusSpec, &ShortModelParams),
    scratch: &mut DecompScratch,
) {
    let unit = locus.primary_motif_len;
    let one_unit =
        (locus.motifs_ref_oriented.iter()).all(|m| u32::try_from(m.len()).is_ok_and(|l| l == unit));
    if !one_unit || unit > p.long_consensus.part_unit_max_motif_len {
        return;
    }
    let branch = |a: &CalledAllele| locus.branches.iter().position(|b| b.id == a.branch_id);
    let called: Vec<(usize, u32)> = (alleles.iter())
        .map(|a| (branch(a).unwrap_or(usize::MAX), a.repcn))
        .collect();
    let of = |(b, units): (usize, u32)| {
        (spanning.iter()).filter(move |o| o.decomp.branch_idx == b && o.decomp.repcn == units)
    };
    // Two alleles the phaser already told apart at one count: the pooled reads fit neither.
    let apart = |i: usize| {
        (called.iter().zip(alleles.iter()))
            .any(|(&s, a)| s == called[i] && a.allele_bp != alleles[i].allele_bp)
    };
    let skip: Vec<bool> = (0..called.len()).map(apart).collect();
    let votes = |slot| of(slot).filter_map(|o| o.flank_span_bp).collect();
    // One-base indels are common enough in long reads that a second length at one count is noise
    // (thinned HG002 HiFi: 8 of 9 such splits were false): only the length most reads show.
    let q = McSplitParams {
        min_share: 1.0,
        ..p.mc_split
    };
    let own = confirmed_lengths(&called, votes, &q);
    for (((a, &slot), bp), skip) in alleles.iter_mut().zip(&called).zip(own).zip(skip) {
        let Some(bp) = bp.filter(|bp| !skip && (1..unit).contains(&bp.abs_diff(a.allele_bp)))
        else {
            continue;
        };
        let tracts = of(slot)
            .filter(|o| o.flank_span_bp == Some(bp))
            .map(|o| o.repeat_seq.as_slice())
            .filter(|s| u32::try_from(s.len()) == Ok(bp));
        let Some(seq) = most_common(tracts) else {
            continue;
        };
        let Some(d) = decompose_slice_for_branch(locus, slot.0, seq, None, scratch)
            .filter(|d| d.repcn == a.repcn && d.allele_bp == bp)
        else {
            continue;
        };
        a.allele_bp = bp;
        a.motif_counts = d.motif_counts;
        a.purity = Some(d.purity);
        a.alt_seq = Some(seq.to_vec());
    }
}

/// The sequence most of `seqs` share (then the first in base order), when two or more do.
fn most_common<'a>(seqs: impl Iterator<Item = &'a [u8]>) -> Option<&'a [u8]> {
    let mut n: BTreeMap<&[u8], usize> = BTreeMap::new();
    for s in seqs {
        *n.entry(s).or_default() += 1;
    }
    let (seq, k) = n.into_iter().rev().max_by_key(|&(_, k)| k)?;
    (k >= 2).then_some(seq)
}
