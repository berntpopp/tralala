//! Per-allele `MC` of two alleles of one length (`"mc_split"` JSON section, ws-9c).
//!
//! Both alleles of a length homozygote are built from the same reads, so they report one `MC`
//! even when the haplotypes carry another unit mix (sim multi `ARX` `2_12_2 / 5_10_1` called
//! `2_12_2` twice). The enclosing reads of that length are grouped by their own unit counts;
//! two groups that each explain the length in whole units and each hold a het's share of the
//! reads give each allele its own `MC`. Length, `GT`, `GQ` and sequence are left as they are.
//! The same two groups by base, at a column of those reads, give each allele its own sequence
//! (a het `SNV` inside the tract, #101): `GT` follows, length and `GQ` stay.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::automaton::{DecompScratch, decompose_slice_for_branch};
use crate::catalog::LocusSpec;
use crate::genotype::fragment::ClassifiedFragments;
use crate::genotype::short_allele::mc_gap;
use crate::genotype::types::CalledAllele;
use crate::num::usize_to_f64;

/// The `"mc_split"` JSON section.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct McSplitParams {
    /// Enclosing reads each of the two unit-count (or base) groups needs (`3`; `0` off).
    pub min_reads: usize,
    /// Share of the reads of that length each group needs (`0.25`): a read-error group of a
    /// homozygote holds a few percent, a het's groups about half each.
    pub min_share: f64,
    /// Base quality a read base needs to count in the base groups (`20`, #101): the Illumina
    /// strand-specific errors that split real HG002 tracts were `Q11` (NovaSeq's lowest bin, 7 of
    /// 7 false hets), the `SNV` bases of real hets `Q25` / `Q37` (542 of 545 kept).
    pub base_qual: u8,
    /// Reads of each strand the minor base group needs (`0` off): a strand-specific error sits on
    /// one strand, but on real HG002 a bound of 1 dropped 12 of 545 hets and kept 3 of 7 errors.
    pub strand_reads: usize,
}

impl McSplitParams {
    /// The defaults.
    pub const DEFAULT: Self = Self {
        min_reads: 3,
        min_share: 0.25,
        base_qual: 20,
        strand_reads: 0,
    };

    /// Validation rules.
    #[must_use]
    pub(crate) fn rules(self) -> [(&'static str, bool); 1] {
        let ok = (0.0..=0.5).contains(&self.min_share);
        [("0 <= mc_split.min_share <= 0.5", ok)]
    }
}

impl Default for McSplitParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

/// Gives each of two alleles of one length, count, branch and `MC` its own reads' `MC` when
/// those reads fall into two whole-unit groups ([`two_groups`]).
pub(crate) fn split_equal_length_mc(
    alleles: &mut [CalledAllele],
    locus: &LocusSpec,
    frags: &ClassifiedFragments,
    p: &McSplitParams,
    scratch: &mut DecompScratch,
) {
    let [a, b] = alleles else { return };
    let same = a.allele_bp == b.allele_bp
        && a.repcn == b.repcn
        && a.branch_id == b.branch_id
        && a.motif_counts == b.motif_counts;
    if !same || p.min_reads == 0 || locus.motifs_ref_oriented.len() < 2 {
        return;
    }
    let Some(b_idx) = locus.branches.iter().position(|x| x.id == a.branch_id) else {
        return;
    };
    let bp = a.allele_bp;
    let vectors: Vec<Vec<u32>> = (frags.enclosing.iter())
        .filter(|e| e.repeat_seq.len() == bp as usize)
        .filter(|e| e.branch_decomps.get(b_idx).is_some_and(Option::is_some))
        .filter_map(|e| {
            let q = Some(e.repeat_qual.as_slice());
            decompose_slice_for_branch(locus, b_idx, &e.repeat_seq, q, scratch)
        })
        // A group must hold the length in whole units, not a read error's partial unit.
        .filter(|d| d.allele_bp == bp && mc_gap(locus, d) == 0)
        .map(|d| d.motif_counts)
        .collect();
    if let Some((x, y)) = two_groups(&vectors, p) {
        (a.motif_counts, b.motif_counts) = (x, y);
    }
}

/// An enclosing read of the split length: its tract bases, their qualities, its strand.
type Obs<'a> = (&'a [u8], &'a [u8], bool);

/// Gives each of two alleles of one length, count, branch and sequence its own reads' bases where
/// the enclosing reads of that length split into two base groups ([`het_columns`]): a het `SNV`
/// inside the tract keeps the length, so both alleles were one consensus, `1/1` or `0/0` (#101).
pub(crate) fn split_equal_length_seq(
    alleles: &mut [CalledAllele],
    locus: &LocusSpec,
    frags: &ClassifiedFragments,
    p: &McSplitParams,
    scratch: &mut DecompScratch,
) {
    let [a, b] = alleles else { return };
    let bp = a.allele_bp as usize;
    let same = a.allele_bp == b.allele_bp
        && a.repcn == b.repcn
        && a.branch_id == b.branch_id
        && a.alt_seq.as_ref().is_some_and(|s| s.len() == bp)
        && a.alt_seq == b.alt_seq;
    let b_idx = locus.branches.iter().position(|x| x.id == a.branch_id);
    let Some(b_idx) = b_idx.filter(|_| same && p.min_reads > 0) else {
        return;
    };
    let reads: Vec<Obs<'_>> = (frags.enclosing.iter())
        .filter(|e| e.repeat_seq.len() == bp && e.repeat_qual.len() == bp)
        .filter(|e| e.branch_decomps.get(b_idx).is_some_and(Option::is_some))
        .map(|e| {
            (
                e.repeat_seq.as_slice(),
                e.repeat_qual.as_slice(),
                e.read_reverse,
            )
        })
        .collect();
    let cols = het_columns(&reads, p);
    // The strongest column groups the reads; each group's majority sets every het column.
    let Some(&(key, pair)) = cols.first() else {
        return;
    };
    for (allele, base) in [(a, pair[0]), (b, pair[1])] {
        let group: Vec<Obs<'_>> = (reads.iter())
            .filter(|r| r.0[key] == base && r.1[key] >= p.base_qual)
            .copied()
            .collect();
        let Some(seq) = allele.alt_seq.as_mut() else {
            continue;
        };
        for &(c, _) in &cols {
            seq[c] = base_counts(&group, c, p.base_qual)[0].1;
        }
        let dec = decompose_slice_for_branch(locus, b_idx, seq, None, scratch);
        if let Some(d) = dec.filter(|d| d.allele_bp as usize == bp) {
            (allele.motif_counts, allele.purity) = (d.motif_counts, Some(d.purity));
        }
    }
}

/// `(count, base)` of each `ACGT` base of quality `min_q` at column `col` of `reads`, most
/// frequent first (ties: the lower base, so the pick is deterministic).
fn base_counts(reads: &[Obs<'_>], col: usize, min_q: u8) -> [(usize, u8); 4] {
    let mut n = b"ACGT".map(|b| (0_usize, b));
    for &(seq, _, _) in reads.iter().filter(|r| r.1.get(col) >= Some(&min_q)) {
        if let Some(slot) = n.iter_mut().find(|s| seq.get(col) == Some(&s.1)) {
            slot.0 += 1;
        }
    }
    n.sort_by_key(|s| std::cmp::Reverse(s.0));
    n
}

/// Columns whose second base (of quality `base_qual`) holds `min_reads` and `min_share` of
/// the reads, beats a third base (a read error scatters, a het `SNV` holds half its column) and
/// is read on `strand_reads` of each strand, strongest first, with `[major, minor]` bases.
fn het_columns(reads: &[Obs<'_>], p: &McSplitParams) -> Vec<(usize, [u8; 2])> {
    let len = reads.first().map_or(0, |r| r.0.len());
    let mut cols: Vec<(usize, usize, [u8; 2])> = (0..len)
        .filter_map(|c| {
            let [first, second, third, _] = base_counts(reads, c, p.base_qual);
            let share = usize_to_f64(second.0) / usize_to_f64(reads.len());
            let minor = |r: &&Obs<'_>| r.0[c] == second.1 && r.1[c] >= p.base_qual;
            let on = |rev: bool| reads.iter().filter(minor).filter(|r| r.2 == rev).count();
            let het = second.0 >= p.min_reads && share >= p.min_share && third.0 < second.0;
            let het = het && on(false).min(on(true)) >= p.strand_reads;
            het.then_some((second.0, c, [first.1, second.1]))
        })
        .collect();
    cols.sort_by_key(|&(n, c, _)| (std::cmp::Reverse(n), c));
    cols.into_iter().map(|(_, c, pair)| (c, pair)).collect()
}

/// The two largest groups of equal vectors when each holds `min_reads` and `min_share` of
/// `vectors` and a third is smaller than the second (else the split is noise), largest first.
fn two_groups(vectors: &[Vec<u32>], p: &McSplitParams) -> Option<(Vec<u32>, Vec<u32>)> {
    let mut groups: BTreeMap<&[u32], usize> = BTreeMap::new();
    for v in vectors {
        *groups.entry(v.as_slice()).or_default() += 1;
    }
    let mut ranked: Vec<(&[u32], usize)> = groups.into_iter().collect();
    // Stable: equal sizes stay in vector order, so the pick is deterministic.
    ranked.sort_by_key(|g| std::cmp::Reverse(g.1));
    let (first, second) = (ranked.first()?, ranked.get(1)?);
    let third = ranked.get(2).map_or(0, |g| g.1);
    let share = usize_to_f64(second.1) / usize_to_f64(vectors.len());
    (second.1 >= p.min_reads && share >= p.min_share && third < second.1)
        .then(|| (first.0.to_vec(), second.0.to_vec()))
}

#[cfg(test)]
mod tests {
    use super::{McSplitParams, het_columns, two_groups};

    fn reads(groups: &[(&[u32], usize)]) -> Vec<Vec<u32>> {
        let each = groups
            .iter()
            .map(|&(v, n)| std::iter::repeat_n(v.to_vec(), n));
        each.flatten().collect()
    }

    /// `(sequence, count, quality, reverse)` read groups.
    type Groups<'a> = [(&'a [u8], usize, u8, bool)];

    fn cols(groups: &Groups<'_>, p: &McSplitParams) -> Vec<(usize, [u8; 2])> {
        let quals: Vec<Vec<u8>> = groups.iter().map(|g| vec![g.2; g.0.len()]).collect();
        let reads: Vec<super::Obs<'_>> = (groups.iter().zip(&quals))
            .flat_map(|(&(r, n, _, rev), q)| [(r, q.as_slice(), rev)].repeat(n))
            .collect();
        het_columns(&reads, p)
    }

    #[test]
    fn het_column_needs_a_het_share() {
        let p = McSplitParams::DEFAULT;
        let (r, s): (&[u8], &[u8]) = (b"ATATAT", b"ATATTT");
        let het = [
            (r, 3, 37, false),
            (r, 2, 37, true),
            (s, 3, 37, false),
            (s, 2, 37, true),
        ];
        assert_eq!(cols(&het, &p), vec![(4, *b"AT")]);
        // Two read errors in 12 reads, or two error bases of one column, are no het.
        assert_eq!(cols(&[(r, 10, 37, false), (s, 2, 37, true)], &p), vec![]);
        let (err_c, err_g): (&[u8], &[u8]) = (b"ATATCT", b"ATATGT");
        let two = [
            (r, 6, 37, false),
            (err_c, 3, 37, true),
            (err_g, 3, 37, false),
        ];
        assert_eq!(cols(&two, &p), vec![]);
    }

    /// #101: real HG002 strand-specific errors read their base at `Q11`, on one strand.
    #[test]
    fn low_quality_or_one_strand_minor_base_is_no_het() {
        let p = McSplitParams::DEFAULT;
        let (r, s): (&[u8], &[u8]) = (b"ATATAT", b"ATATTT");
        let low = [(r, 6, 37, false), (r, 6, 37, true), (s, 4, 11, true)];
        assert_eq!(cols(&low, &p), vec![]);
        // A one-strand minor base at 25 %: kept by default, dropped with a strand bound.
        let one = [(r, 6, 37, false), (r, 6, 37, true), (s, 4, 37, true)];
        assert_eq!(cols(&one, &p), vec![(4, *b"AT")]);
        let strand = McSplitParams {
            strand_reads: 1,
            ..p
        };
        assert_eq!(cols(&one, &strand), vec![]);
    }

    #[test]
    fn two_balanced_groups_split() {
        let p = McSplitParams::DEFAULT;
        let v = reads(&[(&[2, 12, 2], 9), (&[5, 10, 1], 7), (&[2, 13, 1], 1)]);
        assert_eq!(two_groups(&v, &p), Some((vec![2, 12, 2], vec![5, 10, 1])));
    }

    #[test]
    fn read_error_groups_stay_one_allele() {
        let p = McSplitParams::DEFAULT;
        // A homozygote with errors: a 3-read group is 3/23 of the reads.
        let v = reads(&[(&[2, 12, 2], 18), (&[2, 13, 1], 3), (&[3, 11, 2], 2)]);
        assert_eq!(two_groups(&v, &p), None);
        // Too few reads, however balanced.
        assert_eq!(two_groups(&reads(&[(&[1, 2], 2), (&[2, 1], 2)]), &p), None);
        // A third group as large as the second: no diploid split.
        let v = reads(&[(&[1, 2], 6), (&[2, 1], 4), (&[0, 3], 4)]);
        assert_eq!(two_groups(&v, &p), None);
        assert_eq!(two_groups(&reads(&[(&[1, 2], 9)]), &p), None);
    }
}
