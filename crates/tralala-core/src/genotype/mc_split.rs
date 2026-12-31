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
///
/// When sequence consensus is present (`alt_seq.is_some()`), [`split_equal_length_seq`] is the
/// single source of truth for both `alt_seq` and `motif_counts` so low-quality wobble errors never
/// split a homozygote (#61) and `decompose(ALT_i).motif_counts == MC_i` holds by construction (#62).
pub(crate) fn split_equal_length_mc(
    alleles: &mut [CalledAllele],
    locus: &LocusSpec,
    frags: &ClassifiedFragments,
    p: &McSplitParams,
    scratch: &mut DecompScratch,
) {
    let [a, b] = alleles else { return };
    if a.alt_seq.is_some() || b.alt_seq.is_some() {
        return;
    }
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
    let reads: Vec<Obs<'_>> = (frags.enclosing.iter())
        .filter(|e| e.repeat_seq.len() == bp as usize && e.repeat_qual.len() == bp as usize)
        .filter(|e| e.branch_decomps.get(b_idx).is_some_and(Option::is_some))
        .map(|e| {
            (
                e.repeat_seq.as_slice(),
                e.repeat_qual.as_slice(),
                e.read_reverse,
            )
        })
        .collect();
    let cons = high_qual_consensus(&reads, bp as usize, p.base_qual);
    let vectors: Vec<Vec<u32>> = reads
        .iter()
        .filter_map(|&(seq, qual, _)| {
            let masked = mask_low_qual(seq, qual, &cons, p.base_qual);
            decompose_slice_for_branch(locus, b_idx, &masked, None, scratch)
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

/// Per-column majority base at `Q >= min_q` (falling back to all qualities when none pass).
fn high_qual_consensus(reads: &[Obs<'_>], len: usize, min_q: u8) -> Vec<u8> {
    (0..len)
        .map(|c| {
            group_majority(reads, c, min_q)
                .or_else(|| group_majority(reads, c, 0))
                .unwrap_or(b'A')
        })
        .collect()
}

/// Replaces bases with `qual < min_q` by the corresponding consensus base.
fn mask_low_qual(seq: &[u8], qual: &[u8], cons: &[u8], min_q: u8) -> Vec<u8> {
    seq.iter()
        .zip(qual)
        .zip(cons)
        .map(|((&b, &q), &c)| if q >= min_q { b } else { c })
        .collect()
}

/// Gives each of two alleles of one length, count, branch and sequence its own reads' bases where
/// the enclosing reads of that length phase into two haplotype groups across [`het_columns`]
/// (#101, #103), deriving each allele's `MC` and purity from its split sequence (#62).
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
    let Some((g0, g1)) = phase_two_groups(&reads, &cols, p) else {
        return;
    };
    let Some(base_seq) = a.alt_seq.as_deref() else {
        return;
    };
    let Some((seq_a, seq_b)) = split_sequences(base_seq, (&g0, &g1), &cols, p) else {
        return;
    };
    let dec_a = decompose_slice_for_branch(locus, b_idx, &seq_a, None, scratch)
        .filter(|d| d.allele_bp as usize == bp);
    let dec_b = decompose_slice_for_branch(locus, b_idx, &seq_b, None, scratch)
        .filter(|d| d.allele_bp as usize == bp);
    let (Some(da), Some(db)) = (dec_a, dec_b) else {
        return;
    };
    (a.alt_seq, a.motif_counts, a.purity) = (Some(seq_a), da.motif_counts, Some(da.purity));
    (b.alt_seq, b.motif_counts, b.purity) = (Some(seq_b), db.motif_counts, Some(db.purity));
}

/// Majority `ACGT` base of `reads` at `col` with `Q >= min_q`, or `None` if no base passes.
fn group_majority(reads: &[Obs<'_>], col: usize, min_q: u8) -> Option<u8> {
    let top = base_counts(reads, col, min_q)[0];
    (top.0 > 0).then_some(top.1)
}

/// Count of `Q >= min_q` matches of `read` against haplotypes `(h0, h1)` across `cols`.
fn match_scores(
    read: Obs<'_>,
    cols: &[(usize, [u8; 2])],
    haps: (&[u8], &[u8]),
    min_q: u8,
) -> (usize, usize) {
    let (mut s0, mut s1) = (0_usize, 0_usize);
    for (j, &(c, _)) in cols.iter().enumerate() {
        if read.1[c] >= min_q {
            s0 += usize::from(read.0[c] == haps.0[j]);
            s1 += usize::from(read.0[c] == haps.1[j]);
        }
    }
    (s0, s1)
}

/// Deterministic, read-order-invariant 3-round 2-haplotype assignment across all `het_columns`.
fn phase_two_groups<'a>(
    reads: &[Obs<'a>],
    cols: &[(usize, [u8; 2])],
    p: &McSplitParams,
) -> Option<(Vec<Obs<'a>>, Vec<Obs<'a>>)> {
    let &(key, pair) = cols.first()?;
    let mut g0: Vec<Obs<'a>> = reads
        .iter()
        .copied()
        .filter(|r| r.0[key] == pair[0] && r.1[key] >= p.base_qual)
        .collect();
    let mut g1: Vec<Obs<'a>> = reads
        .iter()
        .copied()
        .filter(|r| r.0[key] == pair[1] && r.1[key] >= p.base_qual)
        .collect();
    let mut h0: Vec<u8> = cols
        .iter()
        .map(|&(c, pr)| group_majority(&g0, c, p.base_qual).unwrap_or(pr[0]))
        .collect();
    let mut h1: Vec<u8> = cols
        .iter()
        .map(|&(c, pr)| group_majority(&g1, c, p.base_qual).unwrap_or(pr[1]))
        .collect();
    for _ in 0..3 {
        g0.clear();
        g1.clear();
        for &r in reads {
            let (s0, s1) = match_scores(r, cols, (&h0, &h1), p.base_qual);
            match s0.cmp(&s1) {
                std::cmp::Ordering::Greater => g0.push(r),
                std::cmp::Ordering::Less => g1.push(r),
                std::cmp::Ordering::Equal => {}
            }
        }
        if g0.is_empty() || g1.is_empty() {
            return None;
        }
        for (j, &(c, _)) in cols.iter().enumerate() {
            if let Some(b) = group_majority(&g0, c, p.base_qual) {
                h0[j] = b;
            }
            if let Some(b) = group_majority(&g1, c, p.base_qual) {
                h1[j] = b;
            }
        }
    }
    let small = g0.len().min(g1.len());
    let share = usize_to_f64(small) / usize_to_f64(reads.len());
    (small >= p.min_reads && share >= p.min_share).then_some((g0, g1))
}

/// Writes each group's strict majority base at every column where both groups have at least
/// `min_reads` `Q >= base_qual` majority bases and disagree.
fn split_sequences(
    base_seq: &[u8],
    groups: (&[Obs<'_>], &[Obs<'_>]),
    cols: &[(usize, [u8; 2])],
    p: &McSplitParams,
) -> Option<(Vec<u8>, Vec<u8>)> {
    let (mut seq_a, mut seq_b) = (base_seq.to_vec(), base_seq.to_vec());
    let mut split_any = false;
    for c in 0..base_seq.len() {
        if p.strand_reads > 0 && !cols.iter().any(|&(col, _)| col == c) {
            continue;
        }
        let ca = base_counts(groups.0, c, p.base_qual);
        let cb = base_counts(groups.1, c, p.base_qual);
        let na: usize = ca.iter().map(|s| s.0).sum();
        let nb: usize = cb.iter().map(|s| s.0).sum();
        if ca[0].0 >= p.min_reads
            && cb[0].0 >= p.min_reads
            && ca[0].1 != cb[0].1
            && 2 * ca[0].0 > na
            && 2 * cb[0].0 > nb
        {
            seq_a[c] = ca[0].1;
            seq_b[c] = cb[0].1;
            split_any = true;
        }
    }
    split_any.then_some((seq_a, seq_b))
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
    use super::{
        McSplitParams, het_columns, split_equal_length_mc, split_equal_length_seq, two_groups,
    };
    use crate::automaton::{DecompScratch, decompose_slice_for_branch};
    use crate::catalog::{LocusSpec, parse_trgt_catalog};
    use crate::genotype::fragment::{ClassifiedFragments, EnclosingFrag};
    use crate::genotype::types::CalledAllele;
    use crate::rng::RngStream;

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

    fn gcn16_locus() -> LocusSpec {
        let bed = "chr1\t2000\t2048\tID=GCN16;MOTIFS=GCA,GCC,GCG,GCT;STRUC=<TR>\n";
        parse_trgt_catalog(bed)
            .ok()
            .and_then(|mut v| v.pop())
            .unwrap_or_else(|| unreachable!("valid static TRGT line"))
    }

    fn make_frags(
        locus: &LocusSpec,
        items: &[(Vec<u8>, Vec<u8>, bool)],
        scratch: &mut DecompScratch,
    ) -> ClassifiedFragments {
        let mut frags = ClassifiedFragments::default();
        for (seq, qual, rev) in items {
            let dec = decompose_slice_for_branch(locus, 0, seq, Some(qual), scratch)
                .unwrap_or_else(|| unreachable!("valid GCN16 slice"));
            frags.enclosing.push(EnclosingFrag {
                repeat_seq: seq.clone(),
                repeat_qual: qual.clone(),
                eff_read_len: 150,
                min_anchor_bp: 50,
                mapq: 60,
                outer_ref_span: None,
                branch_decomps: vec![Some((dec.repcn, dec.ln_likelihood))],
                best_decomp: dec,
                fit_norm_ln: 0.0,
                ev: None,
                run_alt: None,
                read_reverse: *rev,
                flank_span_bp: None,
            });
        }
        frags
    }

    fn hom_alleles(
        locus: &LocusSpec,
        cons: &[u8],
        scratch: &mut DecompScratch,
    ) -> [CalledAllele; 2] {
        let dec = decompose_slice_for_branch(locus, 0, cons, None, scratch)
            .unwrap_or_else(|| unreachable!("valid GCN16 consensus"));
        let one = CalledAllele {
            repcn: dec.repcn,
            ci_lo: dec.repcn,
            ci_hi: dec.repcn,
            allele_bp: dec.allele_bp,
            motif_counts: dec.motif_counts,
            branch_id: locus.branches[0].id.clone(),
            alt_seq: Some(cons.to_vec()),
            class_resolved: true,
            purity: Some(dec.purity),
            somatic_sd: None,
            cpg_meth: None,
            spread: None,
            km_sized: false,
        };
        [one.clone(), one]
    }

    fn run_split(
        locus: &LocusSpec,
        items: &[(Vec<u8>, Vec<u8>, bool)],
        cons: &[u8],
        p: &McSplitParams,
    ) -> [CalledAllele; 2] {
        let mut scratch = DecompScratch::new();
        let frags = make_frags(locus, items, &mut scratch);
        let mut alleles = hom_alleles(locus, cons, &mut scratch);
        split_equal_length_seq(&mut alleles, locus, &frags, p, &mut scratch);
        split_equal_length_mc(&mut alleles, locus, &frags, p, &mut scratch);
        alleles
    }

    fn codons(s: &str) -> Vec<u8> {
        s.split(' ').flat_map(str::bytes).collect()
    }

    fn noisy_read(
        base: &[u8],
        err_pct: u64,
        rng: &mut RngStream,
        rev: bool,
    ) -> (Vec<u8>, Vec<u8>, bool) {
        let mut seq = base.to_vec();
        let qual = vec![37_u8; seq.len()];
        for b in &mut seq {
            if rng.below(100) < err_pct {
                let alts: Vec<u8> = b"ACGT".iter().copied().filter(|&x| x != *b).collect();
                *b = alts[usize::try_from(rng.below(3)).unwrap_or(0)];
            }
        }
        (seq, qual, rev)
    }

    /// #103: 5-wobble-column `(GCN)16` het with 10% noise phases 100% exact, even when the
    /// strongest column has corrupted/low-Q bases that defeat single-column `cols.first()`.
    #[test]
    fn five_wobble_column_gcn16_het_with_noise_phases_exact() {
        let locus = gcn16_locus();
        let h1 = codons("GCG GCA GCC GCG GCT GCG GCA GCG GCG GCG GCG GCG GCG GCG GCG GCG");
        let h2 = codons("GCG GCG GCG GCA GCC GCG GCG GCG GCG GCG GCG GCG GCG GCG GCG GCG");
        let mut want = [h1.clone(), h2.clone()];
        want.sort();
        for seed in 1_u64..=10 {
            let mut rng = RngStream::new(seed, "MC_SPLIT_5WOBBLE");
            let mut items = Vec::new();
            for i in 0..20 {
                items.push(noisy_read(&h1, 10, &mut rng, i % 2 == 1));
                items.push(noisy_read(&h2, 10, &mut rng, i % 2 == 1));
            }
            let got = run_split(&locus, &items, &h1, &McSplitParams::DEFAULT);
            let mut seqs: Vec<Vec<u8>> = got.iter().filter_map(|a| a.alt_seq.clone()).collect();
            seqs.sort();
            assert_eq!(seqs, want, "seed {seed}");
        }
        // Adversarial single-column failure: at col 5 (`cols[0]` candidate) 6 of 10 h1 reads carry
        // Q11 dropouts while the other 4 wobble columns stay clean Q37, and at col 8 four h2 reads
        // carry Q37 errors so single-column grouping on col 5 loses reads.
        let mut adv = Vec::new();
        for i in 0..10 {
            let (mut q1, mut q2) = (vec![37_u8; h1.len()], vec![37_u8; h2.len()]);
            let (mut s1, mut s2) = (h1.clone(), h2.clone());
            if i < 6 {
                s1[5] = h2[5];
                q1[5] = 11;
            }
            if i < 4 {
                s2[8] = h1[8];
                q2[8] = 11;
            }
            adv.push((s1, q1, i % 2 == 1));
            adv.push((s2, q2, i % 2 == 1));
        }
        let got = run_split(&locus, &adv, &h1, &McSplitParams::DEFAULT);
        let mut seqs: Vec<Vec<u8>> = got.iter().filter_map(|a| a.alt_seq.clone()).collect();
        seqs.sort();
        assert_eq!(seqs, want);
    }

    /// #61/#101: homozygous `(GCG)16` with 20-30% strand-specific `Q11` wobble errors does NOT
    /// split either `alt_seq` or `motif_counts`.
    #[test]
    fn homozygous_gcn16_with_q11_strand_errors_does_not_split() {
        let locus = gcn16_locus();
        let hom = b"GCG".repeat(16);
        let mut err = hom.clone();
        err[2] = b'A';
        err[5] = b'C';
        let mut items = Vec::new();
        for i in 0..16 {
            items.push((hom.clone(), vec![37; hom.len()], i % 2 == 1));
        }
        for _ in 0..6 {
            let mut q = vec![37; err.len()];
            q[2] = 11;
            q[5] = 11;
            items.push((err.clone(), q, true));
        }
        let got = run_split(&locus, &items, &hom, &McSplitParams::DEFAULT);
        assert_eq!(got[0].alt_seq.as_deref(), Some(hom.as_slice()));
        assert_eq!(got[1].alt_seq.as_deref(), Some(hom.as_slice()));
        assert_eq!(got[0].motif_counts, vec![0, 0, 16, 0]);
        assert_eq!(got[1].motif_counts, vec![0, 0, 16, 0]);
        // Even with `alt_seq == None`, `split_equal_length_mc` masks `Q < base_qual` to consensus.
        let mut scratch = DecompScratch::new();
        let frags = make_frags(&locus, &items, &mut scratch);
        let mut no_seq = hom_alleles(&locus, &hom, &mut scratch);
        for a in &mut no_seq {
            a.alt_seq = None;
        }
        split_equal_length_mc(
            &mut no_seq,
            &locus,
            &frags,
            &McSplitParams::DEFAULT,
            &mut scratch,
        );
        assert_eq!(no_seq[0].motif_counts, vec![0, 0, 16, 0]);
        assert_eq!(no_seq[1].motif_counts, vec![0, 0, 16, 0]);
    }

    /// #62: invariant `decompose(alt_seq).motif_counts == motif_counts` holds across het splits,
    /// `Q11` wobble noise, and scattered `Q37` single-codon errors.
    #[test]
    fn split_preserves_decompose_alt_seq_mc_invariant() {
        let locus = gcn16_locus();
        let hom = b"GCG".repeat(16);
        let mut scattered = Vec::new();
        for i in 0..14 {
            scattered.push((hom.clone(), vec![37; hom.len()], i % 2 == 1));
        }
        for c in 0..6 {
            let mut s = hom.clone();
            s[c * 3 + 2] = b'A';
            scattered.push((s, vec![37; hom.len()], true));
        }
        let h1 = codons("GCG GCA GCC GCG GCT GCG GCA GCC GCG GCG GCG GCG GCG GCG GCG GCG");
        let h2 = codons("GCG GCG GCG GCA GCC GCG GCG GCG GCG GCG GCG GCG GCG GCG GCG GCG");
        let mut het = Vec::new();
        for i in 0..10 {
            het.push((h1.clone(), vec![37; h1.len()], i % 2 == 1));
            het.push((h2.clone(), vec![37; h2.len()], i % 2 == 1));
        }
        let mut scratch = DecompScratch::new();
        for (label, items, cons) in [("scattered_hom", scattered, &hom), ("het", het, &h1)] {
            let got = run_split(&locus, &items, cons, &McSplitParams::DEFAULT);
            for a in &got {
                let seq = a.alt_seq.as_deref().unwrap_or(&[]);
                let dec = decompose_slice_for_branch(&locus, 0, seq, None, &mut scratch)
                    .unwrap_or_else(|| unreachable!("valid sequence"));
                assert_eq!(a.motif_counts, dec.motif_counts, "{label}: {a:?}");
            }
        }
    }

    /// Read-shuffle determinism: any permutation of reads produces identical alleles.
    #[test]
    fn split_is_read_order_invariant() {
        let locus = gcn16_locus();
        let h1 = codons("GCG GCA GCC GCG GCT GCG GCA GCC GCG GCG GCG GCG GCG GCG GCG GCG");
        let h2 = codons("GCG GCG GCG GCA GCC GCG GCG GCG GCG GCG GCG GCG GCG GCG GCG GCG");
        let mut rng = RngStream::new(99, "MC_SPLIT_SHUFFLE_GEN");
        let mut base = Vec::new();
        for i in 0..15 {
            base.push(noisy_read(&h1, 8, &mut rng, i % 2 == 1));
            base.push(noisy_read(&h2, 8, &mut rng, i % 2 == 1));
        }
        let reference = run_split(&locus, &base, &h1, &McSplitParams::DEFAULT);
        for seed in 1_u64..=10 {
            let mut perm = base.clone();
            let mut srng = RngStream::new(seed, "MC_SPLIT_SHUFFLE");
            for i in (1..perm.len()).rev() {
                let j = usize::try_from(srng.below((i + 1) as u64)).unwrap_or(0);
                perm.swap(i, j);
            }
            let got = run_split(&locus, &perm, &h1, &McSplitParams::DEFAULT);
            assert_eq!(got, reference, "shuffle seed {seed}");
        }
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
