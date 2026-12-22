//! The order of a call's alleles, and the fields that must follow it.

use std::borrow::Cow;
use std::cmp::Ordering;

use super::{CalledAllele, LocusCall};
use crate::genotype::read_evidence::ReadEvidence;

/// Output order: `(repcn, allele_bp, branch_id, ci_lo, ci_hi)`.
fn output_order(a: &CalledAllele, b: &CalledAllele) -> Ordering {
    a.repcn
        .cmp(&b.repcn)
        .then_with(|| a.allele_bp.cmp(&b.allele_bp))
        .then_with(|| a.branch_id.cmp(&b.branch_id))
        .then_with(|| a.ci_lo.cmp(&b.ci_lo))
        .then_with(|| a.ci_hi.cmp(&b.ci_hi))
}

impl CalledAllele {
    /// The interval every output prints (`REPCI`, `JSON` `ci_lo`/`ci_hi`): it holds `repcn`,
    /// with no upper end when that is open ([`Self::ci_open`]).
    #[must_use]
    pub fn reported_ci(&self) -> (u32, Option<u32>) {
        let hi = (!self.ci_open()).then(|| self.ci_hi.max(self.repcn));
        (self.ci_lo.min(self.repcn), hi)
    }
}

/// Sorts `alleles` in-place as coupled whole structs by `(repcn, allele_bp, branch_id)`.
pub fn sort_coupled_alleles(alleles: &mut [CalledAllele]) {
    alleles.sort_by(output_order);
}

/// Every [`LocusCall`] field that lists or points at alleles by position.
struct PerAllele<'a> {
    alleles: &'a mut Vec<CalledAllele>,
    str_band: &'a mut Vec<Option<String>>,
    read_evidence: &'a mut Option<Vec<ReadEvidence>>,
}

impl LocusCall {
    /// The destructuring names every field without `..` on purpose: a new field does not
    /// compile until it is listed here, as per-allele or not.
    fn per_allele(&mut self) -> PerAllele<'_> {
        let Self {
            alleles,
            str_band,
            read_evidence,
            locus_id: _,
            chrom: _,
            pos_1based: _,
            end_1based: _,
            ref_bases: _,
            has_pad_base: _,
            motifs_ref: _,
            struc: _,
            ploidy: _,
            gq: _,
            biallelic_ridge: _,
            sum_repcn_ci: _,
            both_alleles_ge: _,
            capture_lower_bound: _,
            lower_bound_bp: _,
            frameshift: _,
            repeat_mut: _,
            read_counts: _,
            pack_gene: _,
            str_zyg: _,
            read_tech: _,
            str_flags: _,
            low_support: _,
            // One entry per minority component, not per allele.
            mosaic_repcn: _,
            mosaic_frac: _,
            mosaic_switch: _,
            pool_evidence: _,
            hemi_test: _,
        } = self;
        PerAllele {
            alleles,
            str_band,
            read_evidence,
        }
    }

    /// Keeps the alleles `keep` (old positions, in their new order) with all that is theirs.
    fn select_alleles(&mut self, keep: &[usize]) {
        let f = self.per_allele();
        let n = f.alleles.len();
        if f.str_band.len() == n {
            *f.str_band = pick(f.str_band, keep);
        }
        *f.alleles = pick(f.alleles, keep);
        for e in f.read_evidence.iter_mut().flatten() {
            e.allele = (e.allele)
                .and_then(|old| keep.iter().position(|&k| u32::try_from(k) == Ok(old)))
                .and_then(|new| u32::try_from(new).ok());
        }
    }

    /// Drops every allele after the first `n`, with its band and its reads' assignment.
    pub(crate) fn keep_first_alleles(&mut self, n: usize) {
        let keep: Vec<usize> = (0..self.alleles.len().min(n)).collect();
        self.select_alleles(&keep);
    }

    /// The call as every writer prints it: alleles in [`sort_coupled_alleles`] order, each with
    /// its own `STR_BAND` and reads. Borrowed when they are in order already.
    #[must_use]
    pub fn in_output_order(&self) -> Cow<'_, Self> {
        if self.alleles.is_sorted_by(|a, b| output_order(a, b).is_le()) {
            return Cow::Borrowed(self);
        }
        let mut order: Vec<usize> = (0..self.alleles.len()).collect();
        order.sort_by(|&i, &j| output_order(&self.alleles[i], &self.alleles[j]));
        let mut call = self.clone();
        call.select_alleles(&order);
        Cow::Owned(call)
    }
}

fn pick<T: Clone>(from: &[T], at: &[usize]) -> Vec<T> {
    at.iter().filter_map(|&i| from.get(i).cloned()).collect()
}
