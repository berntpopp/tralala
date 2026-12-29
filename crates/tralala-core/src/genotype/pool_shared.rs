//! Shared-pool loci (ws-8b): two loci whose long alleles are both sized by one pool label's
//! pure pairs (sim FRDA and SCA27B, both `GAA`) cannot be told apart. Pool pairs carry no
//! locus, and every split is a fixed point of the refine step, so the split is arbitrary. Each
//! such locus is flagged `POOL_SHARED` (`FILTER=PoolShared`) and its long-allele `REPCI` widened
//! to run from its own reads (no pool pairs) to the whole shared pool. The point estimate stays.

use std::collections::{BTreeMap, BTreeSet};

use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use super::short::AllocatedIrrEvidence;
use super::{
    CalledAllele, GenotypeConfig, LocalPairs, LocusCall, LocusSource, ShortPrep,
    genotype_locus_internal, prep_needs_reads, with_locus_input,
};
use crate::num::{f64_to_u32_clamped, usize_to_f64};

/// `STR_FLAGS` entry (and `PoolShared` `FILTER`) of a flagged call.
pub const POOL_SHARED_FLAG: &str = "POOL_SHARED";

/// `VCF` header line of the `PoolShared` `FILTER` (written when a call carries the flag).
pub const POOL_SHARED_META: &str = "##FILTER=<ID=PoolShared,Description=\"The long allele is sized by pooled in-repeat pairs that another locus of the same pool label also claims with no enclosing or spanning reads of its own: the split is not identifiable, REPCI runs from the locus's own reads to the whole shared pool (STR_FLAGS=POOL_SHARED)\">";

/// The `"pool_shared"` sub-section of `"sink_gate"`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct PoolSharedParams {
    /// Flag shared-pool loci and widen their `REPCI` (`true`; output-changing, ws-8b).
    pub enabled: bool,
    /// A label is shared only between loci it supplies at least this share of the pooled
    /// pairs to (`0.5`: the label that sizes the locus). `HTT`'s few `CNG` junction pairs beside
    /// its `AGC` bulk do not tie it to the `GCN` loci, whose split by sequence is identifiable.
    pub min_label_frac: f64,
}

impl PoolSharedParams {
    /// The defaults, `const` for test fixtures.
    pub const DEFAULT: Self = Self {
        enabled: true,
        min_label_frac: 0.5,
    };
}

impl Default for PoolSharedParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

type Alloc = BTreeMap<Vec<u8>, u32>;

/// Index of the longest allele.
fn longest(call: &LocusCall) -> Option<usize> {
    (0..call.alleles.len()).max_by_key(|&i| call.alleles[i].allele_bp)
}

/// Per pool label, the `supra` loci (longest allele past the read length: no read encloses
/// it) that take at least `min_frac` of their pooled pairs from the label; only labels with
/// two or more such loci.
fn holders<'a>(
    allocs: &'a [Alloc],
    supra: &[bool],
    min_frac: f64,
) -> BTreeMap<&'a [u8], Vec<usize>> {
    let mut out: BTreeMap<&[u8], Vec<usize>> = BTreeMap::new();
    for (i, alloc) in allocs.iter().enumerate().filter(|(i, _)| supra[*i]) {
        let total = f64::from(alloc.values().sum::<u32>());
        let bulk = |c: u32| c > 0 && f64::from(c) >= min_frac * total;
        for (m, _) in alloc.iter().filter(|e| bulk(*e.1)) {
            out.entry(m.as_slice()).or_default().push(i);
        }
    }
    out.retain(|_, v| v.len() >= 2);
    out
}

/// Locus `i`'s allocation with every label it shares replaced by that label's whole share.
fn whole_alloc(i: usize, allocs: &[Alloc], shared: &BTreeMap<&[u8], Vec<usize>>) -> Alloc {
    let mut out = allocs[i].clone();
    for (m, loci) in shared.iter().filter(|(_, l)| l.contains(&i)) {
        let total = loci.iter().filter_map(|&j| allocs[j].get(*m)).sum();
        out.insert(m.to_vec(), total);
    }
    out
}

/// `(repcn, ci_lo, ci_hi)` per allele of a call, in its allele order (empty: no call).
type Cns = Vec<(u32, u32, u32)>;

fn cns(call: &LocusCall) -> Cns {
    let cn = |a: &CalledAllele| (a.repcn, a.ci_lo, a.ci_hi);
    call.alleles.iter().map(cn).collect()
}

/// A locus's own local pure pairs per label, scaled back from thinning: the split never takes
/// them from it (`pool_with_local_pairs`), so its own-read bound keeps them.
pub(super) fn own_pairs(locals: &LocalPairs, thin_ratio: f64) -> Alloc {
    let scaled = |n: usize| f64_to_u32_clamped((usize_to_f64(n) / thin_ratio.max(1e-6)).round());
    (locals.iter())
        .map(|(m, q)| (m.clone(), scaled(q.len())))
        .filter(|e| e.1 > 0)
        .collect()
}

/// Per locus: mean read length (infinite where the short-read model did not prepare it) and
/// its [`own_pairs`].
pub(super) fn prep_facts(preps: &[Option<ShortPrep>]) -> Vec<(f64, Alloc)> {
    let fact = |p: &ShortPrep| (p.profile.mean_read_len, p.own_pairs.clone());
    (preps.iter())
        .map(|p| p.as_ref().map_or((f64::INFINITY, Alloc::new()), fact))
        .collect()
}

/// The pass-1 state of the loci [`flag_shared`] may re-run: those whose pool label another locus
/// takes too. The final calls use up the rest.
pub(super) fn rerun_preps(
    allocs: &[Alloc],
    preps: &[Option<ShortPrep>],
    cfg: &GenotypeConfig,
) -> BTreeMap<usize, ShortPrep> {
    let ps = cfg.short_model.sink_gate.pool_shared;
    if !ps.enabled {
        return BTreeMap::new();
    }
    let shared = holders(allocs, &vec![true; allocs.len()], ps.min_label_frac);
    let loci: BTreeSet<usize> = shared.into_values().flatten().collect();
    (loci.into_iter())
        .filter_map(|i| Some((i, preps.get(i)?.clone()?)))
        .collect()
}

/// Reads pin the longest allele (`lo..=hi`) when both re-runs call it and neither moves it
/// out: its own reads do not fall below `lo`, the whole pool does not push past `hi`. A
/// re-run with no call pins nothing.
fn pinned((own, whole): (&Cns, &Cns), (lo, hi): (u32, u32)) -> bool {
    let top = |c: &Cns| c.iter().map(|x| x.0).max();
    matches!((top(own), top(whole)), (Some(o), Some(w)) if o >= lo && w <= hi)
}

/// The `(own reads, whole pool)` re-run alleles of a pool-sized locus, else `None` (its
/// reads pin it, [`pinned`]).
fn pool_bounds<S: LocusSource>(
    src: &S,
    cfg: &GenotypeConfig,
    (call, eta, prep): (&LocusCall, f64, Option<&ShortPrep>),
    (own, whole): (Alloc, Alloc),
) -> Option<(Cns, Cns)> {
    let k = longest(call)?;
    let redo = |extra_counts: Alloc| {
        let alloc = AllocatedIrrEvidence {
            extra_counts,
            capture_efficiency: eta,
        };
        with_locus_input(src, prep_needs_reads(src.locus(), prep), |inp| {
            cns(&genotype_locus_internal(inp, cfg, &alloc, prep.cloned()))
        })
    };
    let runs = (redo(own), redo(whole));
    let span = (call.alleles[k].ci_lo, call.alleles[k].ci_hi);
    (!pinned((&runs.0, &runs.1), span)).then_some(runs)
}

/// Flags `call` and widens every allele past `read_len` from the own-read re-run's `ci_lo` to
/// the whole-pool re-run's `ci_hi` at the same rank (the current end where a re-run has no such
/// allele), and `SUMCI` to the sum of the widened intervals.
fn widen(call: &mut LocusCall, read_len: f64, (own, whole): &(Cns, Cns)) {
    for (k, a) in call.alleles.iter_mut().enumerate() {
        if f64::from(a.allele_bp) > read_len {
            a.ci_lo = own.get(k).map_or(a.ci_lo, |c| c.1.min(a.ci_lo));
            a.ci_hi = whole.get(k).map_or(a.ci_hi, |c| c.2.max(a.ci_hi));
        }
    }
    if let Some((sum, lo, hi)) = call.sum_repcn_ci {
        let add =
            |f: fn(&CalledAllele) -> u32| call.alleles.iter().map(f).fold(0, u32::saturating_add);
        call.sum_repcn_ci = Some((sum, lo.min(add(|a| a.ci_lo)), hi.max(add(|a| a.ci_hi))));
    }
    call.str_flags.push(POOL_SHARED_FLAG.to_owned());
}

/// Flags (`POOL_SHARED`) the loci of each pool label that two or more pool-sized loci share,
/// widening each one ([`widen`]). `facts`: [`prep_facts`]; `preps`: [`rerun_preps`].
pub(super) fn flag_shared<S: LocusSource>(
    inputs: &[S],
    cfg: &GenotypeConfig,
    (allocs, facts, eta): (&[Alloc], &[(f64, Alloc)], f64),
    (mut calls, preps): (Vec<LocusCall>, BTreeMap<usize, ShortPrep>),
) -> Vec<LocusCall> {
    let ps = cfg.short_model.sink_gate.pool_shared;
    if !ps.enabled {
        return calls;
    }
    let supra: Vec<bool> = (calls.iter().zip(facts))
        .map(|(c, f)| longest(c).is_some_and(|k| f64::from(c.alleles[k].allele_bp) > f.0))
        .collect();
    let shared = holders(allocs, &supra, ps.min_label_frac);
    let loci: BTreeSet<usize> = shared.values().flatten().copied().collect();
    let bounds: BTreeMap<usize, (Cns, Cns)> = (loci.into_par_iter())
        .filter_map(|i| {
            let runs = (facts[i].1.clone(), whole_alloc(i, allocs, &shared));
            pool_bounds(&inputs[i], cfg, (&calls[i], eta, preps.get(&i)), runs).map(|b| (i, b))
        })
        .collect();
    // ponytail: a pinned holder's pairs still count in the others' whole pool (wider CI only).
    let flagged: BTreeSet<usize> = (shared.values())
        .filter(|l| l.iter().filter(|i| bounds.contains_key(i)).count() >= 2)
        .flatten()
        .filter(|i| bounds.contains_key(i))
        .copied()
        .collect();
    for i in flagged {
        if let Some(b) = bounds.get(&i) {
            widen(&mut calls[i], facts[i].0, b);
        }
    }
    calls
}

/// `meta` plus the `PoolShared` and `ParUnresolved` `FILTER` lines (and the `THIN_PM1`, `LONGER_READS`, `EXPANSION_EVIDENCE`, `PARTIAL_CLASS_<CLASS>` flag lines) when a call
/// carries the flag.
pub(crate) fn header_meta(meta: &[String], calls: &[LocusCall]) -> Vec<String> {
    let used = |flag: &str| (calls.iter()).any(|c| c.str_flags.iter().any(|f| f == flag));
    let mut out = meta.to_vec();
    out.extend(used(POOL_SHARED_FLAG).then(|| POOL_SHARED_META.to_owned()));
    let thin = super::pass_gq::THIN_PM1_FLAG;
    out.extend(used(thin).then(|| super::pass_gq::THIN_PM1_META.to_owned()));
    let longer = super::amplicon_bound::LONGER_READS_FLAG;
    out.extend(used(longer).then(|| super::amplicon_bound::LONGER_READS_META.to_owned()));
    let hemi = super::hemizygous::HEMIZYGOUS_FLAG;
    out.extend(used(hemi).then(|| super::hemizygous::HEMIZYGOUS_META.to_owned()));
    if calls.iter().any(|c| c.hemi_test.is_some()) {
        out.extend(super::hemizygous::HEMI_TEST_META.map(str::to_owned));
    }
    let tie = super::paralog_tie::PARALOG_UNRESOLVED_FLAG;
    out.extend(used(tie).then(|| super::paralog_tie::PARALOG_UNRESOLVED_META.to_owned()));
    let par = super::par_split::PAR_UNRESOLVED_FLAG;
    out.extend(used(par).then(|| super::par_split::PAR_UNRESOLVED_META.to_owned()));
    let odd = super::reference_mismatch::REFERENCE_MISMATCH_FLAG;
    out.extend(used(odd).then(|| super::reference_mismatch::REFERENCE_MISMATCH_META.to_owned()));
    let ev = super::expansion_evidence::EXPANSION_EVIDENCE_FLAG;
    out.extend(used(ev).then(|| super::expansion_evidence::EXPANSION_EVIDENCE_META.to_owned()));
    out.extend(super::long::second_allele::header_lines(calls));
    let partial = super::short::PARTIAL_CLASS_FLAG;
    let classes: BTreeSet<&str> = (calls.iter().flat_map(|c| &c.str_flags))
        .filter(|f| f.starts_with(partial))
        .map(String::as_str)
        .collect();
    out.extend(classes.into_iter().map(super::short::partial_class_meta));
    out
}

#[cfg(test)]
mod tests {
    use super::{Alloc, holders, pinned};

    fn alloc(pairs: &[(&str, u32)]) -> Alloc {
        pairs
            .iter()
            .map(|(m, c)| (m.as_bytes().to_vec(), *c))
            .collect()
    }

    /// `HTT` (`AGC` bulk, a few `CNG` junction pairs) is not tied to the `GCN` loci (`CNG`
    /// bulk), which share their label with each other; an enclosed locus shares nothing.
    #[test]
    fn a_label_is_shared_only_by_loci_it_mostly_sizes() {
        let allocs = [
            alloc(&[("AGC", 30), ("CNG", 6)]),
            alloc(&[("CNG", 40)]),
            alloc(&[("CNG", 35), ("AGC", 2)]),
            alloc(&[("CNG", 9)]),
        ];
        let shared = holders(&allocs, &[true, true, true, false], 0.5);
        assert_eq!(shared.get(b"CNG".as_slice()), Some(&vec![1, 2]));
        assert_eq!(shared.len(), 1);
        let loose = holders(&allocs, &[true; 4], 0.1);
        assert_eq!(loose.get(b"CNG".as_slice()).map(Vec::len), Some(4));
    }

    /// Review 4: a re-run with no call pins nothing, so its locus still counts as a holder;
    /// only two calls that both stay inside `REPCI` pin it.
    #[test]
    fn a_no_call_rerun_pins_nothing() {
        let call = vec![(20, 20, 20), (300, 250, 350)];
        let none = Vec::new();
        assert!(!pinned((&none, &call), (250, 350)));
        assert!(!pinned((&call, &none), (250, 350)));
        assert!(pinned((&call, &call), (250, 350)));
        let pushed = vec![(20, 20, 20), (400, 380, 420)];
        assert!(!pinned((&call, &pushed), (250, 350)));
    }
}
