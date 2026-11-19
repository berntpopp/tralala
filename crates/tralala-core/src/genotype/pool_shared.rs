//! Shared-pool loci (ws-8b): two loci whose long alleles are both sized by one pool label's
//! pure pairs (sim FRDA and SCA27B, both `GAA`) cannot be told apart. Pool pairs carry no
//! locus, and every split is a fixed point of the refine step, so the split is arbitrary. Each
//! such locus is flagged `POOL_SHARED` (`FILTER=PoolShared`) and its long-allele `REPCI` widened
//! to run from its own reads (no pool pairs) to the whole shared pool. The point estimate stays.

use std::collections::BTreeMap;

use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use super::short::AllocatedIrrEvidence;
use super::{GenotypeConfig, LocusCall, LocusSource, genotype_locus_internal};

/// `STR_FLAGS` entry (and `PoolShared` `FILTER`) of a flagged call.
pub const POOL_SHARED_FLAG: &str = "POOL_SHARED";

/// `VCF` header line of the `PoolShared` `FILTER` (written only with the flag enabled).
pub const POOL_SHARED_META: &str = "##FILTER=<ID=PoolShared,Description=\"The long allele is sized by pooled in-repeat pairs that another locus of the same pool label also claims with no enclosing or spanning reads of its own: the split is not identifiable, REPCI runs from the locus's own reads to the whole shared pool (STR_FLAGS=POOL_SHARED)\">";

/// The `"pool_shared"` sub-section of `"sink_gate"`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct PoolSharedParams {
    /// Flag shared-pool loci and widen their `REPCI` (`true`; output-changing, ws-8b).
    pub enabled: bool,
}

impl PoolSharedParams {
    /// The defaults, `const` for test fixtures.
    pub const DEFAULT: Self = Self { enabled: true };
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

/// Per pool label, the loci holding its pairs whose longest allele is past the read length
/// (no read encloses it); only labels with two or more such loci.
fn holders<'a>(
    allocs: &'a [Alloc],
    calls: &[LocusCall],
    read_lens: &[f64],
) -> BTreeMap<&'a [u8], Vec<usize>> {
    let mut out: BTreeMap<&[u8], Vec<usize>> = BTreeMap::new();
    for (i, alloc) in allocs.iter().enumerate() {
        let long = longest(&calls[i]).map(|k| f64::from(calls[i].alleles[k].allele_bp));
        if !long.is_some_and(|bp| bp > read_lens[i]) {
            continue;
        }
        for (m, _) in alloc.iter().filter(|e| *e.1 > 0) {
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

/// `(repcn, ci_lo, ci_hi)` of the longest allele of `call`.
fn long_cn(call: &LocusCall) -> Option<(u32, u32, u32)> {
    longest(call).map(|k| {
        let a = &call.alleles[k];
        (a.repcn, a.ci_lo, a.ci_hi)
    })
}

/// The `(own reads, whole pool)` long-allele bounds of locus `i` when the pool moves its
/// long allele out of its `REPCI` (it is pool-sized), else `None` (enclosing or spanning
/// reads pin it).
fn pool_bounds<S: LocusSource>(
    src: &S,
    cfg: &GenotypeConfig,
    (call, eta): (&LocusCall, f64),
    whole: Alloc,
) -> Option<(u32, u32)> {
    let (_, lo, hi) = long_cn(call)?;
    let redo = |extra_counts: Alloc| {
        let alloc = AllocatedIrrEvidence {
            extra_counts,
            capture_efficiency: eta,
        };
        src.with_input(|inp| long_cn(&genotype_locus_internal(inp, cfg, &alloc, None)))
    };
    let own = redo(Alloc::new()).unwrap_or((0, 0, lo));
    let all = redo(whole)?;
    (own.0 < lo || all.0 > hi).then_some((own.1.min(lo), all.2.max(hi)))
}

/// Flags (`POOL_SHARED`) the loci of each pool label that two or more pool-sized loci share,
/// widening each one's long-allele `REPCI` to its [`pool_bounds`]. `read_lens`: per locus
/// mean read length (infinite for a locus the short-read model did not call).
pub(super) fn flag_shared<S: LocusSource>(
    inputs: &[S],
    cfg: &GenotypeConfig,
    (allocs, read_lens, eta): (&[Alloc], &[f64], f64),
    mut calls: Vec<LocusCall>,
) -> Vec<LocusCall> {
    if !cfg.short_model.sink_gate.pool_shared.enabled {
        return calls;
    }
    let shared = holders(allocs, &calls, read_lens);
    let mut loci: Vec<usize> = shared.values().flatten().copied().collect();
    loci.sort_unstable();
    loci.dedup();
    let bounds: BTreeMap<usize, (u32, u32)> = loci
        .par_iter()
        .filter_map(|&i| {
            let whole = whole_alloc(i, allocs, &shared);
            pool_bounds(&inputs[i], cfg, (&calls[i], eta), whole).map(|b| (i, b))
        })
        .collect();
    // ponytail: a pinned holder's pairs still count in the others' whole pool (wider CI only).
    let flagged = shared
        .values()
        .filter(|l| l.iter().filter(|i| bounds.contains_key(i)).count() >= 2)
        .flatten()
        .filter(|i| bounds.contains_key(i));
    for &i in flagged {
        let call = &mut calls[i];
        if call.str_flags.iter().any(|f| f == POOL_SHARED_FLAG) {
            continue;
        }
        let (Some(k), Some(&(lo, hi))) = (longest(call), bounds.get(&i)) else {
            continue;
        };
        (call.alleles[k].ci_lo, call.alleles[k].ci_hi) = (lo, hi);
        call.str_flags.push(POOL_SHARED_FLAG.to_owned());
    }
    calls
}
