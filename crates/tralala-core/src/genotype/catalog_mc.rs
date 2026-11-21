//! How TRGT-catalogue calls report `MC` and `REPCN` (`"catalog_mc"` JSON section, ws-38).
//!
//! A catalogue `STRUC` such as HTT's `(CAG)nCAACAGCCGCCA(CCG)n` holds literal bases between
//! its tracts. The caller counts pure tract units; TRGT (and the tralala-sim truth, tune v5.3/v5.4
//! `MC` `15_9,42_9` for 13/40 pure CAG) gives every unit of the allele, literal units included,
//! to its nearest motif (`CAA`, `CAG` -> `CAG`; `CCG`, `CCA` -> `CCG`), so catalogue `MC` was
//! 2 short per motif at HTT (48/56 tune alleles). `REPCN` of a multi-motif catalogue locus has no
//! counted segment to follow: TRGT itself reports per-motif `MC` and a total length.
//! Pack loci (their own segment chain and counted segments) and ExpansionHunter `STRUC`s
//! (`(CAG)*`, per-variant pure counts) are left as called.

use serde::{Deserialize, Serialize};

use crate::genotype::types::LocusCall;

/// `MC` convention of a TRGT-catalogue call.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CatalogMcConvention {
    /// Pure tract units only (the output before ws-38).
    Pure,
    /// Every interruption-literal unit too, given to the motif it is nearest by Hamming
    /// distance (first listed motif on a tie), as TRGT and the sim truth count. Default: user
    /// decision 2026-11-21, TRGT convention; ws-38.
    #[default]
    NearestMotif,
}

/// What `REPCN` of a TRGT-catalogue call counts.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CatalogRepcn {
    /// The sum of the allele's `MC`: its total length in units, TRGT's total length (`AL`) in
    /// units when all motifs share a length (with `pure` the pre-ws-38 output). Default: user
    /// decision 2026-11-21, TRGT convention; ws-38.
    #[default]
    Total,
    /// The first `MOTIFS` entry's `MC` (HTT: the CAG count); the `CI` moves with it.
    FirstMotif,
}

/// The `"catalog_mc"` JSON section.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct CatalogMcParams {
    /// `MC` convention (`nearest_motif`).
    pub convention: CatalogMcConvention,
    /// `REPCN` meaning (`total`).
    pub repcn: CatalogRepcn,
    /// Most mismatches a literal unit may have to its nearest motif for the literal to be an
    /// interruption (`1`: HTT's `CAA` and `CCA` are one base off `CAG` and `CCG`). A literal with
    /// any farther unit is a spacer and adds no unit (ARX's 84 bp literal is not 28 `GCC`).
    pub max_unit_mismatches: usize,
}

impl Default for CatalogMcParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

impl CatalogMcParams {
    /// The defaults.
    pub const DEFAULT: Self = Self {
        convention: CatalogMcConvention::NearestMotif,
        repcn: CatalogRepcn::Total,
        max_unit_mismatches: 1,
    };
}

/// `calls` with every TRGT-catalogue call's `MC` and `REPCN` in the `p` convention.
pub(crate) fn report(mut calls: Vec<LocusCall>, p: CatalogMcParams) -> Vec<LocusCall> {
    for c in calls.iter_mut().filter(|c| c.pack_gene.is_none()) {
        let Some(extra) = literal_units(&c.struc, &c.motifs_ref, p.max_unit_mismatches) else {
            continue;
        };
        let extra = match p.convention {
            CatalogMcConvention::Pure => vec![0; extra.len()],
            CatalogMcConvention::NearestMotif => extra,
        };
        // No literal unit to add: a `total` call stays exactly as called.
        if p.repcn == CatalogRepcn::Total && extra.iter().all(|&e| e == 0) {
            continue;
        }
        for a in &mut c.alleles {
            let old = i64::from(a.repcn);
            // An unknown split (empty `MC`) still gains the literal units in its total.
            let new = if a.motif_counts.len() == extra.len() {
                (a.motif_counts.iter_mut().zip(&extra)).for_each(|(m, e)| *m += e);
                match p.repcn {
                    CatalogRepcn::Total => a.motif_counts.iter().sum(),
                    CatalogRepcn::FirstMotif => a.motif_counts.first().copied().unwrap_or(0),
                }
            } else {
                match p.repcn {
                    CatalogRepcn::Total => a.repcn + extra.iter().sum::<u32>(),
                    CatalogRepcn::FirstMotif => a.repcn,
                }
            };
            let shift = |x: u32| u32::try_from((i64::from(x) + i64::from(new) - old).max(0));
            (a.ci_lo, a.ci_hi) = (shift(a.ci_lo).unwrap_or(0), shift(a.ci_hi).unwrap_or(0));
            a.repcn = new;
        }
    }
    calls
}

/// Per motif, the units of the TRGT `STRUC`'s interruption literals nearest to it (each literal
/// cut into whole units from its start; a literal counts only when every unit is within
/// `max_mm` mismatches of a motif); `None` for an ExpansionHunter or unparsed `STRUC` or motifs
/// of several lengths.
// ponytail: motifs of one length only (every catalogued compound we have); a mixed-length
// `STRUC` keeps pure counts until a TRGT-style alignment of its literals is needed.
fn literal_units(struc: &str, motifs: &[Vec<u8>], max_mm: usize) -> Option<Vec<u32>> {
    let unit = motifs.first()?.len();
    if unit == 0 || motifs.iter().any(|m| m.len() != unit) {
        return None;
    }
    let mut out = vec![0_u32; motifs.len()];
    for (_, lit) in super::split::struc_tokens(struc)?
        .into_iter()
        .filter(|t| !t.0)
    {
        let near: Vec<(usize, usize)> = (lit.as_bytes().chunks_exact(unit))
            .filter_map(|chunk| {
                let dist = |m: &Vec<u8>| chunk.iter().zip(m).filter(|(a, b)| a != b).count();
                (motifs.iter().enumerate()).map(|(k, m)| (dist(m), k)).min()
            })
            .collect();
        if near.iter().any(|&(d, _)| d > max_mm) {
            continue;
        }
        for (_, k) in near {
            *out.get_mut(k)? += 1;
        }
    }
    Some(out)
}

#[cfg(test)]
#[path = "catalog_mc_tests.rs"]
mod tests;
