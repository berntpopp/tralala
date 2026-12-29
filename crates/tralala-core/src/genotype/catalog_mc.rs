//! How TRGT-catalogue calls report `MC` and `REPCN` (`"catalog_mc"` JSON section, ws-38).
//!
//! A catalogue `STRUC` such as HTT's `(CAG)nCAACAGCCGCCA(CCG)n` holds literal bases between
//! its tracts. The caller counts pure tract units; TRGT (and the tralala-sim truth, tune v5.3/v5.4
//! `MC` `15_9,42_9` for 13/40 pure CAG) gives every unit of the allele, literal units included,
//! to its nearest motif (`CAA`, `CAG` -> `CAG`; `CCG`, `CCA` -> `CCG`), so catalogue `MC` was
//! 2 short per motif at HTT (48/56 tune alleles). `REPCN` of a multi-motif catalogue locus has no
//! counted segment to follow: TRGT itself reports per-motif `MC` and a total length.
//! It applies to every catalogue locus with a TRGT-syntax `STRUC`: TRGT BED and a BED whose 4th
//! column is a `STRUC`. Pack loci (their own segment chain and counted segments) and
//! ExpansionHunter `STRUC`s (`(CAG)*`, per-variant pure counts) are left as called. The call's
//! other unit fields (`ALLR`, `ALIQR`, `SUMCI`, `BOTH_GE`, `MOSAIC_REPCN`) and spanning reads'
//! units move with `REPCN`.

use serde::{Deserialize, Serialize};

use crate::genotype::read_evidence::EvidenceKind;
use crate::genotype::types::{CalledAllele, LocusCall, UnitSpread};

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
    /// The first `MOTIFS` entry's `MC` (HTT: the CAG count); the `CI` moves with it. Only for a
    /// `STRUC` of two or more tracts with one `MOTIFS` entry each (not an IUPAC `(GCN)n`, whose
    /// first expanded motif is no tract); otherwise, and for an allele whose `MC` is unknown
    /// (empty), `REPCN` is the total.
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
    /// interruption (`1`: HTT's `CAA` and `CCA` are one base off `CAG` and `CCG`); a unit also
    /// needs fewer than half its bases off, so a 1-2 bp motif's literal is a spacer. A literal with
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
        if let Some(extra) = literal_units(&c.struc, &c.motifs_ref, p.max_unit_mismatches) {
            convert(c, &extra, p);
        }
    }
    calls
}

/// `c` in the `p` convention, its interruption literals holding `extra` units per motif.
fn convert(c: &mut LocusCall, extra: &[u32], p: CatalogMcParams) {
    let extra = match p.convention {
        CatalogMcConvention::Pure => vec![0; extra.len()],
        CatalogMcConvention::NearestMotif => extra.to_vec(),
    };
    let first = p.repcn == CatalogRepcn::FirstMotif && one_motif_per_tract(c);
    // No literal unit to add: a `total` call stays exactly as called.
    if !first && extra.iter().all(|&e| e == 0) {
        return;
    }
    let shifts: Vec<i64> = (c.alleles.iter_mut())
        .map(|a| convert_allele(a, &extra, first))
        .collect();
    move_unit_fields(c, &shifts);
    if let std::borrow::Cow::Owned(sorted) = c.in_output_order() {
        *c = sorted;
    }
}

/// `a` in the convention (its reads' `spread`, `ALLR` and `ALIQR`, moved with it), returning its
/// `REPCN` shift. An unknown `MC` (empty) takes the
/// total: its literal units are known even when its tract split is not.
fn convert_allele(a: &mut CalledAllele, extra: &[u32], first: bool) -> i64 {
    let old = a.repcn;
    a.repcn = if a.motif_counts.len() == extra.len() {
        (a.motif_counts.iter_mut().zip(extra)).for_each(|(m, e)| *m += e);
        match a.motif_counts.first() {
            Some(&m) if first => m,
            _ => a.motif_counts.iter().sum(),
        }
    } else {
        a.repcn + extra.iter().sum::<u32>()
    };
    let d = i64::from(a.repcn) - i64::from(old);
    let ci_hi = if a.ci_open() {
        CalledAllele::OPEN_CI_HI
    } else {
        moved(a.ci_hi, d)
    };
    (a.ci_lo, a.ci_hi) = (moved(a.ci_lo, d), ci_hi);
    a.spread = a.spread.map(|s| UnitSpread {
        min: moved(s.min, d),
        q1: moved(s.q1, d),
        q3: moved(s.q3, d),
        max: moved(s.max, d),
        support: s.support,
    });
    d
}

/// The call's other `REPCN`-scale fields moved with its alleles' `shifts`: `SUMCI` by their
/// sum, `BOTH_GE` by the smallest, `MOSAIC_REPCN` (expanded components) by the longest
/// allele's, a spanning read's units by its allele's (else the smallest). A partial's units stay:
/// pure units are still a lower bound on the total.
fn move_unit_fields(c: &mut LocusCall, shifts: &[i64]) {
    let (sum, min) = (
        shifts.iter().sum(),
        shifts.iter().copied().min().unwrap_or(0),
    );
    let longest = (c.alleles.iter().zip(shifts)).max_by_key(|(a, _)| a.repcn);
    let top = longest.map_or(min, |(_, &d)| d);
    if let Some((s, lo, hi)) = c.sum_repcn_ci.as_mut() {
        (*s, *lo, *hi) = (moved(*s, sum), moved(*lo, sum), moved(*hi, sum));
    }
    c.both_alleles_ge = c.both_alleles_ge.map(|g| moved(g, min));
    c.mosaic_repcn.iter_mut().for_each(|m| *m = moved(*m, top));
    for e in c.read_evidence.iter_mut().flatten() {
        if e.kind == EvidenceKind::Spanning {
            let i = e.allele.and_then(|i| usize::try_from(i).ok());
            e.units = moved(
                e.units,
                i.and_then(|i| shifts.get(i)).copied().unwrap_or(min),
            );
        }
    }
}

fn moved(x: u32, d: i64) -> u32 {
    u32::try_from((i64::from(x) + d).max(0)).unwrap_or(u32::MAX)
}

/// Whether `c`'s `STRUC` has two or more repeat groups listing one motif each per
/// `motifs_ref` entry: `first_motif` is then the first tract's count. An IUPAC `(GCN)n`
/// expands to four motifs, of which the first (`GCA`) is no tract.
fn one_motif_per_tract(c: &LocusCall) -> bool {
    let Some(tokens) = super::split::struc_tokens(&c.struc) else {
        return false;
    };
    let groups: Vec<&str> = (tokens.into_iter()).filter(|t| t.0).map(|t| t.1).collect();
    let listed = (groups.iter())
        .flat_map(|g| g.trim_start_matches('(').trim_end_matches(")n").split(','))
        .count();
    groups.len() >= 2 && listed == c.motifs_ref.len()
}

/// Per motif, the units of the TRGT `STRUC`'s interruption literals nearest to it (each literal
/// cut into whole units from its start; a literal counts only when every unit is within
/// `max_mm` mismatches of a motif and under half its length off); `None` for an ExpansionHunter or unparsed `STRUC` or motifs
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
        // A unit half its motif or more off is no interruption (1-2 bp motifs).
        if near.iter().any(|&(d, _)| d > max_mm || 2 * d >= unit) {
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
