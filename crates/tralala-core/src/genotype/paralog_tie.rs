//! Paralog-tied short alleles (`"paralog_tie"` JSON section, #89).
//!
//! A pack paralog with the locus's repeat and flanks (GOLGA8B for GOLGA8A) maps its reads
//! equally well to both copies (`MAPQ` 0: the aligner's score ties the secondary). Their short
//! allele may be the paralog's: beside an expansion the locus carrying one copy (a common
//! heterozygous deletion) was called `ref/expansion`. Such a short allele is left unresolved.

use serde::{Deserialize, Serialize};

use super::CalledAllele;
use super::fragment::ClassifiedFragments;
use crate::catalog::LocusSpec;

/// `STR_FLAGS` value of a call whose short allele was left unresolved.
pub const PARALOG_UNRESOLVED_FLAG: &str = "PARALOG_UNRESOLVED";

/// `VCF` header line for [`PARALOG_UNRESOLVED_FLAG`] (written when a call carries it).
pub const PARALOG_UNRESOLVED_META: &str = "##tralala_str_flag=<ID=PARALOG_UNRESOLVED,Description=\"Short reads at a locus whose pack declares a paralog: every read of the short allele maps equally well to the paralog (MAPQ <= paralog_tie.max_tied_mapq), so it may be the paralog's; beside an expansion no read encloses, that allele is unresolved (GT ./1)\">";

/// The `"paralog_tie"` JSON section.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct ParalogTieParams {
    /// A fragment at or under this `MAPQ` maps as well to the paralog (`0`, `bwa`'s `AS == XS`).
    pub max_tied_mapq: u8,
    /// Enclosing fragments above `max_tied_mapq` the short allele needs to stay (`1`); `0` turns
    /// the rule off.
    pub min_placed_fragments: usize,
}

impl ParalogTieParams {
    /// The defaults.
    pub const DEFAULT: Self = Self {
        max_tied_mapq: 0,
        min_placed_fragments: 1,
    };

    /// Drops the short allele of a het `alleles` (sorted) at a paralog locus when fewer than
    /// `min_placed_fragments` of its enclosing fragments (one-unit stutter) are placed above
    /// `max_tied_mapq` and no fragment encloses the longer allele (in-repeat reads size it).
    /// Returns whether it did.
    pub(crate) fn unresolve(
        self,
        alleles: &mut Vec<CalledAllele>,
        locus: &LocusSpec,
        frags: &ClassifiedFragments,
    ) -> bool {
        let [short, long] = alleles.as_slice() else {
            return false;
        };
        let near =
            |n: u32| (frags.enclosing.iter()).filter(move |e| e.best_decomp.repcn.abs_diff(n) <= 1);
        let placed = near(short.repcn)
            .filter(|e| e.mapq > self.max_tied_mapq)
            .count();
        let tied = self.min_placed_fragments > 0
            && !locus.paralogs.is_empty()
            && long.repcn > short.repcn.saturating_add(1)
            && placed < self.min_placed_fragments
            && near(long.repcn).next().is_none();
        if tied {
            alleles.remove(0);
        }
        tied
    }
}

impl Default for ParalogTieParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}
