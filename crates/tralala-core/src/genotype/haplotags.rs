//! Untagged long-read input (`"haplotags"` JSON section, #106).
//!
//! Without `HP` tags the long-read caller sorts reads into the two copies itself from flank
//! het SNVs and the real-read slip kernel (`long_slip`). Where a locus has few SNVs, one-unit
//! hets are still lost somewhat more often (real HG002 ONT at ~14x: 1-2.5 points at
//! dinucleotides). The run then says so: one log line, a
//! `##tralala_haplotags=` header line and a `JSON` provenance note. Calls are not changed.

use serde::{Deserialize, Serialize};

use super::ReadBag;
use super::types::TechMode;
use crate::catalog::LocusSpec;
use crate::num::u64_to_f64;

/// The `"haplotags"` JSON section.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct HaplotagParams {
    /// A long-read run whose spanning reads carry `HP` 1 or 2 below this share gets the note
    /// (`0.5`: a haplotagged run tags most reads; `0` turns it off).
    pub warn_below_share: f64,
}

impl HaplotagParams {
    /// The defaults.
    pub const DEFAULT: Self = Self {
        warn_below_share: 0.5,
    };

    /// Validation rules.
    #[must_use]
    pub(crate) fn rules(self) -> [(&'static str, bool); 1] {
        [(
            "0 <= haplotags.warn_below_share <= 1",
            (0.0..=1.0).contains(&self.warn_below_share),
        )]
    }
}

impl Default for HaplotagParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

/// `(reads with HP 1 or 2, reads)` over the primary reads spanning each locus's repeat
/// (a read spanning two loci counts twice). A plain sum: the same at any thread count.
#[must_use]
pub fn hp_tagged_counts(loci: &[LocusSpec], bags: &[ReadBag]) -> (u64, u64) {
    loci.iter().zip(bags).fold((0, 0), |(t, n), (l, b)| {
        let span = (
            i64::try_from(l.start0).unwrap_or(i64::MAX),
            i64::try_from(l.end).unwrap_or(i64::MAX),
        );
        let (bt, bn) = b.hp_spanning(span);
        (t + bt, n + bn)
    })
}

/// The run's note on untagged long reads.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct HaplotagNote {
    /// `##tralala_haplotags=<...>` header line.
    pub meta: String,
    /// The plain-text advice (log line and `JSON` provenance note).
    pub message: String,
}

/// The note for a long-read run whose spanning reads carry `HP` 1 or 2 at a share under
/// [`HaplotagParams::warn_below_share`]; `None` for short reads, no spanning reads, or a
/// tagged run.
#[must_use]
pub fn untagged_note(
    tech: TechMode,
    (tagged, reads): (u64, u64),
    p: &HaplotagParams,
) -> Option<HaplotagNote> {
    if !tech.is_long_read() || reads == 0 {
        return None;
    }
    let share = u64_to_f64(tagged) / u64_to_f64(reads);
    if share >= p.warn_below_share {
        return None;
    }
    let pct = share * 100.0;
    let advice = if tech == TechMode::HiFi {
        "one-unit heterozygous calls can be slightly less reliable; for best results haplotag the reads (HP tags) with a read-backed phasing tool before calling"
    } else {
        "one-unit heterozygous calls are missed somewhat more often, most on dinucleotide repeats at low depth; for best results haplotag the reads (HP tags) with a read-backed phasing tool before calling"
    };
    let message = format!(
        "input reads are mostly not haplotagged ({pct:.1}% of {reads} spanning reads carry HP 1 or 2); tralala phases reads from nearby SNVs, but at loci with few nearby SNVs {advice}"
    );
    let meta = format!(
        "##tralala_haplotags=<TaggedShare={share:.3},SpanningReads={reads},Description=\"{message}\">"
    );
    Some(HaplotagNote { meta, message })
}

#[cfg(test)]
#[path = "haplotags_tests.rs"]
mod tests;
