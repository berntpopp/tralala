//! Insert histogram window (`"insert_window"` JSON section, ws-7i): the flank pairs whose
//! fragments lie wholly in a fixed window around the locus, Horvitz-Thompson weighted by their
//! exact start positions there.

use serde::{Deserialize, Serialize};

use crate::catalog::LocusSpec;
use crate::num::i64_to_f64;

/// The `"insert_window"` JSON section.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct InsertWindowParams {
    /// Flank bp each side of the locus (`1500`, the smallest short-read harvest pad): a fragment
    /// wholly inside has both mates harvested whatever its length, so its start positions are
    /// known exactly. The covered span of all reads was not: one stray read megabases away
    /// flattened the weights and thinned the upper insert tail (spanning sizes one unit low).
    /// `0`: no fragment fits, so the insert sizes are not learned but the read length's default.
    pub flank_bp: u64,
}

impl InsertWindowParams {
    /// The defaults.
    pub const DEFAULT: Self = Self { flank_bp: 1_500 };

    /// `[start, end)` reference window of the insert histogram around `locus`.
    #[must_use]
    pub(crate) fn window(self, locus: &LocusSpec) -> (i64, i64) {
        let lo = locus.start0.saturating_sub(self.flank_bp);
        let hi = locus.end.saturating_add(self.flank_bp);
        (
            i64::try_from(lo).unwrap_or(0),
            i64::try_from(hi).unwrap_or(i64::MAX),
        )
    }
}

impl Default for InsertWindowParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

/// Start positions in `win` of a fragment of `x` bp wholly inside it, less those overlapping
/// `excl` (longer fragments overlap the left-out locus pairs more often).
pub(crate) fn ht_positions(x: i64, win: (i64, i64), excl: Option<(i64, i64)>) -> f64 {
    let all = (win.1 - win.0 - x + 1).max(0);
    let hit = excl.map_or(0, |(b, e)| {
        (e.min(win.1 - x + 1) - (b - x + 1).max(win.0)).max(0)
    });
    i64_to_f64((all - hit).max(1))
}

#[cfg(test)]
mod tests {
    use super::ht_positions;

    #[test]
    fn positions_drop_fragments_overlapping_the_locus() {
        // 1000 bp window, 100 bp fragment: 901 starts; 40 bp locus at 500 hits starts 401..=539.
        assert!((ht_positions(100, (0, 1000), None) - 901.0).abs() < 1e-9);
        assert!((ht_positions(100, (0, 1000), Some((500, 540))) - 762.0).abs() < 1e-9);
        assert!((ht_positions(2000, (0, 1000), None) - 1.0).abs() < 1e-9);
    }
}
