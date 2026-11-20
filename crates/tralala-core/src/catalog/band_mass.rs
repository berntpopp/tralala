//! Population mass a pack's empirical length pmf cut away (sim `docs/locus-pack.md`, "Population
//! lengths"): fractions of all source alleles before cutting, the pmf keeping the rest.

use crate::error::CoreError;

/// Cut masses of an `empirical` length prior; `kept` (the pmf's share) is `1 - below - above -
/// dropped`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BandMasses {
    /// Fraction of all source alleles below the normal band's minimum.
    pub below: f64,
    /// Fraction of all source alleles above the normal band's maximum.
    pub above: f64,
    /// Fraction inside the band dropped with bins under 5 alleles.
    pub dropped: f64,
    /// Curation judged most of `above` a source genotyping artefact, not a population tail.
    pub above_artefact: bool,
}

impl BandMasses {
    /// The pmf's share of all source alleles, clamped to `[0, 1]`.
    #[must_use]
    pub fn kept(&self) -> f64 {
        (1.0 - self.below - self.above - self.dropped).clamp(0.0, 1.0)
    }
}

/// Validates the raw `[below, above, dropped]` masses and artefact flag: all three or none, each
/// in `[0, 1]`, the flag only `true` and only with the masses.
pub(crate) fn compile(
    masses: [Option<f64>; 3],
    artefact: Option<bool>,
) -> Result<Option<BandMasses>, CoreError> {
    let bad = |m: &str| Err(CoreError::InvalidCatalog(format!("empirical length: {m}")));
    if artefact == Some(false) {
        return bad("above_band_artefact may only be true");
    }
    if masses.iter().flatten().any(|m| !(0.0..=1.0).contains(m)) {
        return bad("band mass not in [0, 1]");
    }
    match masses {
        [Some(below), Some(above), Some(dropped)] => Ok(Some(BandMasses {
            below,
            above,
            dropped,
            above_artefact: artefact == Some(true),
        })),
        [None, None, None] if artefact.is_none() => Ok(None),
        _ => bad("below/above/dropped band masses come together (and the artefact flag with them)"),
    }
}

#[cfg(test)]
mod tests {
    use super::{BandMasses, compile};

    #[test]
    fn masses_compile_all_or_none() {
        let full = compile([Some(0.1), Some(0.2), Some(0.05)], Some(true));
        let want = BandMasses {
            below: 0.1,
            above: 0.2,
            dropped: 0.05,
            above_artefact: true,
        };
        assert!(matches!(full, Ok(Some(m)) if m == want));
        assert!(matches!(full, Ok(Some(m)) if (m.kept() - 0.65).abs() < 1e-12));
        assert!(matches!(compile([None; 3], None), Ok(None)));
        assert!(compile([Some(0.1), None, None], None).is_err());
        assert!(compile([None; 3], Some(true)).is_err());
        assert!(compile([Some(0.0); 3], Some(false)).is_err());
        assert!(compile([Some(-0.1), Some(0.0), Some(0.0)], None).is_err());
        assert!(compile([Some(0.0), Some(1.5), Some(0.0)], None).is_err());
        assert!(compile([Some(f64::NAN), Some(0.0), Some(0.0)], None).is_err());
    }
}
