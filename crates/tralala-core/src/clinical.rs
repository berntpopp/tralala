//! Clinical band (`INFO/STR_BAND`) and zygosity (`INFO/STR_ZYG`) for pack-compiled loci
//! (design §4.9; precedence rule sim #86 in `tralala-sim/docs/locus-pack.md`).

use serde::{Deserialize, Serialize};

/// One copy-number band `[min, max]` (`max = None`: open-ended).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Band {
    /// Band label (`normal`, `intermediate`, `premutation`, `pathogenic`, ...).
    pub label: String,
    /// Inclusive lower bound in counted units.
    pub min: u32,
    /// Inclusive upper bound, `None` when open-ended.
    pub max: Option<u32>,
}

/// Clinical metadata of one allele class.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ClassClinical {
    /// Allele-class ID (`ClassBranch::id`).
    pub id: String,
    /// Class significance label (`pathogenic`, `benign`, `uncertain`, `risk`), if any.
    pub label: Option<String>,
    /// Class-specific bands; empty when the class has none.
    pub bands: Vec<Band>,
}

/// Pack clinical metadata: `ranges.bands`, per-class bands/labels and `zygosity_rule`.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct ClinicalSpec {
    /// `ranges.bands` (used by the default class and by classes without bands).
    pub bands: Vec<Band>,
    /// Per-class labels and bands.
    pub classes: Vec<ClassClinical>,
    /// `monoallelic` or `biallelic`, if the pack states it.
    pub zygosity_rule: Option<String>,
    /// Rule for `risk` / `reduced_penetrance` bands; `None` = `zygosity_rule`.
    #[serde(default)]
    pub risk_zygosity_rule: Option<String>,
}

/// Higher is worse; drives "worst plausible class" and boundary checks.
fn severity(label: &str) -> u8 {
    match label {
        "normal" => 0,
        "intermediate" => 1,
        "premutation" => 2,
        "reduced_penetrance" | "risk" => 3,
        "pathogenic" | "contraction_pathogenic" => 5,
        _ => 4, // uncertain, and any label outside the vocabulary
    }
}

fn lookup(bands: &[Band], n: u32) -> Option<&str> {
    bands
        .iter()
        .find(|b| n >= b.min && b.max.is_none_or(|m| n <= m))
        .map(|b| b.label.as_str())
}

fn label_band(label: &str) -> &str {
    match label {
        "pathogenic" => "pathogenic",
        "benign" => "normal",
        _ => "uncertain",
    }
}

impl ClinicalSpec {
    /// Band of `n` units for a resolved class: class bands, else `ranges.bands` (a `benign` label
    /// demotes to `normal`), else the class label alone. `None` when nothing applies.
    fn class_band(&self, class_id: &str, n: u32) -> Option<String> {
        let class = self.classes.iter().find(|c| c.id == class_id);
        if let Some(c) = class.filter(|c| !c.bands.is_empty()) {
            return Some(lookup(&c.bands, n).unwrap_or("uncertain").to_owned());
        }
        let label = class.and_then(|c| c.label.as_deref());
        if !self.bands.is_empty() {
            let band = lookup(&self.bands, n).unwrap_or("uncertain");
            let benign = label == Some("benign");
            return Some(if benign { "normal" } else { band }.to_owned());
        }
        label.map(|l| label_band(l).to_owned())
    }

    /// Band over the 95% CI `(lo, hi)` for one class: `uncertain` when the CI crosses a boundary.
    fn ci_band(&self, class_id: &str, n: u32, ci: (u32, u32)) -> Option<String> {
        let mid = self.class_band(class_id, n)?;
        let ends = [ci.0.min(n), ci.1.max(n)].map(|e| self.class_band(class_id, e));
        let same = ends.iter().all(|e| e.as_deref() == Some(mid.as_str()));
        Some(if same { mid } else { "uncertain".to_owned() })
    }

    /// `(band, class_unresolved)` for one allele. An unresolved class (no allele sequence, so the
    /// grammar class is unseen) reports the worst band over every class (design §4.9).
    #[must_use]
    pub fn allele_band(
        &self,
        class_id: &str,
        resolved: bool,
        n: u32,
        ci: (u32, u32),
    ) -> (Option<String>, bool) {
        if resolved || self.classes.is_empty() {
            return (self.ci_band(class_id, n, ci), false);
        }
        let ids = std::iter::once("default").chain(self.classes.iter().map(|c| c.id.as_str()));
        let worst = ids
            .filter_map(|id| self.ci_band(id, n, ci))
            .max_by_key(|b| severity(b));
        (worst, true)
    }
}

impl ClinicalSpec {
    /// Whether any band applies: `ranges.bands` or a class's own bands.
    #[must_use]
    pub fn has_bands(&self) -> bool {
        !self.bands.is_empty() || self.classes.iter().any(|c| !c.bands.is_empty())
    }
}

/// `STR_FLAGS` entry of a mosaic minority of `n` units reported beside the called alleles:
/// `MOSAIC_<BAND>` with its worst plausible band over every class (no read shows its class),
/// and whether that band is premutation or worse (then `STR_ZYG` must not say `unaffected`).
#[must_use]
pub fn mosaic_flag(spec: &ClinicalSpec, class_id: &str, n: u32) -> Option<(String, bool)> {
    let band = spec.allele_band(class_id, false, n, (n, n)).0?;
    Some((
        format!("MOSAIC_{}", band.to_uppercase()),
        severity(&band) >= 2,
    ))
}

/// `STR_ZYG` from per-allele bands, the pack rules `(zygosity_rule, risk_zygosity_rule)` and the
/// locus ploidy. The risk rule (default: the main rule) sets how many risk-or-worse alleles make
/// `at_risk`, so a biallelic disease can still carry a dominant risk (GLS, Hujoel et al. 2026).
#[must_use]
pub fn zygosity(
    (rule, risk_rule): (Option<&str>, Option<&str>),
    bands: &[Option<String>],
    ploidy: usize,
) -> Option<&'static str> {
    let rule = rule?;
    let sev = |b: &Option<String>| severity(b.as_deref().unwrap_or("uncertain"));
    let unsure = |b: &Option<String>| b.as_deref().is_none_or(|l| l == "uncertain");
    let need = |r: &str| {
        if r == "biallelic" && ploidy >= 2 {
            2
        } else {
            1
        }
    };
    let n_path = bands.iter().filter(|b| sev(b) == 5).count();
    // Premutation and reduced-penetrance alleles meet the rule only as `at_risk` (e.g. FMR1
    // 30/95, FXN 52/800; #32).
    let n_risk = n_path + bands.iter().filter(|b| (2..=3).contains(&sev(b))).count();
    if n_path >= need(rule) {
        return Some("affected");
    }
    if n_risk >= need(risk_rule.unwrap_or(rule)) {
        return Some("at_risk");
    }
    if bands.iter().any(unsure) {
        return Some("indeterminate");
    }
    Some(if n_risk == 1 { "carrier" } else { "unaffected" })
}

/// `(STR_BAND per allele, STR_ZYG, CLASS_UNRESOLVED)` for a pack-compiled call.
#[must_use]
pub fn locus_fields(
    spec: &ClinicalSpec,
    alleles: &[crate::genotype::CalledAllele],
    ploidy: usize,
) -> (Vec<Option<String>>, Option<&'static str>, bool) {
    let mut unresolved = false;
    let bands: Vec<Option<String>> = alleles
        .iter()
        .map(|a| {
            let (band, unres) =
                spec.allele_band(&a.branch_id, a.class_resolved, a.repcn, (a.ci_lo, a.ci_hi));
            unresolved |= unres;
            band
        })
        .collect();
    let zyg = (!alleles.is_empty())
        .then(|| {
            let rules = (
                spec.zygosity_rule.as_deref(),
                spec.risk_zygosity_rule.as_deref(),
            );
            zygosity(rules, &bands, ploidy)
        })
        .flatten();
    (bands, zyg, unresolved)
}

#[cfg(test)]
#[path = "clinical_tests.rs"]
mod tests;
