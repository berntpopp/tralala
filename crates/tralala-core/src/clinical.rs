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
    /// Fewest counted units an allele of this class can have (its repeat segments' minimum
    /// lengths); `None` when the pack gives none. An unresolved allele never takes the band of a
    /// class it is too short for (ws-13: FAME1 2/2 from 2 reads was `affected`).
    #[serde(default)]
    pub min_units: Option<u32>,
    /// Canonical motifs of the class's repeat units that the default class lacks (FAME
    /// `AAATG`); non-empty makes the class motif-defined (ws-15).
    #[serde(default)]
    pub motifs: Vec<Vec<u8>>,
    /// `[bp before, units, bp after]` of the class segment holding those motifs, at the pack's
    /// minimum lengths (FAME3 `TTCAT`: `[1940, 5, 0]`, SCA37 `GAAAT`: `[290, 31, 300]`).
    #[serde(default)]
    pub motif_geometry: Option<[u32; 3]>,
    /// The same segment behind the pack's longest flanking segments (`bounds().1`): the layout
    /// least favourable to seeing it, for proving it absent (SCA37 `GAAAT`: `[450, 31, 395]`).
    #[serde(default)]
    pub absence_geometry: Option<[u32; 3]>,
    /// `(canonical motif, fewest, most units)` over the class's repeat segments of that one
    /// unit (a several-unit segment gives each unit `0..=max`): how well an allele's `MC` fits.
    #[serde(default)]
    pub motif_ranges: Vec<(Vec<u8>, u32, u32)>,
}

impl ClassClinical {
    /// Units by which `counts` (`(canonical motif, units)`) fall outside this class's ranges,
    /// each widened by `tol` of its bounds; a motif the class lacks has range `0..=0`.
    #[must_use]
    pub fn range_misfit(&self, counts: &[(Vec<u8>, u32)], tol: f64) -> f64 {
        let n =
            |m: &[u8]| (counts.iter().filter(|c| c.0 == m)).fold(0.0, |s, c| s + f64::from(c.1));
        let off = |m: &[u8], lo: u32, hi: u32| {
            let x = n(m);
            (f64::from(lo) * (1.0 - tol) - x).max(0.0) + (x - f64::from(hi) * (1.0 + tol)).max(0.0)
        };
        let inside: f64 = (self.motif_ranges.iter())
            .map(|r| off(&r.0, r.1, r.2))
            .sum();
        let ranged = |m: &[u8]| self.motif_ranges.iter().any(|r| r.0 == m);
        let outside: f64 = (counts.iter())
            .filter(|c| !ranged(&c.0))
            .map(|c| f64::from(c.1))
            .sum();
        inside + outside
    }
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

/// Every clinical band label of the pack schema with its severity: higher is worse; drives
/// "worst plausible class" and boundary checks.
pub(crate) const BAND_SEVERITY: [(&str, u8); 8] = [
    ("normal", 0),
    ("intermediate", 1),
    ("premutation", 2),
    ("reduced_penetrance", 3),
    ("risk", 3),
    ("uncertain", UNCERTAIN),
    ("pathogenic", 5),
    ("contraction_pathogenic", 5),
];
const UNCERTAIN: u8 = 4;

/// [`BAND_SEVERITY`] of `label`. The pack loader lets no other label through
/// (`catalog/pack_check.rs`); one from elsewhere counts as `uncertain`.
fn severity(label: &str) -> u8 {
    (BAND_SEVERITY.iter().find(|l| l.0 == label)).map_or(UNCERTAIN, |l| l.1)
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
        let gated = self.motif_gated();
        // Motif-gated: a class allele by its label (no own bands), never by `ranges.bands`.
        if gated && class_id != "default" {
            return label.map(|l| label_band(l).to_owned());
        }
        if !self.bands.is_empty() {
            let band = lookup(&self.bands, n).or_else(|| self.default_expansion(gated));
            let benign = label == Some("benign");
            return Some(
                if benign {
                    "normal"
                } else {
                    band.unwrap_or("uncertain")
                }
                .to_owned(),
            );
        }
        // A motif-gated default is the benign repeat at any length (ws-15).
        let gated = (class_id == "default" && gated).then_some("normal");
        label.map(label_band).or(gated).map(str::to_owned)
    }

    /// Band of a motif-gated default allele past `ranges.bands`: `normal` when the pack labels
    /// the default motif's own expansion benign (RFC1 `AAAAG_exp`: a class of no other motif).
    fn default_expansion(&self, gated: bool) -> Option<&'static str> {
        let benign =
            |c: &ClassClinical| c.motifs.is_empty() && c.label.as_deref() == Some("benign");
        (gated && self.classes.iter().any(benign)).then_some("normal")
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
        let worst = (self.plausible_bands(n, ci)).max_by_key(|b| severity(b));
        // A motif-gated class is read off motifs, not length: unseen, it is `uncertain` (ws-15).
        let gated = self.motif_gated() && worst.as_deref().is_some_and(|b| severity(b) > 0);
        (
            if gated {
                Some("uncertain".to_owned())
            } else {
                worst
            },
            true,
        )
    }

    /// Bands of the default class and of every class the allele can belong to (ws-13: not one
    /// it is too short for).
    fn plausible_bands(&self, n: u32, ci: (u32, u32)) -> impl Iterator<Item = String> + '_ {
        let fits = move |c: &&ClassClinical| c.min_units.is_none_or(|m| m <= ci.1.max(n));
        let classes = self.classes.iter().filter(fits).map(|c| c.id.as_str());
        std::iter::once("default")
            .chain(classes)
            .filter_map(move |id| self.ci_band(id, n, ci))
    }

    /// The mildest plausible band of an allele (a band-less default class counts as `normal`).
    fn best_band(&self, a: &crate::genotype::CalledAllele) -> Option<String> {
        let ci = (a.ci_lo, a.ci_hi);
        let default = self
            .ci_band("default", a.repcn, ci)
            .unwrap_or_else(|| "normal".to_owned());
        (self.plausible_bands(a.repcn, ci))
            .chain(std::iter::once(default))
            .min_by_key(|b| severity(b))
    }

    /// An unresolved allele whose plausible classes give different bands: its worst band is a
    /// warning, not a finding, so it never makes a call `affected`, `at_risk` or `carrier`.
    fn class_ambiguous(&self, a: &crate::genotype::CalledAllele) -> bool {
        let ci = (a.ci_lo, a.ci_hi);
        let mut sevs: Vec<u8> = (self.plausible_bands(a.repcn, ci))
            .map(|b| severity(&b))
            .collect();
        // A motif-gated pack's default class has no bands: it is the normal one.
        if self.ci_band("default", a.repcn, ci).is_none() {
            sevs.push(severity("normal"));
        }
        !a.class_resolved && sevs.iter().min() != sevs.iter().max()
    }
}

impl ClinicalSpec {
    /// The candidate class whose segment ranges `mc` fits best ([`ClassClinical::range_misfit`]);
    /// the first on a tie, so a lone candidate is kept as is.
    pub(crate) fn best_fit<'a>(
        &self,
        candidates: impl Iterator<Item = &'a str>,
        mc: &[(Vec<u8>, u32)],
        tol: f64,
    ) -> Option<&'a str> {
        let misfit = |id: &str| {
            (self.classes.iter().find(|c| c.id == id)).map_or(0.0, |c| c.range_misfit(mc, tol))
        };
        let mut best: Option<(&str, f64)> = None;
        for c in candidates {
            let m = misfit(c);
            if best.is_none_or(|b| m < b.1) {
                best = Some((c, m));
            }
        }
        best.map(|b| b.0)
    }

    /// Whether classes `a` and `b` have the same motifs: reads showing one show the other.
    pub(crate) fn same_motifs(&self, a: &str, b: &str) -> bool {
        let motifs = |id: &str| self.classes.iter().find(|c| c.id == id).map(|c| &c.motifs);
        motifs(a).is_some_and(|x| {
            motifs(b).is_some_and(|y| x.len() == y.len() && x.iter().all(|m| y.contains(m)))
        })
    }

    /// Whether any band applies: `ranges.bands` or a class's own bands.
    #[must_use]
    pub fn has_bands(&self) -> bool {
        !self.bands.is_empty() || self.classes.iter().any(|c| !c.bands.is_empty())
    }

    /// A class defined by a motif the default lacks, and no `ranges.bands` label but `normal`
    /// (length alone never makes an allele pathogenic: FAME, SCA37, RFC1): the class comes from
    /// motif evidence; default alleles take `ranges.bands`, class alleles their label or own
    /// bands (ws-15).
    #[must_use]
    pub fn motif_gated(&self) -> bool {
        self.bands.iter().all(|b| b.label == "normal")
            && self.classes.iter().any(|c| !c.motifs.is_empty())
    }
}

/// `STR_FLAGS` entry of a mosaic minority of `n` units reported beside the called alleles:
/// `MOSAIC_<BAND>` with its worst plausible band over every class (no read shows its class),
/// and whether that band is premutation or worse (then `STR_ZYG` must not say `unaffected`).
#[must_use]
pub fn mosaic_flag(spec: &ClinicalSpec, class_id: &str, n: u32) -> Option<(String, bool)> {
    // A motif-gated minority takes the class it is given: no read shows one of its own (ws-15).
    let band = spec
        .allele_band(class_id, spec.motif_gated(), n, (n, n))
        .0?;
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
    let unsure = |b: &Option<String>| sev(b) == UNCERTAIN;
    let need = |r: &str| {
        if r == "biallelic" && ploidy >= 2 {
            2
        } else {
            1
        }
    };
    let n_path = bands.iter().filter(|b| sev(b) == 5).count();
    let n_unsure = bands.iter().filter(|b| unsure(b)).count();
    // Premutation and reduced-penetrance alleles meet the rule only as `at_risk` (e.g. FMR1
    // 30/95, FXN 52/800; #32).
    let n_risk = n_path + bands.iter().filter(|b| (2..=3).contains(&sev(b))).count();
    if n_path >= need(rule) {
        return Some("affected");
    }
    if n_path + n_unsure >= need(rule) {
        return Some("inconclusive");
    }
    if n_risk >= need(risk_rule.unwrap_or(rule)) {
        return Some("at_risk");
    }
    if n_unsure > 0 {
        return Some("inconclusive");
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
    let rules = (
        spec.zygosity_rule.as_deref(),
        spec.risk_zygosity_rule.as_deref(),
    );
    // An ambiguous allele's worst band decides nothing unless its best band gives another status.
    let best: Vec<Option<String>> = (alleles.iter().zip(&bands))
        .map(|(a, b)| {
            if spec.class_ambiguous(a) {
                spec.best_band(a)
            } else {
                b.clone()
            }
        })
        .collect();
    // An unresolved allele slot (#89) is a band unknown: `uncertain`.
    let slots = |b: &[Option<String>]| {
        let mut v = b.to_vec();
        v.resize(ploidy.max(b.len()), None);
        v
    };
    let zyg = (!alleles.is_empty())
        .then(|| {
            let worst = zygosity(rules, &slots(&bands), ploidy);
            if worst == zygosity(rules, &slots(&best), ploidy) {
                worst
            } else {
                Some("inconclusive")
            }
        })
        .flatten();
    (bands, zyg, unresolved)
}

#[cfg(test)]
#[path = "clinical_tests.rs"]
mod tests;
