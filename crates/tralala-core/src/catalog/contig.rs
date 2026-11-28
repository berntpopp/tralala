//! Human contig naming (`chr`/bare/RefSeq aliases) and index-count sex inference parameters/report.

use serde::{Deserialize, Serialize};

use super::Karyotype;

/// Maps human contig aliases (`chr1..22,X,Y,M/MT`, `1..22,X,Y,MT`, `NC_000001..24,NC_012920`)
/// onto canonical IDs (`1..=22` autosomes, `23` `X`, `24` `Y`, `25` `MT`).
#[must_use]
pub fn canonical_human_contig_id(name: &str) -> Option<u8> {
    let base = name.split('.').next().unwrap_or(name);
    if let Some(nc_num) = base
        .strip_prefix("NC_")
        .or_else(|| base.strip_prefix("nc_"))
    {
        return match nc_num.parse::<u32>().ok()? {
            n @ 1..=22 => u8::try_from(n).ok(),
            23 => Some(23),
            24 => Some(24),
            12_920 => Some(25),
            _ => None,
        };
    }
    let stripped = name
        .strip_prefix("chr")
        .or_else(|| name.strip_prefix("CHR"))
        .unwrap_or(name);
    if stripped.eq_ignore_ascii_case("X") {
        return Some(23);
    }
    if stripped.eq_ignore_ascii_case("Y") {
        return Some(24);
    }
    if stripped.eq_ignore_ascii_case("M") || stripped.eq_ignore_ascii_case("MT") {
        return Some(25);
    }
    if !stripped.starts_with('0')
        && let Ok(num) = stripped.parse::<u8>()
        && (1..=22).contains(&num)
    {
        return Some(num);
    }
    None
}

/// `--sex auto` karyotype inference from per-contig index read counts (defaults: tuned values).
///
/// Inference runs only on whole-genome-like coverage; anything else (panels, WES, sparse or
/// window `BAM`s) reports a fallback and the caller uses `XX` with a warning.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct SexInferenceParams {
    /// Fewest autosomal reads to attempt inference (`50`).
    pub min_autosome_reads: u64,
    /// Lowest autosomal reads/bp accepted as whole-genome coverage (`1e-4`).
    pub min_autosome_read_density: f64,
    /// Largest max/min reads-per-bp ratio across `chr1..22` (`2.0`): uniform WGS sits near
    /// `1.0-1.3`; panel/exome density follows target or gene content, and one empty autosome fails.
    pub max_autosome_density_ratio: f64,
    /// `Y` copy estimate at which `Y` counts as present (`0.35`).
    pub y_present_copies: f64,
    /// `Y` copy estimate calling a second `Y` (`1.45`).
    pub y_gain_copies: f64,
    /// `X` copy estimate calling a second `X` when `Y` is present (`1.45`).
    pub x_gain_with_y_copies: f64,
    /// `X` copy estimate below which a female-pattern sample is `X0` (`1.35`).
    pub x_loss_copies: f64,
    /// `X` copy estimate calling `XXX` (`2.55`).
    pub x_gain_copies: f64,
    /// Panel fallback (#76): median non-PAR `chrX` over median autosomal locus flank depth
    /// below which the sample is `XY` (`0.75`); `X0` reads as `XY` here.
    pub max_xy_locus_depth_ratio: f64,
    /// Fewest non-PAR `chrX` loci with reads for the locus-depth fallback (`3`).
    pub min_x_depth_loci: usize,
    /// Fewest autosomal loci with reads for the locus-depth fallback (`10`).
    pub min_autosome_depth_loci: usize,
    /// `chrX` PAR1 end, 0-based exclusive (`2_781_479`: the largest of `GRCh37`/`GRCh38`/`CHM13`).
    pub x_par1_end: u64,
    /// `chrX` PAR2 start, 0-based (`153_925_834`: the smallest of `GRCh37`/`GRCh38`/`CHM13`).
    pub x_par2_start: u64,
}

impl SexInferenceParams {
    /// Ordering rules, each with its rule text: a swapped or zero threshold would call every
    /// sample one karyotype with full confidence.
    #[must_use]
    pub fn rules(&self) -> [(&'static str, bool); 6] {
        let f = [
            self.max_xy_locus_depth_ratio,
            self.min_autosome_read_density,
            self.max_autosome_density_ratio,
            self.y_present_copies,
        ];
        let g = [
            self.y_gain_copies,
            self.x_gain_with_y_copies,
            self.x_loss_copies,
            self.x_gain_copies,
        ];
        [
            ("sex thresholds >= 0", f.iter().chain(&g).all(|v| *v >= 0.0)),
            ("sex.y_present_copies > 0", self.y_present_copies > 0.0),
            (
                "sex.y_present_copies < sex.y_gain_copies",
                self.y_present_copies < self.y_gain_copies,
            ),
            (
                "sex.x_loss_copies < sex.x_gain_copies",
                self.x_loss_copies < self.x_gain_copies,
            ),
            (
                "sex.max_autosome_density_ratio >= 1",
                self.max_autosome_density_ratio >= 1.0,
            ),
            (
                "0 < sex.max_xy_locus_depth_ratio <= 1",
                self.max_xy_locus_depth_ratio > 0.0 && self.max_xy_locus_depth_ratio <= 1.0,
            ),
        ]
    }

    /// `XX`/`XY` and the `chrX`/autosome ratio from per-locus flank read depths (zeros are
    /// dropped), or `None` with too few loci: the panel fallback when index counts fail.
    #[must_use]
    pub fn karyotype_from_locus_depth(
        &self,
        x: &mut Vec<u32>,
        auto: &mut Vec<u32>,
    ) -> Option<(Karyotype, f64)> {
        x.retain(|d| *d > 0);
        auto.retain(|d| *d > 0);
        if x.len() < self.min_x_depth_loci.max(1)
            || auto.len() < self.min_autosome_depth_loci.max(1)
        {
            return None;
        }
        let ratio = median(x) / median(auto);
        let k = if ratio < self.max_xy_locus_depth_ratio {
            Karyotype::Xy
        } else {
            Karyotype::Xx
        };
        Some((k, ratio))
    }
}

/// Median of a non-empty slice (mean of the middle two on even length).
pub(crate) fn median(v: &mut [u32]) -> f64 {
    v.sort_unstable();
    let mid = v.len().div_euclid(2);
    let hi = f64::from(v[mid]);
    if v.len().is_multiple_of(2) {
        f64::midpoint(f64::from(v[mid - 1]), hi)
    } else {
        hi
    }
}

impl Default for SexInferenceParams {
    fn default() -> Self {
        Self {
            min_autosome_reads: 50,
            min_autosome_read_density: 1e-4,
            max_autosome_density_ratio: 2.0,
            y_present_copies: 0.35,
            y_gain_copies: 1.45,
            x_gain_with_y_copies: 1.45,
            x_loss_copies: 1.35,
            x_gain_copies: 2.55,
            max_xy_locus_depth_ratio: 0.75,
            min_x_depth_loci: 3,
            min_autosome_depth_loci: 10,
            x_par1_end: 2_781_479,
            x_par2_start: 153_925_834,
        }
    }
}

/// The karyotype a `call` used and where it came from (`JSON` `"sex"`, `##tralala_sex`).
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct SexReport {
    /// [`super::Karyotype::label`] of the karyotype used.
    pub value: &'static str,
    /// `"auto"` (inferred), `"fallback"` (`--sex auto` defaulted to `XX`) or `"user"` (`--sex`).
    pub source: &'static str,
    /// How `"auto"` inferred it: `"index_counts"` or `"locus_depth"` (panel fallback, #76).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub method: Option<&'static str>,
    /// `chrX` over autosome depth: pooled `chr1..22` index reads per bp, or the median locus
    /// flank depth ratio under `"locus_depth"` (`None` when neither applies).
    pub x_auto_ratio: Option<f64>,
    /// `chrY` over pooled `chr1..22` index reads per bp (`None` unless counts look whole-genome).
    pub y_auto_ratio: Option<f64>,
}
