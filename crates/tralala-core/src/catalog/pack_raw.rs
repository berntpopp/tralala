//! Raw `serde` deserialization DTOs for `tralala-locus-pack/1` JSON files.

use std::collections::BTreeMap;

use serde::Deserialize;

use crate::catalog::types::{ChromClass, ClinicalClass, VariantKind};
use crate::error::CoreError;

#[derive(Debug, Clone, Deserialize)]
pub(crate) struct RawPack {
    pub schema: String,
    pub id: String,
    pub chrom_class: String,
    pub unit_orientation: String,
    pub identity: RawIdentity,
    pub flank_bp: Option<u64>,
    pub builds: BTreeMap<String, RawBuild>,
    pub units: BTreeMap<String, String>,
    pub segments: Vec<RawSegment>,
    #[serde(default)]
    pub allele_classes: Vec<RawAlleleClass>,
    pub ranges: Option<RawRanges>,
    #[serde(default)]
    pub variants: BTreeMap<String, RawVariant>,
    #[serde(default)]
    pub variant_rules: Vec<RawVariantRule>,
    #[serde(default)]
    pub paralogs: Vec<RawParalog>,
    #[serde(default)]
    pub decoy_sequences: Vec<String>,
}

#[derive(Debug, Clone, Deserialize)]
pub(crate) struct RawIdentity {
    pub strand: String,
    #[serde(default)]
    pub gene: String,
}

#[derive(Debug, Clone, Deserialize)]
pub(crate) struct RawBuild {
    pub chrom: String,
    pub start0: u64,
    pub end: u64,
    #[serde(default)]
    pub reverse: bool,
    #[serde(default)]
    pub patches: Vec<RawPatch>,
}

#[derive(Debug, Clone, Deserialize)]
pub(crate) struct RawPatch {
    pub start0: u64,
    pub end: u64,
    pub sequence: String,
    pub reason: Option<String>,
}

#[derive(Debug, Clone, Deserialize)]
pub(crate) struct RawParalog {
    pub build: String,
    pub chrom: String,
    pub start0: u64,
    pub end: u64,
    pub note: Option<String>,
}

#[derive(Debug, Clone, Deserialize)]
pub(crate) struct RawRanges {
    pub counted_segments: Option<Vec<String>>,
    #[serde(default)]
    pub bands: Vec<crate::clinical::Band>,
    pub zygosity_rule: Option<String>,
    /// Rule for `risk` / `reduced_penetrance` bands when it differs from `zygosity_rule`
    /// (GLS: biallelic deficiency, but a single highly expanded allele is a dominant risk).
    pub risk_zygosity_rule: Option<String>,
}

#[derive(Debug, Clone, Deserialize)]
pub(crate) struct RawAlleleClass {
    pub id: String,
    pub weight: f64,
    pub label: Option<String>,
    #[serde(default)]
    pub bands: Vec<crate::clinical::Band>,
    #[serde(default)]
    pub segments: Vec<RawSegment>,
    pub duplicate: Option<RawDuplicate>,
}

#[derive(Debug, Clone, Deserialize)]
pub(crate) struct RawDuplicate {
    pub segment: String,
    pub start: usize,
    pub end: usize,
    pub copies: usize,
}

#[derive(Debug, Clone, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub(crate) enum RawSegment {
    Fixed {
        id: String,
        sequence: String,
        unit_bp: Option<usize>,
    },
    Choice {
        id: String,
        options: Vec<RawChoiceOption>,
    },
    Repeat {
        id: String,
        chain: RawChain,
        length: RawLength,
    },
    Array {
        id: String,
        units: Vec<String>,
    },
    Reference {
        id: String,
        builds: BTreeMap<String, RawRefInterval>,
    },
}

impl RawSegment {
    pub(crate) fn id(&self) -> &str {
        match self {
            Self::Fixed { id, .. }
            | Self::Choice { id, .. }
            | Self::Repeat { id, .. }
            | Self::Array { id, .. }
            | Self::Reference { id, .. } => id,
        }
    }
}

#[derive(Debug, Clone, Deserialize)]
pub(crate) struct RawChoiceOption {
    pub sequence: String,
    pub weight: f64,
}

#[derive(Debug, Clone, Deserialize)]
pub(crate) struct RawChain {
    pub start: BTreeMap<String, f64>,
    #[serde(default)]
    pub end_states: Vec<String>,
    #[serde(default)]
    pub transitions: BTreeMap<String, BTreeMap<String, f64>>,
}

#[derive(Debug, Clone, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub(crate) enum RawLength {
    Fixed {
        value: u32,
    },
    Uniform {
        min: u32,
        max: u32,
    },
    TruncatedNormal {
        mean: f64,
        sd: f64,
        min: u32,
        max: u32,
    },
    Empirical {
        pmf: BTreeMap<String, f64>,
        below_band_mass: Option<f64>,
        above_band_mass: Option<f64>,
        dropped_mass: Option<f64>,
        above_band_artefact: Option<bool>,
    },
}

impl RawLength {
    /// The fewest units this prior allows (`Empirical`: its smallest key).
    pub(crate) fn min_units(&self) -> Option<u32> {
        match self {
            Self::Fixed { value } => Some(*value),
            Self::Uniform { min, .. } | Self::TruncatedNormal { min, .. } => Some(*min),
            Self::Empirical { pmf, .. } => pmf.keys().filter_map(|k| k.parse().ok()).min(),
        }
    }

    /// The most units this prior allows (`Empirical`: its largest key).
    pub(crate) fn max_units(&self) -> Option<u32> {
        match self {
            Self::Fixed { value } => Some(*value),
            Self::Uniform { max, .. } | Self::TruncatedNormal { max, .. } => Some(*max),
            Self::Empirical { pmf, .. } => pmf.keys().filter_map(|k| k.parse().ok()).max(),
        }
    }
}

#[derive(Debug, Clone, Deserialize)]
pub(crate) struct RawRefInterval {
    pub start0: u64,
    pub end: u64,
}

#[derive(Debug, Clone, Deserialize)]
pub(crate) struct RawVariant {
    pub segment: String,
    pub allowed_units: Vec<String>,
    pub allowed_indices: Option<Vec<u32>>,
    pub edits: Vec<RawEdit>,
    pub net_len: Option<i32>,
    pub kind: String,
    pub class: Option<String>,
    pub strict: bool,
}

#[derive(Debug, Clone, Deserialize)]
pub(crate) struct RawEdit {
    pub start: u32,
    pub del_len: u32,
    pub ins: String,
}

#[derive(Debug, Clone, Deserialize)]
pub(crate) struct RawVariantRule {
    pub id: String,
    pub segment: String,
    pub net_len_mod3: Option<u8>,
    pub allowed_indices: Option<Vec<u32>>,
    pub class: String,
}

pub(crate) fn parse_chrom_class(s: &str) -> Result<ChromClass, CoreError> {
    match s {
        "autosome" => Ok(ChromClass::Autosome),
        "X" => Ok(ChromClass::X),
        "Y" => Ok(ChromClass::Y),
        "MT" => Ok(ChromClass::Mt),
        other => Err(CoreError::InvalidCatalog(format!(
            "unknown chrom_class '{other}'"
        ))),
    }
}

pub(crate) fn parse_variant_kind(s: &str) -> Result<VariantKind, CoreError> {
    match s {
        "real" => Ok(VariantKind::Real),
        "synthetic" => Ok(VariantKind::Synthetic),
        other => Err(CoreError::InvalidCatalog(format!(
            "unknown variant kind '{other}'"
        ))),
    }
}

pub(crate) fn parse_clinical_class(s: &str) -> Result<ClinicalClass, CoreError> {
    match s {
        "pathogenic" => Ok(ClinicalClass::Pathogenic),
        "likely_pathogenic" => Ok(ClinicalClass::LikelyPathogenic),
        "uncertain" => Ok(ClinicalClass::Uncertain),
        "likely_benign" => Ok(ClinicalClass::LikelyBenign),
        "benign" => Ok(ClinicalClass::Benign),
        other => Err(CoreError::InvalidCatalog(format!(
            "unknown clinical class '{other}'"
        ))),
    }
}
