//! Generalized pack-driven intra-repeat mutation engine (`<VNTRMUT>` across SR, HiFi, ONT, and Amplicon).

pub mod edit_norm;
mod hap_split;
mod hp_slip;
mod long_absence;
pub mod long_call;
mod long_window;
pub mod short_call;
pub mod short_index;
mod short_kmer_scan;
mod short_len_gate;
mod short_tally;
mod short_tpl;

use serde::{Deserialize, Serialize};

use crate::automaton::FrameshiftCall;

pub use long_absence::LongMutParams;
pub(crate) use long_call::{LongMutEvalEnv, evaluate_long_repeat_mut};
pub(crate) use short_call::evaluate_short_locus_mut;
pub use short_call::{ShortMutEvalEnv, evaluate_short_repeat_mut};
pub use short_index::ShortRepeatMutIndex;

/// Clinical evaluation status of intra-repeat mutations at a locus.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum RepeatMutStatus {
    /// Locus has no `variant_rules` and no pathogenic intra-unit `variants`.
    #[default]
    NotEvaluated,
    /// One or more catalog or frame-rule intra-repeat mutations passed all gates.
    Detected,
    /// Zero mutations passed and locus coverage met clinical sensitivity floors.
    NotDetected,
    /// Zero confident calls, or coverage / strand / allelic-dropout QC failed.
    Inconclusive,
}

impl RepeatMutStatus {
    /// Canonical `VCF` `INFO/VMUT_STATUS` string.
    #[must_use]
    pub const fn as_vcf_str(self) -> &'static str {
        match self {
            Self::NotEvaluated => "not_evaluated",
            Self::Detected => "detected",
            Self::NotDetected => "not_detected",
            Self::Inconclusive => "inconclusive",
        }
    }
}

/// Discovery tier of a called intra-repeat mutation.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum VntrMutTier {
    /// Curated variant present in `LocusSpec::variants`.
    Catalog,
    /// Uncataloged variant discovered via `LocusSpec::variant_rules` (`net_len_mod3`).
    Novel,
}

impl VntrMutTier {
    /// Canonical `VCF` `INFO/VMUT_TIER` token.
    #[must_use]
    pub const fn as_vcf_str(self) -> &'static str {
        match self {
            Self::Catalog => "catalog",
            Self::Novel => "novel",
        }
    }
}

/// Quality / review filter flags specific to `<VNTRMUT>` evaluation.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub enum VntrMutFilter {
    /// Locus single-copy / spanning read depth below clinical floor.
    LowDepth,
    /// Suspected long-allele `PCR` dropout on targeted amplicon.
    AlleleDropout,
    /// Mutant support restricted to a single sequencing strand.
    StrandBias,
    /// Uncataloged frame-rule call requiring manual clinical review.
    NovelReview,
    /// Long-read homopolymer slips at this sample's catalogue-free boundaries are too frequent
    /// for a het frameshift in that run to clear the threshold: absence is not evidence.
    HpNoise,
    /// Short reads: a weak call on an allele whose 95% CI is too wide to place it (#79).
    WideCi,
    /// The reference does not hold the pack's repeat at the locus.
    ReferenceMismatch,
}

impl VntrMutFilter {
    /// Canonical `VCFv4.2` `FILTER` ID string.
    #[must_use]
    pub const fn as_vcf_str(self) -> &'static str {
        match self {
            Self::LowDepth => "LowDepth",
            Self::AlleleDropout => "AlleleDropout",
            Self::StrandBias => "StrandBias",
            Self::NovelReview => "NovelReview",
            Self::HpNoise => "HpNoise",
            Self::WideCi => "WideCI",
            Self::ReferenceMismatch => "ReferenceMismatch",
        }
    }
}

/// Single called intra-repeat mutation with molecular identity and read support.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct VntrMutationCall {
    /// Canonical 3'-normalized unit-relative name (e.g. `"X:59dupC"`, `"B:58_59insG"`).
    pub canonical_name: String,
    /// Catalog variant identifier when `tier == Catalog` (e.g. `Some("dupC")`).
    pub catalog_id: Option<String>,
    /// Catalog vs bounded novel frame-rule tier.
    pub tier: VntrMutTier,
    /// Wild-type repeat unit symbol carrying the edit (e.g. `"X"`).
    pub unit_symbol: String,
    /// 1-based start offset of the canonical edit in `unit_symbol`.
    pub pos_1based: u32,
    /// Net length change in bp (`+1`, `-2`, `-26`, `+25`, etc.).
    pub net_len: i32,
    /// Called mutant allele copy state (`1` heterozygous, `2` homozygous/biallelic).
    pub copy_state: u8,
    /// Carrier haplotype (`1` or `2`) when resolved by long-read phasing.
    pub haplotype: Option<u8>,
    /// 1-based repeat unit ordinal from the 5' end (pack orientation), when resolved.
    pub unit_idx5: Option<u32>,
    /// 0-based unit distance from the 3' end (`repcn - unit_idx5`), when resolved.
    pub unit_idx3: Option<u32>,
    /// Deduplicated mutant fragment / spanning read count.
    pub mut_count: u32,
    /// Deduplicated wild-type counterpart fragment / spanning read count.
    pub wt_count: u32,
    /// Forward-strand mutant fragment / read count.
    pub fwd_count: u32,
    /// Reverse-strand mutant fragment / read count.
    pub rev_count: u32,
    /// Estimated single-copy per-haplotype depth at the locus.
    pub hap_depth: f64,
    /// Calibrated slip / background error rate used in the null model.
    pub eps_slip: f64,
    /// Natural-log Bayes factor `ln(P(D | H1) / P(D | H0))` (after novel-tier prior penalty).
    pub ln_bayes_factor: f64,
    /// Phred-scaled call quality (`0..=999`).
    pub phred_qual: u32,
    /// Pathogenicity flag under `LocusSpec` rules.
    pub is_pathogenic: bool,
}

impl VntrMutationCall {
    /// Display identifier preserving catalog names (`"dupC"`) for legacy `FORMAT/FS`.
    #[must_use]
    pub fn legacy_name(&self) -> &str {
        self.catalog_id.as_deref().unwrap_or(&self.canonical_name)
    }

    /// Converts this call into a backward-compatible [`FrameshiftCall`].
    #[must_use]
    pub fn to_legacy_frameshift(&self) -> FrameshiftCall {
        FrameshiftCall {
            variant_name: self.legacy_name().to_owned(),
            copy_state: self.copy_state,
            mut_count: self.mut_count,
            wt_count: self.wt_count,
            d_hat_per_hap: self.hap_depth,
            eps_plus: self.eps_slip,
            ln_bayes_factor: self.ln_bayes_factor,
            phred_qual: self.phred_qual,
            is_frameshift_pathogenic: self.is_pathogenic,
        }
    }
}

/// Complete intra-repeat mutation evaluation report attached to [`crate::genotype::LocusCall`].
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct RepeatMutReport {
    /// Clinical status (`NotEvaluated`, `Detected`, `NotDetected`, `Inconclusive`).
    pub status: RepeatMutStatus,
    /// Sorted unique `<VNTRMUT>` QC / review filters (`empty` => `PASS`).
    pub filters: Vec<VntrMutFilter>,
    /// Empirical single-copy per-haplotype depth.
    pub hap_depth: f64,
    /// Wild-type reference counterpart fragment / spanning count.
    pub wt_depth: u32,
    /// Total spanning long reads evaluated (`0` on short reads).
    pub spanning_reads: u32,
    /// Minor haplotype spanning read count when phased on long reads / amplicons.
    pub minor_hap_reads: Option<u32>,
    /// Ranked passing mutation calls (highest `ln_bayes_factor` first).
    pub calls: Vec<VntrMutationCall>,
}

impl RepeatMutReport {
    /// Returns the top call converted to a backward-compatible [`FrameshiftCall`].
    #[must_use]
    pub fn top_legacy_frameshift(&self) -> Option<FrameshiftCall> {
        self.calls
            .first()
            .map(VntrMutationCall::to_legacy_frameshift)
    }
}
