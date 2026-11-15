//! VNTR intra-unit frameshift call record and library slip floors.

use serde::{Deserialize, Serialize};

/// PCR-amplified library `+1` homopolymer slip floor (`1e-3`).
pub const PCR_SLIP_FLOOR: f64 = 1e-3;

/// PCR-free library `+1` homopolymer slip floor (`2e-4`).
pub const PCR_FREE_SLIP_FLOOR: f64 = 2e-4;

/// Confident intra-unit VNTR variant call formatted for `FORMAT/FS`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FrameshiftCall {
    /// Registered variant identifier (e.g. `"dupC"`).
    pub variant_name: String,
    /// Called mutant copy count (`1` or `2`).
    pub copy_state: u8,
    /// Deduplicated high-quality (`q >= 25`) fragment count supporting the mutant junction.
    pub mut_count: u32,
    /// Deduplicated high-quality (`q >= 25`) fragment count supporting the wild-type counterpart.
    pub wt_count: u32,
    /// Empirical single-copy per-haplotype interior VNTR depth estimated from boundary junctions.
    pub d_hat_per_hap: f64,
    /// Calibrated `+1` slip rate used in the Negative Binomial null model.
    pub eps_plus: f64,
    /// Natural-log Bayes factor `ln(P(K_mut | m) / P(K_mut | m=0))`.
    pub ln_bayes_factor: f64,
    /// Phred-scaled call quality (`0..=999`).
    pub phred_qual: u32,
    /// Whether this variant causes a pathogenic frameshift under `LocusSpec` rules.
    pub is_frameshift_pathogenic: bool,
}

impl FrameshiftCall {
    /// Formats the call for VCF `FORMAT/FS` using `|` delimiter (`"dupC|14|68"`, NEVER `:`, `Opus I6`).
    #[must_use]
    pub fn format_vcf_fs(&self) -> String {
        format!("{}|{}|{}", self.variant_name, self.mut_count, self.wt_count)
    }
}
