//! `JSON` report views of [`crate::vcf`] (`write_json_report`).

use serde::Serialize;

use crate::genotype::{CalledAllele, UnitSpread};

/// One allele in the `JSON` report.
#[derive(Serialize)]
pub(crate) struct JsonAlleleView<'a> {
    pub(crate) repcn: u32,
    pub(crate) ci_lo: u32,
    pub(crate) ci_hi: Option<u32>,
    pub(crate) allele_bp: u32,
    pub(crate) motif_counts: &'a [u32],
    pub(crate) branch_id: &'a str,
    pub(crate) alt_seq: Option<String>,
    pub(crate) purity: Option<f64>,
    pub(crate) somatic_sd: Option<f64>,
    pub(crate) cpg_meth: Option<f64>,
    pub(crate) spread: Option<UnitSpread>,
}

impl<'a> From<&'a CalledAllele> for JsonAlleleView<'a> {
    fn from(a: &'a CalledAllele) -> Self {
        Self {
            repcn: a.repcn,
            ci_lo: a.ci_lo,
            ci_hi: Some(a.ci_hi),
            allele_bp: a.allele_bp,
            motif_counts: &a.motif_counts,
            branch_id: &a.branch_id,
            alt_seq: a
                .alt_seq
                .as_ref()
                .map(|s| String::from_utf8_lossy(s).into_owned()),
            purity: a.purity,
            somatic_sd: a.somatic_sd,
            cpg_meth: a.cpg_meth,
            spread: a.spread,
        }
    }
}
