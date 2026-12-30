//! Data model, `tralala-call/1` `JSON` parser, and `TSV` writer for [`crate::trio`].

use std::io::Write;

use serde::Deserialize;
use serde_json::Value;

use crate::catalog::ChromClass;
use crate::error::CoreError;
use crate::vcf::CALL_JSON_SCHEMA;

/// Parsed `tralala-call/1` `JSON` document for one pedigree member.
#[derive(Debug, Clone, Default, Deserialize)]
#[serde(default)]
pub struct TrioCallDoc {
    pub schema: Option<String>,
    pub sample: String,
    pub sex: Option<TrioSex>,
    pub contigs: Vec<(String, u64)>,
    pub loci: Vec<TrioLocus>,
}

/// Karyotype metadata from `call --json` `"sex"`.
#[derive(Debug, Clone, Default, Deserialize)]
#[serde(default)]
pub struct TrioSex {
    pub value: String,
    pub source: String,
}

/// One locus record parsed from `tralala-call/1` `JSON`.
#[derive(Debug, Clone, Default, Deserialize)]
#[serde(default)]
pub struct TrioLocus {
    pub locus_id: String,
    pub chrom: String,
    pub pos_1based: u64,
    pub end_1based: u64,
    pub filter: Option<String>,
    pub alleles: Vec<TrioAllele>,
    pub pack_gene: Option<String>,
    pub str_flags: Vec<String>,
    pub biallelic_ridge: bool,
    pub both_alleles_ge: Option<u32>,
    pub capture_lower_bound: bool,
    pub lower_bound_bp: Option<u32>,
    pub low_support: bool,
    pub mosaic_repcn: Vec<u32>,
    pub repeat_mut: Option<TrioRepeatMut>,
}

/// One called allele from `tralala-call/1` `JSON`.
#[derive(Debug, Clone, Default, Deserialize)]
#[serde(default)]
pub struct TrioAllele {
    pub repcn: u32,
    pub ci_lo: u32,
    pub ci_hi: Option<u32>,
    pub allele_bp: u32,
    pub branch_id: String,
    #[serde(default = "default_true")]
    pub class_resolved: bool,
}

const fn default_true() -> bool {
    true
}

/// `<VNTRMUT>` summary in `tralala-call/1` `JSON`.
#[derive(Debug, Clone, Default, Deserialize)]
#[serde(default)]
pub struct TrioRepeatMut {
    pub status: String,
    pub calls: Vec<TrioRepeatMutCall>,
}

/// One called `<VNTRMUT>` variant.
#[derive(Debug, Clone, Default, Deserialize)]
#[serde(default)]
pub struct TrioRepeatMutCall {
    pub canonical_name: String,
}

/// Optional pack metadata supplied via `-p / --packs`.
#[derive(Debug, Clone, Default)]
pub struct TrioPackMeta {
    pub gene: Option<String>,
}

/// Pedigree consistency verdict for one locus.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TrioVerdict {
    Concordant,
    SizeShiftExceedsCi,
    UnresolvableBound,
    UnresolvableSex,
    PossibleNullOrDropout,
    ParentalMosaicTransmission,
    ClassTransition,
    LowQuality,
    MissingCall,
    NotApplicable,
}

impl TrioVerdict {
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Concordant => "CONCORDANT",
            Self::SizeShiftExceedsCi => "SIZE_SHIFT_EXCEEDS_CI",
            Self::UnresolvableBound => "UNRESOLVABLE_BOUND",
            Self::UnresolvableSex => "UNRESOLVABLE_SEX",
            Self::PossibleNullOrDropout => "POSSIBLE_NULL_OR_DROPOUT",
            Self::ParentalMosaicTransmission => "PARENTAL_MOSAIC_TRANSMISSION",
            Self::ClassTransition => "CLASS_TRANSITION",
            Self::LowQuality => "LOW_QUALITY",
            Self::MissingCall => "MISSING_CALL",
            Self::NotApplicable => "NOT_APPLICABLE",
        }
    }
}

/// Parent-of-origin summary for a locus evaluation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ParentOfOrigin {
    Maternal,
    Paternal,
    Biparental,
    Ambiguous,
    None,
}

impl ParentOfOrigin {
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Maternal => "maternal",
            Self::Paternal => "paternal",
            Self::Biparental => "biparental",
            Self::Ambiguous => "ambiguous",
            Self::None => ".",
        }
    }
}

/// `<VNTRMUT>` transmission summary for one locus.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum VntrMutTransmission {
    NotEvaluated,
    ConcordantAbsent,
    MaternalTransmission,
    PaternalTransmission,
    BiparentalTransmission,
    NotTransmitted,
    ProbandOnlyVmut,
    UnresolvableParentalVmut,
    Inconclusive,
}

impl VntrMutTransmission {
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::NotEvaluated => "not_evaluated",
            Self::ConcordantAbsent => "CONCORDANT_ABSENT",
            Self::MaternalTransmission => "MATERNAL_TRANSMISSION",
            Self::PaternalTransmission => "PATERNAL_TRANSMISSION",
            Self::BiparentalTransmission => "BIPARENTAL_TRANSMISSION",
            Self::NotTransmitted => "NOT_TRANSMITTED",
            Self::ProbandOnlyVmut => "PROBAND_ONLY_VMUT",
            Self::UnresolvableParentalVmut => "UNRESOLVABLE_PARENTAL_VMUT",
            Self::Inconclusive => "INCONCLUSIVE",
        }
    }
}

/// Evaluated trio row for one locus.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TrioRow {
    pub locus_id: String,
    pub chrom: String,
    pub pos_1based: u64,
    pub chrom_class: ChromClass,
    pub gene: String,
    pub proband: (String, String),
    pub mother: (String, String),
    pub father: (String, String),
    pub verdict: TrioVerdict,
    pub parent_of_origin: ParentOfOrigin,
    pub delta_units: Option<i64>,
    pub vntrmut_transmission: VntrMutTransmission,
    pub flags: Vec<String>,
}

const LOCUS_REQ: &str = "locus_id,chrom,pos_1based,end_1based,motifs,gq,filter,alleles,pack_gene,str_band,str_zyg,str_flags,biallelic_ridge,both_alleles_ge,capture_lower_bound,low_support";
const ALLELE_REQ: &str = "repcn,ci_lo,ci_hi,allele_bp,branch_id";
const TRIO_HEADER: &str = "locus_id\tchrom\tpos\tchrom_class\tgene\tproband_gt\tproband_ci\tmother_gt\tmother_ci\tfather_gt\tfather_ci\tverdict\tparent_of_origin\tdelta_units\tvntrmut_transmission\tflags";

fn check_keys(obj: &Value, keys: &str, ctx: &str) -> Result<(), String> {
    let map = obj
        .as_object()
        .ok_or_else(|| format!("{ctx}: expected object"))?;
    for k in keys.split(',') {
        if !map.contains_key(k) {
            return Err(format!("{ctx}: missing required field '{k}'"));
        }
    }
    Ok(())
}

/// Parses and validates a `tralala-call/1` `JSON` document.
pub fn parse_call_json(text: &str) -> Result<TrioCallDoc, String> {
    let doc: TrioCallDoc = serde_json::from_str(text).map_err(|e| e.to_string())?;
    match doc.schema.as_deref() {
        None => return Ok(doc),
        Some(CALL_JSON_SCHEMA) => {}
        Some(o) => {
            return Err(format!(
                "unsupported schema '{o}': expected '{CALL_JSON_SCHEMA}'"
            ));
        }
    }
    let v: Value = serde_json::from_str(text).map_err(|e| e.to_string())?;
    check_keys(&v, "version,sample,loci", "call JSON")?;
    let loci = v
        .get("loci")
        .and_then(Value::as_array)
        .ok_or("'loci' must be array")?;
    for (i, loc) in loci.iter().enumerate() {
        check_keys(loc, LOCUS_REQ, &format!("loci[{i}]"))?;
        let als = loc
            .get("alleles")
            .and_then(Value::as_array)
            .ok_or("'alleles' must be array")?;
        for (j, al) in als.iter().enumerate() {
            check_keys(al, ALLELE_REQ, &format!("loci[{i}].alleles[{j}]"))?;
        }
    }
    Ok(doc)
}

const fn chrom_class_str(c: ChromClass) -> &'static str {
    match c {
        ChromClass::Autosome => "autosome",
        ChromClass::X => "chrX",
        ChromClass::Y => "chrY",
        ChromClass::Par => "par",
        ChromClass::ParY => "parY",
        ChromClass::SplitParX => "splitParX",
        ChromClass::SplitParY => "splitParY",
        ChromClass::Mt => "chrM",
    }
}

/// Writes evaluated [`TrioRow`]s as a deterministic 16-column `TSV` table.
pub fn write_trio_tsv<W: Write + ?Sized>(
    writer: &mut W,
    rows: &[TrioRow],
) -> Result<(), CoreError> {
    let io_err = |e: std::io::Error| CoreError::Serialization(e.to_string());
    writeln!(writer, "{TRIO_HEADER}").map_err(io_err)?;
    for r in rows {
        let d = r.delta_units.map_or_else(
            || ".".to_owned(),
            |v| {
                if v > 0 {
                    format!("+{v}")
                } else {
                    v.to_string()
                }
            },
        );
        let fl = if r.flags.is_empty() {
            ".".to_owned()
        } else {
            r.flags.join(";")
        };
        writeln!(
            writer,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            r.locus_id,
            r.chrom,
            r.pos_1based,
            chrom_class_str(r.chrom_class),
            r.gene,
            r.proband.0,
            r.proband.1,
            r.mother.0,
            r.mother.1,
            r.father.0,
            r.father.1,
            r.verdict.as_str(),
            r.parent_of_origin.as_str(),
            d,
            r.vntrmut_transmission.as_str(),
            fl,
        )
        .map_err(io_err)?;
    }
    Ok(())
}
