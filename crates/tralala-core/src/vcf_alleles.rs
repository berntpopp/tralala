//! Per-allele `VCF`/`TSV` text of one call: `ALT`, `GT` and the allele-ordered lists.
//!
//! Every list has one entry per `GT` slot: an allele slot the call leaves unresolved (`GT`
//! `./1`, #89) is a leading `.` in each of them.

use std::collections::BTreeMap;

use crate::genotype::{CalledAllele, LocusCall, UnitSpread};
use crate::vcf::sanitize_vcf_token;

/// Symbolic `ALT` IDs of a file, `(units, ID suffix)` to `##ALT` description.
pub(crate) type SymbolicAlts = BTreeMap<(u32, String), String>;

/// An allele without a sequence: `<STRn>`, plus a suffix when the record already has another
/// allele of `n` units ([`symbolic_alt`]).
#[derive(Debug, Clone, PartialEq, Eq)]
struct SymbolicAlt {
    units: u32,
    suffix: String,
    description: String,
}

/// Whether two alleles without a sequence are one allele: the same length, and not two known
/// classes. Units alone do not say so: `DBQD2_XYLT1` 14/14 can be 250 and 265 bp, and an
/// `RFC1` 800/800 `AAGGG` and `AAAGG`.
fn same_symbolic(a: &CalledAllele, b: &CalledAllele) -> bool {
    let two_classes = a.class_resolved && b.class_resolved && a.branch_id != b.branch_id;
    a.repcn == b.repcn && a.allele_bp == b.allele_bp && !two_classes
}

/// The symbolic `ALT` of `a` beside the `earlier` ones of its record. `<STRn>` for the first
/// allele of `n` units; a different one is told apart by its length, `<STRn:265bp>`, or at the
/// same length by its class, `<STRn:AAGGG_exp>`.
fn symbolic_alt(a: &CalledAllele, earlier: &[&CalledAllele]) -> SymbolicAlt {
    let n = a.repcn;
    let rivals = || earlier.iter().filter(|e| e.repcn == n);
    let (suffix, what) = if rivals().count() == 0 {
        (String::new(), String::new())
    } else if rivals().all(|e| e.allele_bp != a.allele_bp) {
        let bp = a.allele_bp;
        (format!(":{bp}bp"), format!(", {bp} bp"))
    } else {
        let class = sanitize_vcf_token(&a.branch_id).replace(['<', '>', '"', '\\'], "_");
        (format!(":{class}"), format!(", class {class}"))
    };
    SymbolicAlt {
        units: n,
        suffix,
        description: format!("Tandem repeat of {n} units{what}"),
    }
}

/// `a`'s sequence as it stands in `ALT`, `None` when it has none.
fn alt_sequence(call: &LocusCall, a: &CalledAllele) -> Option<String> {
    let body = a.alt_seq.as_ref()?;
    let pad = call.ref_bases.first().filter(|_| call.has_pad_base);
    let full: Vec<u8> = pad.into_iter().chain(body).copied().collect();
    (!full.is_empty()).then(|| String::from_utf8_lossy(&full).into_owned())
}

/// The `ALT` alleles of `call` in `GT` order, the symbolic ones among them, and its `GT`.
fn alts_and_gt(call: &LocusCall) -> (Vec<String>, Vec<SymbolicAlt>, String) {
    let ref_str = String::from_utf8_lossy(&call.ref_bases);
    let mut alts: Vec<String> = Vec::new();
    let mut symbolic: Vec<(&CalledAllele, usize)> = Vec::new();
    let mut declared = Vec::new();
    let mut gt = vec![".".to_owned(); unresolved_slots(call)];
    for a in &call.alleles {
        let text = if let Some(seq) = alt_sequence(call, a) {
            seq
        } else if let Some((_, slot)) = symbolic.iter().find(|s| same_symbolic(s.0, a)) {
            gt.push(slot.to_string());
            continue;
        } else {
            let earlier: Vec<&CalledAllele> = symbolic.iter().map(|s| s.0).collect();
            let alt = symbolic_alt(a, &earlier);
            symbolic.push((a, alts.len() + 1));
            let text = format!("<STR{}{}>", alt.units, alt.suffix);
            declared.push(alt);
            text
        };
        if text == ref_str {
            gt.push("0".to_owned());
        } else if let Some(pos) = alts.iter().position(|x| *x == text) {
            gt.push((pos + 1).to_string());
        } else {
            alts.push(text);
            gt.push(alts.len().to_string());
        }
    }
    (alts, declared, gt.join("/"))
}

/// Every symbolic `ALT` that `calls` (in output order) will write.
pub(crate) fn symbolic_alts<'a>(calls: impl Iterator<Item = &'a LocusCall>) -> SymbolicAlts {
    calls
        .filter(|c| c.ploidy > 0)
        .flat_map(|c| alts_and_gt(c).1)
        .map(|s| ((s.units, s.suffix), s.description))
        .collect()
}

/// Allele slots the call leaves unresolved (#89: a paralog-tied short allele).
fn unresolved_slots(call: &LocusCall) -> usize {
    call.ploidy.saturating_sub(call.alleles.len())
}

/// One entry per `GT` slot, joined by `sep`: `.` for each unresolved slot, then each allele's.
fn per_slot(call: &LocusCall, sep: &str, entries: impl Iterator<Item = String>) -> String {
    let slots = std::iter::repeat_n(".".to_owned(), unresolved_slots(call));
    slots.chain(entries).collect::<Vec<_>>().join(sep)
}

/// [`per_slot`] of an optional value, or one `.` when no allele has it.
fn optional(call: &LocusCall, value: impl Fn(&CalledAllele) -> Option<String>) -> String {
    let values: Vec<Option<String>> = call.alleles.iter().map(value).collect();
    if values.iter().all(Option::is_none) {
        return ".".to_owned();
    }
    let or_dot = |v: Option<String>| v.unwrap_or_else(|| ".".to_owned());
    per_slot(call, ",", values.into_iter().map(or_dot))
}

/// `INFO/STR_BAND` value (`.` for an allele without a band), empty for a catalogue locus.
pub(crate) fn joined_bands(call: &LocusCall) -> String {
    if call.str_band.is_empty() {
        return String::new();
    }
    let band = |b: &Option<String>| b.as_deref().unwrap_or(".").to_owned();
    per_slot(call, ",", call.str_band.iter().map(band))
}

/// The allele columns the `VCF` and `TSV` share.
pub(crate) struct AlleleText {
    pub(crate) alt: String,
    pub(crate) gt: String,
    pub(crate) al_bp: String,
    pub(crate) mc: String,
    pub(crate) copies: String,
    pub(crate) ci: String,
    pub(crate) class: String,
}

impl AlleleText {
    /// `call` in output order ([`LocusCall::in_output_order`]), with alleles.
    pub(crate) fn of(call: &LocusCall) -> Self {
        let (alts, _, gt) = alts_and_gt(call);
        let each = |sep: &str, f: fn(&CalledAllele) -> String| {
            per_slot(call, sep, call.alleles.iter().map(f))
        };
        Self {
            alt: if alts.is_empty() {
                ".".to_owned()
            } else {
                alts.join(",")
            },
            gt,
            al_bp: each(",", |a| a.allele_bp.to_string()),
            mc: each(",", motif_counts),
            copies: each("/", |a| a.repcn.to_string()),
            ci: each("/", repci),
            class: each(",", |a| sanitize_vcf_token(&a.branch_id)),
        }
    }
}

/// `MC` of one allele; `.` when the reads could not split its total between its motifs.
fn motif_counts(a: &CalledAllele) -> String {
    if a.motif_counts.is_empty() {
        return ".".to_owned();
    }
    let counts: Vec<String> = a.motif_counts.iter().map(u32::to_string).collect();
    counts.join("_")
}

/// `REPCI` of one allele: its deciding `95%` `HPD`, `lo-.` when its upper end is open
/// ([`CalledAllele::ci_open`]; ws-39, user decision 2026-11-21).
fn repci(a: &CalledAllele) -> String {
    let (lo, hi) = a.reported_ci();
    hi.map_or_else(|| format!("{lo}-."), |hi| format!("{lo}-{hi}"))
}

/// `AP:SOM_SD:METH` and `ALLR:ALIQR:SD` of the sample column.
pub(crate) fn optional_formats(call: &LocusCall) -> (String, String) {
    let float = |decimals: usize, value: fn(&CalledAllele) -> Option<f64>| {
        optional(call, |a| value(a).map(|v| format!("{v:.decimals$}")))
    };
    let spread = |text: fn(&UnitSpread) -> String| optional(call, |a| a.spread.as_ref().map(text));
    (
        [
            float(3, |a| a.purity),
            float(2, |a| a.somatic_sd),
            float(3, |a| a.cpg_meth),
        ]
        .join(":"),
        [
            spread(|s| format!("{}-{}", s.min, s.max)),
            spread(|s| format!("{}-{}", s.q1, s.q3)),
            spread(|s| s.support.to_string()),
        ]
        .join(":"),
    )
}

#[cfg(test)]
#[path = "vcf_alleles_tests.rs"]
mod tests;
