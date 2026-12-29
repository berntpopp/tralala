//! `<VNTRMUT>` clinical report rendering and optional allele/mosaic detail formatters.

use std::fmt::Write as _;

use super::html::{MUTED, esc, nice, round_u64};
use super::model::{Allele, Locus, RepeatMut, RepeatMutCall};

/// Whether `l` carries a `<VNTRMUT>` `detected` call.
pub(super) fn is_detected(l: &Locus) -> bool {
    l.repeat_mut
        .as_ref()
        .is_some_and(|m| m.status == "detected")
}

/// Picks the primary `<VNTRMUT>` call for display: first pathogenic catalog call if any,
/// otherwise the highest-ranked call (`calls[0]`).
fn primary_call(m: &RepeatMut) -> Option<&RepeatMutCall> {
    m.calls
        .iter()
        .find(|c| c.tier == "catalog" && c.is_pathogenic)
        .or_else(|| m.calls.first())
}

/// Whether `l` carries a clean (`PASS`, `catalog`, `is_pathogenic`) `<VNTRMUT>` detection.
pub(super) fn is_clean_pathogenic(l: &Locus) -> bool {
    l.repeat_mut.as_ref().is_some_and(|m| {
        m.status == "detected"
            && m.filters.is_empty()
            && m.calls
                .iter()
                .any(|c| c.tier == "catalog" && c.is_pathogenic)
    })
}

/// Whether `l` passed `<VNTRMUT>` screening as `not_detected` with no `<VNTRMUT>` filters.
pub(super) fn is_pass_not_detected(l: &Locus) -> bool {
    l.repeat_mut
        .as_ref()
        .is_some_and(|m| m.status == "not_detected" && m.filters.is_empty())
}

/// Whether `l` was evaluated for `<VNTRMUT>` and returned `inconclusive`.
pub(super) fn is_inconclusive(l: &Locus) -> bool {
    l.repeat_mut
        .as_ref()
        .is_some_and(|m| m.status == "inconclusive")
}

/// Synthetic flag pushed onto `Locus::flags()` when `<VNTRMUT>` is `detected`, preventing
/// `plainly_normal` from collapsing the locus.
pub(super) fn synthetic_flag(l: &Locus) -> Option<&'static str> {
    if !is_detected(l) {
        return None;
    }
    Some(if is_clean_pathogenic(l) {
        "VNTRMUT"
    } else {
        "VNTRMUT_REVIEW"
    })
}

/// `(meaning, follow-up)` of synthetic `<VNTRMUT>` flags.
pub(super) fn flag_text(flag: &str) -> Option<(String, &'static str)> {
    match flag {
        "VNTRMUT" => Some((
            "Catalog pathogenic intra-repeat VNTR mutation detected; confirm with an orthogonal assay (e.g. SNaPshot, long-range PCR, or long-read sequencing).".to_owned(),
            "Confirm by an orthogonal clinical assay before reporting.",
        )),
        "VNTRMUT_REVIEW" => Some((
            "Candidate intra-repeat VNTR mutation flagged for manual review (filtered or uncataloged variant); do not report without orthogonal confirmation.".to_owned(),
            "Review read support and confirm with an orthogonal assay.",
        )),
        _ => None,
    }
}

fn call_label(c: &RepeatMutCall) -> &str {
    c.catalog_id
        .as_deref()
        .filter(|s| !s.is_empty())
        .unwrap_or(c.canonical_name.as_str())
}

/// `<VNTRMUT>` classification override (`None` delegates to length-band classification).
pub(super) fn classification(l: &Locus) -> Option<(String, &'static str)> {
    if is_detected(l) {
        if is_clean_pathogenic(l) {
            let label = l
                .repeat_mut
                .as_ref()
                .and_then(primary_call)
                .map_or("detected", call_label);
            return Some((format!("Pathogenic VNTR mutation ({label})"), "#A3261B"));
        }
        return Some(("VNTR mutation — Review / filtered".to_owned(), "#8A4A00"));
    }
    if l.str_zyg.is_none() && !l.not_assessable() {
        if is_pass_not_detected(l) {
            return Some(("No VNTR mutation detected".to_owned(), "#1E6B3E"));
        }
        if is_inconclusive(l) {
            return Some(("Inconclusive (VNTR mutation)".to_owned(), "#3D4450"));
        }
    }
    None
}

/// `<VNTRMUT>` severity rank override (`0..=4` Findings, `5..=6` Notes).
pub(super) fn severity(l: &Locus) -> Option<u8> {
    if is_detected(l) {
        return Some(u8::from(!is_clean_pathogenic(l)));
    }
    if l.str_zyg.is_none() && !l.not_assessable() {
        if is_pass_not_detected(l) {
            return Some(6);
        }
        if is_inconclusive(l) {
            return Some(3);
        }
    }
    None
}

/// Whether a length-unbanded VNTR locus passed `<VNTRMUT>` as `not_detected` cleanly.
pub(super) fn plainly_normal_vntr(l: &Locus) -> bool {
    l.str_zyg.is_none() && is_pass_not_detected(l) && l.flags().is_empty() && !l.not_assessable()
}

/// Note wording for a short-read VNTR whose length is not assessable, when `<VNTRMUT>` ran.
pub(super) fn not_assessable_reason(l: &Locus) -> Option<String> {
    if is_pass_not_detected(l) {
        return Some(
            "No dupC-class mutation detected at sufficient interior depth (length not sized on short reads)."
                .to_owned(),
        );
    }
    let m = l.repeat_mut.as_ref()?;
    if m.status == "inconclusive" {
        let filt = format_filters(m);
        return Some(format!(
            "Not assessable with short reads: VNTR length not sized and intra-repeat mutation screen inconclusive{filt}; use a dedicated assay (e.g. long-read sequencing)."
        ));
    }
    None
}

fn format_filters(m: &RepeatMut) -> String {
    if m.filters.is_empty() {
        String::new()
    } else {
        format!(" ({})", esc(&m.filters.join(", ")))
    }
}

/// Finding sentence for a `<VNTRMUT>` finding (`Detected`, or long-read unbanded `Inconclusive`).
pub(super) fn finding_reason(l: &Locus) -> Option<String> {
    let m = l.repeat_mut.as_ref()?;
    if m.status == "detected" {
        let Some(c) = primary_call(m) else {
            return Some(format!(
                "Candidate intra-repeat VNTR mutation flagged for manual review{}; confirm with an orthogonal assay.",
                format_filters(m)
            ));
        };
        let label = esc(call_label(c));
        let canon = esc(&c.canonical_name);
        if is_clean_pathogenic(l) {
            return Some(format!(
                "Catalog pathogenic intra-repeat mutation {label} ({canon}, copy state {}, {} mut / {} wt, Q{}) — confirm by orthogonal assay (e.g. SNaPshot or long-read sequencing).",
                c.copy_state, c.mut_count, c.wt_count, c.phred_qual
            ));
        }
        let mut tags = Vec::new();
        if c.tier == "novel" {
            tags.push("novel".to_owned());
        }
        if !m.filters.is_empty() {
            tags.push(format!("filtered: {}", esc(&m.filters.join(", "))));
        }
        if !c.is_pathogenic {
            tags.push("non-pathogenic rule".to_owned());
        }
        let detail = if tags.is_empty() {
            String::new()
        } else {
            format!("; {}", tags.join("; "))
        };
        return Some(format!(
            "Candidate intra-repeat mutation {label} ({canon}, Review / filtered{detail}; {} mut / {} wt, Q{}) — manual review and orthogonal confirmation required.",
            c.mut_count, c.wt_count, c.phred_qual
        ));
    }
    if l.str_zyg.is_none() && !l.not_assessable() && m.status == "inconclusive" {
        return Some(format!(
            "Intra-repeat VNTR mutation screen inconclusive{}; confirm with an orthogonal assay or higher depth.",
            format_filters(m)
        ));
    }
    None
}

/// Formats `mosaic_frac` shares as `"~12%, estimated"` (joined by `", "`).
pub(super) fn mosaic_share_text(fracs: &[f64]) -> Option<String> {
    let parts: Vec<String> = fracs
        .iter()
        .copied()
        .filter(|x| x.is_finite())
        .map(|f| format!("~{}%, estimated", round_u64(f.clamp(0.0, 1.0) * 100.0)))
        .collect();
    (!parts.is_empty()).then(|| parts.join(", "))
}

fn mosaic_metric(l: &Locus) -> Option<String> {
    if l.mosaic_repcn.is_empty() && l.mosaic_frac.is_empty() {
        return None;
    }
    if l.mosaic_repcn.is_empty() {
        return mosaic_share_text(&l.mosaic_frac).map(|s| format!("mosaic {s}"));
    }
    let items: Vec<String> = l
        .mosaic_repcn
        .iter()
        .enumerate()
        .map(
            |(i, &u)| match l.mosaic_frac.get(i).copied().filter(|x| x.is_finite()) {
                Some(f) => format!(
                    "{}u (~{}%, estimated)",
                    nice(u.into()),
                    round_u64(f.clamp(0.0, 1.0) * 100.0)
                ),
                None => format!("{}u", nice(u.into())),
            },
        )
        .collect();
    Some(format!("mosaic {}", items.join(", ")))
}

fn vntrmut_metric(l: &Locus) -> Option<String> {
    let m = l.repeat_mut.as_ref()?;
    match m.status.as_str() {
        "" | "not_evaluated" => None,
        "detected" => {
            let label = primary_call(m).map_or("candidate", call_label);
            let note = if is_clean_pathogenic(l) {
                "confirm orthogonally"
            } else {
                "Review / filtered"
            };
            Some(format!("VNTR mutation: {} ({note})", esc(label)))
        }
        "not_detected" => {
            if m.filters.is_empty() && l.not_assessable() {
                Some(
                    "No dupC-class mutation detected at sufficient interior depth (length not sized on short reads)"
                        .to_owned(),
                )
            } else {
                Some(format!(
                    "VNTR mutation screen: not detected{}",
                    format_filters(m)
                ))
            }
        }
        "inconclusive" => Some(format!(
            "VNTR mutation screen: inconclusive{}",
            format_filters(m)
        )),
        other => Some(format!("VNTR mutation screen: {}", esc(other))),
    }
}

/// Optional suffix appended to `html::metrics` when mosaic or `<VNTRMUT>` data are present.
pub(super) fn extra_metrics(l: &Locus) -> String {
    let mut out = String::new();
    if let Some(m) = mosaic_metric(l) {
        let _ = write!(out, " · {m}");
    }
    if let Some(v) = vntrmut_metric(l) {
        let _ = write!(out, " · {v}");
    }
    out
}

fn allele_detail_tokens(motifs: &[String], a: &Allele) -> (Vec<String>, Option<String>) {
    let mut tokens = Vec::new();
    let mut ribbon = None;
    if let Some(sd) = a.somatic_sd.filter(|x| x.is_finite() && *x > 0.0) {
        tokens.push(format!("somatic SD {sd:.1}u"));
    }
    if let Some(sp) = &a.spread {
        tokens.push(format!(
            "spread {}–{}u (IQR {}–{}u, n={})",
            nice(sp.min.into()),
            nice(sp.max.into()),
            nice(sp.q1.into()),
            nice(sp.q3.into()),
            nice(sp.support.into()),
        ));
    }
    if let Some(m) = a.cpg_meth.filter(|x| x.is_finite()) {
        tokens.push(format!(
            "CpG meth {}% (measured, not interpreted)",
            round_u64(m.clamp(0.0, 1.0) * 100.0)
        ));
    }
    if let Some(s) = a.structure.as_deref().filter(|s| !s.is_empty()) {
        let strand = match a.structure_strand.as_deref() {
            Some("gene_5to3") => " (5'→3' gene)",
            Some("ref_plus") => " (ref +)",
            _ => "",
        };
        let pure = a.longest_pure_run.map_or_else(String::new, |r| {
            format!(" (longest pure run {}u)", nice(r.into()))
        });
        tokens.push(format!(
            "<span class=\"mono\">{}</span>{strand}{pure}",
            esc(s)
        ));
        ribbon = super::svg::architecture_ribbon(s, motifs, a.structure_strand.as_deref());
    }
    (tokens, ribbon)
}

/// Optional per-allele details list (`somatic_sd`, `spread`, `cpg_meth`, `structure`).
/// Returns `""` when none of these fields are populated (preserving legacy HTML byte-for-byte).
pub(super) fn allele_details_html(l: &Locus) -> String {
    let items: Vec<String> = l
        .alleles
        .iter()
        .enumerate()
        .filter_map(|(i, a)| {
            let (tokens, ribbon) = allele_detail_tokens(&l.motifs, a);
            if tokens.is_empty() {
                return None;
            }
            let prefix = if l.alleles.len() > 1 {
                format!("Allele {}: ", i + 1)
            } else {
                "Allele: ".to_owned()
            };
            let svg = ribbon.unwrap_or_default();
            Some(format!("<li>{prefix}{}{svg}</li>", tokens.join(" · ")))
        })
        .collect();
    if items.is_empty() {
        return String::new();
    }
    format!(
        "<ul style=\"margin:0;padding-left:18px;font-size:13px;color:{MUTED}\">{}</ul>\n",
        items.join("")
    )
}
