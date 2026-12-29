//! Inline `SVG` charts of `tralala report`: the log-scale context chart and per-allele read pileups.
//!
//! x positions are percentages of the chart width, so every chart fills its column without script.

use std::fmt::Write as _;

use super::html::{INK, MUTED, band, ci, esc, nice, sizes};
use super::model::{Locus, Pack};
use super::pile::{read_title, thin};

pub(super) const PAL: [&str; 7] = [
    "#2F5FB3", "#D07A2A", "#2A8C78", "#8A5BB5", "#B5486A", "#6E7F2E", "#4F86A8",
];
pub(super) const INTERRUPTION: &str = "#2B2F36";
pub(super) const FLANK: &str = "#D3D6DB";
/// Flank drawn on each side of a pileup, bp.
pub(super) const FL: u32 = 60;
/// Top of the context plot area inside its `SVG`.
const Y0: f64 = 18.0;

pub(super) fn swatch(bg: &str, label: &str, w: u32, h: u32) -> String {
    format!(
        "<span class=\"sw\"><span style=\"width:{w}px;height:{h}px;background:{bg};border:1px solid #C9CDD4\"></span>{label}</span>"
    )
}

pub(super) fn same_size(l: &Locus) -> bool {
    l.alleles.len() == 2 && l.alleles[0].repcn == l.alleles[1].repcn
}

fn shade_of(label: &str) -> &'static str {
    match label {
        "normal" => "#E3EFE6",
        "pathogenic" => "#F7DCD8",
        "premutation" | "reduced_penetrance" | "risk" => "#EFD9A8",
        _ => "#F5EAD0",
    }
}

/// The log-x context chart: pack bands, population bars, read dots and called alleles with CIs.
/// `max_dots` caps the read dots, thinned evenly.
pub(super) fn context_chart(l: &Locus, pack: Option<&Pack>, gene: &str, max_dots: usize) -> String {
    let top = l
        .alleles
        .iter()
        .map(|a| f64::from(a.ci_hi.unwrap_or(a.repcn)) * 1.4)
        .fold(2000.0, f64::max);
    let x = |v: f64| (v.max(1.0).log10() / top.log10() * 100.0).min(100.0);
    let empty = Pack::default();
    let pk = pack.unwrap_or(&empty);
    let (mut g, mut legend) = pack_layer(pk, &x);
    let _ = write!(
        g,
        "<line x1=\"0\" x2=\"100%\" y1=\"{0}\" y2=\"{0}\" stroke=\"#C9CDD4\"/><line x1=\"0\" x2=\"100%\" y1=\"{1}\" y2=\"{1}\" stroke=\"{INK}\"/>",
        Y0 + 36.0,
        Y0 + 80.0
    );
    if let (Some(p), Some(text)) = (&l.pool_evidence, super::html::pool_text(l)) {
        legend.push_str("<span class=\"sw\"><span style=\"width:12px;height:12px;border:1px solid #C9CDD4;background:repeating-linear-gradient(45deg,#7A3E9D 0 2px,#FFFFFF 2px 5px)\"></span>pooled in-repeat pairs (count only, no per-read sizes)</span>");
        let lo = x(f64::from(p.min_units));
        let _ = write!(
            g,
            "<rect x=\"{lo:.2}%\" y=\"{}\" width=\"{:.2}%\" height=\"18\" fill=\"url(#hatch)\" opacity=\"0.6\"><title>{text}</title></rect>",
            Y0 + 60.0,
            100.0 - lo
        );
    }
    call_marks(&mut g, l, &x);
    read_dots(&mut g, l, &x, max_dots);
    for t in [1u32, 10, 100, 1000, 10_000]
        .into_iter()
        .filter(|&t| x(f64::from(t)) < 85.0)
    // keep clear of the axis label
    {
        let _ = write!(
            g,
            "<text x=\"{:.2}%\" y=\"112\" text-anchor=\"middle\">{}</text>",
            x(f64::from(t)),
            nice(t.into())
        );
    }
    let pop = if pk.pmf.is_empty() {
        String::new()
    } else {
        esc(&pk.pop_label)
    };
    let label = |h: u32, s: &str| {
        format!("<span style=\"height:{h}px;display:flex;align-items:center\">{s}</span>")
    };
    format!(
        "<div class=\"ctxw\">\n<figure style=\"margin:0;display:grid;grid-template-columns:130px minmax(0,1fr);column-gap:10px\">\n<div style=\"display:flex;flex-direction:column;font-size:12px;color:{MUTED};padding-top:18px\"><span style=\"height:36px;display:flex;align-items:flex-end;padding-bottom:2px\">{pop}</span>{}{}</div>\n<svg class=\"ctx\" tabindex=\"0\" role=\"img\" aria-label=\"{gene} allele sizes and reads against population and clinical ranges. Arrow keys pick a read.\" width=\"100%\" height=\"114\" font-size=\"12\" fill=\"{MUTED}\">{g}<text x=\"100%\" y=\"112\" text-anchor=\"end\">repeat units (log)</text></svg>\n<div></div>\n<div style=\"display:flex;flex-wrap:wrap;gap:4px 16px;margin-top:6px;font-size:12px;color:{MUTED}\">{legend}</div>\n</figure>\n<p class=\"cap\" aria-live=\"polite\"></p>\n</div>\n",
        label(22, "Spanning reads"),
        label(22, "Ending in repeat"),
    )
}

/// Pack bands shaded and population `pmf` bars, with their legend.
fn pack_layer(p: &Pack, x: &dyn Fn(f64) -> f64) -> (String, String) {
    let mut g = String::new();
    let mut legend = String::new();
    for bd in &p.bands {
        let lo = x(f64::from(bd.min.max(1)));
        let hi = bd.max.map_or(100.0, |m| x(f64::from(m) + 1.0));
        let _ = write!(
            g,
            "<rect x=\"{lo:.2}%\" y=\"{Y0}\" width=\"{:.2}%\" height=\"80\" fill=\"{}\"/>",
            (hi - lo).max(0.0),
            shade_of(&bd.label)
        );
        let range = bd
            .max
            .map_or_else(|| format!("≥{}", bd.min), |m| format!("{}–{m}", bd.min));
        legend.push_str(&swatch(
            shade_of(&bd.label),
            &format!("{} {range}", esc(&bd.label.replace('_', " "))),
            12,
            12,
        ));
    }
    let pmax = p.pmf.iter().map(|e| e.1).fold(0.0, f64::max);
    let total: f64 = p.pmf.iter().map(|e| e.1).sum();
    let source = esc(&p.pop_label);
    for &(size, prob) in &p.pmf {
        let bar = ((prob / pmax).sqrt() * 32.0).max(1.0);
        let _ = write!(
            g,
            "<line x1=\"{0:.2}%\" x2=\"{0:.2}%\" y1=\"{1:.1}\" y2=\"{2}\" stroke=\"#8B919C\" stroke-width=\"3\"><title>{source}: {3} units, {4:.1}%</title></line>",
            x(f64::from(size)),
            Y0 + 36.0 - bar,
            Y0 + 36.0,
            nice(size.into()),
            prob / total * 100.0
        );
    }
    if p.pmf.is_empty() {
        legend.push_str(&swatch(
            "#FFFFFF",
            "no population distribution in pack",
            12,
            12,
        ));
    }
    (g, legend)
}

fn call_marks(g: &mut String, l: &Locus, x: &dyn Fn(f64) -> f64) {
    let same = same_size(l);
    let sz = sizes(l);
    for (i, (label, al)) in
        sz.iter()
            .zip(&l.alleles)
            .enumerate()
            .take(if same { 1 } else { usize::MAX })
    {
        let (xn, lo) = (x(f64::from(al.repcn)), x(f64::from(al.ci_lo)));
        let hi = al.ci_hi.map_or(100.0, |h| x(f64::from(h))); // open CI: to the right edge
        let anchor = if xn > 90.0 { "end" } else { "middle" };
        let _ = write!(
            g,
            "<g><title>allele {} {label} (CI {}), {}</title><rect x=\"{lo:.2}%\" y=\"{}\" width=\"{:.2}%\" height=\"3\" fill=\"{INK}\"/><line x1=\"{xn:.2}%\" x2=\"{xn:.2}%\" y1=\"{Y0}\" y2=\"{}\" stroke=\"{INK}\" stroke-dasharray=\"3 3\"/><text x=\"{xn:.2}%\" y=\"14\" text-anchor=\"{anchor}\" font-weight=\"600\" fill=\"{INK}\">{label}{}</text></g>",
            i + 1,
            ci(al),
            band(l, i),
            Y0 - 2.0,
            (hi - lo).max(0.4),
            Y0 + 80.0,
            if same { " (both)" } else { "" },
        );
    }
}

fn read_dots(g: &mut String, l: &Locus, x: &dyn Fn(f64) -> f64, max: usize) {
    let (mut si, mut ci) = (0u32, 0u32);
    let unit = super::pile::unit_bp(l);
    for (k, read) in thin(l.read_evidence.iter().flatten().enumerate().collect(), max) {
        let spanning = read.kind == "spanning";
        let (row, count, fill) = if spanning {
            (42.0, &mut si, INK)
        } else {
            (64.0, &mut ci, "#FFFFFF")
        };
        let y = Y0 + row + f64::from(*count % 3) * 5.0 + 3.5;
        *count += 1;
        let _ = write!(
            g,
            "<circle data-r=\"{k}\" cx=\"{:.2}%\" cy=\"{y}\" r=\"2.75\" stroke=\"{INK}\" stroke-width=\"1.5\" fill=\"{fill}\"><title>{}</title></circle>",
            x(f64::from(read.units)),
            read_title(l, read, unit)
        );
    }
}

/// The population sentence: share of pack `pmf` alleles at or above each called allele.
pub(super) fn pop_line(l: &Locus, pack: Option<&Pack>) -> String {
    let Some(p) = pack.filter(|p| !p.pmf.is_empty()) else {
        return "No population size distribution in this pack.".to_owned();
    };
    let last = p.pmf[p.pmf.len() - 1].0;
    let total: f64 = p.pmf.iter().map(|e| e.1).sum();
    let sz = sizes(l);
    let parts: Vec<String> = l
        .alleles
        .iter()
        .zip(&sz)
        .enumerate()
        .map(|(i, (a, size))| {
            if a.repcn > last {
                return format!(
                    "allele {} ({size}) exceeds the largest listed size ({})",
                    i + 1,
                    nice(last.into())
                );
            }
            let above: f64 = p.pmf.iter().filter(|e| e.0 >= a.repcn).map(|e| e.1).sum();
            format!(
                "allele {} ({size} units): {:.1}% of alleles ≥ {}",
                i + 1,
                above / total * 100.0,
                nice(a.repcn.into())
            )
        })
        .collect();
    format!("{}: {}.", esc(&p.pop_label), parts.join("; "))
}

/// Maximum `allele.structure` length accepted for inline `SVG` ribbon rendering.
const MAX_ARCH_LEN: usize = 4096;
/// Maximum segment count accepted for inline `SVG` ribbon rendering.
const MAX_ARCH_SEGS: usize = 128;
/// Visual width floor (%) so 1-unit interruptions (e.g. `AGG`) stay legible on long alleles.
const MIN_RIBBON_PCT: f64 = 2.0;

struct ArchSeg<'a> {
    motif: &'a str,
    count: u32,
    bp: u32,
    is_literal: bool,
}

fn is_dna_bytes(b: &[u8]) -> bool {
    !b.is_empty()
        && b.iter()
            .all(|&c| matches!(c.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T' | b'N'))
}

fn parse_run_seg(rest: &str) -> Option<(ArchSeg<'_>, &str)> {
    let in_paren = rest.strip_prefix('(')?;
    let rp = in_paren.find(')')?;
    let motif = &in_paren[..rp];
    if !is_dna_bytes(motif.as_bytes()) {
        return None;
    }
    let in_brace = in_paren[rp + 1..].strip_prefix('{')?;
    let rb = in_brace.find('}')?;
    let count: u32 = in_brace[..rb].parse().ok()?;
    if count == 0 {
        return None;
    }
    let unit_bp = u32::try_from(motif.len()).ok()?;
    let bp = unit_bp.checked_mul(count)?;
    Some((
        ArchSeg {
            motif,
            count,
            bp,
            is_literal: false,
        },
        &in_brace[rb + 1..],
    ))
}

fn parse_arch_segs(s: &str) -> Option<Vec<ArchSeg<'_>>> {
    if s.is_empty() || s.len() > MAX_ARCH_LEN {
        return None;
    }
    let mut rest = s;
    let mut segs = Vec::new();
    while !rest.is_empty() {
        if segs.len() >= MAX_ARCH_SEGS {
            return None;
        }
        if rest.starts_with('(') {
            let (seg, next) = parse_run_seg(rest)?;
            segs.push(seg);
            rest = next;
        } else {
            let end = rest.find('(').unwrap_or(rest.len());
            let lit = &rest[..end];
            if !is_dna_bytes(lit.as_bytes()) {
                return None;
            }
            let bp = u32::try_from(lit.len()).ok()?;
            segs.push(ArchSeg {
                motif: lit,
                count: 1,
                bp,
                is_literal: true,
            });
            rest = &rest[end..];
        }
    }
    (!segs.is_empty()).then_some(segs)
}

fn motif_color(seg: &ArchSeg<'_>, motifs: &[String], gene_5to3: bool) -> &'static str {
    if seg.is_literal {
        return INTERRUPTION;
    }
    let target = if gene_5to3 {
        tralala_core::seq::revcomp_bytes(seg.motif.as_bytes())
    } else {
        seg.motif.as_bytes().to_vec()
    };
    motifs
        .iter()
        .position(|m| m.as_bytes().eq_ignore_ascii_case(&target))
        .or_else(|| {
            motifs
                .iter()
                .position(|m| m.as_bytes().eq_ignore_ascii_case(seg.motif.as_bytes()))
        })
        .map_or(INTERRUPTION, |idx| PAL[idx % PAL.len()])
}

fn ribbon_widths(segs: &[ArchSeg<'_>]) -> Vec<f64> {
    let Ok(n_u32) = u32::try_from(segs.len()) else {
        return Vec::new();
    };
    if n_u32 == 0 {
        return Vec::new();
    }
    let floor = (100.0 / f64::from(n_u32)).min(MIN_RIBBON_PCT);
    let mut widths = vec![0.0_f64; segs.len()];
    let mut pinned = vec![false; segs.len()];
    let mut free_width = 100.0;
    loop {
        let free_bp: f64 = segs
            .iter()
            .enumerate()
            .filter(|&(i, _)| !pinned[i])
            .map(|(_, s)| f64::from(s.bp))
            .sum();
        if free_bp <= 0.0 {
            break;
        }
        let mut newly_pinned = false;
        for (i, s) in segs.iter().enumerate() {
            if pinned[i] {
                continue;
            }
            let w = free_width * f64::from(s.bp) / free_bp;
            if w < floor {
                widths[i] = floor;
                pinned[i] = true;
                free_width -= floor;
                newly_pinned = true;
            } else {
                widths[i] = w;
            }
        }
        if !newly_pinned {
            break;
        }
    }
    widths
}

/// 14px inline `SVG` repeat architecture ribbon for `allele.structure`, or `None` on malformed,
/// oversized, or non-DNA strings (caller falls back to escaped monospace text).
pub(super) fn architecture_ribbon(
    structure: &str,
    motifs: &[String],
    strand: Option<&str>,
) -> Option<String> {
    let segs = parse_arch_segs(structure)?;
    let widths = ribbon_widths(&segs);
    let gene_5to3 = strand == Some("gene_5to3");
    let mut rects = String::new();
    let mut x = 0.0_f64;
    for (seg, w) in segs.iter().zip(widths) {
        let fill = motif_color(seg, motifs, gene_5to3);
        let tip = if seg.is_literal {
            format!("{} ({} bp)", esc(seg.motif), nice(seg.bp.into()))
        } else {
            format!(
                "{} × {} ({} bp)",
                esc(seg.motif),
                nice(seg.count.into()),
                nice(seg.bp.into())
            )
        };
        let _ = write!(
            rects,
            "<rect x=\"{x:.2}%\" y=\"0\" width=\"{w:.2}%\" height=\"14\" fill=\"{fill}\"><title>{tip}</title></rect>"
        );
        x += w;
    }
    Some(format!(
        "<svg class=\"arch-ribbon\" role=\"img\" aria-label=\"Repeat architecture: {}\" width=\"100%\" height=\"14\" style=\"max-width:420px;margin-top:4px\">{rects}</svg>",
        esc(structure)
    ))
}
