//! Read pileups of `tralala report`: one row per exported read, the first `max` shown, the rest
//! in the markup behind a "Show all" button (`hidden` until the page script runs).

use std::collections::BTreeSet;
use std::fmt::Write as _;

use super::html::{INK, MUTED, band, ci, esc, nice, sizes};
use super::model::{Locus, ReadEv};
use super::svg::{FL, FLANK, INTERRUPTION, PAL, same_size, swatch};

/// The read-row marker shapes: 3′ arrowheads (`ar`, `al`) and the dashed open end (`oe`).
pub(super) const MARKER_DEFS: &str = "<polygon id=\"ar\" points=\"0,0 4,3 0,6\" fill=\"#1B1F27\"/><polygon id=\"al\" points=\"0,0 -4,3 0,6\" fill=\"#1B1F27\"/><rect id=\"oe\" x=\"2.5\" y=\"0.5\" width=\"5\" height=\"5\" fill=\"none\" stroke=\"#4E5563\" stroke-dasharray=\"2 1\"/><use id=\"oe4\" href=\"#oe\" x=\"4\"/>";

/// A percentage to three decimals without trailing zeros (`12%`, `12.5%`): read rows dominate
/// the page size.
fn short_pct(v: f64) -> String {
    let s = format!("{v:.3}");
    s.trim_end_matches('0').trim_end_matches('.').to_owned()
}

/// Read title segments listed before an ellipsis.
const TITLE_SEGS: usize = 6;

/// Repeat unit length in bp.
// ponytail: one unit length (the first motif's) for the axis; loci mixing motif lengths are approximate.
pub(super) fn unit_bp(locus: &Locus) -> u32 {
    locus
        .motifs
        .first()
        .map_or(1, |m| u32::try_from(m.len()).unwrap_or(1).max(1))
}

/// Display order: spanning first, then in-repeat, flanking, `IRR`; by length within a kind.
fn kind_rank(kind: &str) -> u8 {
    match kind {
        "spanning" => 0,
        "in_repeat" => 1,
        "flanking" => 2,
        "irr" => 3,
        _ => 4,
    }
}

/// At most `max` items, picked evenly across `v`.
pub(super) fn thin<T: Copy>(v: Vec<T>, max: usize) -> Vec<T> {
    let total = v.len();
    if total <= max {
        return v;
    }
    (0..max).map(|k| v[(k * total).div_euclid(max)]).collect()
}

/// For display only: a `-1` run shorter than two units joins the preceding label (the following one
/// at the start), so sequencing errors do not read as interruptions; neighbours of one label merge.
pub(super) fn absorb_short_interruptions(segs: &[(i64, u32)], unit: u32) -> Vec<(i64, u32)> {
    let mut out: Vec<(i64, u32)> = Vec::with_capacity(segs.len());
    let mut carry = 0;
    for &(label, bp) in segs {
        if label < 0 && bp < 2 * unit {
            match out.last_mut() {
                Some(prev) => prev.1 += bp,
                None => carry += bp,
            }
            continue;
        }
        match out.last_mut() {
            Some(prev) if prev.0 == label => prev.1 += bp,
            _ => out.push((label, bp + std::mem::take(&mut carry))),
        }
    }
    if carry > 0 {
        out.push((-1, carry));
    }
    out
}

/// Tooltip of one read: kind, allele, units, strand and its displayed runs.
pub(super) fn read_title(l: &Locus, r: &ReadEv, unit: u32) -> String {
    let allele = r
        .allele
        .map_or_else(|| "no allele".to_owned(), |a| format!("allele {}", a + 1));
    let segs = absorb_short_interruptions(&r.segs, unit);
    let mut runs: Vec<String> = segs
        .iter()
        .take(TITLE_SEGS)
        .map(|&(m, bp)| {
            let name = usize::try_from(m)
                .ok()
                .and_then(|m| l.motifs.get(m))
                .map_or("interruption", String::as_str);
            let units = (bp + unit.div_euclid(2)).div_euclid(unit);
            format!("{} {}u", esc(name), nice(units.into()))
        })
        .collect();
    if segs.len() > TITLE_SEGS {
        runs.push("…".to_owned());
    }
    format!(
        "{} · {allele} · {} units · {} strand · {}",
        esc(&r.kind),
        nice(r.units.into()),
        esc(&r.strand),
        runs.join(", ")
    )
}

/// Per-allele read pileups with their motif legend, then "Unassigned reads" for reads with no allele;
/// one "All reads" pileup when no read has an allele.
/// `keep_hidden` embeds the reads past `max` behind "Show all"; without it only the shown ones.
pub(super) fn pileups(
    l: &Locus,
    reads: &[ReadEv],
    (max, keep_hidden): (usize, bool),
    gene: &str,
) -> String {
    let max = if keep_hidden {
        (max, usize::MAX)
    } else {
        (max, max)
    };
    let indexed: Vec<(usize, &ReadEv)> = reads.iter().enumerate().collect();
    let pick = |f: &dyn Fn(&ReadEv) -> bool| {
        indexed
            .iter()
            .copied()
            .filter(|r| f(r.1))
            .collect::<Vec<_>>()
    };
    let mut panels = String::new();
    if reads.iter().all(|r| r.allele.is_none()) {
        panels.push_str(&panel(l, None, pick(&|_| true), max, "All reads"));
    } else if same_size(l) {
        let title = format!("Both alleles: {} units", sizes(l)[0]);
        panels.push_str(&panel(
            l,
            Some(0),
            pick(&|r| r.allele.is_some()),
            max,
            &title,
        ));
    } else {
        for i in 0..l.alleles.len() {
            let title = format!("Allele {}: {} units", i + 1, sizes(l)[i]);
            panels.push_str(&panel(
                l,
                Some(i),
                pick(&|r| r.allele == Some(i)),
                max,
                &title,
            ));
        }
    }
    let unassigned = pick(&|r| r.allele.is_none());
    if !unassigned.is_empty() && unassigned.len() < reads.len() {
        panels.push_str(&panel(l, None, unassigned, max, "Unassigned reads"));
    }
    let used: BTreeSet<usize> = reads
        .iter()
        .flat_map(|r| r.segs.iter().filter_map(|s| usize::try_from(s.0).ok()))
        .collect();
    let mut legend: String = used
        .iter()
        .map(|&m| {
            let name = l
                .motifs
                .get(m)
                .map_or_else(|| format!("motif {m}"), |s| esc(s));
            swatch(PAL[m % PAL.len()], &name, 14, 8)
        })
        .collect();
    legend.push_str(&swatch(INTERRUPTION, "no pack motif", 14, 8));
    legend.push_str(&swatch(FLANK, "flank", 14, 8));
    format!(
        "<div role=\"group\" aria-label=\"{gene} read pileups\" style=\"display:flex;flex-direction:column;gap:14px\">\n<div style=\"display:flex;flex-wrap:wrap;gap:6px 18px;font-size:12px;color:{MUTED}\">{legend}<span class=\"sw\"><span style=\"width:8px;height:8px;box-sizing:border-box;border:1px dashed {MUTED}\"></span>read ends inside the repeat</span></div>\n{panels}</div>\n"
    )
}

/// Tick step in units: 1, 2 or 5 times a power of ten, about five ticks over `units`.
fn tick_step(units: u32) -> u32 {
    let raw = units.div_ceil(5).max(1);
    let mut e = 1;
    while e * 10 <= raw {
        e *= 10;
    }
    [1, 2, 5, 10]
        .into_iter()
        .map(|m| m * e)
        .find(|&s| s >= raw)
        .unwrap_or(10 * e)
}

/// The zoom and "Show all" buttons, `hidden` until the page script runs.
fn controls(title: &str, total: usize, shown: usize) -> String {
    let b = |act: &str, label: &str, text: &str| {
        format!("<button type=\"button\" data-act=\"{act}\" aria-label=\"{label}\">{text}</button>")
    };
    let mut c =
        b("out", "Zoom out", "−") + &b("in", "Zoom in", "+") + &b("fit", "Fit to width", "Fit");
    if total > shown {
        let _ = write!(
            c,
            "<button type=\"button\" data-act=\"all\" data-n=\"{total}\" aria-expanded=\"false\">Show all {total} reads</button>"
        );
    }
    format!("<div class=\"ctl\" role=\"toolbar\" aria-label=\"{title}: view\" hidden>{c}</div>")
}

/// One pileup by kind then length: `max.0` reads (evenly thinned) shown, and up to `max.1` in the
/// markup, the rest of those hidden behind "Show all".
fn panel(
    locus: &Locus,
    i: Option<usize>,
    mut rs: Vec<(usize, &ReadEv)>,
    max: (usize, usize),
    title: &str,
) -> String {
    let unit = unit_bp(locus);
    rs.sort_by_key(|r| (kind_rank(&r.1.kind), r.1.units));
    let shown: BTreeSet<usize> = thin(rs.iter().map(|r| r.0).collect(), max.0)
        .into_iter()
        .collect();
    let total = rs.len();
    if max.1 < total {
        rs.retain(|r| shown.contains(&r.0));
    }
    let al = i.and_then(|i| locus.alleles.get(i));
    let body_max = rs
        .iter()
        .map(|r| r.1.segs.iter().map(|s| s.1).sum::<u32>())
        .fold(
            al.map_or(0, |a| a.ci_hi.unwrap_or(a.repcn).saturating_mul(unit)),
            u32::max,
        );
    // Flanks are context: at most an eighth of the repeat so short alleles stay legible.
    let fl = FL.min(body_max.div_euclid(8).max(2 * unit));
    let span = f64::from(fl) * 2.0 + f64::from(body_max.max(1));
    let pct = |bp: u32| f64::from(bp) / span * 100.0;
    let (mut svg, y) = rows(locus, &rs, &shown, &pct, (unit, fl));
    let _ = write!(
        svg,
        "<line x1=\"{0:.2}%\" x2=\"{0:.2}%\" y1=\"0\" y2=\"100%\" stroke=\"{INK}\"/>",
        pct(fl)
    );
    if let Some(a) = al {
        let call = fl.saturating_add(a.repcn.saturating_mul(unit));
        let _ = write!(
            svg,
            "<line x1=\"{0:.2}%\" x2=\"{0:.2}%\" y1=\"0\" y2=\"100%\" stroke=\"{INK}\" stroke-dasharray=\"3 3\"/>",
            pct(call)
        );
    }
    let ci_band = i.map_or_else(String::new, |i| allele_note(locus, i));
    let n = shown.len();
    let note = if total > n {
        format!(" ({n} shown)")
    } else {
        String::new()
    };
    format!(
        "<div class=\"pile\" style=\"display:flex;flex-direction:column;gap:6px\">\n<div style=\"display:flex;flex-wrap:wrap;gap:4px 16px;align-items:baseline\"><span style=\"font-weight:600\">{title}</span><span style=\"color:{MUTED}\">{ci_band}{total} reads{note}</span></div>\n{}\n<div class=\"zw\"><div class=\"zi\"><svg class=\"reads\" tabindex=\"0\" role=\"img\" aria-label=\"{title}: read pileup, {total} reads. Arrow keys pick a read.\" width=\"100%\" height=\"{}\">{svg}</svg>\n<svg width=\"100%\" height=\"16\" font-size=\"12\" fill=\"{MUTED}\">{}</svg></div></div>\n<p class=\"cap\" aria-live=\"polite\"></p>\n</div>\n",
        controls(title, rs.len(), n),
        y + 4,
        ticks(&pct, (unit, fl), body_max),
    )
}

/// `CI … · band · ` of allele `i`, noting an upper CI end extrapolated past twice the call from
/// reads ending in the repeat.
fn allele_note(locus: &Locus, i: usize) -> String {
    let Some(a) = locus.alleles.get(i) else {
        return String::new();
    };
    let censored = locus.lower_bound(i) || locus.read_counts.censored_long > 0;
    let extrapolated = a.ci_hi.is_some_and(|hi| hi > a.repcn.saturating_mul(2)) && censored;
    format!(
        "CI {} · {} · {}",
        ci(a),
        band(locus, i),
        if extrapolated {
            "upper CI end extrapolated from reads ending in the repeat · "
        } else {
            ""
        }
    )
}

/// Every read row, the hidden ones (not in `shown`) stacked at the top; returns the rows and their height.
fn rows(
    locus: &Locus,
    rs: &[(usize, &ReadEv)],
    shown: &BTreeSet<usize>,
    pct: &dyn Fn(u32) -> f64,
    (unit, fl): (u32, u32),
) -> (String, u32) {
    let mut svg = String::new();
    let mut y = 4;
    for &(k, r) in rs {
        let on = shown.contains(&k);
        let class = if on { "rd" } else { "rd x" };
        let _ = write!(
            svg,
            "<g class=\"{class}\" data-r=\"{k}\" transform=\"translate(0,{})\"><title>{}</title>",
            if on { y } else { 0 },
            read_title(locus, r, unit)
        );
        pile_row(&mut svg, r, pct, (unit, fl));
        y += if on { 8 } else { 0 };
    }
    (svg, y)
}

/// Unit ticks along a pileup's linear axis.
fn ticks(pct: &dyn Fn(u32) -> f64, (unit, fl): (u32, u32), body_max: u32) -> String {
    let step = tick_step(body_max.div_euclid(unit));
    let mut out = "<text x=\"100%\" y=\"12\" text-anchor=\"end\">repeat units</text>".to_owned();
    for t in (0..)
        .step_by(step as usize)
        .take_while(|&t: &u32| t.saturating_mul(unit) <= body_max)
        .filter(|&t| pct(fl.saturating_add(t * unit)) < 86.0)
    // clear of the axis label
    {
        let _ = write!(
            out,
            "<text x=\"{:.2}%\" y=\"12\" text-anchor=\"middle\">{}</text>",
            pct(fl.saturating_add(t * unit)),
            nice(t.into())
        );
    }
    out
}

/// One read (inside its open `<g>`): grey flanks, repeat runs by motif, an arrowhead at the 3′ end,
/// and a dashed open end unless it spans (its size is a lower bound); closes the `<g>`.
fn pile_row(out: &mut String, read: &ReadEv, pct: &dyn Fn(u32) -> f64, (unit, fl): (u32, u32)) {
    let (lf, rf) = (read.flank_l.min(fl), read.flank_r.min(fl));
    let start = fl - lf;
    let mut at = start;
    let mut rect = |out: &mut String, bp: u32, fill: &str| {
        if bp > 0 {
            let _ = write!(
                out,
                "<rect x=\"{}%\" width=\"{}%\" height=\"6\" fill=\"{fill}\"/>",
                short_pct(pct(at)),
                short_pct(pct(bp))
            );
        }
        at = at.saturating_add(bp);
    };
    rect(out, lf, FLANK);
    for (motif, bp) in absorb_short_interruptions(&read.segs, unit) {
        let fill = usize::try_from(motif).map_or(INTERRUPTION, |m| PAL[m % PAL.len()]);
        rect(out, bp, fill);
    }
    rect(out, rf, FLANK);
    // Shared shapes (`MARKER_DEFS`), placed by percent.
    let mut marker = |x: u32, shape: &str, class: &str| {
        let _ = write!(
            out,
            "<use{class} href=\"#{shape}\" x=\"{}%\"/>",
            short_pct(pct(x))
        );
    };
    let mut open_end = "oe";
    match read.strand.as_str() {
        "+" => {
            marker(at, "ar", " class=\"arw\"");
            open_end = "oe4"; // past the arrowhead
        }
        "-" => marker(start, "al", " class=\"arw\""),
        _ => {}
    }
    if read.kind != "spanning" {
        marker(at, open_end, "");
    }
    out.push_str("</g>");
}
