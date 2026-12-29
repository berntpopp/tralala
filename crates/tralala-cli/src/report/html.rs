//! Page layout of `tralala report` (static `HTML`, no script, no network).

use std::collections::BTreeMap;
use std::fmt::Write as _;

use super::ReportArgs;
use super::findings::{self, classification, motif_html, plainly_normal};
use super::model::{CallJson, Locus, Pack};
use super::pile::MARKER_DEFS;
pub(crate) use super::prov::Stamp;
use super::svg;

pub(super) const MUTED: &str = "#4E5563";
pub(super) const INK: &str = "#1B1F27";

const STYLE: &str = "\
html,body{margin:0;background:#FFFFFF;-webkit-print-color-adjust:exact;print-color-adjust:exact}
a{color:#1F4E9A;text-decoration-thickness:1px;text-underline-offset:2px}a:hover{color:#163A73}
::selection{background:#DCE6F5}
table{border-collapse:collapse;width:100%}
th{text-align:left;font-weight:600;padding:6px 12px 6px 0}
td{padding:8px 12px 8px 0}
.r{text-align:right;white-space:nowrap}
.mono{font-family:'IBM Plex Mono',ui-monospace,monospace}
summary{cursor:pointer}
.sw{display:inline-flex;align-items:center;gap:6px}
svg{display:block;overflow:visible}
.ctl{display:flex;gap:4px;flex-wrap:wrap}.ctl[hidden]{display:none}
button{font:inherit;font-size:12px;padding:2px 8px;border:1px solid #C9CDD4;background:#F5F6F8;border-radius:3px;color:#1B1F27;cursor:pointer}
th button{border:0;background:none;padding:0;font-weight:600;color:inherit;font-size:inherit}
:focus-visible{outline:2px solid #1F4E9A;outline-offset:1px}
.cap{margin:0;min-height:1.5em;font-size:12px;color:#4E5563}.ctxw .cap{padding-left:140px}.zw{overflow-x:auto}.zi{width:100%}
g.rd.x{display:none}.all g.rd.x{display:inline}
g.rd.hl>rect{stroke:#E8A100;stroke-width:2}circle.hl{fill:#E8A100;stroke:#E8A100}
tr[hidden]{display:none}
@page{size:A4;margin:12mm}@media print{.ctl{display:none!important}tr[hidden]{display:table-row!important}.calls{min-width:0!important;font-size:11px}.tw{overflow:visible!important}.zw{overflow:visible!important}.zi{width:100%!important}.wrap{padding:0!important}figure,.pile{break-inside:avoid}section{break-before:auto}}";

/// The one page script: progressive enhancement only, the page reads the same without it.
pub(super) const SCRIPT: &str = include_str!("report.js");

const DEFS: &str = "\
<dt style=\"font-weight:600\">Rows</dt><dd style=\"margin:0\">One read each, grouped by the allele it supports, sorted by length. Grey ends are flanking sequence; the solid line marks the repeat start, the dashed line the called size.</dd>
<dt style=\"font-weight:600\">Colours</dt><dd style=\"margin:0\">Repeat sequence coloured by the pack motif it matches. Dark blocks are sequence matching no pack motif (interruptions).</dd>
<dt style=\"font-weight:600\">≥ size</dt><dd style=\"margin:0\">No read spans the allele (LOWER_BOUND_SIZE, or an open CI); the size is the censored lower bound.</dd>
<dt style=\"font-weight:600\">Interaction</dt><dd style=\"margin:0\">Hover or focus a read row or dot for its details; the two highlight together. Arrowheads mark each read's 3′ end. Zoom, Show all and table sorting need JavaScript; without it the first reads of each allele show.</dd>
<dt style=\"font-weight:600\">GQ</dt><dd style=\"margin:0\">Phred confidence in the exact genotype. Low GQ with the whole CI inside one band leaves the band call unaffected.</dd>";

/// `HTML`-escapes text and attribute values.
pub(super) fn esc(s: &str) -> String {
    let mut o = String::with_capacity(s.len());
    for c in s.chars() {
        match c {
            '&' => o.push_str("&amp;"),
            '<' => o.push_str("&lt;"),
            '>' => o.push_str("&gt;"),
            '"' => o.push_str("&quot;"),
            '\'' => o.push_str("&#39;"),
            c => o.push(c),
        }
    }
    o
}

/// Rounds a non-negative mean for display (negative or non-finite values show as 0).
pub(super) fn round_u64(x: f64) -> u64 {
    if x.is_finite() && x > 0.0 {
        format!("{x:.0}").parse().unwrap_or(0)
    } else {
        0
    }
}

/// `1234567` as `1,234,567`.
pub(super) fn nice(n: u64) -> String {
    let d = n.to_string();
    let mut o = String::new();
    for (i, c) in d.chars().enumerate() {
        if i > 0 && (d.len() - i).is_multiple_of(3) {
            o.push(',');
        }
        o.push(c);
    }
    o
}

/// Allele sizes, `≥` on lower bounds; a `LowerBound` allele shows what the reads show, then its
/// `REPCN` (`CAG`, 150 bp reads: `≥50 (199)`; ws-39).
pub(super) fn sizes(l: &Locus) -> Vec<String> {
    let lb = |i: usize| if l.lower_bound(i) { "≥" } else { "" };
    l.alleles
        .iter()
        .enumerate()
        .map(|(i, a)| match l.read_bound_units(i) {
            Some(n) => format!("≥{} ({})", nice(n.into()), nice(a.repcn.into())),
            None => format!("{}{}", lb(i), nice(a.repcn.into())),
        })
        .collect()
}

/// The `95%` CI of one allele; `≥lo` for a missing upper end.
pub(super) fn ci(a: &super::model::Allele) -> String {
    a.ci_hi.map_or_else(
        || format!("≥{}", nice(a.ci_lo.into())),
        |hi| format!("{}–{}", nice(a.ci_lo.into()), nice(hi.into())),
    )
}

/// The band of allele `i` with spaces.
pub(super) fn band(l: &Locus, i: usize) -> String {
    l.str_band
        .get(i)
        .and_then(Option::as_deref)
        .map_or_else(|| "—".to_owned(), |b| esc(&b.replace('_', " ")))
}

/// The allele bands, one band once when every allele shares it.
pub(super) fn bands(l: &Locus) -> String {
    let all: Vec<String> = (0..l.alleles.len()).map(|i| band(l, i)).collect();
    if all.windows(2).all(|w| w[0] == w[1]) {
        all.into_iter().next().unwrap_or_else(|| "—".to_owned())
    } else {
        all.join(" / ")
    }
}

fn gene<'a>(l: &'a Locus, pack: Option<&'a Pack>) -> &'a str {
    pack.and_then(|p| p.gene.as_deref())
        .or(l.pack_gene.as_deref())
        .unwrap_or(&l.locus_id)
}

/// Renders the whole page.
pub(crate) fn render(
    call: &CallJson,
    packs: &BTreeMap<String, Pack>,
    args: &ReportArgs,
    stamp: &Stamp,
) -> String {
    let assessed: Vec<&Locus> = call
        .loci
        .iter()
        .filter(|l| l.no_reads != Some(true))
        .collect();
    let title = esc(args.title.as_deref().unwrap_or(&call.sample));
    let card = super::summary::card(call, args);
    let mut o = format!(
        "<!doctype html>\n<html lang=\"en\">\n<head>\n<meta charset=\"utf-8\">\n<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">\n<title>{title}</title>\n<style>\n{STYLE}\n</style>\n</head>\n<body>\n<svg width=\"0\" height=\"0\" style=\"position:absolute\" aria-hidden=\"true\"><defs><pattern id=\"hatch\" width=\"6\" height=\"6\" patternUnits=\"userSpaceOnUse\" patternTransform=\"rotate(45)\"><line x1=\"0\" y1=\"0\" x2=\"0\" y2=\"6\" stroke=\"#7A3E9D\" stroke-width=\"2\"/></pattern>{MARKER_DEFS}</defs></svg>\n<div class=\"wrap\" style=\"max-width:1180px;margin:0 auto;box-sizing:border-box;padding:40px 24px 64px;font-family:'IBM Plex Sans',system-ui,sans-serif;font-size:14px;line-height:1.5;color:{INK};font-variant-numeric:tabular-nums;display:flex;flex-direction:column;gap:40px\">\n<header style=\"display:flex;flex-direction:column;gap:8px;border-bottom:1px solid #D9DCE1;padding-bottom:16px\">\n<h1 style=\"margin:0;font-size:24px;line-height:1.25;font-weight:600\">{title}</h1>\n{card}<p style=\"margin:0;color:{MUTED}\">Research use only.</p>\n</header>\n"
    );
    for note in super::input::notes(call, packs) {
        let _ = writeln!(
            o,
            "<p role=\"note\" style=\"margin:0;border-left:3px solid #8A4A00;padding-left:12px\">{}</p>",
            esc(&note)
        );
    }
    let gene_of = |l: &Locus| gene(l, packs.get(&l.locus_id)).to_owned();
    findings::findings(&mut o, (call.loci.len(), &assessed, packs), &gene_of);
    calls_table(&mut o, call, &assessed, packs);
    let (normal, found): (Vec<&Locus>, Vec<&Locus>) =
        assessed.iter().partition(|l| plainly_normal(l));
    for l in found {
        locus_section(&mut o, l, packs.get(&l.locus_id), args.max_reads);
    }
    normal_loci(
        &mut o,
        (&normal, call.filters_recorded()),
        packs,
        args.max_reads,
    );
    findings::glossary(&mut o, &assessed);
    let _ = write!(
        o,
        "<section aria-labelledby=\"def-h\" style=\"display:flex;flex-direction:column;gap:8px;border-top:1px solid #D9DCE1;padding-top:20px\">\n<h2 id=\"def-h\" style=\"margin:0;font-size:18px;font-weight:600\">Reading the plots</h2>\n<dl style=\"margin:0;display:grid;grid-template-columns:160px minmax(0,1fr);gap:6px 16px\">\n{DEFS}\n</dl>\n</section>\n",
    );
    super::summary::loci_table(&mut o, call, packs);
    findings::methods(&mut o, call, &assessed, packs);
    super::prov::section(&mut o, call.provenance.as_ref(), stamp);
    let _ = write!(
        o,
        "<footer style=\"font-size:12px;color:{MUTED}\">tralala report · plots show at most {} reads per allele</footer>\n</div>\n<script>{SCRIPT}</script>\n</body>\n</html>\n",
        args.max_reads
    );
    o
}

fn calls_table(
    o: &mut String,
    call: &CallJson,
    assessed: &[&Locus],
    packs: &BTreeMap<String, Pack>,
) {
    let th =
        |s: &str, right: bool| format!("<th{}>{s}</th>", if right { " class=\"r\"" } else { "" });
    let head: String = [
        ("Locus", false),
        ("Motif", false),
        ("Repeat units", true),
        ("95% CI", true),
        ("Band", false),
        ("Classification", false),
        ("GQ", true),
        ("Reads (spanning / in repeat)", true),
        ("Flags", false),
    ]
    .iter()
    .map(|&(s, r)| th(s, r))
    .collect();
    let _ = write!(
        o,
        "<section aria-labelledby=\"calls-h\" style=\"display:flex;flex-direction:column;gap:10px\">\n<h2 id=\"calls-h\" style=\"margin:0;font-size:18px;font-weight:600\">Calls</h2>\n<div class=\"tw\" style=\"overflow-x:auto\">\n<label class=\"ctl\" hidden style=\"font-size:13px;color:{MUTED};align-items:center\"><input type=\"checkbox\" id=\"flagged\"> hide normal</label>\n<table class=\"calls\">\n<thead><tr style=\"border-bottom:1px solid {INK};color:{MUTED};font-size:13px\">{head}</tr></thead>\n<tbody>\n"
    );
    for l in assessed {
        o.push_str(&call_row(l, gene(l, packs.get(&l.locus_id))));
    }
    o.push_str("</tbody>\n</table>\n</div>\n");
    not_assessed(o, call, packs);
}

/// One row of the calls table; the locus id is the gene link's title.
fn call_row(l: &Locus, gene: &str) -> String {
    let (class, fg) = classification(l);
    let id = esc(&l.locus_id);
    let cis: Vec<String> = l.alleles.iter().map(ci).collect();
    let flags = l.flags();
    let flags = if flags.is_empty() {
        "—".to_owned()
    } else {
        esc(&flags.join(", "))
    };
    let pooled = l.pool_evidence.as_ref().map_or_else(String::new, |p| {
        format!(" +{} pooled", nice(p.pairs.into()))
    });
    format!(
        "<tr class=\"call\"{} style=\"border-bottom:1px solid #E3E5E9\"><td><a href=\"#{id}\" title=\"{id}\"><i>{}</i></a></td><td class=\"mono\" style=\"font-size:13px\">{}</td><td class=\"r\" data-v=\"{}\" style=\"font-weight:600\">{}</td><td class=\"r\" data-v=\"{}\" style=\"color:{MUTED}\">{}</td><td>{}</td><td style=\"font-weight:600;color:{fg}\">{}</td><td class=\"r\" data-v=\"{}\">{}</td><td class=\"r\" data-v=\"{}\">{} / {}{pooled}</td><td class=\"mono\" style=\"font-size:12px;color:{MUTED}\">{flags}</td></tr>\n",
        if plainly_normal(l) {
            ""
        } else {
            " data-f=\"1\""
        },
        esc(gene),
        motif_html(&l.motifs),
        l.alleles.iter().map(|a| a.repcn).max().unwrap_or(0),
        sizes(l).join(" / "),
        l.alleles.iter().map(|a| a.ci_lo).max().unwrap_or(0),
        cis.join(" / "),
        bands(l),
        esc(&class),
        l.gq,
        l.gq,
        l.n_spanning(),
        l.n_spanning(),
        l.n_in_repeat(),
    )
}

/// Why a no-call with reads has no genotype (ws-48), `None` for a locus without reads.
fn no_call_text(l: &Locus) -> Option<String> {
    let n = l.n_local();
    match l.no_call_reason.as_deref()? {
        "capture_pool_empty" => Some(format!(
            "Locus covered ({n} reads), but an expansion cannot be assessed with this capture assay; confirm with RP-PCR or long-read sequencing."
        )),
        "thin_evidence" => Some(format!(
            "Too few reads ({n}) to genotype the locus; insufficient evidence for a call. Repeat at higher depth or confirm by an orthogonal method."
        )),
        _ => None,
    }
}

/// One line per no-call with reads, the one `<details>` line listing the loci without reads,
/// and the end of the calls section.
fn not_assessed(o: &mut String, call: &CallJson, packs: &BTreeMap<String, Pack>) {
    for l in call.loci.iter().filter(|l| l.no_reads == Some(true)) {
        if let Some(t) = no_call_text(l) {
            let g = esc(gene(l, packs.get(&l.locus_id)));
            let _ = writeln!(
                o,
                "<p style=\"margin:0\"><i>{g}</i>: not assessable. {t}</p>"
            );
        }
    }
    let missing: Vec<String> = call
        .loci
        .iter()
        .filter(|l| l.reads_absent())
        .map(|l| esc(gene(l, packs.get(&l.locus_id))))
        .collect();
    if missing.is_empty() {
        o.push_str("</section>\n");
        return;
    }
    let _ = write!(
        o,
        "<details style=\"color:{MUTED}\">\n<summary>{} of {} loci not assessed (no reads)</summary>\n<p style=\"margin:8px 0 0;font-style:italic\">{}</p>\n</details>\n</section>\n",
        missing.len(),
        call.loci.len(),
        missing.join(", ")
    );
}

/// The pooled in-repeat pairs sentence, `POOL_ONLY:` first when that flag is set.
pub(super) fn pool_text(l: &Locus) -> Option<String> {
    let p = l.pool_evidence.as_ref()?;
    let only = if l.str_flags.iter().any(|f| f == "POOL_ONLY") {
        "POOL_ONLY: "
    } else {
        ""
    };
    let pairs = if p.pairs == 1 { "pair" } else { "pairs" };
    Some(format!(
        "{only}{} pooled in-repeat {pairs} (motif {}), each ≥{} units",
        nice(p.pairs.into()),
        esc(&p.motif),
        nice(p.min_units.into())
    ))
}

fn metrics(l: &Locus, pack: Option<&Pack>) -> String {
    let mut m = format!(
        "Motif {} · GT {} · GQ {} · {} spanning, {} ending in repeat",
        motif_html(&l.motifs),
        sizes(l).join("/"),
        l.gq,
        l.n_spanning(),
        l.n_in_repeat()
    );
    let classes: Vec<&str> = l.alleles.iter().map(|a| a.branch_id.as_str()).collect();
    if !classes.is_empty() {
        let _ = write!(m, " · class {}", esc(&classes.join(" / ")));
    }
    if let Some(text) = pool_text(l) {
        let _ = write!(m, " · {text}");
    }
    m.push_str(&super::vntrmut::extra_metrics(l));
    let Some(p) = pack else {
        return m + " · no pack";
    };
    if let Some(b) = p.bands.iter().find(|b| b.label == "pathogenic") {
        let _ = write!(m, " · pathogenic ≥{}", nice(b.min.into()));
    } else if let Some(max) = p.bands.iter().filter_map(|b| b.max).max() {
        let _ = write!(
            m,
            " · no length threshold beyond normal ≤{}",
            nice(max.into())
        );
    }
    if let Some((name, inheritance)) = &p.disease {
        let _ = write!(
            m,
            " · {}{}",
            esc(name),
            if inheritance.is_empty() {
                String::new()
            } else {
                format!(" ({})", esc(inheritance))
            }
        );
    }
    m
}

/// "Normal loci": every plainly normal locus as one closed line; `filters`: whether the `JSON`
/// says that they passed the `VCF` filters.
fn normal_loci(
    o: &mut String,
    (normal, filters): (&[&Locus], bool),
    packs: &BTreeMap<String, Pack>,
    max: usize,
) {
    if normal.is_empty() {
        return;
    }
    let _ = write!(
        o,
        "<section aria-labelledby=\"normal-h\" style=\"display:flex;flex-direction:column;gap:4px;border-top:1px solid #D9DCE1;padding-top:20px\">\n<h2 id=\"normal-h\" style=\"margin:0;font-size:18px;font-weight:600\">Normal loci ({})</h2>\n<p style=\"margin:0 0 6px;color:{MUTED}\">Classified normal, with no flags{}. Open a locus for its plots.</p>\n",
        normal.len(),
        if filters {
            " and FILTER PASS"
        } else {
            " (filters not recorded)"
        }
    );
    for l in normal {
        locus_section(o, l, packs.get(&l.locus_id), max);
    }
    o.push_str("</section>\n");
}

/// One locus's evidence; a plainly normal locus is a closed `<details>` with a one-line summary
/// and only the reads its plots show.
fn locus_section(o: &mut String, l: &Locus, pack: Option<&Pack>, max_reads: usize) {
    let (class, fg) = classification(l);
    let (id, g) = (esc(&l.locus_id), esc(gene(l, pack)));
    let collapsed = plainly_normal(l);
    let anchor = if collapsed {
        let _ = write!(
            o,
            "<details id=\"{id}\" style=\"border-top:1px solid #E3E5E9;padding:6px 0\">\n<summary><i>{g}</i> · {} · normal</summary>\n",
            sizes(l).join(" / ")
        );
        String::new()
    } else {
        format!(" id=\"{id}\"")
    };
    let _ = write!(
        o,
        "<section{anchor} aria-label=\"{g} evidence\" style=\"display:flex;flex-direction:column;gap:14px;border-top:1px solid #D9DCE1;padding-top:20px\">\n<div style=\"display:flex;flex-wrap:wrap;justify-content:space-between;align-items:baseline;gap:4px 24px\">\n<h2 style=\"margin:0;font-size:18px;font-weight:600\"><i>{g}</i> <span style=\"font-weight:400;color:{MUTED}\">{id} · {}:{}–{}</span></h2>\n<span style=\"font-weight:600;color:{fg}\">{}</span>\n</div>\n<p style=\"margin:0;color:{MUTED}\">{}</p>\n",
        esc(&l.chrom),
        nice(l.pos_1based),
        nice(l.end_1based),
        esc(&class),
        metrics(l, pack),
    );
    o.push_str(&super::vntrmut::allele_details_html(l));
    o.push_str(&svg::context_chart(
        l,
        pack,
        &g,
        if collapsed {
            max_reads
        } else {
            max_reads.saturating_mul(4)
        },
    ));
    let _ = writeln!(
        o,
        "<p style=\"margin:0;font-size:13px\">{}</p>",
        svg::pop_line(l, pack)
    );
    read_plots(o, l, (max_reads, !collapsed), &g);
    o.push_str(&findings::locus_flags(l, pack));
    o.push_str(if collapsed {
        "</section>\n</details>\n"
    } else {
        "</section>\n"
    });
}

/// The pileups, or why there are none; `keep_hidden` embeds reads past `max` for "Show all".
fn read_plots(o: &mut String, l: &Locus, (max, keep_hidden): (usize, bool), g: &str) {
    let note = match &l.read_evidence {
        Some(reads) if !reads.is_empty() => {
            o.push_str(&super::pile::pileups(l, reads, (max, keep_hidden), g));
            return;
        }
        Some(_) => "No reads to plot.",
        None => "No read plots: run call with --read-evidence for read plots.",
    };
    let _ = writeln!(
        o,
        "<p style=\"margin:0;font-size:13px;color:{MUTED}\">{note}</p>"
    );
}
