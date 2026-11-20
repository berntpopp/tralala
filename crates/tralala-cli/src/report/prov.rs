//! The "Provenance" section of `tralala report`: the call run's record and the report's own.

use std::fmt::Write as _;

use super::html::{MUTED, esc, nice};
use crate::provenance::{InputFile, Provenance};

/// The report's own provenance: when it was generated and the digest of its input `JSON`.
#[derive(Debug)]
pub(crate) struct Stamp {
    /// `UTC` generation time (`SOURCE_DATE_EPOCH` honoured).
    pub(crate) generated: String,
    /// `SHA-256` of the `call --json` file read.
    pub(crate) json_sha256: String,
}

/// A hash: its first 12 characters visible, the whole one folded below.
fn hash(h: &str) -> String {
    let short: String = h.chars().take(12).collect();
    format!(
        "<details style=\"display:inline-block;vertical-align:top\"><summary class=\"mono\">{}…</summary><span class=\"mono\" style=\"word-break:break-all;font-size:12px\">{}</span></details>",
        esc(&short),
        esc(h)
    )
}

fn row(o: &mut String, dt: &str, dd: &str) {
    let _ = writeln!(
        o,
        "<dt style=\"font-weight:600\">{dt}</dt><dd style=\"margin:0;display:flex;flex-wrap:wrap;gap:4px 12px;align-items:baseline;min-width:0\">{dd}</dd>"
    );
}

fn role_label(f: &InputFile) -> String {
    match f.role.as_str() {
        "pack" => esc(f.id.as_deref().unwrap_or("pack")),
        "reads" => "Reads".to_owned(),
        "reads_index" => "Reads index".to_owned(),
        "reference_fai" => "Reference .fai".to_owned(),
        "model_params" => "Model params".to_owned(),
        "catalog" => "Catalog".to_owned(),
        other => esc(other),
    }
}

fn input_dd(f: &InputFile) -> String {
    let mut dd = format!(
        "<span class=\"mono\" style=\"word-break:break-all\">{}</span><span>{} bytes</span>",
        esc(&f.path),
        nice(f.size_bytes)
    );
    if let Some(m) = &f.mtime {
        let _ = write!(dd, "<span>modified {}</span>", esc(m));
    }
    for (label, h) in [("header", &f.header_sha256), ("sha256", &f.sha256)] {
        if let Some(h) = h {
            let _ = write!(dd, "<span>{label} {}</span>", hash(h));
        }
    }
    dd
}

/// The pack set's digest, its pack files folded below.
fn packs_row(o: &mut String, packs: &[&InputFile], digest: Option<&str>) {
    let mut dd = digest.map_or_else(String::new, |h| format!("<span>sha256 {}</span>", hash(h)));
    let mut list = String::new();
    for f in packs {
        row(&mut list, &role_label(f), &input_dd(f));
    }
    let _ = write!(
        dd,
        "<details style=\"flex-basis:100%\"><summary>{} pack file{}</summary><dl style=\"margin:6px 0 0;display:grid;grid-template-columns:200px minmax(0,1fr);gap:4px 16px\">\n{list}</dl></details>",
        packs.len(),
        if packs.len() == 1 { "" } else { "s" }
    );
    row(o, "Pack set", &dd);
}

fn run_rows(o: &mut String, p: &Provenance) {
    let src = p
        .time_source
        .as_deref()
        .map_or_else(String::new, |s| format!(" ({})", esc(s)));
    row(
        o,
        "Run",
        &format!("{} → {}{src}", esc(&p.run_start), esc(&p.run_end)),
    );
    let commit = p
        .git_commit
        .as_deref()
        .map_or_else(String::new, |c| format!(" · commit {}", esc(c)));
    row(
        o,
        "tralala",
        &format!("{}{commit}", esc(&p.tralala_version)),
    );
    let cmd = format!(
        "<span class=\"mono\" style=\"word-break:break-all\">{}</span>",
        esc(&p.command_line)
    );
    row(o, "Command", &cmd);
    let sm = p
        .read_group_sm
        .as_deref()
        .map_or_else(String::new, |s| format!(" (read group SM {})", esc(s)));
    row(o, "Sample", &format!("{}{sm}", esc(&p.sample)));
    let (packs, files): (Vec<_>, Vec<_>) = p.inputs.iter().partition(|f| f.role == "pack");
    for f in files {
        row(o, &role_label(f), &input_dd(f));
    }
    if !packs.is_empty() {
        packs_row(o, &packs, p.packs_sha256.as_deref());
    }
}

/// Appends the "Provenance" section: the call run's record, or a note when the `JSON` has none.
pub(super) fn section(o: &mut String, prov: Option<&Provenance>, stamp: &Stamp) {
    let _ = write!(
        o,
        "<section aria-labelledby=\"prov-h\" style=\"display:flex;flex-direction:column;gap:8px;border-top:1px solid #D9DCE1;padding-top:20px\">\n<h2 id=\"prov-h\" style=\"margin:0;font-size:18px;font-weight:600\">Provenance</h2>\n<dl style=\"margin:0;display:grid;grid-template-columns:160px minmax(0,1fr);gap:6px 16px\">\n"
    );
    match prov {
        Some(p) => run_rows(o, p),
        None => row(
            o,
            "Call run",
            &format!("<i style=\"color:{MUTED}\">provenance not recorded</i>"),
        ),
    }
    row(o, "Report generated", &esc(&stamp.generated));
    row(
        o,
        "Call JSON",
        &format!("<span>sha256 {}</span>", hash(&stamp.json_sha256)),
    );
    o.push_str("</dl>\n</section>\n");
}
