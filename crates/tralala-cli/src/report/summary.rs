//! What was analysed: the "Analysis" card under the title and the "Loci analysed" table.

use std::collections::BTreeMap;
use std::fmt::Write as _;

use super::ReportArgs;
use super::findings::motif_html;
use super::html::{MUTED, esc, nice};
use super::input::RunInfo;
#[cfg(test)]
use super::input::command_build;
use super::model::{Band, CallJson, Locus, Pack};

/// Words for a `--tech` value.
pub(super) fn platform(tech: &str) -> String {
    match tech {
        "ont" => "Oxford Nanopore (long reads)".to_owned(),
        "hifi" => "PacBio HiFi (long reads)".to_owned(),
        "clr" => "PacBio CLR (long reads)".to_owned(),
        "sr" => "Illumina-type short reads".to_owned(),
        other => other.to_owned(),
    }
}

/// Words for an `--assay` value.
pub(super) fn assay(assay: &str) -> String {
    match assay {
        "capture" => "Targeted capture (exome/panel)".to_owned(),
        "wgs" => "Whole genome".to_owned(),
        "amplicon" => "Amplicon".to_owned(),
        "cas9" => "Cas9-targeted enrichment".to_owned(),
        other => other.to_owned(),
    }
}

/// The genome build of a recorded `call` command line (`-b` / `--build`, default `hg38`).
#[cfg(test)]
pub(super) fn build_name(command_line: &str) -> String {
    build_words(command_build(command_line))
}

/// Words for a build key.
fn build_words(build: &str) -> String {
    let alias = match build {
        "hg38" => " (GRCh38)",
        "hg19" => " (GRCh37)",
        "t2t" => " (T2T-CHM13)",
        _ => "",
    };
    format!("{}{alias}", esc(build))
}

const NOT_RECORDED: &str = "not recorded";

/// `(label, tooltip, value HTML)` of the card rows that come from the run's provenance.
fn run_rows(call: &CallJson) -> Vec<(&'static str, &'static str, String)> {
    let p = call.provenance.as_ref();
    let run = RunInfo::of(p);
    let platform_words = run.tech.as_deref().map(|t| {
        let how = match run.tech_from.as_deref() {
            Some("header") => " (from the alignment header)",
            Some(_) => " (detected from the reads)",
            None => "",
        };
        format!("{}{how}", esc(&platform(t)))
    });
    let or_not = |v: Option<String>, fallback: &str| v.unwrap_or_else(|| fallback.to_owned());
    let reads = p.and_then(|p| p.reads.as_ref()).map(|r| {
        let mut s = format!(
            "median {} bp, mean {} bp (at the loci, not library-wide)",
            nice(r.read_length_median.into()),
            nice(crate::report::html::round_u64(r.read_length_mean))
        );
        if let Some(i) = r.insert_size_median {
            let _ = write!(s, "; locus insert median {} bp", nice(i.into()));
        }
        s
    });
    vec![
        (
            "Platform",
            "Sequencing technology the calls used: given to the caller (--tech), else from the alignment header or the reads.",
            or_not(platform_words, "not recorded (detected from the reads)"),
        ),
        (
            "Reads at the loci",
            "Reads the caller collected at the analysed loci (primary, not duplicates). Not library-wide: recruitment at repeats favours longer reads and longer fragments, so these exceed the library's typical read length and insert size.",
            or_not(reads, NOT_RECORDED),
        ),
        (
            "Assay",
            "Library type given to the caller (--assay); without it the caller detects it per locus.",
            or_not(
                run.assay.as_deref().map(|a| esc(&assay(a))),
                if p.is_some_and(|p| p.assay.is_some()) {
                    "Detected per locus"
                } else {
                    "not recorded (detected per locus)"
                },
            ),
        ),
    ]
}

/// The genome build and reference index of the run.
fn reference(call: &CallJson) -> String {
    let p = call.provenance.as_ref();
    p.map_or_else(
        || NOT_RECORDED.to_owned(),
        |p| {
            let fai = p.inputs.iter().find(|f| f.role == "reference_fai");
            let mut s = (RunInfo::of(Some(p)).build)
                .map_or_else(|| "build not recorded".to_owned(), |b| build_words(&b));
            if let Some(f) = fai {
                let name = f.path.rsplit(['/', '\\']).next().unwrap_or(&f.path);
                let _ = write!(s, " · {}", esc(name));
                if let Some(h) = &f.sha256 {
                    let short: String = h.chars().take(12).collect();
                    let _ = write!(s, " (sha256 <span class=\"mono\">{}</span>)", esc(&short));
                }
            }
            s
        },
    )
}

/// Which loci were analysed: those of packs, which classify, and plain catalogue lines.
fn scope(loci: &[Locus], digest: &str) -> String {
    let plain = loci.iter().filter(|l| l.unclassifiable()).count();
    let known = format!(
        "{} known disease-associated repeat loci (tralala locus packs{digest})",
        loci.len() - plain
    );
    let lines =
        format!("{plain} repeat loci of the catalogue given, not classified (no locus pack)");
    let what = match (loci.len() - plain, plain) {
        (_, 0) => known,
        (0, _) => lines,
        _ => format!("{known} and {lines}"),
    };
    format!("Targeted genotyping of {what}. Not a genome-wide repeat-expansion scan.")
}

/// The version and commit of the caller.
fn caller(call: &CallJson) -> String {
    let version = format!("tralala {}", esc(&call.version));
    let commit = (call.provenance.as_ref()).and_then(|p| p.git_commit.as_deref());
    commit.map_or_else(
        || version.clone(),
        |c| format!("{version} · commit {}", esc(c)),
    )
}

/// The "Analysis" card: what was analysed, on what, with what and when.
pub(super) fn card(call: &CallJson, args: &ReportArgs) -> String {
    let p = call.provenance.as_ref();
    let mut sample = esc(&call.sample);
    if let Some(sm) = p
        .and_then(|p| p.read_group_sm.as_ref())
        .filter(|sm| **sm != call.sample)
    {
        let _ = write!(sample, " (read group SM {})", esc(sm));
    }
    let missing = call.loci.iter().filter(|l| l.reads_absent()).count();
    let no_call = call
        .loci
        .iter()
        .filter(|l| l.no_reads == Some(true))
        .count();
    let unassessable = match no_call - missing {
        0 => String::new(),
        n => format!(", {n} with reads but not assessable"),
    };
    let digest = p
        .and_then(|p| p.packs_sha256.as_deref())
        .map_or_else(String::new, |h| {
            format!(
                ", pack set {}",
                esc(&h.chars().take(12).collect::<String>())
            )
        });
    let run = p.map_or_else(
        || NOT_RECORDED.to_owned(),
        |p| format!("{} (UTC)", esc(&p.run_start)),
    );
    let mut rows = vec![(
        "Sample",
        "Sample name of the calls; the read-group SM tag of the reads when it differs.",
        sample,
    )];
    rows.extend(run_rows(call));
    rows.extend([
        ("Scope", "Which repeats were analysed: the loci of the locus packs and catalogue given, not the whole genome.", scope(&call.loci, &digest)),
        ("Result coverage", "Loci with reads were assessed; loci without reads lie outside the sequenced regions.", format!("{} assessed, {missing} without reads (outside the sequenced regions){unassessable}", call.loci.len() - no_call)),
        ("Reference", "Genome build of the calls and the reference index (.fai) used, with its SHA-256.", reference(call)),
        ("Caller", "The tralala version and git commit that made the calls.", caller(call)),
        ("Run", "When the calls were made.", run),
    ]);
    if let Some(d) = &args.date {
        rows.push(("Date", "Date given to the report (--date).", esc(d)));
    }
    let dl = rows.iter().fold(String::new(), |mut o, (label, tip, value)| {
        let _ = writeln!(o, "<dt title=\"{tip}\" style=\"font-weight:600\">{label}</dt><dd style=\"margin:0\">{value}</dd>");
        o
    });
    format!(
        "<div id=\"analysis\" role=\"region\" aria-label=\"Analysis\" style=\"background:#F4F6F9;border:1px solid #E1E5EB;border-radius:6px;padding:14px 18px\">\n<dl style=\"margin:0;display:grid;grid-template-columns:140px minmax(0,1fr);gap:6px 16px\">\n{dl}</dl>\n</div>\n"
    )
}

/// A band's range: `1–24`, `≥61`.
fn range(b: &Band) -> String {
    b.max.map_or_else(
        || format!("≥{}", nice(b.min.into())),
        |m| format!("{}–{}", nice(b.min.into()), nice(m.into())),
    )
}

/// One row of the loci table.
fn locus_row(l: &Locus, pack: Option<&Pack>) -> String {
    let band = |label: &str| {
        pack.and_then(|p| p.bands.iter().find(|b| b.label == label))
            .map_or_else(|| "—".to_owned(), range)
    };
    let (disease, inheritance) = pack
        .and_then(|p| p.disease.as_ref())
        .map_or(("—", "—"), |(d, i)| {
            (d.as_str(), if i.is_empty() { "—" } else { i.as_str() })
        });
    let status = if l.reads_absent() {
        "no reads"
    } else if l.no_reads == Some(true) || l.not_assessable() {
        "not assessable"
    } else {
        "assessed"
    };
    let gene = (pack.and_then(|p| p.gene.as_deref()))
        .or(l.pack_gene.as_deref())
        .unwrap_or(&l.locus_id);
    format!(
        "<tr style=\"border-bottom:1px solid #E3E5E9\"><td><i>{}</i></td><td class=\"mono\" style=\"font-size:12px\">{}</td><td class=\"mono\" style=\"font-size:12px\">{}</td><td>{}</td><td>{}</td><td class=\"r\">{}</td><td class=\"r\">{}</td><td>{status}</td></tr>\n",
        esc(gene),
        esc(&l.locus_id),
        motif_html(&l.motifs),
        esc(disease),
        esc(inheritance),
        band("normal"),
        band("pathogenic"),
    )
}

/// "Loci analysed": every catalogue locus with its pack's disease and ranges, folded.
pub(super) fn loci_table(o: &mut String, call: &CallJson, packs: &BTreeMap<String, Pack>) {
    let rows: String = call
        .loci
        .iter()
        .map(|l| locus_row(l, packs.get(&l.locus_id)))
        .collect();
    let head = [
        "Gene",
        "Locus",
        "Motif",
        "Disease",
        "Inheritance",
        "Normal (units)",
        "Pathogenic (units)",
        "Status",
    ]
    .iter()
    .fold(String::new(), |mut o, h| {
        let _ = write!(o, "<th>{h}</th>");
        o
    });
    let _ = write!(
        o,
        "<section aria-labelledby=\"loci-h\" style=\"display:flex;flex-direction:column;gap:8px;border-top:1px solid #D9DCE1;padding-top:20px\">\n<h2 id=\"loci-h\" style=\"margin:0;font-size:18px;font-weight:600\">Loci analysed ({})</h2>\n<details>\n<summary style=\"color:{MUTED}\">Every catalogue locus: gene, motif, disease, inheritance and the pack's normal and pathogenic ranges</summary>\n<table style=\"margin-top:8px;font-size:13px\">\n<thead><tr style=\"color:{MUTED}\">{head}</tr></thead>\n<tbody>\n{rows}</tbody>\n</table>\n</details>\n</section>\n",
        call.loci.len()
    );
}
