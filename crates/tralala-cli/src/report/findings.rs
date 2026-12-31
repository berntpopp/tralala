//! Plain-language parts of `tralala report`: classification wording, motif labels, flag
//! explanations, the findings block, the flag glossary and the methods and limits.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;

use super::html::{MUTED, esc, sizes};
use super::model::{CallJson, Locus, Pack};
use tralala_core::genotype::short::PARTIAL_CLASS_FLAG as PARTIAL_CLASS;

/// Motifs longer than this (bp) make a locus a `VNTR` in labels.
const VNTR_MOTIF_BP: usize = 12;
/// Motifs listed before "+ N more".
const MAX_LISTED_MOTIFS: usize = 4;

/// The classification of a locus in words, with its colour.
pub(super) fn classification(l: &Locus) -> (String, &'static str) {
    if let Some(v) = super::vntrmut::classification(l) {
        return v;
    }
    if l.str_flags.iter().any(|f| f == "VNTRMUT") {
        return ("Pathogenic VNTR mutation".to_owned(), "#A3261B");
    }
    if l.str_flags.iter().any(|f| f == "VNTRMUT_REVIEW") {
        return ("VNTR mutation — Review / filtered".to_owned(), "#8A4A00");
    }
    if l.not_assessable() {
        return ("Not assessable".to_owned(), "#6B7280");
    }
    let (text, colour) = match l.str_zyg.as_deref() {
        Some("affected") => ("Pathogenic range", "#A3261B"),
        Some("at_risk") => ("Reduced-penetrance / risk range", "#8A4A00"),
        Some("carrier") => ("Carrier", "#1F4FA8"),
        Some("unaffected") => ("Normal", "#1E6B3E"),
        Some("inconclusive") => ("Inconclusive", "#3D4450"),
        _ => ("Not classified", "#3D4450"),
    };
    if l.str_zyg.as_deref() == Some("unaffected") && l.failing_filters().next().is_some() {
        return ("Normal (filtered)".to_owned(), "#3D4450");
    }
    if l.str_zyg.as_deref() != Some("affected") || l.alleles.len() < 2 {
        return (text.to_owned(), colour);
    }
    let pathogenic = |i: usize| {
        l.str_band
            .get(i)
            .and_then(Option::as_deref)
            .is_some_and(|b| b.contains("pathogenic"))
    };
    let zyg = if (0..l.alleles.len()).all(pathogenic) {
        "biallelic"
    } else {
        "heterozygous"
    };
    (format!("{text} ({zyg})"), colour)
}

/// Whether a locus needs no attention: classified normal, without flags and, where the `JSON`
/// records it, with `FILTER=PASS`.
pub(super) fn plainly_normal(l: &Locus) -> bool {
    (l.str_zyg.as_deref() == Some("unaffected") && l.flags().is_empty() && !l.not_assessable())
        || super::vntrmut::plainly_normal_vntr(l)
}

/// A genotyped catalogue line without a pack: not a finding, as nothing could classify it.
fn unclassified_line(l: &Locus) -> bool {
    l.unclassifiable()
        && !l.not_assessable()
        && !super::vntrmut::is_detected(l)
        && !l
            .str_flags
            .iter()
            .any(|f| matches!(f.as_str(), "VNTRMUT" | "VNTRMUT_REVIEW"))
}

/// Rank of a locus that is not plainly normal: findings `0..=4` (pathogenic, risk, carrier,
/// inconclusive, not classified), then notes (not assessable, normal with a flag).
fn severity(l: &Locus) -> u8 {
    if let Some(rank) = super::vntrmut::severity(l) {
        return rank;
    }
    if l.str_flags.iter().any(|f| f == "VNTRMUT") {
        return 0;
    }
    if l.str_flags.iter().any(|f| f == "VNTRMUT_REVIEW") {
        return 1;
    }
    if l.not_assessable() {
        return 5;
    }
    match l.str_zyg.as_deref() {
        Some("affected") => 0,
        Some("at_risk") => 1,
        Some("carrier") => 2,
        Some("inconclusive") => 3,
        Some("unaffected") => 6,
        _ => 4,
    }
}

/// Ranks from here on are notes.
const FIRST_NOTE: u8 = 5;

/// The finding of a short-read `VNTR` the reads cannot size.
const NOT_ASSESSABLE: &str = "Not assessable with short reads: VNTR longer than the fragments; use a dedicated assay (e.g. long-read sequencing).";

/// `(short label, full list)` of the motifs: `VNTR, 60-bp unit (36 variants)` for long units,
/// `GCG + 3 more` for many, else the list.
pub(super) fn motif_label(motifs: &[String]) -> (String, String) {
    let full = motifs.join(", ");
    let n = motifs.len();
    let short = if let Some(long) = motifs.iter().find(|m| m.len() > VNTR_MOTIF_BP) {
        let variants = if n > 1 {
            format!(" ({n} variants)")
        } else {
            String::new()
        };
        format!("VNTR, {}-bp unit{variants}", long.len())
    } else if n > MAX_LISTED_MOTIFS {
        format!("{} + {} more", motifs[0], n - 1)
    } else {
        full.clone()
    };
    (short, full)
}

/// The motif label as `HTML`: abbreviated with the full list in its `title`.
pub(super) fn motif_html(motifs: &[String]) -> String {
    let (short, full) = motif_label(motifs);
    if short == full {
        esc(&full)
    } else {
        format!("<span title=\"{}\">{}</span>", esc(&full), esc(&short))
    }
}

/// `(flag, what it means, suggested follow-up)`; meanings follow the caller's code and `VCF` headers.
const FLAGS: [(&str, &str, &str); 35] = [
    (
        "REFERENCE_MISMATCH",
        "The reference does not hold the pack's repeat at this locus, so the reads collected there may come from unrelated sequence: the call is not reliable and has no clinical status.",
        "Check that the reference, the reads and the pack's coordinates belong together, then call again.",
    ),
    (
        "POOL_ONLY",
        "Expansion beyond read length suggested only by in-repeat read pairs pooled from the genome; the size cannot be determined from short reads.",
        "Confirm by RP-PCR or long-read sequencing.",
    ),
    (
        "POOL_SHARED",
        "The long allele is sized by pooled in-repeat pairs that another locus with the same motif also claims, with no spanning reads of its own; how the pool splits between the loci is not identifiable.",
        "Confirm by RP-PCR or long-read sequencing.",
    ),
    (
        "PAR_UNRESOLVED",
        "The locus lies in a pseudoautosomal region, and the reference has its copy on the Y chromosome unmasked: reads can be aligned to either copy, so an allele may be missing here or lie on the other record.",
        "Align to a reference whose chrY pseudoautosomal regions are masked, and call again.",
    ),
    (
        "LOWER_BOUND_SIZE",
        "No read spans the expanded allele; the size shown is a lower bound.",
        "If the exact size matters, size by a method that spans the expansion (long-range PCR or Southern blot).",
    ),
    (
        "CLASS_UNRESOLVED",
        "No read shows which motif class the allele carries; the worst plausible class was used for classification.",
        "Determine the motif class by sequencing across the repeat (long reads).",
    ),
    (
        "LowSupport",
        "An allele has little direct read support (short reads: the second allele has GQ ≤ 5 and no spanning or in-repeat read; long reads: at most two spanning reads, or under 1 % of them, beside a better-supported allele, or a possible second allele left out of the call); such a call is never classified Pathogenic, Risk or Carrier.",
        "Repeat at higher depth or confirm by an orthogonal method.",
    ),
    (
        "SINGLE_READ_ALLELE",
        "An allele rests on at most two spanning long reads, or on under 1 % of them, beside a better-supported allele; its size stands, but the locus is not classified on so few reads (a single chimeric or somatic read must not classify a sample).",
        "Confirm with more long-read depth or an orthogonal method.",
    ),
    (
        "LONGER_READS",
        "Amplicon or Cas9 short reads: some templates reach past the longest called allele, but too few or too inconsistent to call a longer one. A poorly amplified expansion looks like this.",
        "Do not read the call as normal: confirm with repeat-primed PCR, Southern blot or long reads.",
    ),
    (
        "SECOND_ALLELE_SUSPECT",
        "One allele is called, but a few long reads show a clearly different length, or end inside a clearly longer repeat, and at this depth a second allele could have given that few. When that allele would change the clinical status, the locus is not classified.",
        "Look at the read lengths; confirm with more long-read depth or an orthogonal method.",
    ),
    (
        "SECOND_COPY_UNSEEN",
        "The clinical status needs both copies, but all long reads may come from one copy (there are few of them, or haplotags place them all on one haplotype): the locus is not classified.",
        "Confirm with more long-read depth, haplotagged reads or an orthogonal method.",
    ),
    (
        "HAPLOTYPE_MISSING",
        "One allele is called and nearly all haplotagged reads come from one haplotype: the other allele may have dropped out (capture, amplification or read length) or be deleted.",
        "Check the locus for allele dropout or a deletion before reading the call as homozygous.",
    ),
    (
        "READS_WITHOUT_REPEAT",
        "One allele is called, but a good share of the long reads across the locus show no readable repeat: the other allele may have lost the repeat with its edges, or carry other sequence inside it.",
        "Look at the reads for a deletion or insertion at the locus before reading the call as homozygous.",
    ),
    (
        "BIALLELIC_RIDGE",
        "Both alleles are longer than the sequenced fragments: only their sum is identifiable, so the split between the two alleles is uncertain.",
        "Size the alleles by long reads, RP-PCR or Southern blot.",
    ),
    (
        "CAPTURE_LB",
        "Capture assay: an allele is longer than the captured fragments, so its size is a lower-bound estimate.",
        "Size the allele by long reads or RP-PCR.",
    ),
    (
        "LowerBound",
        "An allele longer than the reads is a lower bound: the real size can be larger. Either the motif's GC content lies outside the range the sample was fitted on and too few in-repeat read pairs show such reads are kept, or, in amplicon and Cas9 data, no read encloses the allele.",
        "Size the allele by long reads or RP-PCR.",
    ),
    (
        "THIN_PM1",
        "Heterozygous call one repeat unit apart whose minor allele has few (by default at most 3) spanning fragments; GQ is capped, as such calls are about 10% wrong in simulation.",
        "Treat the one-unit difference as uncertain.",
    ),
    (
        "EXPANSION_EVIDENCE",
        "Capture assay: a thin, inconclusive call is kept rather than dropped because at least one molecule carries a pure repeat tract longer than the normal range (or an anchored in-repeat read longer than it).",
        "Test for an expansion by RP-PCR or long-read sequencing.",
    ),
    (
        "WideCI",
        "An allele's 95% CI spans 6 or more repeat units: its length is imprecise.",
        "Near a range boundary, read the CI rather than the point size.",
    ),
    (
        "SATELLITE_FLANK",
        "The locus lies in satellite sequence of its own motif, so in-repeat reads cannot be told from the satellite's; an allele no read spans is a lower bound with capped GQ.",
        "Size the allele by long reads.",
    ),
    (
        "LongGqHomLean",
        "Long reads: homozygous call whose GQ is capped because one-sided reads lean one unit off.",
        "Treat a one-unit difference as uncertain.",
    ),
    (
        "LongGqSomaticSe",
        "Long reads: GQ is capped because the allele's size spread (somatic variation) leaves its median imprecise.",
        "Read the CI rather than the point size.",
    ),
    (
        "LongGqMixedMotif",
        "Long reads: GQ is capped for an impure allele of mixed motifs.",
        "Check the motif composition in the read pileup.",
    ),
    (
        "LowGQ",
        "The genotype quality is below the floor of the read type: another genotype explains the reads nearly as well.",
        "Repeat at higher depth or confirm by an orthogonal method before using the exact sizes.",
    ),
    (
        "LowDepth",
        "Fewer than 4 reads or read pairs of any kind inform the call.",
        "Repeat at higher depth.",
    ),
    (
        "MosaicSwitch",
        "The called homozygote replaced a heterozygous call because the longer allele fits better as a minority (mosaic) share; allelic bias can look the same.",
        "Confirm by an orthogonal method whether the longer allele is present.",
    ),
    (
        "NoReads",
        "No informative read covers the locus.",
        "Check that the assay targets the locus and that the reads were aligned to this reference.",
    ),
    (
        "NotAssessable",
        "The locus has reads, but they do not support a genotype.",
        "Repeat at higher depth or confirm by an orthogonal method.",
    ),
    (
        "THIN_EVIDENCE",
        "Reads cover the locus, but too few to genotype it.",
        "Repeat at higher depth or confirm by an orthogonal method.",
    ),
    (
        "CAPTURE_POOL_EMPTY",
        "Capture assay: the locus is covered, but without in-repeat read pairs an expansion cannot be assessed.",
        "Test for an expansion by RP-PCR or long-read sequencing.",
    ),
    (
        "UNENCLOSABLE",
        "No read encloses the repeat, and an allele is longer than a read can enclose: its exact size rests on partial reads and pairs, so GQ is capped below the floor.",
        "Size the allele by long reads or RP-PCR.",
    ),
    (
        "SizeUncertain",
        "Long reads: the range of each allele is certain, but GQ is below the floor: the exact sizes, or whether there are one or two alleles of close lengths, are not.",
        "Read the range and the CI rather than the point size.",
    ),
    (
        "HEMIZYGOUS_SUSPECT",
        "Long reads: all reads show one allele at a depth unlikely for two copies, so the locus is reported with one allele, not as homozygous. This points to a heterozygous deletion of the locus.",
        "Check for a deletion by copy-number analysis or an orthogonal method.",
    ),
    (
        "PARALOG_UNRESOLVED",
        "Short reads: every read of the short allele maps equally well to a paralogous locus, so that allele is unresolved beside the expansion.",
        "Confirm the short allele with a locus-specific assay or long reads.",
    ),
    (
        "MOSAIC_",
        "A minority (mosaic) allele in the {} range is reported beside the called genotype; its share is not assessed here, and at premutation or worse the locus is not called Normal.",
        "Confirm a relevant mosaic allele by an orthogonal method.",
    ),
];

/// `(meaning, follow-up)` of `PARTIAL_CLASS_<class>`, naming `class` as given.
fn partial_class_text(class: &str) -> (String, &'static str) {
    (
        format!(
            "Partial reads suggest {class}: flank-anchored reads that do not span the allele fit that class better; the call (size, CI, classification) does not use them."
        ),
        "Confirm the allele's interruption pattern by sequencing across the repeat (long reads).",
    )
}

/// `(meaning, follow-up)` of a flag, `None` for an unknown one.
pub(super) fn flag_text(flag: &str) -> Option<(String, &'static str)> {
    if let Some(n) = flag.strip_prefix("BOTH_GE≥") {
        return Some((
            format!(
                "Both alleles are at least {n} units long; their individual sizes are not resolved."
            ),
            "Size the alleles by long reads, RP-PCR or Southern blot.",
        ));
    }
    if let Some(class) = flag.strip_prefix(PARTIAL_CLASS) {
        return Some(partial_class_text(class));
    }
    if let Some(band) = flag.strip_prefix("MOSAIC_") {
        let (_, what, next) = FLAGS[FLAGS.len() - 1];
        let band = band.to_lowercase().replace('_', " ");
        return Some((what.replace("{}", &band), next));
    }
    if let Some(v) = super::vntrmut::flag_text(flag) {
        return Some(v);
    }
    let name = super::model::flag_of_filter(flag);
    let (_, what, next) = FLAGS.iter().find(|f| f.0 == name)?;
    Some(((*what).to_owned(), next))
}

/// One flag as `HTML`: name, meaning and follow-up.
fn flag_line(flag: &str) -> String {
    let (what, next) = flag_text(flag).unwrap_or_default();
    explained_line(flag, &what, next)
}

/// A flag with its meaning and follow-up, or the bare name when it has none.
fn explained_line(flag: &str, what: &str, next: &str) -> String {
    if what.is_empty() {
        return format!("<b class=\"mono\">{}</b>", esc(flag));
    }
    format!(
        "<b class=\"mono\">{}</b>: {} <i>{}</i>",
        esc(flag),
        esc(what),
        esc(next)
    )
}

/// The flags to explain for a locus, `(flag, meaning, follow-up)`: a flag implied by a more
/// specific one folds into it (`LowerBound` into `POOL_ONLY` / `CAPTURE_LB`, `BOTH_GE` into
/// `BIALLELIC_RIDGE`).
fn explained(l: &Locus, pack: Option<&Pack>) -> Vec<(String, String, &'static str)> {
    let flags = l.flags();
    let has = |name: &str| flags.iter().any(|f| f == name);
    let implied = |f: &str| {
        (f == "LowerBound" && (has("POOL_ONLY") || has("CAPTURE_LB")))
            || (f.starts_with("BOTH_GE") && has("BIALLELIC_RIDGE"))
    };
    let mut out = Vec::new();
    for f in flags.iter().filter(|f| !implied(f)) {
        let (mut what, next) = class_named(f, pack)
            .or_else(|| flag_text(f))
            .unwrap_or_default();
        if f == "BIALLELIC_RIDGE"
            && let Some(n) = l.both_alleles_ge
        {
            let _ = write!(what, " Both alleles are at least {n} units long.");
        }
        if f.starts_with("MOSAIC_")
            && let Some(shares) = super::vntrmut::mosaic_share_text(&l.mosaic_frac)
        {
            what = what.replace("its share is not assessed here", &format!("share {shares}"));
        }
        out.push((f.clone(), what, next));
    }
    out
}

/// One `<li>` per flag.
fn flag_items<'a>(flags: impl IntoIterator<Item = &'a String>) -> String {
    flags.into_iter().fold(String::new(), |mut o, f| {
        let _ = write!(o, "<li>{}</li>", flag_line(f));
        o
    })
}

/// [`partial_class_text`] with the class id as `pack` writes it (the flag token is upper case).
fn class_named(flag: &str, pack: Option<&Pack>) -> Option<(String, &'static str)> {
    let token = flag.strip_prefix(PARTIAL_CLASS)?;
    let ids = pack.map(|p| p.classes.as_slice()).unwrap_or_default();
    let id = ids.iter().find(|c| c.eq_ignore_ascii_case(token));
    Some(partial_class_text(id.map_or(token, String::as_str)))
}

/// The flags of a locus with their meanings, or "No flags.".
pub(super) fn locus_flags(l: &Locus, pack: Option<&Pack>) -> String {
    let flags = explained(l, pack);
    if flags.is_empty() {
        return format!("<p style=\"margin:0;font-size:13px;color:{MUTED}\">No flags.</p>\n");
    }
    let items = flags.iter().fold(String::new(), |mut o, (f, what, next)| {
        let _ = write!(o, "<li>{}</li>", explained_line(f, what, next));
        o
    });
    format!("<ul style=\"margin:0;padding-left:18px;font-size:13px\">{items}</ul>\n")
}

/// The findings block, by severity: every assessed locus classified other than normal; then
/// "Notes": short-read `VNTR`s that are not assessable and normal loci that only carry a flag.
pub(super) fn findings(
    o: &mut String,
    (n_loci, assessed, packs): (usize, &[&Locus], &BTreeMap<String, Pack>),
    gene: &dyn Fn(&Locus) -> String,
) {
    let mut ranked: Vec<(u8, &Locus)> = (assessed.iter())
        .filter(|l| !plainly_normal(l) && !unclassified_line(l))
        .map(|l| (severity(l), *l))
        .collect();
    ranked.sort_by_key(|r| r.0);
    let (found, notes): (Vec<_>, Vec<_>) = ranked.into_iter().partition(|r| r.0 < FIRST_NOTE);
    o.push_str(&heading("findings-h", "Findings", ""));
    let plain = assessed.iter().filter(|l| unclassified_line(l)).count();
    if found.is_empty() {
        no_findings(o, (n_loci, assessed.len(), plain), !notes.is_empty());
    } else {
        finding_list(o, (&found, packs), gene);
    }
    if plain > 0 {
        let _ = writeln!(
            o,
            "<p style=\"margin:0\">Not classified: {plain} catalogue loci without a locus pack, so without size ranges. Their genotypes are in the table below.</p>"
        );
    }
    o.push_str("</section>\n");
    if !notes.is_empty() {
        o.push_str(&heading(
            "notes-h",
            "Notes",
            "border-top:1px solid #D9DCE1;padding-top:20px;",
        ));
        finding_list(o, (&notes, packs), gene);
        o.push_str("</section>\n");
    }
}

/// What an empty list of findings means, of `n_loci` loci with `assessed` calls, `plain` of them
/// catalogue lines: a locus without a call is never counted as normal.
fn no_findings(o: &mut String, (n_loci, assessed, plain): (usize, usize, usize), has_notes: bool) {
    let missing = n_loci - assessed;
    let judged = assessed - plain;
    let mut text = match (has_notes, judged) {
        (true, _) => "No findings; see the notes below.".to_owned(),
        (false, 0) if assessed == 0 => {
            "No locus could be assessed, so there is no result.".to_owned()
        }
        (false, 0) => String::new(),
        (false, n) => {
            let which = if plain == 0 { "" } else { "with a locus pack " };
            format!("No findings: all {n} assessed loci {which}are in the normal range.")
        }
    };
    if missing > 0 && assessed > 0 {
        let _ = write!(text, " {missing} of {n_loci} loci could not be assessed.");
    }
    if !text.is_empty() {
        let _ = writeln!(o, "<p style=\"margin:0\">{}</p>", text.trim_start());
    }
}

/// An open section with an `h2`.
fn heading(id: &str, title: &str, style: &str) -> String {
    format!(
        "<section aria-labelledby=\"{id}\" style=\"display:flex;flex-direction:column;gap:8px;{style}\">\n<h2 id=\"{id}\" style=\"margin:0;font-size:18px;font-weight:600\">{title}</h2>\n"
    )
}

/// One line per locus: gene, sizes, classification and the reason.
fn finding_list(
    o: &mut String,
    (loci, packs): (&[(u8, &Locus)], &BTreeMap<String, Pack>),
    gene: &dyn Fn(&Locus) -> String,
) {
    o.push_str(
        "<ul style=\"margin:0;padding-left:18px;display:flex;flex-direction:column;gap:6px\">\n",
    );
    for &(_, l) in loci {
        let (class, colour) = classification(l);
        let reasons = explained(l, packs.get(&l.locus_id));
        let reason = if let Some(v) = super::vntrmut::finding_reason(l) {
            v
        } else if l.not_assessable() {
            super::vntrmut::not_assessable_reason(l).unwrap_or_else(|| NOT_ASSESSABLE.to_owned())
        } else if reasons.is_empty() {
            band_reason(l)
        } else {
            let text: Vec<String> = reasons
                .iter()
                .map(|(f, what, _)| if what.is_empty() { esc(f) } else { esc(what) })
                .collect();
            // A filter says how sure the call is, not what was found.
            let found = l.failing_filters().next().is_some() && severity(l) < FIRST_NOTE;
            let band = if found {
                band_reason(l) + ". "
            } else {
                String::new()
            };
            format!("{band}{}", text.join(" "))
        };
        let _ = writeln!(
            o,
            "<li><a href=\"#{}\"><i>{}</i></a> {} · <b style=\"color:{colour}\">{}</b> · {reason}</li>",
            esc(&l.locus_id),
            esc(&gene(l)),
            sizes(l).join(" / "),
            esc(&class)
        );
    }
    o.push_str("</ul>\n");
}

/// Which alleles lie outside the normal range: "allele 2 in the pathogenic range".
fn band_reason(l: &Locus) -> String {
    let off: Vec<(usize, &str)> = (l.str_band.iter().enumerate())
        .filter_map(|(i, b)| Some((i, b.as_deref()?)))
        .filter(|(_, b)| *b != "normal")
        .collect();
    let range = |b: &str| format!("the {} range", esc(&b.replace('_', " ")));
    match off.as_slice() {
        [] => format!("bands {}", super::html::bands(l)),
        [(_, b), rest @ ..]
            if off.len() == l.alleles.len() && off.len() > 1 && rest.iter().all(|r| r.1 == *b) =>
        {
            format!("both alleles in {}", range(b))
        }
        _ => off
            .iter()
            .map(|(i, b)| format!("allele {} in {}", i + 1, range(b)))
            .collect::<Vec<_>>()
            .join(", "),
    }
}

/// "Flags in this report": the meaning of each flag present, `""` when there is none.
pub(super) fn glossary(o: &mut String, assessed: &[&Locus]) {
    let present: BTreeSet<String> = assessed.iter().flat_map(|l| l.flags()).collect();
    if present.is_empty() {
        return;
    }
    let rows = flag_items(present.iter());
    let _ = write!(
        o,
        "<section aria-labelledby=\"flags-h\" style=\"display:flex;flex-direction:column;gap:8px;border-top:1px solid #D9DCE1;padding-top:20px\">\n<h2 id=\"flags-h\" style=\"margin:0;font-size:18px;font-weight:600\">Flags in this report</h2>\n<ul style=\"margin:0;padding-left:18px;display:flex;flex-direction:column;gap:6px\">{rows}</ul>\n</section>\n"
    );
}

/// Read type of a `--tech` value.
pub(super) fn read_type(tech: &str) -> String {
    match tech {
        "ont" => "ONT long reads".to_owned(),
        "hifi" => "PacBio HiFi long reads".to_owned(),
        "clr" => "PacBio CLR long reads".to_owned(),
        "sr" => "short reads".to_owned(),
        other => other.to_owned(),
    }
}

/// "Methods and limits": assay, read classes, what is not assessed, ranges and population sources.
pub(super) fn methods(
    o: &mut String,
    call: &CallJson,
    assessed: &[&Locus],
    packs: &BTreeMap<String, Pack>,
) {
    let run = super::input::RunInfo::of(call.provenance.as_ref());
    let tech = (run.tech.as_deref()).map_or_else(|| "read type not recorded".to_owned(), read_type);
    let assay = run.assay.as_deref().unwrap_or("auto-detected");
    let pops: BTreeSet<&str> = assessed
        .iter()
        .filter_map(|l| packs.get(&l.locus_id))
        .filter(|p| !p.pmf.is_empty())
        .map(|p| p.pop_label.as_str())
        .collect();
    let pops = if pops.is_empty() {
        "none in the packs used".to_owned()
    } else {
        pops.into_iter().collect::<Vec<_>>().join(", ")
    };
    let digest = call
        .provenance
        .as_ref()
        .and_then(|p| p.packs_sha256.as_deref())
        .map_or_else(String::new, |h| {
            format!(
                " (pack set sha256 <span class=\"mono\">{}…</span>)",
                esc(&h.chars().take(12).collect::<String>())
            )
        });
    let size_ranges = if call.loci.iter().all(Locus::unclassifiable) {
        "None: the loci come from a catalogue without locus packs, so no allele is classified."
            .to_owned()
    } else {
        format!("From the tralala locus packs{digest}.")
    };
    let rows = [
        ("Assay", format!("{}; assay {}", esc(&tech), esc(assay))),
        ("Read counts", "<b>Spanning</b>: reads (or read pairs) that enclose the whole repeat with flank on both sides; they size an allele directly. <b>In repeat</b>: reads ending inside the repeat, or pairs with a mate in it; they show an allele is at least that long. <b>Pooled</b>: in-repeat read pairs with no locus of their own, pooled genome-wide by motif and shared among loci; a count only, with no per-read size.".to_owned()),
        ("Not assessed", "Clinical interpretation of DNA methylation (CpG methylation is reported as measured, not interpreted); repeat architecture without multi-read spanning consensus or in degenerate (GCN)n tracts; unvalidated mosaic fraction precision (shown as estimated); VNTR repeat lengths (e.g. MUC1) on short reads (intra-repeat dupC-class mutations are screened when interior depth is sufficient).".to_owned()),
        ("Size ranges", size_ranges),
        ("Population", format!("{} size distributions from the packs.", esc(&pops))),
        ("Use", "Research use only; not for clinical decisions without confirmation.".to_owned()),
    ];
    let dl = rows.iter().fold(String::new(), |mut o, (dt, dd)| {
        let _ = writeln!(
            o,
            "<dt style=\"font-weight:600\">{dt}</dt><dd style=\"margin:0\">{dd}</dd>"
        );
        o
    });
    let _ = write!(
        o,
        "<section aria-labelledby=\"methods-h\" style=\"display:flex;flex-direction:column;gap:8px;border-top:1px solid #D9DCE1;padding-top:20px\">\n<h2 id=\"methods-h\" style=\"margin:0;font-size:18px;font-weight:600\">Methods and limits</h2>\n<dl style=\"margin:0;display:grid;grid-template-columns:160px minmax(0,1fr);gap:6px 16px\">\n{dl}</dl>\n</section>\n"
    );
}
