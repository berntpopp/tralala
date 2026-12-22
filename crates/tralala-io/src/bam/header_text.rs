//! What the `SAM` header text says of the reads: sample names (`@RG SM`) and the sequencing
//! platform (`@RG PL`/`DS`, `@PG`).

/// `@RG PL` names, upper case, with the hint each stands for: the `SAM` specification's (§1.3)
/// and the variants files carry. `"pacbio"` is `HiFi` or `CLR`, told apart by the rest of the
/// header. `CAPILLARY` gives none: its reads fit neither model.
const PLATFORMS: [(&str, &str); 17] = [
    ("ONT", "ont"),
    ("NANOPORE", "ont"),
    ("PACBIO", "pacbio"),
    ("ILLUMINA", "sr"),
    ("COMPLETE", "sr"),
    ("DNBSEQ", "sr"),
    ("BGISEQ", "sr"),
    ("MGISEQ", "sr"),
    ("MGI", "sr"),
    ("ELEMENT", "sr"),
    ("IONTORRENT", "sr"),
    ("TORRENT", "sr"),
    ("LS454", "sr"),
    ("SINGULAR", "sr"),
    ("SOLID", "sr"),
    ("HELICOS", "sr"),
    ("ULTIMA", "sr"),
];

/// Names this long are looked for inside a word too (`PL:OxfordNanopore`); a shorter one must be
/// a whole word: `ONT` is part of `IONTORRENT`.
const UNAMBIGUOUS_LEN: usize = 6;

/// The letter-and-digit runs of `text`.
fn words(text: &str) -> impl Iterator<Item = &str> {
    text.split(|c: char| !c.is_ascii_alphanumeric())
        .filter(|w| !w.is_empty())
}

fn contains_any_icase(haystack: &str, needles: &[&str]) -> bool {
    let bytes = haystack.as_bytes();
    needles.iter().any(|needle| {
        bytes
            .windows(needle.len())
            .any(|w| w.eq_ignore_ascii_case(needle.as_bytes()))
    })
}

/// The hint of a `PL` value.
fn platform_of(pl: &str) -> Option<&'static str> {
    let named = |name: &str| {
        words(pl).any(|w| w.eq_ignore_ascii_case(name))
            || (name.len() >= UNAMBIGUOUS_LEN && contains_any_icase(pl, &[name]))
    };
    PLATFORMS
        .iter()
        .find(|(name, _)| named(name))
        .map(|&(_, hint)| hint)
}

fn header_lines<'a>(sam_text: &'a str, record: &'a str) -> impl Iterator<Item = &'a str> {
    sam_text
        .lines()
        .filter_map(move |l| l.trim_end_matches('\r').strip_prefix(record))
}

fn extract_sam_tag<'a>(tab_fields: &'a str, prefix: &str) -> Option<&'a str> {
    tab_fields.split('\t').find_map(|f| f.strip_prefix(prefix))
}

impl super::BamHeader {
    /// The sample to call the reads as (the first `@RG SM`, else `fallback`) and
    /// [`Self::sample_names`].
    pub(crate) fn samples_or(&self, fallback: &str) -> (String, Vec<String>) {
        let used = self.sample_name().unwrap_or(fallback).to_owned();
        (used, self.sample_names().to_vec())
    }
}

/// The distinct `@RG SM` values, in header order.
pub(super) fn sample_names(sam_text: &str) -> Vec<String> {
    let mut names: Vec<String> = Vec::new();
    for rest in header_lines(sam_text, "@RG\t") {
        if let Some(sm) = extract_sam_tag(rest, "SM:").filter(|s| !s.is_empty())
            && names.iter().all(|n| n != sm)
        {
            names.push(sm.to_owned());
        }
    }
    names
}

pub(super) fn parse_platform_hint(sam_text: &str) -> Option<&'static str> {
    let mut saw_pacbio_rg = false;
    let mut rg_has_hifi = false;
    for rest in header_lines(sam_text, "@RG\t") {
        rg_has_hifi |= contains_any_icase(rest, &["ccs", "hifi"]);
        match extract_sam_tag(rest, "PL:").and_then(platform_of) {
            Some("pacbio") => saw_pacbio_rg = true,
            Some(hint) => return Some(hint),
            None => {}
        }
    }
    let pg_hint = scan_pg_platform_hint(sam_text);
    if saw_pacbio_rg {
        return if rg_has_hifi || pg_hint == Some("hifi") {
            Some("hifi")
        } else {
            Some("pacbio")
        };
    }
    pg_hint
}

/// Whether a `@PG` field names the `ccs` program or a file of its reads: `ccs` as a word, not in
/// a directory name (a project folder says nothing of the reads).
fn names_ccs(val: &str) -> bool {
    val.split_whitespace().any(|arg| {
        let file = arg.rsplit('/').next().unwrap_or(arg);
        words(file).any(|w| w.eq_ignore_ascii_case("ccs"))
    })
}

fn scan_pg_platform_hint(sam_text: &str) -> Option<&'static str> {
    for rest in header_lines(sam_text, "@PG\t") {
        for field in rest.split('\t') {
            if let Some((tag, val)) = field.split_once(':')
                && matches!(tag, "PN" | "CL" | "ID")
            {
                if contains_any_icase(val, &["dorado", "guppy", "bonito"]) {
                    return Some("ont");
                }
                if contains_any_icase(val, &["pbmm2"]) || names_ccs(val) {
                    return Some("hifi");
                }
            }
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn platform_hints_detect_ont_hifi_pacbio_and_short_read_headers() {
        assert_eq!(
            parse_platform_hint("@RG\tID:1\tPL:ONT\tSM:S1\n"),
            Some("ont")
        );
        assert_eq!(
            parse_platform_hint("@PG\tID:d\tPN:dorado\tCL:dorado basecaller\n"),
            Some("ont")
        );
        assert_eq!(
            parse_platform_hint("@RG\tID:1\tPL:PACBIO\tDS:READTYPE=CCS\n"),
            Some("hifi")
        );
        assert_eq!(
            parse_platform_hint("@RG\tID:1\tPL:PACBIO\n@PG\tID:p\tPN:pbmm2\n"),
            Some("hifi")
        );
        assert_eq!(
            parse_platform_hint("@RG\tID:1\tPL:PACBIO\n@PG\tID:m\tPN:minimap2\n"),
            Some("pacbio")
        );
        assert_eq!(parse_platform_hint("@RG\tID:1\tPL:ILLUMINA\n"), Some("sr"));
        assert_eq!(parse_platform_hint("@RG\tID:1\tPL:ELEMENT\n"), Some("sr"));
        assert_eq!(parse_platform_hint("@HD\tVN:1.6\n"), None);
    }

    fn pl(value: &str) -> Option<&'static str> {
        parse_platform_hint(&format!("@RG\tID:1\tPL:{value}\tSM:s\n"))
    }

    #[test]
    fn every_spec_platform_gets_its_own_hint_in_either_case() {
        for (value, want) in [
            ("ONT", Some("ont")),
            ("PACBIO", Some("pacbio")),
            ("ILLUMINA", Some("sr")),
            ("DNBSEQ", Some("sr")),
            ("ELEMENT", Some("sr")),
            ("HELICOS", Some("sr")),
            ("IONTORRENT", Some("sr")),
            ("LS454", Some("sr")),
            ("SINGULAR", Some("sr")),
            ("SOLID", Some("sr")),
            ("ULTIMA", Some("sr")),
            ("CAPILLARY", None),
            ("UNKNOWN", None),
        ] {
            assert_eq!(pl(value), want, "{value}");
            assert_eq!(pl(&value.to_ascii_lowercase()), want, "{value}");
        }
    }

    #[test]
    fn platform_variants_seen_in_files_keep_their_hint() {
        for value in ["nanopore", "Oxford Nanopore", "OxfordNanopore", "ONT_R10"] {
            assert_eq!(pl(value), Some("ont"), "{value}");
        }
        for value in ["PacBio_HiFi", "PACBIO CCS"] {
            assert_eq!(pl(value), Some("hifi"), "{value}");
        }
        for value in [
            "Illumina NovaSeq",
            "ILLUMINA_HISEQ",
            "COMPLETE_GENOMICS",
            "MGI",
            "MGISEQ-2000",
            "Ion Torrent",
            "ion_torrent",
        ] {
            assert_eq!(pl(value), Some("sr"), "{value}");
        }
    }

    #[test]
    fn a_ccs_directory_in_a_command_line_is_not_a_hifi_hint() {
        let pg = |cl: &str| parse_platform_hint(&format!("@PG\tID:bwa\tPN:bwa\tCL:{cl}\n"));
        assert_eq!(pg("bwa mem /data/ccs/ref.fa /home/accs/r1.fq"), None);
        assert_eq!(
            pg("minimap2 -ax map-hifi r.fa /d/m1.ccs.fastq.gz"),
            Some("hifi")
        );
        assert_eq!(
            parse_platform_hint("@PG\tID:ccs-6.4.0\tPN:ccs\n"),
            Some("hifi")
        );
    }

    #[test]
    fn sample_names_are_distinct_and_in_header_order() {
        let text = "@RG\tID:1\tSM:b\n@RG\tID:2\tSM:a\r\n@RG\tID:3\tSM:b\n@RG\tID:4\tSM:\n";
        assert_eq!(sample_names(text), ["b", "a"]);
        assert_eq!(sample_names("@HD\tVN:1.6\n"), Vec::<String>::new());
    }
}
