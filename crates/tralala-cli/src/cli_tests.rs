use std::ffi::OsString;

use crate::cli::{Command, parse_cli};

fn parse(line: &str) -> Result<Command, String> {
    parse_cli(line.split(' ').map(OsString::from))
}

const CALL: &str = "call -r a.bam -f a.fa -p packs -o a.vcf";

#[test]
fn no_value_option_is_silently_the_last_one_given() {
    for (pair, flag) in [
        ("-b hg19 --build hg38", "--build"),
        ("--sex XX --sex XY", "--sex"),
        ("--tech sr --tech ont", "--tech"),
        ("--assay wgs --assay capture", "--assay"),
        ("--pcr pcr --pcr auto", "--pcr"),
        ("-s A --sample B", "--sample"),
        ("-o b.vcf", "--vcf"),
        ("--vcf -", "--vcf"),
        ("--json a --json b", "--json"),
        ("--tsv a --tsv b", "--tsv"),
        ("-t 2 -t 3", "--threads"),
        ("--max-long-reads 1 --max-long-reads 2", "--max-long-reads"),
    ] {
        let err = parse(&format!("{CALL} {pair}")).unwrap_err();
        assert_eq!(err, format!("{flag} given more than once"), "{pair}");
    }
    let formats = "-c x --catalog-format bed --catalog-format bed";
    for cmd in [CALL, "sinks -f a.fa", "validate-catalog"] {
        let err = parse(&format!("{cmd} {formats}")).unwrap_err();
        assert!(err.contains("--catalog-format given more"), "{cmd}: {err}");
    }
    for cmd in [
        "profile -r a",
        "sinks -f a.fa -p p",
        "validate-catalog -p p",
    ] {
        let err = parse(&format!("{cmd} -o a -o b")).unwrap_err();
        assert!(err.contains("--out given more"), "{cmd}: {err}");
    }
}

#[test]
fn an_option_without_effect_is_an_error() {
    let err = parse(&format!("{CALL} --hash-inputs")).unwrap_err();
    assert!(err.contains("--hash-inputs needs --json"), "{err}");
    for cmd in [CALL, "sinks -f a.fa -p p", "validate-catalog -p p"] {
        let err = parse(&format!("{cmd} --catalog-format eh")).unwrap_err();
        assert!(err.contains("--catalog-format needs --catalog"), "{err}");
    }
    for line in ["version junk", "--version --bogus", "-V x"] {
        assert!(parse(line).unwrap_err().contains("after 'version'"));
    }
    assert!(matches!(parse("version"), Ok(Command::Version)));
}

#[test]
fn a_sample_name_must_fit_a_vcf_column() {
    let sample = |name: &str| {
        let mut words: Vec<OsString> = CALL.split(' ').map(OsString::from).collect();
        words.extend(["-s".into(), name.into()]);
        parse_cli(words)
    };
    for bad in ["", " ", "a\tb", "a\nb", "a\rb", "a\u{0}b"] {
        let err = sample(bad).unwrap_err();
        assert!(err.contains("--sample"), "{bad:?}: {err}");
    }
    for ok in ["S1", "Probe 7", "Müller-3"] {
        assert!(sample(ok).is_ok(), "{ok}");
    }
}

#[test]
fn dash_still_means_stdout() {
    let Ok(Command::Call(a)) = parse("call -r a -f b -p c -o - --json j") else {
        panic!("a plain call parses");
    };
    assert_eq!(a.vcf_out, None);
    assert!(parse("call -r a -f b -p c -o - --json -").is_err());
}
