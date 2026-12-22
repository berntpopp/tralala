//! The outputs of `call`: `VCF`, `--json` and `--tsv`, written in that order and put in place
//! together once all are complete.

use std::io::Write;
use std::path::Path;

use tralala_core::catalog::SexReport;
use tralala_core::genotype::{LocusCall, ShortModelParams};
use tralala_core::vcf::{write_json_report_filtered, write_tsv_report, write_vcf_filtered};

use crate::cli::CallArgs;
use crate::output::{Named, Output, check_distinct};
use crate::provenance::Provenance;

/// The run-level values the outputs carry besides the calls.
#[derive(Debug)]
pub(crate) struct OutputHead<'a> {
    pub(crate) sample: &'a str,
    /// The reference sinks label (`##tralala_sinks=`, `JSON` `irr_sinks`).
    pub(crate) sinks_label: &'a str,
    /// `##tralala_sex=`, `JSON` `sex`.
    pub(crate) sex: &'a SexReport,
    /// The `--model-params` overrides (`##tralala_model_params=`), when given.
    pub(crate) overrides: Option<&'a str>,
    /// `##tralala_tract_survival=`.
    pub(crate) tract: Option<&'a str>,
    /// The whole `##tralala_haplotags=` line.
    pub(crate) haplotags: Option<&'a str>,
    /// The pack loci whose repeat the reference does not hold (`##tralala_reference_mismatch=`).
    pub(crate) mismatch: &'a [String],
    /// The `JSON` `provenance` object (built only with `--json`: no hashing otherwise).
    pub(crate) provenance: Option<&'a Provenance>,
}

/// The prepared outputs of one `call`.
#[derive(Debug)]
pub(crate) struct CallOutputs {
    vcf: Output,
    json: Option<Output>,
    tsv: Option<Output>,
}

/// `-` selects `stdout` (`None`).
fn file_or_stdout(path: &Path) -> Option<&Path> {
    (path.as_os_str() != "-").then_some(path)
}

/// Every file `call` reads, by option. An index is an input too.
fn inputs(args: &CallArgs) -> Vec<(&'static str, std::path::PathBuf)> {
    let mut v = Vec::new();
    for p in crate::run::read_paths(args) {
        let indexes = tralala_io::input_check::index_files(&p);
        v.extend(indexes.into_iter().map(|i| ("--reads index", i)));
        v.push(("--reads", p));
    }
    let mut fai = args.reference.as_os_str().to_os_string();
    fai.push(".fai");
    v.push(("--reference index", fai.into()));
    v.push(("--reference", args.reference.clone()));
    let optional = [
        ("--fastq", &args.fastq),
        ("--fastq2", &args.fastq2),
        ("--packs", &args.packs),
        ("--catalog", &args.catalog),
        ("--model-params", &args.model_params),
        ("--irr-sinks", &args.irr_sinks),
    ];
    v.extend(
        optional
            .into_iter()
            .filter_map(|(f, p)| Some((f, p.clone()?))),
    );
    v
}

impl CallOutputs {
    /// Checks every output before the run: none is an input or another output, all are writable.
    pub(crate) fn prepare(args: &CallArgs) -> Result<Self, String> {
        let json = args.json_out.as_deref().map(file_or_stdout);
        let tsv = args.tsv_out.as_deref().map(file_or_stdout);
        let given = inputs(args);
        let named_in: Vec<Named<'_>> = given.iter().map(|(f, p)| (*f, p.as_path())).collect();
        let named_out: Vec<Named<'_>> = [
            ("--vcf", args.vcf_out.as_deref()),
            ("--json", json.flatten()),
            ("--tsv", tsv.flatten()),
        ]
        .into_iter()
        .filter_map(|(f, p)| Some((f, p?)))
        .collect();
        check_distinct(&named_in, &named_out)?;
        Ok(Self {
            vcf: Output::prepare("VCF", args.vcf_out.as_deref())?,
            json: json.map(|p| Output::prepare("JSON", p)).transpose()?,
            tsv: tsv.map(|p| Output::prepare("TSV", p)).transpose()?,
        })
    }

    /// Writes the outputs; none of the files is replaced unless all could be written.
    pub(crate) fn write<W: Write>(
        mut self,
        (head, meta): (&OutputHead<'_>, &[String]),
        (contigs, model): (&[(String, u64)], &ShortModelParams),
        calls: &[LocusCall],
        stdout_sink: &mut W,
    ) -> Result<(), String> {
        let pass_gq = model.pass_gq;
        let mut bw = self.vcf.open(stdout_sink)?;
        write_vcf_filtered(&mut bw, (head.sample, meta), contigs, calls, pass_gq)
            .map_err(|e| e.to_string())?;
        bw.flush().map_err(|e| e.to_string())?;
        drop(bw);
        if let Some(out) = &mut self.json {
            let mut bw = out.open(stdout_sink)?;
            let top = (
                head.sample,
                Some(head.sinks_label),
                Some(head.sex),
                head.provenance,
            );
            write_json_report_filtered(&mut bw, top, contigs, calls, pass_gq)
                .map_err(|e| e.to_string())?;
            bw.flush().map_err(|e| e.to_string())?;
        }
        if let Some(out) = &mut self.tsv {
            let mut bw = out.open(stdout_sink)?;
            write_tsv_report(&mut bw, head.sample, contigs, calls).map_err(|e| e.to_string())?;
            bw.flush().map_err(|e| e.to_string())?;
        }
        for out in [Some(self.vcf), self.json, self.tsv].into_iter().flatten() {
            out.commit()?;
        }
        Ok(())
    }
}

/// The `##tralala_*` header lines of the `VCF`.
pub(crate) fn vcf_meta(
    head: &OutputHead<'_>,
    model: &ShortModelParams,
    inputs_line: Option<String>,
) -> Vec<String> {
    let (sex, pass_gq) = (head.sex, model.pass_gq);
    let mut meta = vec![
        format!("##tralala_sinks={}", head.sinks_label),
        format!("##tralala_sex=<Value={},Source={}>", sex.value, sex.source),
        format!(
            "##tralala_low_gq_below=<ShortRead={},LongRead={}>",
            pass_gq.low_gq_below_short, pass_gq.low_gq_below_long
        ),
    ];
    meta.extend(
        head.overrides
            .map(|j| format!("##tralala_model_params={j}")),
    );
    meta.extend(head.tract.map(|t| format!("##tralala_tract_survival={t}")));
    meta.extend(head.haplotags.map(str::to_owned));
    if !head.mismatch.is_empty() {
        let loci = head.mismatch.join(",");
        meta.push(format!("##tralala_reference_mismatch=<Loci=\"{loci}\">"));
    }
    meta.extend(inputs_line);
    meta
}
