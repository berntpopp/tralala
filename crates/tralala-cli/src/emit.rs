//! The outputs of `call`: `VCF`, `--json` and `--tsv`, written in that order and put in place
//! together once all are complete.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::{self, File, OpenOptions};
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

use tralala_core::catalog::SexReport;
use tralala_core::genotype::pass_gq::PassGqParams;
use tralala_core::genotype::{EvidenceCounts, LocusCall, ReadBag, ShortModelParams, TechMode};
use tralala_core::num::u64_to_f64;
use tralala_core::repeat_mut::RepeatMutReport;
use tralala_core::vcf::{
    VcfFormat, write_json_report_filtered, write_tsv_report, write_vcf_filtered,
    write_vcf_filtered_with_format, write_vcf_v45_header, write_vcf_v45_record,
};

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
    vcf_format: VcfFormat,
    json: Option<Output>,
    tsv: Option<Output>,
}

/// `-` selects `stdout` (`None`).
fn file_or_stdout(path: &Path) -> Option<&Path> {
    (path.as_os_str() != "-").then_some(path)
}

/// Every file `call` reads, by option. An index is an input too.
fn inputs(args: &CallArgs) -> Vec<(&'static str, PathBuf)> {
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
            vcf_format: args.vcf_format,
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
        write_vcf_filtered_with_format(
            &mut bw,
            (head.sample, meta),
            (contigs, calls),
            pass_gq,
            self.vcf_format,
        )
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

static STREAM_TMP_SEQ: AtomicU64 = AtomicU64::new(0);

/// Temporary body spool file removed automatically on drop.
struct TempBody {
    path: PathBuf,
    writer: BufWriter<File>,
    has_bytes: bool,
}

impl TempBody {
    /// A spool in the directory of the output `beside` (it needs that space anyway; the temporary
    /// directory can be a small RAM disk), else, or where that takes no new file, in the latter.
    fn create(tag: &str, beside: Option<&Path>) -> Result<Self, String> {
        let dir = beside.and_then(Path::parent).map(|d| match d.as_os_str() {
            s if s.is_empty() => Path::new("."),
            _ => d,
        });
        if let Some(body) = dir.and_then(|d| Self::create_in(d, tag).ok()) {
            return Ok(body);
        }
        Self::create_in(&std::env::temp_dir(), tag)
    }

    fn create_in(dir: &Path, tag: &str) -> Result<Self, String> {
        let pid = std::process::id();
        for _ in 0..100 {
            let seq = STREAM_TMP_SEQ.fetch_add(1, Ordering::Relaxed);
            let path = dir.join(format!(".tralala-stream-{tag}-{pid}-{seq}.tmp"));
            match OpenOptions::new().write(true).create_new(true).open(&path) {
                Ok(file) => {
                    return Ok(Self {
                        path,
                        writer: BufWriter::with_capacity(64 * 1024, file),
                        has_bytes: false,
                    });
                }
                Err(e) if e.kind() == io::ErrorKind::AlreadyExists => {}
                Err(e) => {
                    return Err(format!(
                        "failed creating stream spool '{}': {e}",
                        path.display()
                    ));
                }
            }
        }
        Err("failed creating unique stream spool file".to_owned())
    }

    fn write_all(&mut self, bytes: &[u8]) -> Result<(), String> {
        if !bytes.is_empty() {
            let failed = |e| format!("failed writing spool '{}': {e}", self.path.display());
            self.writer.write_all(bytes).map_err(failed)?;
            self.has_bytes = true;
        }
        Ok(())
    }

    fn copy_into<W: Write>(&mut self, dst: &mut W) -> Result<(), String> {
        let failed = |e| format!("failed writing spool '{}': {e}", self.path.display());
        self.writer.flush().map_err(failed)?;
        if !self.has_bytes {
            return Ok(());
        }
        let mut src = File::open(&self.path).map_err(|e| e.to_string())?;
        io::copy(&mut src, dst).map_err(|e| e.to_string())?;
        Ok(())
    }
}

impl Drop for TempBody {
    fn drop(&mut self) {
        let _ = fs::remove_file(&self.path);
    }
}

/// Parses `(units, suffix)` from a `##ALT=<ID=STR<units><suffix>,...>` VCF header line.
fn parse_symbolic_alt_key(line: &str) -> Option<(u32, String)> {
    let rest = line.strip_prefix("##ALT=<ID=STR")?;
    let id = &rest[..rest.find(',')?];
    let split = id.find(|c: char| !c.is_ascii_digit()).unwrap_or(id.len());
    let units = id[..split].parse::<u32>().ok()?;
    Some((units, id[split..].to_owned()))
}

/// Minimal placeholder call carrying accumulated `str_flags` and `hemi_test` so `write_vcf_filtered`
/// emits the exact canonical global header lines in order.
fn header_stub_call(flags: &BTreeSet<String>, has_hemi_test: bool) -> LocusCall {
    LocusCall {
        locus_id: "_".to_owned(),
        read_tech: TechMode::HiFi,
        chrom: "_".to_owned(),
        pos_1based: 1,
        end_1based: 1,
        ref_bases: b"N".to_vec(),
        has_pad_base: false,
        motifs_ref: Vec::new(),
        struc: String::new(),
        ploidy: 0,
        alleles: Vec::new(),
        gq: 0,
        biallelic_ridge: false,
        sum_repcn_ci: None,
        both_alleles_ge: None,
        capture_lower_bound: false,
        lower_bound_bp: None,
        frameshift: None,
        repeat_mut: RepeatMutReport::default(),
        read_counts: EvidenceCounts::default(),
        pack_gene: None,
        str_band: Vec::new(),
        str_zyg: None,
        str_flags: flags.iter().cloned().collect(),
        low_support: false,
        mosaic_repcn: Vec::new(),
        mosaic_frac: Vec::new(),
        mosaic_switch: false,
        read_evidence: None,
        pool_evidence: None,
        hemi_test: has_hemi_test.then_some((0.5, 0.01)),
    }
}

/// Streaming writer for chunked long-read `call` outputs (`VCF`, optional `JSON`, optional `TSV`)
/// producing byte-identical output to [`CallOutputs::write`] in `O(B)` call RAM.
pub(crate) struct StreamedOutputs {
    outputs: CallOutputs,
    sample: String,
    contigs: Vec<(String, u64)>,
    contig_rank: BTreeMap<String, usize>,
    pass_gq: PassGqParams,
    vcf_body: TempBody,
    json_body: Option<TempBody>,
    tsv_body: Option<TempBody>,
    alt_lines: BTreeMap<(u32, String), String>,
    seen_flags: BTreeSet<String>,
    has_hemi_test: bool,
    scratch: Vec<u8>,
}

impl StreamedOutputs {
    /// Initializes streamed output spools for `outputs`.
    pub(crate) fn begin(
        outputs: CallOutputs,
        sample: &str,
        contigs: &[(String, u64)],
        pass_gq: PassGqParams,
    ) -> Result<Self, String> {
        let contig_rank = contigs
            .iter()
            .enumerate()
            .map(|(i, (n, _))| (n.clone(), i))
            .collect();
        let vcf_body = TempBody::create("vcf", outputs.vcf.path())?;
        let json_body = outputs
            .json
            .is_some()
            .then(|| TempBody::create("json", outputs.json.as_ref().and_then(Output::path)))
            .transpose()?;
        let tsv_body = outputs
            .tsv
            .is_some()
            .then(|| TempBody::create("tsv", outputs.tsv.as_ref().and_then(Output::path)))
            .transpose()?;
        Ok(Self {
            outputs,
            sample: sample.to_owned(),
            contigs: contigs.to_vec(),
            contig_rank,
            pass_gq,
            vcf_body,
            json_body,
            tsv_body,
            alt_lines: BTreeMap::new(),
            seen_flags: BTreeSet::new(),
            has_hemi_test: false,
            scratch: Vec::new(),
        })
    }

    fn batch_contigs(&self, calls: &[LocusCall]) -> Vec<(String, u64)> {
        let mut seen: BTreeSet<usize> = BTreeSet::new();
        for c in calls {
            if let Some(&idx) = self.contig_rank.get(&c.chrom) {
                seen.insert(idx);
            }
        }
        seen.into_iter().map(|i| self.contigs[i].clone()).collect()
    }

    /// Streams one sorted batch of finalized calls into the output spools.
    pub(crate) fn push_batch(&mut self, calls: &[LocusCall]) -> Result<(), String> {
        if calls.is_empty() {
            return Ok(());
        }
        for c in calls {
            self.seen_flags.extend(c.str_flags.iter().cloned());
            self.has_hemi_test |= c.hemi_test.is_some();
        }
        let b_contigs = self.batch_contigs(calls);
        self.push_vcf_batch(&b_contigs, calls)?;
        self.push_json_batch(&b_contigs, calls)?;
        self.push_tsv_batch(&b_contigs, calls)
    }

    fn push_vcf_batch(
        &mut self,
        b_contigs: &[(String, u64)],
        calls: &[LocusCall],
    ) -> Result<(), String> {
        self.scratch.clear();
        if self.outputs.vcf_format == VcfFormat::V45 {
            let mut order: Vec<usize> = (0..calls.len()).collect();
            order.sort_by_key(|&i| {
                let c = &calls[i];
                let rank = self
                    .contig_rank
                    .get(&c.chrom)
                    .copied()
                    .unwrap_or(usize::MAX);
                (rank, c.chrom.as_str(), c.pos_1based, c.locus_id.as_str())
            });
            for idx in order {
                write_vcf_v45_record(&mut self.scratch, &calls[idx], self.pass_gq)
                    .map_err(|e| e.to_string())?;
            }
            return self.vcf_body.write_all(&self.scratch);
        }
        write_vcf_filtered(
            &mut self.scratch,
            (&self.sample, &[]),
            b_contigs,
            calls,
            self.pass_gq,
        )
        .map_err(|e| e.to_string())?;
        for line in self.scratch.split_inclusive(|&b| b == b'\n') {
            if line.starts_with(b"#") {
                if let Ok(s) = std::str::from_utf8(line)
                    && let Some(key) = parse_symbolic_alt_key(s)
                {
                    self.alt_lines
                        .entry(key)
                        .or_insert_with(|| s.trim_end_matches('\n').to_owned());
                }
            } else {
                self.vcf_body.write_all(line)?;
            }
        }
        Ok(())
    }

    fn push_json_batch(
        &mut self,
        b_contigs: &[(String, u64)],
        calls: &[LocusCall],
    ) -> Result<(), String> {
        let Some(body) = &mut self.json_body else {
            return Ok(());
        };
        self.scratch.clear();
        let top = ("", None, None, None::<&()>);
        write_json_report_filtered(&mut self.scratch, top, b_contigs, calls, self.pass_gq)
            .map_err(|e| e.to_string())?;
        let text = std::str::from_utf8(&self.scratch).map_err(|e| e.to_string())?;
        let marker = "\n  \"loci\": [\n";
        let start = text
            .find(marker)
            .map(|i| i + marker.len())
            .ok_or_else(|| "unexpected JSON report layout".to_owned())?;
        let inner = text[start..]
            .strip_suffix("\n  ]\n}\n")
            .ok_or_else(|| "unexpected JSON report trailer".to_owned())?;
        if body.has_bytes {
            body.write_all(b",\n")?;
        }
        body.write_all(inner.as_bytes())
    }

    fn push_tsv_batch(
        &mut self,
        b_contigs: &[(String, u64)],
        calls: &[LocusCall],
    ) -> Result<(), String> {
        let Some(body) = &mut self.tsv_body else {
            return Ok(());
        };
        self.scratch.clear();
        write_tsv_report(&mut self.scratch, &self.sample, b_contigs, calls)
            .map_err(|e| e.to_string())?;
        if let Some(nl) = self.scratch.iter().position(|&b| b == b'\n') {
            body.write_all(&self.scratch[nl + 1..])?;
        }
        Ok(())
    }

    /// Writes finalized headers + streamed bodies and atomically commits all prepared outputs.
    pub(crate) fn finish<W: Write>(
        mut self,
        head: &OutputHead<'_>,
        meta: &[String],
        stdout_sink: &mut W,
    ) -> Result<(), String> {
        self.write_final_vcf(head, meta, stdout_sink)?;
        self.write_final_json(head, stdout_sink)?;
        self.write_final_tsv(stdout_sink)?;
        for out in [Some(self.outputs.vcf), self.outputs.json, self.outputs.tsv]
            .into_iter()
            .flatten()
        {
            out.commit()?;
        }
        Ok(())
    }

    fn write_final_vcf<W: Write>(
        &mut self,
        head: &OutputHead<'_>,
        meta: &[String],
        stdout_sink: &mut W,
    ) -> Result<(), String> {
        let mut bw = self.outputs.vcf.open(stdout_sink)?;
        if self.outputs.vcf_format == VcfFormat::V45
            && self.seen_flags.is_empty()
            && !self.has_hemi_test
        {
            write_vcf_v45_header(&mut bw, (head.sample, meta), &self.contigs)
                .map_err(|e| e.to_string())?;
        } else {
            self.write_stub_vcf_header(&mut bw, head, meta)?;
        }
        self.vcf_body.copy_into(&mut bw)?;
        bw.flush().map_err(|e| e.to_string())
    }

    fn write_stub_vcf_header<W: Write>(
        &self,
        bw: &mut W,
        head: &OutputHead<'_>,
        meta: &[String],
    ) -> Result<(), String> {
        let stub = header_stub_call(&self.seen_flags, self.has_hemi_test);
        let mut hdr = Vec::new();
        write_vcf_filtered_with_format(
            &mut hdr,
            (head.sample, meta),
            (&self.contigs, std::slice::from_ref(&stub)),
            self.pass_gq,
            self.outputs.vcf_format,
        )
        .map_err(|e| e.to_string())?;
        let mut alts_written = self.outputs.vcf_format == VcfFormat::V45;
        for line in hdr.split_inclusive(|&b| b == b'\n') {
            if !line.starts_with(b"#") {
                break;
            }
            if !alts_written && line.starts_with(b"##INFO=<ID=TRID,") {
                for alt in self.alt_lines.values() {
                    writeln!(bw, "{alt}").map_err(|e| e.to_string())?;
                }
                alts_written = true;
            }
            bw.write_all(line).map_err(|e| e.to_string())?;
        }
        Ok(())
    }

    fn write_final_json<W: Write>(
        &mut self,
        head: &OutputHead<'_>,
        stdout_sink: &mut W,
    ) -> Result<(), String> {
        let (Some(out), Some(body)) = (&mut self.outputs.json, &mut self.json_body) else {
            return Ok(());
        };
        let mut hdr = Vec::new();
        let top = (
            head.sample,
            Some(head.sinks_label),
            Some(head.sex),
            head.provenance,
        );
        write_json_report_filtered(&mut hdr, top, &self.contigs, &[], self.pass_gq)
            .map_err(|e| e.to_string())?;
        let mut bw = out.open(stdout_sink)?;
        if body.has_bytes {
            let prefix = hdr
                .strip_suffix(b"\n  \"loci\": []\n}\n")
                .ok_or_else(|| "unexpected empty JSON report layout".to_owned())?;
            bw.write_all(prefix).map_err(|e| e.to_string())?;
            bw.write_all(b"\n  \"loci\": [\n")
                .map_err(|e| e.to_string())?;
            body.copy_into(&mut bw)?;
            bw.write_all(b"\n  ]\n}\n").map_err(|e| e.to_string())?;
        } else {
            bw.write_all(&hdr).map_err(|e| e.to_string())?;
        }
        bw.flush().map_err(|e| e.to_string())
    }

    fn write_final_tsv<W: Write>(&mut self, stdout_sink: &mut W) -> Result<(), String> {
        let (Some(out), Some(body)) = (&mut self.outputs.tsv, &mut self.tsv_body) else {
            return Ok(());
        };
        let mut bw = out.open(stdout_sink)?;
        write_tsv_report(&mut bw, &self.sample, &self.contigs, &[]).map_err(|e| e.to_string())?;
        body.copy_into(&mut bw)?;
        bw.flush().map_err(|e| e.to_string())
    }
}

/// Exact bounded-memory `ReadStats` accumulator matching `provenance::read_stats` bit-for-bit.
#[derive(Default)]
pub(crate) struct StreamReadStats {
    lens: BTreeMap<u32, u64>,
    inserts: BTreeMap<u32, u64>,
    total_len: u128,
    n: u64,
    n_inserts: u64,
    paired: u64,
}

impl StreamReadStats {
    pub(crate) fn ingest(&mut self, bags: &[ReadBag]) {
        const SKIP: u16 = 0x100 | 0x200 | 0x400 | 0x800;
        for (flag, len, tlen) in bags.iter().flat_map(ReadBag::shapes) {
            if flag & SKIP != 0 || len == 0 {
                continue;
            }
            *self
                .lens
                .entry(u32::try_from(len).unwrap_or(u32::MAX))
                .or_insert(0) += 1;
            self.total_len += len as u128;
            self.n += 1;
            if flag & 0x1 != 0 {
                self.paired += 1;
                if tlen > 0 {
                    *self.inserts.entry(tlen.unsigned_abs()).or_insert(0) += 1;
                    self.n_inserts += 1;
                }
            }
        }
    }

    pub(crate) fn finish(&self) -> Option<crate::provenance::ReadStats> {
        let median_len = hist_median(&self.lens, self.n)?;
        #[expect(clippy::cast_precision_loss, reason = "matches usize_to_f64 mean")]
        let mean = (self.total_len as f64) / u64_to_f64(self.n);
        let insert = (self.paired * 2 >= self.n)
            .then(|| hist_median(&self.inserts, self.n_inserts))
            .flatten();
        Some(crate::provenance::ReadStats {
            read_length_median: median_len,
            read_length_mean: (mean * 10.0).round() / 10.0,
            insert_size_median: insert,
        })
    }
}

fn hist_median(hist: &BTreeMap<u32, u64>, n: u64) -> Option<u32> {
    if n == 0 {
        return None;
    }
    let target = (n - 1).div_euclid(2);
    let mut seen = 0_u64;
    for (&val, &cnt) in hist {
        seen += cnt;
        if seen > target {
            return Some(val);
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use tralala_core::genotype::RawReadRecord;

    #[test]
    fn stream_read_stats_matches_provenance_read_stats_exactly() {
        let rec = |len: usize, flag: u16, tlen: i32| RawReadRecord {
            seq: vec![b'A'; len],
            qual: vec![30; len],
            flag,
            tlen,
            ..RawReadRecord::default()
        };
        let bags = vec![
            ReadBag::from(vec![rec(100, 1, 300), rec(150, 1, -300), rec(151, 1, 400)]),
            ReadBag::from(vec![
                rec(150, 1, 350),
                rec(999, 0x101, 1),
                rec(999, 0x401, 1),
            ]),
        ];
        let mut s = StreamReadStats::default();
        s.ingest(&bags[..1]);
        s.ingest(&bags[1..]);
        assert_eq!(s.finish(), crate::provenance::read_stats(&bags));
    }
}
