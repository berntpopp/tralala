//! Run provenance for `call --json` and `tralala report`: `UTC` clock (honouring
//! `SOURCE_DATE_EPOCH`), streamed `SHA-256` file digests and the per-input records.

use std::ffi::OsStr;
use std::fs::{self, File};
use std::io::{self, Read};
use std::path::Path;
use std::time::{SystemTime, UNIX_EPOCH};

use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

use tralala_core::genotype::{AssayMode, LocusCall, ReadBag, TechMode};
use tralala_core::num::usize_to_f64;
use tralala_io::harvest::HarvestedDataset;
use tralala_io::input_check::index_of;

use crate::catalog::SourceFile;
use crate::cli::CallArgs;
use crate::headers::ReadsFile;

/// Read size of the streamed file digest.
const HASH_CHUNK_BYTES: usize = 1 << 20;

/// The `provenance` object of `call --json`.
#[derive(Debug, Default, Serialize, Deserialize)]
#[serde(default)]
pub(crate) struct Provenance {
    pub(crate) tralala_version: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(crate) git_commit: Option<String>,
    /// The invocation, each word quoted for a `POSIX` shell where it needs it.
    pub(crate) command_line: String,
    /// The `--build` key the packs were read on, given or default (`None`: a run without packs).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(crate) build: Option<String>,
    /// The reference's build by its chromosome 1 length (`hg38`, `hg19`, `t2t`).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(crate) reference_build: Option<String>,
    /// IDs of the pack loci whose repeat the reference does not hold: calls there are not reliable.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub(crate) reference_mismatch: Vec<String>,
    /// Read type the calls used (`sr`, `hifi`, `ont`, `clr`); `None` when not one for all loci.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(crate) tech: Option<String>,
    /// How `tech` was decided: `user` (`--tech`), `header` or `reads`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(crate) tech_source: Option<String>,
    /// `--assay` as used; `auto` is detected per locus.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(crate) assay: Option<String>,
    pub(crate) run_start: String,
    pub(crate) run_end: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(crate) time_source: Option<String>,
    pub(crate) sample: String,
    /// Where `sample` comes from: `user` (`-s`) or `reads` (`@RG SM`, else the file name).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(crate) sample_source: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(crate) read_group_sm: Option<String>,
    /// Every `@RG SM` of the inputs, when that is not `read_group_sm` alone.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub(crate) read_group_samples: Vec<String>,
    /// Read lengths and insert size of the harvested reads ([`read_stats`]).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(crate) reads: Option<ReadStats>,
    pub(crate) inputs: Vec<InputFile>,
    /// Long reads mostly without `HP` tags: the advice also logged (`haplotags`, #106).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(crate) haplotags: Option<String>,
    /// Digest over the sorted `<pack id>\t<sha256>\n` lines of every pack used.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(crate) packs_sha256: Option<String>,
}

/// Read statistics of the harvested reads: primary, not duplicate, not QC-failed.
#[derive(Debug, Default, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub(crate) struct ReadStats {
    pub(crate) read_length_median: u32,
    /// Mean read length, bp, to one decimal.
    pub(crate) read_length_mean: f64,
    /// Median `TLEN` of paired templates, when most reads are paired.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(crate) insert_size_median: Option<u32>,
}

/// [`ReadStats`] over the reads harvested for every locus (in memory: no new pass over the
/// input). A read held for two loci counts twice. `None` without reads.
pub(crate) fn read_stats(bags: &[ReadBag]) -> Option<ReadStats> {
    // Secondary, QC-fail, duplicate, supplementary.
    const SKIP: u16 = 0x100 | 0x200 | 0x400 | 0x800;
    let mut lens = Vec::new();
    let (mut paired, mut inserts) = (0_usize, Vec::new());
    for (flag, len, tlen) in bags.iter().flat_map(ReadBag::shapes) {
        if flag & SKIP != 0 || len == 0 {
            continue;
        }
        lens.push(len);
        if flag & 0x1 != 0 {
            paired += 1;
            if tlen > 0 {
                inserts.push(tlen.unsigned_abs());
            }
        }
    }
    let total: usize = lens.iter().sum();
    let n = lens.len();
    let median_len = median(&mut lens)?;
    let mean = usize_to_f64(total) / usize_to_f64(n);
    let insert = (paired * 2 >= n).then(|| median(&mut inserts)).flatten();
    Some(ReadStats {
        read_length_median: u32::try_from(median_len).unwrap_or(u32::MAX),
        read_length_mean: (mean * 10.0).round() / 10.0,
        insert_size_median: insert,
    })
}

/// The lower middle value, `None` when empty.
fn median<T: Ord + Copy>(v: &mut [T]) -> Option<T> {
    v.sort_unstable();
    v.get(v.len().saturating_sub(1).div_euclid(2)).copied()
}

/// One input file: `role` is `reads`, `reads_index`, `reference_fai`, `pack`, `model_params`
/// or `catalog`.
#[derive(Debug, Default, Serialize, Deserialize)]
#[serde(default)]
pub(crate) struct InputFile {
    pub(crate) role: String,
    pub(crate) path: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(crate) id: Option<String>,
    pub(crate) size_bytes: u64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(crate) mtime: Option<String>,
    /// `SHA-256` of the `SAM` header text (reads only).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(crate) header_sha256: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(crate) sha256: Option<String>,
}

/// `(seconds since the epoch, true when taken from SOURCE_DATE_EPOCH)`.
pub(crate) fn clock() -> Result<(u64, bool), String> {
    clock_from(
        std::env::var_os("SOURCE_DATE_EPOCH").as_deref(),
        SystemTime::now(),
    )
}

fn clock_from(sde: Option<&OsStr>, now: SystemTime) -> Result<(u64, bool), String> {
    if let Some(v) = sde {
        let s = v.to_string_lossy();
        let secs = s
            .trim()
            .parse()
            .map_err(|_| format!("invalid SOURCE_DATE_EPOCH '{s}': want whole seconds"))?;
        return Ok((secs, true));
    }
    let d = now.duration_since(UNIX_EPOCH).unwrap_or_default();
    Ok((d.as_secs(), false))
}

/// `secs` since the epoch as `UTC` `YYYY-MM-DDTHH:MM:SSZ` (proleptic Gregorian).
pub(crate) fn utc_iso(secs: u64) -> String {
    let (days, tod) = (secs.div_euclid(86_400), secs.rem_euclid(86_400));
    // Hinnant's civil_from_days, shifted so eras start on 0000-03-01.
    let z = days + 719_468;
    let (era, doe) = (z.div_euclid(146_097), z.rem_euclid(146_097));
    let yoe = (doe - doe.div_euclid(1_460) + doe.div_euclid(36_524) - doe.div_euclid(146_096))
        .div_euclid(365);
    let doy = doe - (365 * yoe + yoe.div_euclid(4) - yoe.div_euclid(100));
    let mp = (5 * doy + 2).div_euclid(153);
    let day = doy - (153 * mp + 2).div_euclid(5) + 1;
    let month = if mp < 10 { mp + 3 } else { mp - 9 };
    let year = yoe + era * 400 + u64::from(month <= 2);
    format!(
        "{year:04}-{month:02}-{day:02}T{:02}:{:02}:{:02}Z",
        tod.div_euclid(3_600),
        tod.rem_euclid(3_600).div_euclid(60),
        tod.rem_euclid(60)
    )
}

fn hex(bytes: &[u8]) -> String {
    use std::fmt::Write as _;
    bytes.iter().fold(String::with_capacity(64), |mut s, b| {
        let _ = write!(s, "{b:02x}");
        s
    })
}

/// Lower-case hex `SHA-256` of `bytes`.
pub(crate) fn sha256_hex(bytes: &[u8]) -> String {
    hex(&Sha256::digest(bytes))
}

/// Lower-case hex `SHA-256` of `r`, read `chunk` bytes at a time (never whole into memory).
fn sha256_reader<R: Read>(mut r: R, chunk: usize) -> io::Result<String> {
    let mut h = Sha256::new();
    let mut buf = vec![0_u8; chunk.max(1)];
    loop {
        let n = r.read(&mut buf)?;
        if n == 0 {
            return Ok(hex(&h.finalize()));
        }
        h.update(&buf[..n]);
    }
}

/// Streamed `SHA-256` of the file at `path`.
pub(crate) fn sha256_file(path: &Path) -> Result<String, String> {
    File::open(path)
        .and_then(|f| sha256_reader(f, HASH_CHUNK_BYTES))
        .map_err(|e| format!("failed hashing '{}': {e}", path.display()))
}

/// Order-independent digest of `(pack id, sha256)` pairs.
pub(crate) fn packs_digest(packs: &[(String, String)]) -> String {
    let mut lines: Vec<String> = packs.iter().map(|(i, h)| format!("{i}\t{h}\n")).collect();
    lines.sort_unstable();
    sha256_hex(lines.concat().as_bytes())
}

/// A small text input recorded from the `text` that was read.
pub(crate) fn text_input(role: &str, path: &Path, text: &str) -> InputFile {
    InputFile {
        role: role.to_owned(),
        path: path.display().to_string(),
        size_bytes: text.len() as u64,
        sha256: Some(sha256_hex(text.as_bytes())),
        ..InputFile::default()
    }
}

/// Size, and with `full` the `SHA-256`, of an input file; `mtime` only with `with_mtime`.
pub(crate) fn input_file(
    role: &str,
    path: &Path,
    full: bool,
    with_mtime: bool,
) -> Result<InputFile, String> {
    let meta =
        fs::metadata(path).map_err(|e| format!("failed reading '{}': {e}", path.display()))?;
    let mtime = meta
        .modified()
        .ok()
        .and_then(|t| t.duration_since(UNIX_EPOCH).ok())
        .map(|d| utc_iso(d.as_secs()));
    Ok(InputFile {
        role: role.to_owned(),
        path: path.display().to_string(),
        size_bytes: meta.len(),
        mtime: mtime.filter(|_| with_mtime),
        sha256: full.then(|| sha256_file(path)).transpose()?,
        ..InputFile::default()
    })
}

/// What a run reads, known before the harvest.
#[derive(Debug)]
pub(crate) struct RunSources<'a> {
    pub(crate) catalog: &'a [SourceFile],
    pub(crate) reads: &'a [ReadsFile],
    pub(crate) reference_build: Option<&'static str>,
    /// [`Provenance::reference_mismatch`].
    pub(crate) reference_mismatch: &'a [String],
}

/// The `provenance` object of a `call` that started at `start` (seconds since the epoch), with
/// every input recorded before the harvest: an input edited during a long run keeps the digest of
/// what was read, and a pipe is never opened twice. [`Provenance::finish`] adds the rest. `None`
/// without `--json`, the only output that carries it (and so nothing is hashed).
pub(crate) fn begin(
    args: &CallArgs,
    start: u64,
    src: &RunSources<'_>,
    model_params: Option<InputFile>,
) -> Result<Option<Provenance>, String> {
    if args.json_out.is_none() {
        return Ok(None);
    }
    let mut inputs = reads_inputs(args, src.reads)?;
    let mut fai = args.reference.as_os_str().to_os_string();
    fai.push(".fai");
    inputs.push(input_file("reference_fai", Path::new(&fai), true, false)?);
    let record = |f: &SourceFile| InputFile {
        role: f.role.to_owned(),
        path: f.path.display().to_string(),
        id: f.id.clone(),
        size_bytes: f.size_bytes,
        sha256: Some(f.sha256.clone()),
        ..InputFile::default()
    };
    let (packs, catalogs): (Vec<_>, Vec<_>) = src.catalog.iter().partition(|f| f.role == "pack");
    let digests: Vec<(String, String)> = (packs.iter())
        .map(|f| (f.id.clone().unwrap_or_default(), f.sha256.clone()))
        .collect();
    inputs.extend(packs.into_iter().map(record));
    inputs.extend(model_params);
    inputs.extend(catalogs.into_iter().map(record));
    Ok(Some(Provenance {
        tralala_version: tralala_core::VERSION.to_owned(),
        // Set by build.rs inside a git checkout; ends in `-dirty` when the sources differ from it.
        git_commit: option_env!("TRALALA_GIT_COMMIT").map(str::to_owned),
        command_line: args.command_line.clone(),
        build: (!digests.is_empty()).then(|| args.build.clone()),
        reference_build: src.reference_build.map(str::to_owned),
        reference_mismatch: src.reference_mismatch.to_vec(),
        assay: Some(assay_label(args.assay).to_owned()),
        sample_source: Some(
            if args.sample.is_some() {
                "user"
            } else {
                "reads"
            }
            .to_owned(),
        ),
        run_start: utc_iso(start),
        read_group_sm: (src.reads.first())
            .and_then(|r| r.header.as_ref()?.sample_name().map(str::to_owned)),
        read_group_samples: (src.reads.iter())
            .filter_map(|r| r.header.as_ref())
            .flat_map(|h| h.sample_names().to_vec())
            .collect(),
        inputs,
        packs_sha256: (!digests.is_empty()).then(|| packs_digest(&digests)),
        ..Provenance::default()
    }))
}

impl Provenance {
    /// Adds what only the finished run knows: the sample, read statistics, read type and end.
    pub(crate) fn finish(
        &mut self,
        sample: &str,
        ds: &HarvestedDataset,
        (given, effective): (TechMode, TechMode),
        calls: &[LocusCall],
    ) -> Result<(), String> {
        let (end, from_sde) = clock()?;
        self.run_end = utc_iso(end);
        self.time_source = from_sde.then(|| "SOURCE_DATE_EPOCH".to_owned());
        sample.clone_into(&mut self.sample);
        self.reads = read_stats(&ds.locus_reads);
        self.set_samples(&ds.header_samples);
        let (tech, source) = if given != TechMode::Auto {
            (Some(given), "user")
        } else if effective != TechMode::Auto {
            (Some(effective), "header")
        } else {
            (common_tech(calls), "reads")
        };
        self.tech = tech.and_then(tech_label).map(str::to_owned);
        self.tech_source = self.tech.is_some().then(|| source.to_owned());
        Ok(())
    }
}

impl Provenance {
    /// Adds the names of the `harvested` header (a pipe's is not read before) to those of the
    /// files: each once, and none when `read_group_sm` says it all.
    fn set_samples(&mut self, harvested: &[String]) {
        let names = &mut self.read_group_samples;
        names.extend_from_slice(harvested);
        names.sort_unstable();
        names.dedup();
        if names.as_slice() == self.read_group_sm.as_slice() {
            names.clear();
        }
    }
}

/// The read type of every call with alleles, when they agree.
fn common_tech(calls: &[LocusCall]) -> Option<TechMode> {
    let mut called = calls.iter().filter(|c| !c.alleles.is_empty());
    let first = called.next()?.read_tech;
    called.all(|c| c.read_tech == first).then_some(first)
}

/// The `--tech` value of a resolved read type.
const fn tech_label(tech: TechMode) -> Option<&'static str> {
    match tech {
        TechMode::Auto => None,
        TechMode::ShortRead => Some("sr"),
        TechMode::HiFi => Some("hifi"),
        TechMode::Ont => Some("ont"),
        TechMode::Clr => Some("clr"),
    }
}

const fn assay_label(assay: AssayMode) -> &'static str {
    match assay {
        AssayMode::Auto => "auto",
        AssayMode::Wgs => "wgs",
        AssayMode::Amplicon => "amplicon",
        AssayMode::Capture => "capture",
        AssayMode::Cas9 => "cas9",
    }
}

/// The reads (`BAM`/`CRAM` with header digest and index, or `FASTQ`; stdin has no file). A pipe
/// has neither header digest nor `--hash-inputs` digest: both would read it a second time.
fn reads_inputs(args: &CallArgs, reads: &[ReadsFile]) -> Result<Vec<InputFile>, String> {
    let file = |path: &Path| {
        let full = args.hash_inputs && path.is_file();
        input_file("reads", path, full, true)
    };
    let mut inputs = Vec::new();
    for fq in [&args.fastq, &args.fastq2].into_iter().flatten() {
        inputs.push(file(fq)?);
    }
    for r in reads.iter().filter(|r| r.path.as_os_str() != "-") {
        // A file that is missing or unreadable is the harvest's error to report.
        let Ok(rec) = file(&r.path) else { continue };
        inputs.push(InputFile {
            header_sha256: (r.header.as_ref()).map(|h| sha256_hex(h.sam_text().as_bytes())),
            ..rec
        });
        if let Some(idx) = index_of(&r.path) {
            inputs.push(input_file("reads_index", &idx, true, false)?);
        }
    }
    Ok(inputs)
}

/// `words` as one line a `POSIX` shell reads back as the same words.
pub(crate) fn shell_line<'a>(words: impl IntoIterator<Item = std::borrow::Cow<'a, str>>) -> String {
    let safe = |c: char| c.is_ascii_alphanumeric() || "-_./=:,+@%".contains(c);
    let quoted = words.into_iter().map(|w| {
        if !w.is_empty() && w.chars().all(safe) {
            w.into_owned()
        } else {
            format!("'{}'", w.replace('\'', "'\\''"))
        }
    });
    quoted.collect::<Vec<_>>().join(" ")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn utc_iso_formats_known_epochs_including_leap_days() {
        assert_eq!(utc_iso(0), "1970-01-01T00:00:00Z");
        assert_eq!(utc_iso(951_782_400), "2000-02-29T00:00:00Z");
        assert_eq!(utc_iso(1_700_000_000), "2023-11-14T22:13:20Z");
        assert_eq!(utc_iso(1_709_208_000), "2024-02-29T12:00:00Z");
        assert_eq!(utc_iso(4_107_542_400), "2100-03-01T00:00:00Z");
        assert_eq!(utc_iso(1_798_761_599), "2026-12-31T23:59:59Z");
    }

    #[test]
    fn source_date_epoch_wins_and_must_be_whole_seconds() {
        let now = UNIX_EPOCH + std::time::Duration::from_secs(42);
        assert_eq!(clock_from(None, now), Ok((42, false)));
        assert_eq!(
            clock_from(Some(OsStr::new("1700000000")), now),
            Ok((1_700_000_000, true))
        );
        assert!(clock_from(Some(OsStr::new("yesterday")), now).is_err());
    }

    const ABC: &str = "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad";

    #[test]
    fn file_digest_matches_the_known_sha256_and_streams_in_chunks() -> Result<(), String> {
        let dir = std::env::temp_dir().join(format!("tralala_prov_{}", std::process::id()));
        fs::create_dir_all(&dir).map_err(|e| e.to_string())?;
        let f = dir.join("abc.txt");
        fs::write(&f, "abc").map_err(|e| e.to_string())?;
        assert_eq!(sha256_file(&f)?, ABC);
        let two_bytes = sha256_reader(File::open(&f).map_err(|e| e.to_string())?, 2);
        assert_eq!(two_bytes.map_err(|e| e.to_string())?, ABC);
        let rec = input_file("catalog", &f, true, false)?;
        assert_eq!((rec.size_bytes, rec.sha256.as_deref()), (3, Some(ABC)));
        assert_eq!(input_file("catalog", &f, false, false)?.sha256, None);
        let _ = fs::remove_dir_all(&dir);
        Ok(())
    }

    #[test]
    fn read_stats_give_the_length_median_and_mean_and_the_paired_insert_median() {
        use tralala_core::genotype::{RawReadRecord, ReadBag};
        let rec = |len: usize, flag: u16, tlen: i32| RawReadRecord {
            seq: vec![b'A'; len],
            qual: vec![30; len],
            flag,
            tlen,
            ..RawReadRecord::default()
        };
        let a = ReadBag::from(vec![
            rec(100, 0x1, 300),
            rec(150, 0x1, -300),
            rec(151, 0x1, 400),
        ]);
        let b = ReadBag::from(vec![
            rec(150, 0x1, 350),
            rec(999, 0x101, 1),
            rec(999, 0x401, 1),
            rec(999, 0x801, 1),
        ]);
        let s = read_stats(&[a, b]).unwrap();
        assert_eq!(
            (s.read_length_median, s.insert_size_median),
            (150, Some(350))
        );
        assert!(
            (s.read_length_mean - 137.8).abs() < 1e-9,
            "{}",
            s.read_length_mean
        );
        let long = ReadBag::from(vec![rec(9000, 0, 0), rec(11000, 0, 0)]);
        let s = read_stats(&[long]).unwrap();
        assert_eq!((s.read_length_median, s.insert_size_median), (9000, None));
        assert!(read_stats(&[ReadBag::default()]).is_none());
    }

    #[test]
    fn pack_digest_is_order_independent() {
        let a = ("A".to_owned(), "11".to_owned());
        let b = ("B".to_owned(), "22".to_owned());
        let d = packs_digest(&[a.clone(), b.clone()]);
        assert_eq!(d, packs_digest(&[b, a.clone()]));
        assert_eq!(d, sha256_hex(b"A\t11\nB\t22\n"));
        assert_ne!(d, packs_digest(&[a]));
    }
}
