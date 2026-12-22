//! Run provenance for `call --json` and `tralala report`: `UTC` clock (honouring
//! `SOURCE_DATE_EPOCH`), streamed `SHA-256` file digests and the per-input records.

use std::ffi::OsStr;
use std::fs::{self, File};
use std::io::{self, Read};
use std::path::{Path, PathBuf};
use std::time::{SystemTime, UNIX_EPOCH};

use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

use tralala_core::genotype::ReadBag;
use tralala_core::num::usize_to_f64;

use crate::cli::CallArgs;

/// Read size of the streamed file digest.
const HASH_CHUNK_BYTES: usize = 1 << 20;

/// The `provenance` object of `call --json`.
#[derive(Debug, Default, Serialize, Deserialize)]
#[serde(default)]
pub(crate) struct Provenance {
    pub(crate) tralala_version: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(crate) git_commit: Option<String>,
    pub(crate) command_line: String,
    pub(crate) run_start: String,
    pub(crate) run_end: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(crate) time_source: Option<String>,
    pub(crate) sample: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(crate) read_group_sm: Option<String>,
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

/// The first existing index of an alignment file, in the order the readers look for it.
pub(crate) fn alignment_index(reads: &Path) -> Option<PathBuf> {
    let with = |ext: &str| {
        let mut s = reads.as_os_str().to_os_string();
        s.push(ext);
        PathBuf::from(s)
    };
    [
        with(".crai"),
        with(".bai"),
        reads.with_extension("bai"),
        with(".csi"),
        reads.with_extension("csi"),
    ]
    .into_iter()
    .find(|p| p.is_file())
}

/// The `provenance` object of a `call` that started at `start` (seconds since the epoch):
/// `packs` are the `(pack id, pack file)` pairs used, `sample` the output sample name. `None`
/// without `--json`, the only output that carries it (and so nothing is hashed).
pub(crate) fn for_call(
    args: &CallArgs,
    start: u64,
    packs: &[(String, PathBuf)],
    (sample, bags): (&str, &[ReadBag]),
) -> Result<Option<Provenance>, String> {
    if args.json_out.is_none() {
        return Ok(None);
    }
    let (end, from_sde) = clock()?;
    let (mut inputs, read_group_sm) = reads_inputs(args)?;
    let mut fai = args.reference.as_os_str().to_os_string();
    fai.push(".fai");
    inputs.push(input_file("reference_fai", Path::new(&fai), true, false)?);
    let mut digests = Vec::with_capacity(packs.len());
    for (id, path) in packs {
        let rec = InputFile {
            id: Some(id.clone()),
            ..input_file("pack", path, true, false)?
        };
        digests.push((id.clone(), rec.sha256.clone().unwrap_or_default()));
        inputs.push(rec);
    }
    for (role, path) in [
        ("model_params", args.model_params.as_deref()),
        ("catalog", args.catalog.as_deref()),
    ] {
        inputs.extend(path.map(|p| input_file(role, p, true, false)).transpose()?);
    }
    let prov = Provenance {
        tralala_version: tralala_core::VERSION.to_owned(),
        // Set by build.rs inside a git checkout; ends in `-dirty` when the sources differ from it.
        git_commit: option_env!("TRALALA_GIT_COMMIT").map(str::to_owned),
        command_line: args.command_line.clone(),
        run_start: utc_iso(start),
        run_end: utc_iso(end),
        time_source: from_sde.then(|| "SOURCE_DATE_EPOCH".to_owned()),
        sample: sample.to_owned(),
        read_group_sm,
        reads: read_stats(bags),
        inputs,
        packs_sha256: (!digests.is_empty()).then(|| packs_digest(&digests)),
        haplotags: None,
    };
    Ok(Some(prov))
}

/// The reads (`BAM`/`CRAM` with header digest and index, or `FASTQ`; stdin has no file) and
/// the `@RG SM` of the alignment header.
fn reads_inputs(args: &CallArgs) -> Result<(Vec<InputFile>, Option<String>), String> {
    let full = args.hash_inputs;
    let mut inputs = Vec::new();
    let Some(bam) = args.bam.as_deref() else {
        for fq in [args.fastq.as_deref(), args.fastq2.as_deref()]
            .into_iter()
            .flatten()
        {
            inputs.push(input_file("reads", fq, full, true)?);
        }
        return Ok((inputs, None));
    };
    if bam.as_os_str() == "-" {
        return Ok((inputs, None));
    }
    let mut first_sm = None;
    for (i, bam) in crate::run::read_paths(args).iter().enumerate() {
        let (text, sm) = alignment_header(bam, &args.reference)
            .map_err(|e| format!("failed reading header of '{}': {e}", bam.display()))?;
        inputs.push(InputFile {
            header_sha256: Some(sha256_hex(text.as_bytes())),
            ..input_file("reads", bam, full, true)?
        });
        if let Some(idx) = alignment_index(bam) {
            inputs.push(input_file("reads_index", &idx, true, false)?);
        }
        if i == 0 {
            first_sm = sm;
        }
    }
    Ok((inputs, first_sm))
}

/// `(SAM header text, @RG SM)` of a `BAM`, or of a `CRAM` decoded against `reference`.
fn alignment_header(
    path: &Path,
    reference: &Path,
) -> Result<(String, Option<String>), tralala_io::IoError> {
    #[cfg(feature = "cram")]
    if path
        .extension()
        .is_some_and(|e| e.eq_ignore_ascii_case("cram"))
    {
        let r = tralala_io::cram::CramIndexedReader::open(path, reference)?;
        let h = r.header();
        return Ok((h.sam_text().to_owned(), h.sample_name().map(str::to_owned)));
    }
    #[cfg(not(feature = "cram"))]
    let _ = reference;
    let r = tralala_io::bam::BamStreamReader::open(path)?;
    let h = r.header();
    Ok((h.sam_text().to_owned(), h.sample_name().map(str::to_owned)))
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
