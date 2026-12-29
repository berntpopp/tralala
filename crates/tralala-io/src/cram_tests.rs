//! Tests of [`super`] against `samtools`-written `CRAM`s (skipped, with a line on `stderr`,
//! without `samtools`).

use std::fmt::Write as _;
use std::path::PathBuf;

use noodles_core::{Position, Region};
use noodles_sam::alignment::RecordBuf;

use super::*;
use crate::test_support::{samtools, samtools_ready};

const CONTIG_LEN: usize = 300_000;

/// Two-contig indexed `CRAM` with 50 bp reads every 97 bp, some spanning a 30 bp deletion.
/// `None` without `samtools`.
fn write_two_contig_cram(
    dir: &Path,
    view_opts: &[&str],
) -> std::io::Result<Option<(PathBuf, PathBuf)>> {
    if !samtools_ready("a CRAM reader test")? {
        return Ok(None);
    }
    std::fs::create_dir_all(dir)?;
    let (fa, sam, cram) = (dir.join("r.fa"), dir.join("r.sam"), dir.join("r.cram"));
    let mut fa_txt = String::new();
    let mut sam_txt = String::from("@HD\tVN:1.6\tSO:coordinate\n");
    let mut x = 0x2545_f491_u64;
    let names = ["c1", "c2"];
    let seqs: Vec<Vec<u8>> = names
        .iter()
        .map(|_| {
            (0..CONTIG_LEN)
                .map(|_| {
                    x ^= x << 13;
                    x ^= x >> 7;
                    x ^= x << 17;
                    b"ACGT"[usize::try_from(x % 4).unwrap_or(0)]
                })
                .collect()
        })
        .collect();
    for (n, s) in names.iter().zip(&seqs) {
        let _ = writeln!(fa_txt, ">{n}\n{}", String::from_utf8_lossy(s));
        let _ = writeln!(sam_txt, "@SQ\tSN:{n}\tLN:{CONTIG_LEN}");
    }
    for (n, s) in names.iter().zip(&seqs) {
        for (i, p0) in (100..CONTIG_LEN - 200).step_by(97).enumerate() {
            let (cigar, read) = if i % 5 == 0 {
                (
                    "25M30D25M",
                    [&s[p0..p0 + 25], &s[p0 + 55..p0 + 80]].concat(),
                )
            } else {
                ("50M", s[p0..p0 + 50].to_vec())
            };
            let r = String::from_utf8_lossy(&read).into_owned();
            // Odd reads carry varied qualities and a tag, so every field round-trips.
            let (q, tag) = if i % 2 == 1 {
                (quals(read.len(), i), "\tNM:i:1")
            } else {
                ("*".to_owned(), "")
            };
            let _ = writeln!(
                sam_txt,
                "{n}_{i}\t0\t{n}\t{}\t60\t{cigar}\t*\t0\t0\t{r}\t{q}{tag}",
                p0 + 1
            );
        }
    }
    // An unplaced tail after the placed records.
    for i in 0..UNPLACED {
        let r = String::from_utf8_lossy(&seqs[0][i * 50..i * 50 + 40]).into_owned();
        let q = quals(40, i);
        let _ = writeln!(sam_txt, "u_{i}\t4\t*\t0\t0\t*\t*\t0\t0\t{r}\t{q}");
    }
    std::fs::write(&fa, fa_txt)?;
    std::fs::write(&sam, sam_txt)?;
    samtools_index_cram((&fa, &sam, &cram), view_opts)?;
    Ok(Some((cram, fa)))
}

/// `faidx` the `FASTA`, write the `SAM` as an indexed `CRAM` (`view_opts` added to `view`).
fn samtools_index_cram(
    (fa, sam, cram): (&Path, &Path, &Path),
    view_opts: &[&str],
) -> std::io::Result<()> {
    samtools(&["faidx".as_ref(), fa.as_os_str()])?;
    let mut output = std::ffi::OsString::from("--output=");
    output.push(cram);
    let mut args: Vec<&std::ffi::OsStr> = vec!["view".as_ref(), "-C".as_ref(), "-T".as_ref()];
    args.extend([fa.as_os_str(), &output]);
    args.extend(view_opts.iter().map(std::ffi::OsStr::new));
    args.push(sam.as_os_str());
    samtools(&args)?;
    samtools(&["index".as_ref(), cram.as_os_str()])
}

const UNPLACED: usize = 30;

/// `len` Phred+33 qualities varying with `i` and position.
fn quals(len: usize, i: usize) -> String {
    (0..len)
        .map(|j| char::from(b'#' + u8::try_from((i * 7 + j * 3) % 39).unwrap_or(0)))
        .collect()
}

/// The pre-`ws-5z` path: an owned `RecordBuf`, re-encoded as `BAM` and parsed.
fn via_record_buf(header: &sam::Header, rec: &RecordBuf) -> Result<BamRecord, IoError> {
    let mut w = noodles_bam::io::Writer::from(Vec::new());
    w.write_alignment_record(header, rec)?;
    bam_from_body(w.get_ref().get(4..).unwrap_or_default())
}

#[test]
fn direct_bam_encoding_matches_the_record_buf_path() -> TestResult {
    let dir = std::env::temp_dir().join(format!("tralala_cram_direct_{}", std::process::id()));
    let Some((cram, fa)) = write_two_contig_cram(&dir, &["--output-fmt", "cram,version=3.0"])?
    else {
        return Ok(()); // samtools unavailable
    };
    let mut rdr = CramIndexedReader::open(&cram, &fa)?;
    // 3.0 (rANS 4x8) decodes with our codecs too.
    assert_eq!(cram_version(&cram)?, (3, 0));
    assert!(rdr.own_codecs);
    let whole = u64::try_from(CONTIG_LEN)?;
    let mut ours = rdr.fetch_intervals_by_id(1, &[(0, whole)])?;
    let header = rdr.sam_header.clone();
    let region = Region::new("c2", ..);
    let theirs = rdr
        .inner
        .query(&header, &rdr.shared.index.crai, &region)?
        .records();
    let theirs: Vec<BamRecord> = theirs
        .map(|r| via_record_buf(&header, &r?))
        .collect::<Result<_, IoError>>()?;
    assert!(ours.len() > 3_000);
    // An untagged record's `NM` is counted from the reference (checked in `cram_lazy_tests`).
    for (o, t) in ours.iter_mut().zip(&theirs) {
        if t.nm.is_none() && !o.is_unmapped() {
            assert!(o.nm.is_some(), "{}", String::from_utf8_lossy(&o.qname));
            o.nm = None;
        }
    }
    assert_eq!(ours, theirs);
    let mut unplaced = Vec::new();
    let n = rdr.for_each_unplaced(|r| {
        unplaced.push(r.clone());
        Ok(())
    })?;
    let theirs: Vec<BamRecord> = rdr
        .inner
        .query_unmapped(&header, &rdr.shared.index.crai)?
        .map(|r| via_record_buf(&header, &r?))
        .collect::<Result<_, IoError>>()?;
    assert_eq!((n, unplaced.len()), (u64::try_from(UNPLACED)?, UNPLACED));
    assert_eq!(unplaced, theirs);
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

fn to_position(one_based: u64) -> Option<Position> {
    usize::try_from(one_based).ok().and_then(Position::new)
}

fn names(recs: &[BamRecord]) -> Vec<Vec<u8>> {
    recs.iter().map(|r| r.qname.clone()).collect()
}

/// Names of the records of `noodles`' own query of `region`, in its order.
fn queried_names(rdr: &mut CramIndexedReader, region: &Region) -> Result<Vec<Vec<u8>>, IoError> {
    let index = Arc::clone(&rdr.shared.index);
    let query = rdr.inner.query(&rdr.sam_header, &index.crai, region)?;
    let recs = query.records();
    recs.map(|r| Ok(via_record_buf(&rdr.sam_header, &r?)?.qname))
        .collect()
}

#[test]
fn one_pass_fetch_matches_per_interval_queries_and_decodes_each_container_once() -> TestResult {
    let dir = std::env::temp_dir().join(format!("tralala_cram_unit_{}", std::process::id()));
    let Some((cram, fa)) = write_two_contig_cram(&dir, &[])? else {
        return Ok(()); // samtools unavailable
    };
    let start = crate::io_stats::thread_counts();
    let mut rdr = CramIndexedReader::open(&cram, &fa)?;
    // Two contigs do not fit, so entering the second evicts the first (idle by then).
    rdr.shared.reference.budget_bp = 400_000;
    // Every interval lies in c1's single container, which is decoded once. One interval
    // ends inside a deletion; (1_217, ..) starts right after read c1_11's last base and
    // (.., 1_265) ends on read c1_12's first base (off-by-one guards).
    let ivs = [
        (1_000, 1_100),
        (1_217, 1_230),
        (1_250, 1_265),
        (5_000, 5_050),
        (105_000, 105_400),
    ];
    let together = rdr.fetch_intervals_by_id(0, &ivs)?;
    let after_c1 = crate::io_stats::thread_counts();
    assert_eq!(after_c1[1] - start[1], 1, "containers decoded");
    // Reference: the pre-coalescing path, one raw noodles query per exact interval.
    let mut separate: Vec<Vec<u8>> = Vec::new();
    for (s0, e) in ivs {
        let (Some(lo), Some(hi)) = (to_position(s0 + 1), to_position(e)) else {
            continue;
        };
        let region = Region::new("c1", lo..=hi);
        for qname in queried_names(&mut rdr, &region)? {
            if !separate.contains(&qname) {
                separate.push(qname);
            }
        }
    }
    assert!(together.len() >= 6, "{}", together.len());
    assert!(!separate.contains(&b"c1_11".to_vec()));
    assert_eq!(names(&together), separate);
    assert_eq!(rdr.shared.reference.resident_ids(), [0]);
    let before = crate::io_stats::thread_counts();
    let c2 = rdr.fetch_intervals_by_id(1, &[(2_000, 2_100)])?;
    // The fetch is charged as on the `BAM` path: this thread's exact deltas, so parallel
    // tests charging the process-wide counters (or switching their source) cannot interfere.
    let after = crate::io_stats::thread_counts();
    let d: Vec<u64> = after.iter().zip(before).map(|(a, b)| a - b).collect();
    let n = u64::try_from(c2.len())?;
    assert_eq!((d[0], d[1], d[4]), (1, 1, n), "{d:?}");
    // The whole small file is one buffered read or two, header included.
    let reads = (after[2] - start[2], after[3] - start[3]);
    assert!(reads.0 <= 3 && reads.1 > 0, "{reads:?}");
    assert!(c2.iter().all(|r| r.ref_id == 1) && !c2.is_empty());
    assert_eq!(rdr.shared.reference.resident_ids(), [1]);
    // A sibling takes the boundary container the first reader published, decoding nothing.
    let mut sib = rdr.siblings().open()?;
    let before = crate::io_stats::thread_counts();
    let again = sib.fetch_intervals_by_id(1, &[(2_050, 2_100)])?;
    assert_eq!(crate::io_stats::thread_counts()[1], before[1], "decoded");
    assert!(names(&c2).ends_with(&names(&again)) && !again.is_empty());
    // Uniform depth: a 2 kb window gets about 2 kb / 300 kb of the contig's slice bytes.
    let (all, win) = (
        rdr.estimate_bytes(0, (0, 300_000)),
        rdr.estimate_bytes(0, (1_000, 3_000)),
    );
    assert!(
        all > 100.0 && (50.0..300.0).contains(&(all / win)),
        "{all} {win}"
    );
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

/// Sweep plan: one fetch over sorted windows (several sharing a container) hands each window
/// exactly the records its own fetch returns, decodes each container once, and a far seek
/// reads that container run's bytes, not a whole read buffer.
#[test]
fn merged_fetch_gives_each_window_its_own_records_and_reads_only_its_containers() -> TestResult {
    let dir = std::env::temp_dir().join(format!("tralala_cram_plan_{}", std::process::id()));
    let opts = ["--output-fmt", "cram,version=3.1,seqs_per_slice=100"];
    let Some((cram, fa)) = write_two_contig_cram(&dir, &opts)? else {
        return Ok(()); // samtools unavailable
    };
    let wins = [
        (1_000, 1_100),
        (1_150, 1_400),
        (2_000, 2_050),
        (150_000, 150_300),
    ];
    let mut rdr = CramIndexedReader::open(&cram, &fa)?;
    assert!(rdr.own_codecs, "3.1 decodes with our codecs");
    let offsets = container_offsets(&rdr.shared.index.crai, 0, &wins);
    assert!(
        offsets.len() >= 2 && offsets.len() < wins.len(),
        "{offsets:?}"
    );
    let before = crate::io_stats::thread_counts();
    let merged = rdr.fetch_intervals_by_id(0, &wins)?;
    let after = crate::io_stats::thread_counts();
    assert_eq!(
        after[1] - before[1],
        u64::try_from(offsets.len())?,
        "containers decoded"
    );
    let size = |o: &u64| run_ends(&rdr.shared.index.starts, &[*o])[0].map_or(u64::MAX, |e| e - o);
    let needed: u64 = offsets.iter().map(size).sum();
    assert!(
        after[3] - before[3] <= needed,
        "{} > {needed}",
        after[3] - before[3]
    );
    for w in wins {
        let mut own = CramIndexedReader::open(&cram, &fa)?;
        let alone = own.fetch_intervals_by_id(0, &[w])?;
        let handed: Vec<BamRecord> = merged
            .iter()
            .filter(|r| u64::try_from(r.pos0).is_ok_and(|p| p < w.1) && r.reference_end0() > w.0)
            .cloned()
            .collect();
        assert_ne!(alone.len(), 0);
        assert_eq!(handed, alone, "{w:?}");
    }
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

type TestResult = Result<(), Box<dyn std::error::Error>>;

#[test]
fn a_failed_fetch_releases_its_contig() -> TestResult {
    let dir = std::env::temp_dir().join(format!("tralala_cram_fail_{}", std::process::id()));
    let Some((cram, fa)) = write_two_contig_cram(&dir, &[])? else {
        return Ok(()); // samtools unavailable
    };
    let mut rdr = CramIndexedReader::open(&cram, &fa)?;
    // Other bases, same layout: the contig loads, then the slice `MD5` check fails.
    let text = std::fs::read(&fa)?;
    let mut in_name = false;
    let swapped: Vec<u8> = text
        .iter()
        .map(|&b| {
            in_name = (in_name || b == b'>') && b != b'\n';
            match b {
                b'A' | b'C' | b'G' | b'T' if !in_name => b'A',
                _ => b,
            }
        })
        .collect();
    std::fs::write(&fa, swapped)?;
    // Contig 1 idle and older: the failed fetch's release drops it (budget 0), keeps contig 0.
    rdr.shared.reference.budget_bp = 0;
    drop((
        rdr.shared.reference.enter(0, 1),
        rdr.shared.reference.enter(1, 1),
    ));
    assert!(rdr.fetch_intervals_by_id(0, &[(1_000, 1_100)]).is_err());
    assert!(rdr.current.is_none());
    assert_eq!(rdr.shared.reference.resident_ids(), [0]);
    // Idle, so clearing drops it.
    rdr.shared.reference.clear();
    assert_eq!(rdr.shared.reference.resident_ids(), Vec::<usize>::new());
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}
