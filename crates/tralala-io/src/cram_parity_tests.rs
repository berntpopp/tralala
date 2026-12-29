//! `CRAM` against the `BAM` of the same reads, both written by `samtools`: every field of every
//! record, from the committed fixtures (no `samtools` needed).

use super::*;
use crate::bam::BamIndexedReader;

/// Writes `sam` as an indexed `BAM` without `@PG` lines (they would name local paths).
pub(super) fn write_bam(sam: &Path, bam: &Path) -> TestResult {
    let (sam_s, bam_s) = (sam.to_str().ok_or("path")?, bam.to_str().ok_or("path")?);
    samtools(&["view", "-b", "--no-PG", "-o", bam_s, sam_s])?;
    Ok(samtools(&["index", bam_s])?)
}

/// Gives `cram` the header of `sam`, and an index: `samtools view` adds the reference's local
/// path (`UR`). Not `reheader -i`, which leaves the old header's bytes in the file.
pub(super) fn strip_local_paths(cram: &Path, sam: &Path) -> TestResult {
    let text = std::fs::read_to_string(sam)?;
    let lines: Vec<&str> = text.lines().filter(|l| l.starts_with('@')).collect();
    let header = sam.with_extension("header");
    std::fs::write(&header, lines.join("\n") + "\n")?;
    let (h, c) = (header.to_str().ok_or("path")?, cram.to_str().ok_or("path")?);
    let bytes = crate::test_support::samtools_stdout(&["reheader", "--no-PG", h, c])?;
    std::fs::write(cram, bytes)?;
    std::fs::remove_file(&header)?;
    Ok(samtools(&["index", c])?)
}

/// Rewrites `multi.{fa,bam,cram}`: two contigs in one multi-reference slice.
pub(super) fn write_multi_fixture(dir: &Path) -> TestResult {
    let mut x = 0xdead_beef_cafe_babe_u64;
    let (r1, r2) = (bases(&mut x, 3_000), bases(&mut x, 3_000));
    let (fa, sam) = (dir.join("multi.fa"), dir.join("multi.sam"));
    let (s1, s2) = (String::from_utf8_lossy(&r1), String::from_utf8_lossy(&r2));
    std::fs::write(&fa, format!(">c1\n{s1}\n>c2\n{s2}\n"))?;
    // An unmapped mate placed on the second contig, too.
    let mut text = write_adv_sam(&r1, &r2);
    let (at, unmapped) = (900, String::from_utf8_lossy(&r1[..50]).into_owned());
    let anchor = String::from_utf8_lossy(&r2[at - 1..at + 49]).into_owned();
    let q = "I".repeat(50);
    let _ = writeln!(
        text,
        "um2\t73\tc2\t{at}\t37\t50M\t=\t{at}\t0\t{anchor}\t{q}"
    );
    let _ = writeln!(
        text,
        "um2\t133\tc2\t{at}\t0\t*\t=\t{at}\t0\t{unmapped}\t{q}"
    );
    let _ = writeln!(text, "un\t4\t*\t0\t0\t*\t*\t0\t0\t{unmapped}\t{q}");
    std::fs::write(&sam, text)?;
    let (fa_s, sam_s) = (fa.to_str().ok_or("path")?, sam.to_str().ok_or("path")?);
    let cram = dir.join("multi.cram");
    let cram_s = cram.to_str().ok_or("path")?;
    let fmt = "cram,version=3.0,seqs_per_slice=100,multi_seq_per_slice=1";
    samtools(&["faidx", fa_s])?;
    let args = [
        "view",
        "-C",
        "--no-PG",
        "-T",
        fa_s,
        "--output-fmt",
        fmt,
        "-o",
        cram_s,
        sam_s,
    ];
    samtools(&args)?;
    strip_local_paths(&cram, &sam)?;
    write_bam(&sam, &dir.join("multi.bam"))?;
    Ok(std::fs::remove_file(&sam)?)
}

/// The bases of every contig of `fa`, in file order.
fn contigs_of(fa: &Path) -> std::io::Result<Vec<Vec<u8>>> {
    let text = std::fs::read(fa)?;
    Ok(text
        .split(|&b| b == b'>')
        .skip(1)
        .map(|c| {
            c.split(|&b| b == b'\n')
                .skip(1)
                .flatten()
                .copied()
                .collect()
        })
        .collect())
}

/// `bam`'s record as the `CRAM` gives it: its own virtual offset, a generated name when names
/// were not stored, and `NM` counted against the reference where the read has no tag.
fn as_cram(b: &BamRecord, c: &BamRecord, refs: &[Vec<u8>], names: bool) -> BamRecord {
    let contig = usize::try_from(b.ref_id).ok().and_then(|i| refs.get(i));
    BamRecord {
        virtual_offset: c.virtual_offset,
        qname: if names { &b.qname } else { &c.qname }.clone(),
        nm: b.nm.or_else(|| contig.and_then(|s| b.reference_edits(s))),
        ..b.clone()
    }
}

/// Every record of `cram` (our decoder, and `noodles`) equals `bam`'s; how many were unmapped.
fn assert_same_records(
    (cram, bam, fa): (&Path, &Path, &Path),
    names: bool,
) -> Result<usize, Box<dyn std::error::Error>> {
    let refs = contigs_of(fa)?;
    let mut unmapped = 0;
    for own in [true, false] {
        let mut c = CramIndexedReader::open(cram, fa)?;
        c.own_codecs = own;
        let mut b = BamIndexedReader::open(bam)?;
        for (id, seq) in refs.iter().enumerate() {
            let all = [(0, u64::try_from(seq.len())?)];
            let from_cram = c.fetch_intervals_by_id(id, &all)?;
            let from_bam = b.fetch_intervals_by_id(id, &all)?;
            assert_eq!(from_cram.len(), from_bam.len(), "contig {id}");
            assert!(!from_bam.is_empty(), "contig {id}");
            for (x, y) in from_cram.iter().zip(&from_bam) {
                let q = String::from_utf8_lossy(&y.qname);
                assert_eq!(*x, as_cram(y, x, &refs, names), "own={own} {q}");
                unmapped += usize::from(x.is_unmapped());
            }
        }
        let (mut from_cram, from_bam) = (Vec::new(), b.fetch_unplaced()?);
        c.for_each_unplaced(|r| {
            from_cram.push(r.clone());
            Ok(())
        })?;
        assert_eq!(from_cram.len(), from_bam.len(), "own={own} unplaced");
        for (x, y) in from_cram.iter().zip(&from_bam) {
            assert_eq!(*x, as_cram(y, x, &refs, names), "own={own} unplaced");
        }
    }
    Ok(unmapped)
}

/// Unmapped mates (`MAPQ` 0, as `samtools` decodes a `CRAM`), attached and far mates, embedded
/// and no reference, bzip2 (`noodles`), and an unplaced sweep that hands no placed read.
#[test]
fn every_cram_fixture_gives_the_records_of_its_bam() -> TestResult {
    let dir = fixture_dir();
    let (bam, fa) = (dir.join("reads.bam"), dir.join("r.fa"));
    for (i, (fmt, _)) in VARIANTS.iter().enumerate() {
        let cram = dir.join(format!("v{i}.cram"));
        let names = !fmt.contains("lossy_names");
        let unmapped = assert_same_records((&cram, &bam, &fa), names)?;
        assert_eq!(unmapped, 2 * 56, "{fmt}");
    }
    Ok(())
}

#[test]
fn a_multi_reference_cram_gives_the_records_of_its_bam() -> TestResult {
    let dir = fixture_dir();
    let (cram, bam, fa) = (
        dir.join("multi.cram"),
        dir.join("multi.bam"),
        dir.join("multi.fa"),
    );
    // One unmapped mate per contig, by either decoder.
    assert_eq!(assert_same_records((&cram, &bam, &fa), true)?, 4);
    Ok(())
}

/// `samtools` 1.22.1 writes slices (and single-slice containers) of extent 0 for sparse
/// reference-free slices and `embed_ref=2` with `-T`. Our direct container reader + `cram_lite`
/// decoder reads every slice cleanly with exact BAM parity, while the `noodles` fallback still
/// reports the helpful rewrite hint on span-0 containers it cannot parse.
#[test]
fn a_slice_without_an_extent_decodes_cleanly_and_noodles_fallback_explains() -> TestResult {
    let dir = fixture_dir();
    let mut c = CramIndexedReader::open(&dir.join("no_extent.cram"), &dir.join("r.fa"))?;
    let spans = (c.shared.index.crai.iter()).map(noodles_cram::crai::Record::alignment_span);
    assert_eq!(spans.filter(|&s| s == 0).count(), 5);
    let refs = contigs_of(&dir.join("r.fa"))?;
    let mut b = BamIndexedReader::open(dir.join("reads.bam"))?;
    let mut read = 0;
    for at in (150..30_000).step_by(450) {
        let iv = [(at, at + 60)];
        let want = b.fetch_intervals_by_id(0, &iv)?;
        let got = c.fetch_intervals_by_id(0, &iv)?;
        let light = c.fetch_intervals_lite(0, &iv, &|r| Some(r.clone()), &|_| false)?;
        assert_eq!(got.len(), want.len(), "{at}");
        for (x, y) in got.iter().zip(&want) {
            assert_eq!(*x, as_cram(y, x, &refs, true), "{at}");
        }
        assert_eq!(light.len(), want.len(), "{at}");
        read += want.len();
    }
    assert!(read > 100, "{read}");
    // Forced `noodles` fallback on the single-slice span-0 container still explains the error.
    let mut fallback = CramIndexedReader::open(&dir.join("no_extent.cram"), &dir.join("r.fa"))?;
    fallback.own_codecs = false;
    let err = fallback
        .fetch_intervals_by_id(0, &[(19_200, 19_300)])
        .err()
        .ok_or("expected noodles fallback error on span=0 container")?;
    assert!(
        err.to_string().contains("samtools view -C -T ref.fa"),
        "{err}"
    );
    // The unplaced reads are in a container of their own, a valid one.
    let unplaced = BamIndexedReader::open(dir.join("reads.bam"))?.fetch_unplaced()?;
    let n = c.for_each_unplaced(|_| Ok(()))?;
    assert_eq!((n, n > 0), (u64::try_from(unplaced.len())?, true));
    Ok(())
}

/// Regression (#73): probing `span == 0` containers learns each container's exact max alignment
/// end so downstream queries skip finished upstream containers while never missing a read that
/// extends past the next slice's `alignment_start` or lies in the last slice on the contig.
#[test]
fn span_zero_probing_skips_finished_containers_without_dropping_boundary_reads() -> TestResult {
    let dir = fixture_dir();
    let mut c = CramIndexedReader::open(&dir.join("no_extent.cram"), &dir.join("r.fa"))?;
    let mut b = BamIndexedReader::open(dir.join("reads.bam"))?;
    let refs = contigs_of(&dir.join("r.fa"))?;
    let span0_starts: Vec<(u64, u64)> = c
        .shared
        .index
        .crai
        .iter()
        .filter(|r| r.reference_sequence_id() == Some(0) && r.alignment_span() == 0)
        .filter_map(|r| {
            Some((
                u64::try_from(usize::from(r.alignment_start()?)).ok()?,
                r.offset(),
            ))
        })
        .collect();
    assert!(span0_starts.len() >= 4, "{span0_starts:?}");
    let mut distinct_offs: Vec<u64> = span0_starts.iter().map(|&(_, o)| o).collect();
    distinct_offs.sort_unstable();
    distinct_offs.dedup();
    assert_eq!(distinct_offs.len(), 3, "{distinct_offs:?}");
    let (last_start, last_off) = span0_starts.last().copied().unwrap_or((0, 0));
    // Querying past earlier containers' reads must skip finished upstream containers (only 1 of 3).
    let late_iv = [(last_start + 200, last_start + 500)];
    let want = b.fetch_intervals_by_id(0, &late_iv)?;
    let before = crate::io_stats::thread_counts()[1];
    let got = c.fetch_intervals_by_id(0, &late_iv)?;
    let decoded = crate::io_stats::thread_counts()[1] - before;
    assert_eq!(got.len(), want.len());
    for (x, y) in got.iter().zip(&want) {
        assert_eq!(*x, as_cram(y, x, &refs, true));
    }
    assert_eq!(
        decoded,
        1,
        "expected span==0 probing to decode only the last container, decoded {decoded} of {}",
        distinct_offs.len()
    );
    assert_eq!(c.planned_offsets(0, &late_iv), vec![last_off]);
    // Exact BAM parity across every slice boundary (start-1..start+200) and past the last slice.
    for &(s, _) in &span0_starts {
        let iv = [(s.saturating_sub(50), s + 200)];
        let want = b.fetch_intervals_by_id(0, &iv)?;
        let got = c.fetch_intervals_by_id(0, &iv)?;
        assert_eq!(got.len(), want.len(), "boundary {s}");
        for (x, y) in got.iter().zip(&want) {
            assert_eq!(*x, as_cram(y, x, &refs, true), "boundary {s}");
        }
    }
    Ok(())
}

#[test]
fn read_cram_header_works_without_crai_or_fasta() -> TestResult {
    let dir = std::env::temp_dir().join(format!("tralala_cram_hdr_{}", std::process::id()));
    let _guard = TempDir(dir.clone());
    std::fs::create_dir_all(&dir)?;
    let lone = dir.join("lone.cram");
    std::fs::copy(fixture_dir().join("v0.cram"), &lone)?;
    let hdr = crate::cram::read_cram_header(&lone)?;
    let names: Vec<&str> = hdr.contigs().iter().map(|c| c.name.as_str()).collect();
    assert_eq!(names, ["c1"]);
    Ok(())
}

#[test]
fn for_each_unplaced_lite_upgrades_wanted_and_matches_full_order() -> TestResult {
    let dir = fixture_dir();
    let mut full_r = CramIndexedReader::open(&dir.join("v0.cram"), &dir.join("r.fa"))?;
    let mut lite_r = CramIndexedReader::open(&dir.join("v0.cram"), &dir.join("r.fa"))?;
    let mut full = Vec::new();
    full_r.for_each_unplaced(|r| {
        full.push(r.clone());
        Ok(())
    })?;
    assert_ne!(full.len(), 0);
    let want_name = full[0].qname.clone();
    let mut lite = Vec::new();
    let n = lite_r.for_each_unplaced_lite(&|q| q == want_name.as_slice(), |r| {
        lite.push(r.clone());
        Ok(())
    })?;
    assert_eq!(n, u64::try_from(full.len())?);
    assert_eq!(lite.len(), full.len());
    assert_eq!(
        lite[0], full[0],
        "wanted unplaced record keeps full quals/tags"
    );
    for (l, f) in lite.iter().zip(&full) {
        assert_eq!(
            (&l.qname, l.flag, &l.seq, l.ref_id),
            (&f.qname, f.flag, &f.seq, f.ref_id)
        );
    }
    Ok(())
}

/// The reads of an embedded reference are rebuilt from it, their edits counted against the
/// `FASTA`: they differ when the embedded one is a consensus of the reads.
#[test]
fn nm_of_an_embedded_reference_counts_edits_to_the_fasta() -> TestResult {
    let dir = std::env::temp_dir().join(format!("tralala_cram_embed_{}", std::process::id()));
    let _guard = TempDir(dir.clone());
    std::fs::create_dir_all(&dir)?;
    let mut text = std::fs::read(fixture_dir().join("r.fa"))?;
    // Contig position 10,001 (after ">c1\n"), read by both decodes.
    let b = &mut text[4 + 10_000];
    *b = if *b == b'A' { b'C' } else { b'A' };
    let fa = dir.join("r.fa");
    std::fs::write(&fa, &text)?;
    std::fs::copy(fixture_dir().join("r.fa.fai"), dir.join("r.fa.fai"))?;
    let refs = contigs_of(&fa)?;
    let cram = fixture_dir().join("v4.cram");
    let at = [(10_000, 10_001)];
    let some = |r: &BamRecord| Some(r.clone());
    let mut rdr = CramIndexedReader::open(&cram, &fa)?;
    let light = rdr.fetch_intervals_lite(0, &at, &some, &|_| false)?;
    let full = rdr.fetch_intervals_by_id(0, &at)?;
    assert!(light.iter().any(|r| !r.is_unmapped()));
    for r in light.iter().filter(|r| !r.is_unmapped()) {
        assert_eq!(r.nm, r.reference_edits(&refs[0]));
    }
    // A stored `NM:i` (some first reads carry 1) stays.
    for r in full.iter().filter(|r| !r.is_unmapped()) {
        assert!(r.nm == r.reference_edits(&refs[0]) || r.nm == Some(1));
    }
    // A slice that needs the `FASTA` is refused with the wrong one, not decoded by `noodles`.
    let mut rdr = CramIndexedReader::open(&fixture_dir().join("v0.cram"), &fa)?;
    for err in [
        rdr.fetch_intervals_by_id(0, &at).err(),
        rdr.fetch_intervals_lite(0, &at, &some, &|_| false).err(),
    ] {
        let err = err.ok_or("decoded with the wrong reference")?.to_string();
        assert!(err.contains("not the reference"), "{err}");
    }
    Ok(())
}

/// Copies fixture `name` and its index to `dir`, `edit`ing the `CRAM`'s bytes.
fn edited(dir: &Path, name: &str, edit: impl FnOnce(&mut Vec<u8>)) -> std::io::Result<PathBuf> {
    std::fs::create_dir_all(dir)?;
    let crai = format!("{name}.crai");
    std::fs::copy(fixture_dir().join(&crai), dir.join(&crai))?;
    let mut bytes = std::fs::read(fixture_dir().join(name))?;
    edit(&mut bytes);
    let out = dir.join(name);
    std::fs::write(&out, bytes)?;
    Ok(out)
}

/// Corrupt data is an error of every fetch, whichever decoder the file needs.
#[test]
fn a_corrupt_container_is_an_error_and_never_falls_back() -> TestResult {
    let dir = std::env::temp_dir().join(format!("tralala_cram_corrupt_{}", std::process::id()));
    let _guard = TempDir(dir.clone());
    let fa = fixture_dir().join("r.fa");
    let all = [(0, u64::try_from(LEN)?)];
    let some = |r: &BamRecord| Some(r.clone());
    // v0: our decoder; v6: bzip2, `noodles`.
    for name in ["v0.cram", "v6.cram"] {
        let cram = edited(&dir, name, |b| {
            let mid = b.len().div_euclid(2);
            b[mid] ^= 0x55;
        })?;
        let mut rdr = CramIndexedReader::open(&cram, &fa)?;
        for (what, err) in [
            ("full", rdr.fetch_intervals_by_id(0, &all).err()),
            (
                "light",
                rdr.fetch_intervals_lite(0, &all, &some, &|_| true).err(),
            ),
        ] {
            let err = err.ok_or(format!("{name} {what}: decoded"))?.to_string();
            assert!(err.contains("checksum mismatch"), "{name} {what}: {err}");
        }
    }
    Ok(())
}

/// Data with a valid checksum but no valid content (a crafted file) is ours to refuse: `noodles`
/// would allocate by its counts, or panic.
#[test]
fn a_crafted_slice_count_is_an_error_before_noodles_sees_it() -> TestResult {
    let dir = std::env::temp_dir().join(format!("tralala_cram_crafted_{}", std::process::id()));
    let _guard = TempDir(dir.clone());
    let fa = fixture_dir().join("r.fa");
    let all = [(0, u64::try_from(LEN)?)];
    // v6 needs `noodles`. Its first slice header claims 2^31 - 1 records, its checksum redone.
    let (at, raw) = {
        let mut rdr = CramIndexedReader::open(&fixture_dir().join("v6.cram"), &fa)?;
        let at = container_offsets(&rdr.shared.index.crai, 0, &all)[0];
        (at, rdr.read_raw_batch(&[(at, None)])?.remove(0))
    };
    let slice = raw.landmarks[0];
    let (body, max) = (raw.body(), [0xf7, 0xff, 0xff, 0xff, 0x0f]);
    let head = &body[slice..];
    // Method, type, id, two sizes (each below 128), then the ITF8 fields: contig, start, span, records.
    assert_eq!(head[0], 0, "a raw slice header");
    let itf8_len = |b: u8| usize::try_from(b.leading_ones().min(4) + 1).unwrap_or(1);
    let (size, fields) = (usize::from(head[4]), &head[5..]);
    let mut p = 0;
    for _ in 0..3 {
        p += itf8_len(fields[p]);
    }
    let old = itf8_len(fields[p]);
    let mut block = head[..5].to_vec();
    let grown = u8::try_from(size + max.len() - old)?;
    (block[3], block[4]) = (grown, grown);
    block.extend(&fields[..p]);
    block.extend(max);
    block.extend(&fields[p + old..size]);
    let mut crc = flate2::Crc::new();
    crc.update(&block);
    block.extend(crc.sum().to_le_bytes());
    let crafted = [&body[..slice], &block, &body[slice + 5 + size + 4..]].concat();
    let raw = RawContainer::new(crafted.clone(), crafted.len(), raw.landmarks);
    let rdr = CramIndexedReader::open(&fixture_dir().join("v6.cram"), &fa)?;
    assert!(at > 0);
    for err in [
        rdr.decode_full(&raw).err(),
        rdr.each_record(&raw, |_, _| Ok(())).err(),
    ] {
        let err = err.ok_or("decoded")?.to_string();
        assert!(err.contains("record count"), "{err}");
    }
    Ok(())
}

/// A `CRAI` of another file points past the last container: an error, not "no reads".
#[test]
fn no_container_at_a_crai_offset_is_an_error() -> TestResult {
    let dir = std::env::temp_dir().join(format!("tralala_cram_crai_{}", std::process::id()));
    let _guard = TempDir(dir.clone());
    let fa = fixture_dir().join("r.fa");
    let all = [(0, u64::try_from(LEN)?)];
    let first = {
        let rdr = CramIndexedReader::open(&fixture_dir().join("v0.cram"), &fa)?;
        container_offsets(&rdr.shared.index.crai, 0, &all)[0]
    };
    // The end marker follows the header at once: the index knows containers the file lacks.
    let cram = edited(&dir, "v0.cram", |b| {
        let eof = b.split_off(b.len() - 38);
        b.truncate(usize::try_from(first).unwrap_or(0));
        b.extend(eof);
    })?;
    let mut rdr = CramIndexedReader::open(&cram, &fa)?;
    let err = rdr.fetch_intervals_by_id(0, &[(0, 200)]).err();
    let err = err.ok_or("no error")?.to_string();
    assert!(err.contains("no container"), "{err}");
    Ok(())
}

#[test]
fn a_cram_before_3_0_is_refused_by_version() -> TestResult {
    let dir = std::env::temp_dir().join(format!("tralala_cram_v2_{}", std::process::id()));
    let _guard = TempDir(dir.clone());
    let cram = edited(&dir, "v0.cram", |b| b[4..6].copy_from_slice(&[2, 1]))?;
    let err = CramIndexedReader::open(&cram, &fixture_dir().join("r.fa"));
    let err = err.map(|_| ()).map_err(|e| e.to_string());
    assert!(err.is_err_and(|e| e.contains("CRAM version 2.1")));
    Ok(())
}

#[test]
fn a_compressed_reference_is_refused_by_name() {
    let err = CramIndexedReader::open(&fixture_dir().join("v0.cram"), Path::new("/x/r.fa.gz"));
    let err = err.map(|_| ()).map_err(|e| e.to_string());
    assert!(err.is_err_and(|e| e.contains("r.fa.gz") && e.contains("uncompressed")));
}

/// A read aligned past the end of its contig (some aligners write them) keeps its bases,
/// whichever way the slice stores its reference (`samtools` gives `N`s there for `embed_ref=2`).
#[test]
fn a_read_past_the_contig_end_keeps_its_bases() -> TestResult {
    if !samtools_ready("a_read_past_the_contig_end_keeps_its_bases")? {
        return Ok(());
    }
    let dir = std::env::temp_dir().join(format!("tralala_cram_end_{}", std::process::id()));
    let _guard = TempDir(dir.clone());
    std::fs::create_dir_all(&dir)?;
    let mut x = 0x0123_4567_89ab_cdef_u64;
    let seq = bases(&mut x, 1_000);
    let (fa, sam) = (dir.join("e.fa"), dir.join("e.sam"));
    std::fs::write(&fa, format!(">c1\n{}\n", String::from_utf8_lossy(&seq)))?;
    let mut text = format!("@HD\tVN:1.6\tSO:coordinate\n{}", sq_line("c1", &seq));
    for (name, at) in [("in", 900), ("end", 951), ("past", 981)] {
        let mut read = seq[at - 1..(at + 49).min(1_000)].to_vec();
        read.resize(50, b'A');
        let (read, q) = (String::from_utf8_lossy(&read), "I".repeat(50));
        let _ = writeln!(text, "{name}\t0\tc1\t{at}\t60\t50M\t*\t0\t0\t{read}\t{q}");
    }
    std::fs::write(&sam, text)?;
    let path = |p: &Path| p.to_str().map(str::to_owned).ok_or("path");
    let (fa_s, sam_s) = (path(&fa)?, path(&sam)?);
    samtools(&["faidx", &fa_s])?;
    let bam = dir.join("e.bam");
    write_bam(&sam, &bam)?;
    let want = BamIndexedReader::open(&bam)?.fetch_intervals_by_id(0, &[(0, 1_000)])?;
    let view = |r: &[BamRecord]| {
        r.iter()
            .map(|r| (r.pos0, String::from_utf8_lossy(&r.seq).into_owned()))
            .collect::<Vec<_>>()
    };
    for (i, fmt) in ["", ",embed_ref=1", ",embed_ref=2", ",no_ref=1"]
        .iter()
        .enumerate()
    {
        let cram = dir.join(format!("{i}.cram"));
        let cram_s = path(&cram)?;
        let fmt = format!("cram,version=3.0{fmt}");
        let args = [
            "view",
            "-C",
            "-T",
            &fa_s,
            "--output-fmt",
            &fmt,
            "-o",
            &cram_s,
            &sam_s,
        ];
        samtools(&args)?;
        samtools(&["index", &cram_s])?;
        let mut c = CramIndexedReader::open(&cram, &fa)?;
        let got = c
            .fetch_intervals_by_id(0, &[(0, 1_000)])
            .map_err(|e| format!("{fmt}: {e}"))?;
        assert_eq!(view(&got), view(&want), "{fmt}");
    }
    Ok(())
}

/// Regression (#109): fetching a multi-contig container (`c1` + `c2`) in `(c1, c2)` vs `(c2, c1)`
/// order yields identical full and light/kept records across both our decoder and `noodles`,
/// resolving contig bases by slice `rid` rather than `self.current`.
#[test]
fn multi_contig_container_fetch_order_invariance_109() -> TestResult {
    let dir = fixture_dir();
    let (cram, fa) = (dir.join("multi.cram"), dir.join("multi.fa"));
    let all = [(0, 3_000)];
    let whole = |q: &[u8]| matches!(q, b"xcontig" | b"c2_pair" | b"same_eq" | b"um2");
    let some = |r: &BamRecord| Some(r.clone());

    for own in [true, false] {
        let mut r_fwd = CramIndexedReader::open(&cram, &fa)?;
        let mut r_rev = CramIndexedReader::open(&cram, &fa)?;
        r_fwd.own_codecs = own;
        r_rev.own_codecs = own;

        let f_c1 = r_fwd.fetch_intervals_by_id(0, &all)?;
        let f_c2 = r_fwd.fetch_intervals_by_id(1, &all)?;
        let b_c2 = r_rev.fetch_intervals_by_id(1, &all)?;
        let b_c1 = r_rev.fetch_intervals_by_id(0, &all)?;
        assert!(!f_c1.is_empty() && !f_c2.is_empty());
        assert_eq!(f_c1, b_c1, "full own={own} c1");
        assert_eq!(f_c2, b_c2, "full own={own} c2");

        let mut l_fwd = CramIndexedReader::open(&cram, &fa)?;
        let mut l_rev = CramIndexedReader::open(&cram, &fa)?;
        l_fwd.own_codecs = own;
        l_rev.own_codecs = own;
        let lite_fwd_c1 = l_fwd.fetch_intervals_lite(0, &all, &some, &whole)?;
        let lite_fwd_c2 = l_fwd.fetch_intervals_lite(1, &all, &some, &whole)?;
        let lite_rev_c2 = l_rev.fetch_intervals_lite(1, &all, &some, &whole)?;
        let lite_rev_c1 = l_rev.fetch_intervals_lite(0, &all, &some, &whole)?;
        assert_eq!(lite_fwd_c1, lite_rev_c1, "lite own={own} c1");
        assert_eq!(lite_fwd_c2, lite_rev_c2, "lite own={own} c2");
    }
    Ok(())
}

fn write_two_contig_fallback_sam(dir: &Path) -> Result<(PathBuf, PathBuf), std::io::Error> {
    let mut x = 0x55aa_1090_cafe_u64;
    let (r1, r2) = (bases(&mut x, 1_000), bases(&mut x, 1_000));
    let (fa, sam) = (dir.join("m109.fa"), dir.join("m109.sam"));
    std::fs::write(
        &fa,
        format!(
            ">c1\n{}\n>c2\n{}\n",
            String::from_utf8_lossy(&r1),
            String::from_utf8_lossy(&r2)
        ),
    )?;
    let mut text = format!(
        "@HD\tVN:1.6\tSO:coordinate\n{}{}",
        sq_line("c1", &r1),
        sq_line("c2", &r2)
    );
    let q = "I".repeat(50);
    for (cname, rseq) in [("c1", &r1), ("c2", &r2)] {
        for (i, at) in [100_usize, 300, 981].iter().enumerate() {
            let mut seq = rseq[at - 1..(at + 49).min(1_000)].to_vec();
            seq.resize(50, b'G');
            let _ = writeln!(
                text,
                "{cname}_r{i}\t0\t{cname}\t{at}\t60\t50M\t*\t0\t0\t{}\t{q}",
                String::from_utf8_lossy(&seq)
            );
        }
    }
    std::fs::write(&sam, text)?;
    Ok((fa, sam))
}

/// Regression (#109): a multi-slice multi-contig container (`c1` slice + `c2` slice in one
/// container, including a read past contig end triggering whole-contig fallback) is invariant
/// to `(c1, c2)` vs `(c2, c1)` fetch order under both `cram_lite` and `noodles` (`bzip2`).
#[test]
fn multi_slice_multi_contig_fallback_order_invariance_109() -> TestResult {
    if !samtools_ready("multi_slice_multi_contig_fallback_order_invariance_109")? {
        return Ok(());
    }
    let dir = std::env::temp_dir().join(format!("tralala_cram_109_{}", std::process::id()));
    let _guard = TempDir(dir.clone());
    std::fs::create_dir_all(&dir)?;
    let (fa, sam) = write_two_contig_fallback_sam(&dir)?;
    let (fa_s, sam_s) = (fa.to_str().ok_or("fa")?, sam.to_str().ok_or("sam")?);
    samtools(&["faidx", fa_s])?;
    let all = [(0, 1_000)];
    let whole = |qn: &[u8]| qn.ends_with(b"r2");
    let some = |r: &BamRecord| Some(r.clone());
    for (tag, fmt) in [
        (
            "lite",
            "cram,version=3.0,seqs_per_slice=3,slices_per_container=2",
        ),
        (
            "bz2",
            "cram,version=3.0,seqs_per_slice=3,slices_per_container=2,use_bzip2=1,use_rans=0",
        ),
    ] {
        let cram = dir.join(format!("{tag}.cram"));
        let cram_s = cram.to_str().ok_or("cram")?;
        let args = [
            "view",
            "-C",
            "-T",
            fa_s,
            "--output-fmt",
            fmt,
            "-o",
            cram_s,
            sam_s,
        ];
        samtools(&args)?;
        samtools(&["index", cram_s])?;
        let mut fwd = CramIndexedReader::open(&cram, &fa)?;
        let mut rev = CramIndexedReader::open(&cram, &fa)?;
        let f0 = fwd.fetch_intervals_lite(0, &all, &some, &whole)?;
        let f1 = fwd.fetch_intervals_lite(1, &all, &some, &whole)?;
        let r1 = rev.fetch_intervals_lite(1, &all, &some, &whole)?;
        let r0 = rev.fetch_intervals_lite(0, &all, &some, &whole)?;
        assert_eq!(f0, r0, "{tag} c1");
        assert_eq!(f1, r1, "{tag} c2");
    }
    Ok(())
}
