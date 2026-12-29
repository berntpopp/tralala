//! Tests of [`super`].

use super::*;

type TestResult = Result<(), Box<dyn std::error::Error>>;

#[test]
fn buffered_seeks_read_what_the_file_holds() -> TestResult {
    let dir = std::env::temp_dir().join(format!("tralala_seekbuf_{}", std::process::id()));
    std::fs::create_dir_all(&dir)?;
    let path = dir.join("f.bin");
    // Over twice the buffer, so seeks land inside, behind and past it.
    let data: Vec<u8> = (0..(READ_BUF_BYTES * 2 + 12_345))
        .map(|i| u8::try_from(i % 251).unwrap_or(0))
        .collect();
    std::fs::write(&path, &data)?;
    let mut f = SeekBuf::open(&path)?;
    let len = u64::try_from(data.len())?;
    let at = |p: u64| usize::try_from(p).unwrap_or(0);
    let mut got = [0_u8; 64];
    for pos in [
        SeekFrom::Start(10),
        SeekFrom::Start(5),
        SeekFrom::Current(1_000),
        SeekFrom::Start(len - 64),
        SeekFrom::Start(3),
        SeekFrom::End(-64),
        SeekFrom::Current(-200),
        SeekFrom::Start(u64::try_from(READ_BUF_BYTES)? + 7),
    ] {
        let p = f.seek(pos)?;
        f.read_exact(&mut got)?;
        assert_eq!(&got[..], &data[at(p)..at(p) + 64], "{pos:?}");
        assert_eq!(f.stream_position()?, p + 64, "{pos:?}");
    }
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

#[test]
fn a_planned_far_seek_reads_only_up_to_the_fill_end() -> TestResult {
    let dir = std::env::temp_dir().join(format!("tralala_seekfill_{}", std::process::id()));
    std::fs::create_dir_all(&dir)?;
    let path = dir.join("f.bin");
    let data: Vec<u8> = (0..(READ_BUF_BYTES * 3))
        .map(|i| u8::try_from(i % 253).unwrap_or(0))
        .collect();
    std::fs::write(&path, &data)?;
    let at = u64::try_from(READ_BUF_BYTES * 2)?;
    // Planned: one exact 2.5 kb read; unplanned: a whole buffer.
    for (fill_end, want) in [(Some(at + 2_500), 2_500), (None, READ_BUF_BYTES)] {
        let mut f = SeekBuf::open(&path)?;
        f.set_fill_end(fill_end);
        let before = crate::io_stats::thread_counts()[3];
        f.seek(SeekFrom::Start(at))?;
        let mut got = vec![0_u8; 2_000];
        f.read_exact(&mut got)?;
        let off = usize::try_from(at)?;
        assert_eq!(got, &data[off..off + 2_000]);
        let read = crate::io_stats::thread_counts()[3] - before;
        assert_eq!(read, u64::try_from(want)?, "{fill_end:?}");
    }
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

#[test]
fn contig_reads_match_the_noodles_line_reader() -> TestResult {
    use std::io::Cursor;
    let dir = std::env::temp_dir().join(format!("tralala_contig_{}", std::process::id()));
    std::fs::create_dir_all(&dir)?;
    // (bases per line, terminator, contig length): full and partial last lines, CRLF, and
    // files ending with and without a final line end.
    for (idx, (bases, eol, len, tail)) in [
        (4_usize, "\n", 10_usize, "\n"),
        (4, "\n", 8, "\n"),
        (4, "\r\n", 9, ""),
        (60, "\n", 7, ""),
        (5, "\n", 0, "\n"),
    ]
    .into_iter()
    .enumerate()
    {
        let seq: Vec<u8> = (0..len).map(|i| b"ACGTN"[i % 5]).collect();
        let mut fa = b">x desc\n".to_vec();
        for line in seq.chunks(bases) {
            fa.extend_from_slice(line);
            fa.extend_from_slice(eol.as_bytes());
        }
        fa.truncate(fa.len() - if len > 0 { eol.len() } else { 0 });
        if !tail.is_empty() {
            fa.extend_from_slice(tail.as_bytes());
            fa.extend_from_slice(b">y\nAC\n");
        }
        let width = u64::try_from(bases + eol.len())?;
        let layout = (u64::try_from(bases)?, width);
        let fa_path = dir.join(format!("r{idx}.fa"));
        std::fs::write(&fa_path, &fa)?;
        std::fs::write(
            dir.join(format!("r{idx}.fa.fai")),
            format!("x\t{len}\t8\t{}\t{}\n", layout.0, layout.1),
        )?;
        let indexed = IndexedFasta::open(&fa_path)?;
        let got = indexed.fetch_raw_window("x", 0, u64::try_from(len)?)?;
        assert_eq!(got, seq, "{bases} {eol:?} {len}");
        let nz = |n: u64| std::num::NonZero::new(n).ok_or("zero");
        let fai = fasta::fai::Index::from(vec![fasta::fai::Record::new(
            "x",
            u64::try_from(len)?,
            8,
            nz(layout.0)?,
            nz(width)?,
        )]);
        let mut noodles = fasta::io::IndexedReader::new(Cursor::new(&fa), fai);
        let rec = noodles.query(&noodles_core::Region::new("x", ..))?;
        assert_eq!(rec.sequence().as_ref(), &seq[..], "{bases} {eol:?} {len}");
    }
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

#[test]
fn read_raw_container_accepts_span_zero_eof_and_rejects_bad_crc() -> TestResult {
    // Container header with ref_id=0, start=10, span=0, body=4 bytes [1,2,3,4], landmark=[0].
    let mut hdr = vec![
        4, 0, 0, 0,  // body_len = 4
        0,  // ref_id = 0
        10, // start = 10
        0,  // span = 0 (refused by noodles, valid for cram_lite)
        1,  // record_count = 1
        0,  // record_counter = 0
        50, // base_count = 50
        1,  // block_count = 1
        1, 0, // 1 landmark = [0]
    ];
    let mut crc = flate2::Crc::new();
    crc.update(&hdr);
    hdr.extend_from_slice(&crc.sum().to_le_bytes());
    let mut raw = hdr.clone();
    raw.extend_from_slice(&[1, 2, 3, 4]);
    let got = read_raw_container(&mut raw.as_slice())?.ok_or("expected container")?;
    assert_eq!(got.body(), &[1, 2, 3, 4]);
    assert_eq!(got.landmarks, vec![0]);

    // Corrupted CRC32 is rejected.
    let mut bad_crc = raw;
    bad_crc[hdr.len() - 1] ^= 0xff;
    assert!(read_raw_container(&mut bad_crc.as_slice()).is_err());

    // Canonical CRAM 3.0/3.1 EOF container returns Ok(None).
    let eof = [
        0x0f, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0x00, 0x00,
        0x00, 0x00, 0x01, 0x00, 0x05, 0xbd, 0xd9, 0x4f,
    ];
    assert!(read_raw_container(&mut eof.as_slice())?.is_none());
    Ok(())
}

#[test]
fn entering_a_contig_drops_only_idle_ones_least_recent_first() -> TestResult {
    let dir = std::env::temp_dir().join(format!("tralala_refcache_{}", std::process::id()));
    std::fs::create_dir_all(&dir)?;
    let fa = dir.join("r.fa");
    std::fs::write(&fa, ">a\nACGT\n")?;
    std::fs::write(dir.join("r.fa.fai"), "a\t4\t3\t4\t5\n")?;
    let mut reference = CramReference::open(&fa)?;
    reference.budget_bp = 250;
    let held = reference.enter(0, 100);
    drop(reference.enter(1, 100));
    assert!(
        Arc::ptr_eq(&held, &reference.enter(0, 100)),
        "a resident contig is reused"
    );
    // 0 is in use, 1 idle: 300 bp held, so entering 2 drops 1 only.
    drop(reference.enter(2, 100));
    assert_eq!(reference.resident_ids(), [0, 2]);
    drop(held);
    drop(reference.enter(3, 100));
    assert_eq!(reference.resident_ids(), [2, 3]);
    reference.clear();
    assert_eq!(reference.resident_ids(), Vec::<usize>::new());
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

#[test]
fn releasing_a_contig_drops_idle_ones_over_budget() -> TestResult {
    let dir = std::env::temp_dir().join(format!("tralala_refrel_{}", std::process::id()));
    std::fs::create_dir_all(&dir)?;
    let fa = dir.join("r.fa");
    std::fs::write(&fa, ">a\nACGT\n")?;
    std::fs::write(dir.join("r.fa.fai"), "a\t4\t3\t4\t5\n")?;
    let mut reference = CramReference::open(&fa)?;
    reference.budget_bp = 250;
    let (first, second) = (reference.enter(0, 100), reference.enter(1, 100));
    let third = reference.enter(2, 100);
    drop((first, second));
    // 300 bp held, 2 in use: releasing drops the least recent idle one only.
    reference.release();
    assert_eq!(reference.resident_ids(), [1, 2]);
    drop(third);
    reference.release();
    assert_eq!(reference.resident_ids(), [1, 2], "within budget");
    // The newest idle contig survives a release over budget.
    let (a, b) = (reference.enter(3, 200), reference.enter(4, 200));
    drop(b);
    reference.release();
    assert_eq!(reference.resident_ids(), [3, 4]);
    drop(a);
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

#[test]
fn a_contig_over_budget_loads_once_across_fetches() -> TestResult {
    let dir = std::env::temp_dir().join(format!("tralala_refbig_{}", std::process::id()));
    std::fs::create_dir_all(&dir)?;
    let fa = dir.join("r.fa");
    std::fs::write(&fa, ">a\nACGT\n")?;
    std::fs::write(dir.join("r.fa.fai"), "a\t4\t3\t4\t5\n")?;
    let mut reference = CramReference::open(&fa)?;
    reference.budget_bp = 2;
    let first = reference.enter(0, 4);
    reference.load(&first, b"a");
    drop(first);
    reference.release();
    let second = reference.enter(0, 4);
    assert!(!second.is_empty(), "still loaded");
    drop(second);
    reference.release();
    assert_eq!(reference.resident_ids(), [0]);
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

#[test]
fn windows_read_every_span_of_a_contig_and_nothing_past_it() -> TestResult {
    let dir = std::env::temp_dir().join(format!("tralala_refwin_{}", std::process::id()));
    std::fs::create_dir_all(&dir)?;
    let fa = dir.join("r.fa");
    let seq = b"ACGTNacgtnAAC";
    std::fs::write(&fa, ">a\nACGT\nNacg\ntnAA\nC\n>b\nGG\n")?;
    std::fs::write(dir.join("r.fa.fai"), "a\t13\t3\t4\t5\nb\t2\t23\t2\t3\n")?;
    let reference = CramReference::open(&fa)?;
    for start in 0..=seq.len() {
        for len in 0..=seq.len() - start {
            let got = reference.window(b"a", u64::try_from(start)?, u64::try_from(len)?);
            assert_eq!(got?, &seq[start..start + len], "{start} {len}");
        }
    }
    assert!(reference.window(b"a", 10, 4).is_err(), "past the end");
    assert!(reference.window(b"z", 0, 1).is_err(), "no such contig");
    assert_eq!(reference.window(b"b", 0, 2)?, b"GG");
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

#[test]
fn container_cache_keeps_the_newest_once_each() {
    let cache = ContainerCache::default();
    let recs = Arc::new(DecodedContainer::Bam {
        bam: Vec::new(),
        recs: Vec::new(),
    });
    for off in 0..u64::try_from(SHARED_CONTAINERS).unwrap_or(0) + 2 {
        cache.put(&(off, Arc::clone(&recs)));
        cache.put(&(off, Arc::clone(&recs)));
    }
    assert!(cache.get(0).is_none() && cache.get(1).is_none());
    assert!(cache.get(2).is_some_and(|r| Arc::ptr_eq(&r, &recs)));
    assert_eq!(
        cache.0.lock().map(|c| c.len()).ok(),
        Some(SHARED_CONTAINERS)
    );
}

#[test]
fn back_to_back_containers_share_one_run_end() {
    // Containers 0 and 10 are adjacent, so both read up to 20; 30 is the last indexed one.
    assert_eq!(
        run_ends(&[0, 10, 20, 30], &[0, 10, 30]),
        vec![Some(20), Some(20), None]
    );
}

#[test]
fn container_offsets_bounded_handles_span_zero_overflow_and_last_slice() -> TestResult {
    use noodles_core::Position;
    let pos = |p: usize| Position::new(p).ok_or("position");
    // Three span==0 slices on contig 0: slice 0 overflows past slice 1's start (like long HiFi
    // reads), slice 1 ends cleanly before slice 2, slice 2 is the last slice on contig 0.
    let index: cram::crai::Index = vec![
        cram::crai::Record::new(Some(0), Some(pos(1_000)?), 0, 100, 0, 50),
        cram::crai::Record::new(Some(0), Some(pos(5_000)?), 0, 200, 0, 50),
        cram::crai::Record::new(Some(0), Some(pos(9_000)?), 0, 300, 0, 50),
        cram::crai::Record::new(Some(1), Some(pos(100)?), 0, 400, 0, 50),
    ];
    // Without probed ends, span==0 falls back to u64::MAX (never drops any read).
    assert_eq!(
        container_offsets(&index, 0, &[(9_100, 9_200)]),
        vec![100, 200, 300]
    );
    // With exact probed ends: slice 0 extends to 5_300 (300 bp past slice 1's start 5_000!),
    // slice 1 ends at 8_500, slice 2 ends at 9_200, and contig 1 has no spanned reads (0).
    let mut ends = FxHashMap::default();
    ends.insert((100, 0), 5_300);
    ends.insert((200, 0), 8_500);
    ends.insert((300, 0), 9_200);
    ends.insert((400, 1), 0);
    // Overflow region [5_100, 5_200): both slice 0 (end 5_300) and slice 1 (start 5_000) hit.
    assert_eq!(
        container_offsets_bounded(&index, 0, &[(5_100, 5_200)], Some(&ends)),
        vec![100, 200]
    );
    // Exact boundary: [5_299, 5_300) hits slice 0 (1-based 5_300); [5_300, 5_310) skips slice 0.
    assert_eq!(
        container_offsets_bounded(&index, 0, &[(5_299, 5_300)], Some(&ends)),
        vec![100, 200]
    );
    assert_eq!(
        container_offsets_bounded(&index, 0, &[(5_300, 5_310)], Some(&ends)),
        vec![200]
    );
    // Last slice on contig: hits up to 9_200, skips past 9_200, skips finished slices 0 & 1.
    assert_eq!(
        container_offsets_bounded(&index, 0, &[(9_199, 9_250)], Some(&ends)),
        vec![300]
    );
    assert_eq!(
        container_offsets_bounded(&index, 0, &[(9_200, 9_250)], Some(&ends)),
        Vec::<u64>::new()
    );
    // Empty span==0 container (max_end == 0) is cleanly skipped.
    assert_eq!(
        container_offsets_bounded(&index, 1, &[(100, 200)], Some(&ends)),
        Vec::<u64>::new()
    );
    Ok(())
}
