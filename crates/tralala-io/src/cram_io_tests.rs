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
    // (bases per line, terminator, contig length): full and partial last lines, CRLF, and
    // files ending with and without a final line end.
    for (bases, eol, len, tail) in [
        (4_usize, "\n", 10_usize, "\n"),
        (4, "\n", 8, "\n"),
        (4, "\r\n", 9, ""),
        (60, "\n", 7, ""),
        (5, "\n", 0, "\n"),
    ] {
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
        let got = read_contig(&mut Cursor::new(&fa), 8, u64::try_from(len)?, layout)?;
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
            assert_eq!(
                got.ok_or("plain")??,
                &seq[start..start + len],
                "{start} {len}"
            );
        }
    }
    assert!(
        reference.window(b"a", 10, 4).ok_or("plain")?.is_err(),
        "past the end"
    );
    assert!(
        reference.window(b"z", 0, 1).ok_or("plain")?.is_err(),
        "no such contig"
    );
    assert_eq!(reference.window(b"b", 0, 2).ok_or("plain")??, b"GG");
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

#[test]
fn container_cache_keeps_the_newest_once_each() {
    let cache = ContainerCache::default();
    let recs = Arc::new(DecodedContainer::default());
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
