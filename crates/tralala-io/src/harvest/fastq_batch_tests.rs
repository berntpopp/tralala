//! The parallel `FASTQ` harvest against scoring each read (pair) by itself, in file order.

use std::path::PathBuf;

use super::*;
use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::rng::RngStream;

type Harvest = (Vec<ReadBag>, BTreeMap<Vec<u8>, u32>);

/// Two loci with random 1 kb flanks, and more pairs than two batches hold: from the flanks (some
/// into the repeat), pure repeats, and unrelated reads.
fn fixture(dir: &Path) -> (Vec<LocusSpec>, Vec<LocusRefContext>, [PathBuf; 2]) {
    let mut rng = RngStream::new(9, "FASTQ_BATCHES");
    let mut random = |n: usize| -> Vec<u8> {
        (0..n)
            .map(|_| b"ACGT"[(rng.next_u64() % 4) as usize])
            .collect()
    };
    let bed = "c0\t1000\t1060\tID=A;MOTIFS=CAG;STRUC=(CAG)n\n\
               c0\t1000\t1060\tID=B;MOTIFS=GAA;STRUC=(GAA)n\n";
    let loci = parse_trgt_catalog(bed).unwrap();
    let windows: Vec<Vec<u8>> = [&b"CAG"[..], b"GAA"]
        .iter()
        .map(|m| [random(1_000), m.repeat(20), random(1_000)].concat())
        .collect();
    let ctxs = loci
        .iter()
        .zip(&windows)
        .map(|(l, w)| LocusRefContext::from_window(l, 0, w).unwrap())
        .collect();
    let mut files = [Vec::new(), Vec::new()];
    for i in 0..BATCH_READS + 700 {
        let w = &windows[i % 2];
        let at = (i * 7) % 1_600;
        let (r1, r2) = match i % 5 {
            0 | 1 => (
                w[at..at + 100].to_vec(),
                revcomp_bytes(&w[at + 250..at + 350]),
            ),
            2 => (b"GAA".repeat(33), b"TTC".repeat(33)),
            _ => (random(100), random(100)),
        };
        for (out, (mate, seq)) in files.iter_mut().zip([(1, r1), (2, r2)]) {
            let qual = vec![b'!' + u8::try_from(i % 40).unwrap(); seq.len()];
            out.extend_from_slice(format!("@r{i}/{mate}\n").as_bytes());
            out.extend_from_slice(&[&seq[..], b"\n+\n", &qual, b"\n"].concat());
        }
    }
    std::fs::create_dir_all(dir).unwrap();
    let paths = ["1.fq", "2.fq"].map(|n| dir.join(n));
    for (p, bytes) in paths.iter().zip(files) {
        std::fs::write(p, bytes).unwrap();
    }
    (loci, ctxs, paths)
}

/// Scores each read (pair) alone and adds its evidence at once.
fn one_by_one(
    [r1, r2]: &[PathBuf; 2],
    paired: bool,
    (loci, ctxs): (&[LocusSpec], &[LocusRefContext]),
) -> Harvest {
    let index = build_global_fastq_index(loci, ctxs).unwrap();
    let env = PairedFastqEnv {
        loci,
        index: &index,
        motif_table: &compile_catalog_motif_table(loci),
    };
    let (mut bags, mut counts) = (vec![ReadBag::default(); loci.len()], BTreeMap::new());
    let mut scratch = CandidateScratch::new(loci.len());
    let mut add = |scored: Scored<'_>| match scored {
        Scored::Nothing => {}
        Scored::Irr(motif) => count_irr_pair(&mut counts, motif),
        Scored::Loci(reads) => reads.into_iter().for_each(|(i, r)| bags[i].push_held(r)),
    };
    if paired {
        let mut reader = PairedFastqReader::open(r1, r2).unwrap();
        while let Some(pair) = reader.next_pair().unwrap() {
            add(score_pair(pair, &env, &mut scratch));
        }
    } else {
        let mut reader = FastqReader::open(r1).unwrap();
        while let Some(read) = reader.next_record().unwrap() {
            add(score_single(read, &env, &mut scratch));
        }
    }
    (bags, counts)
}

#[test]
fn batched_scoring_equals_one_read_at_a_time_at_any_thread_count() {
    let dir = std::env::temp_dir().join(format!("tralala_fq_batch_{}", std::process::id()));
    let (loci, ctxs, paths) = fixture(&dir);
    for paired in [true, false] {
        let want = one_by_one(&paths, paired, (&loci, &ctxs));
        assert!(want.0.iter().all(|b| b.len() > 2_000));
        assert!(want.1.values().sum::<u32>() > 3_000, "{:?}", want.1);
        for threads in [1, 4] {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap();
            let fq2 = paired.then_some(paths[1].as_path());
            let gate = PureIrrParams::DEFAULT;
            let (bags, irr, note) = pool
                .install(|| harvest_fastq_files(&paths[0], fq2, &loci, &ctxs, gate))
                .unwrap();
            assert_eq!(note, None);
            assert!((bags, irr.counts_by_motif) == want, "{paired} {threads}");
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn a_bad_record_in_a_later_batch_stops_the_harvest() {
    let dir = std::env::temp_dir().join(format!("tralala_fq_bad_{}", std::process::id()));
    let (loci, ctxs, [r1, _]) = fixture(&dir);
    let mut bytes = std::fs::read(&r1).unwrap();
    bytes.extend_from_slice(b"@bad\nACGT\n+\nII\n");
    std::fs::write(&r1, bytes).unwrap();
    let err = harvest_fastq_files(&r1, None, &loci, &ctxs, PureIrrParams::DEFAULT).unwrap_err();
    assert!(err.to_string().contains("seq length (4)"), "{err}");
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn paired_batch_phred_error_order_is_deterministic_across_threads() {
    let dir = std::env::temp_dir().join(format!("tralala_fq_phred_ord_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let bed = "c0\t1000\t1060\tID=A;MOTIFS=CAG;STRUC=(CAG)n\n";
    let loci = parse_trgt_catalog(bed).unwrap();
    let w = [b"A".repeat(1_000), b"CAG".repeat(20), b"T".repeat(1_000)].concat();
    let ctxs = vec![LocusRefContext::from_window(&loci[0], 0, &w).unwrap()];

    let make = |bad_rec: usize, bad_byte: u8, mate: u8| -> Vec<u8> {
        let mut out = Vec::new();
        for i in 1..=20 {
            let q = if i == bad_rec { bad_byte } else { b'I' };
            out.extend_from_slice(format!("@r{i}/{mate}\nACGT\n+\n").as_bytes());
            out.extend_from_slice(&[q, b'I', b'I', b'I', b'\n']);
        }
        out
    };
    let (p1, p2) = (dir.join("r1.fq"), dir.join("r2.fq"));
    // R2 fails at rec 5 (byte 2), R1 fails later at rec 10 (byte 1) -> must report rec 5 (byte 2).
    std::fs::write(&p1, make(10, 1, 1)).unwrap();
    std::fs::write(&p2, make(5, 2, 2)).unwrap();
    for threads in [1, 4] {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        let err = pool
            .install(|| harvest_fastq_files(&p1, Some(&p2), &loci, &ctxs, PureIrrParams::DEFAULT))
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("byte 2") && err.contains("record 5"),
            "{threads}: {err}"
        );
    }
    // Both fail at rec 5: R1 (byte 1) must win over R2 (byte 2) at any thread count.
    std::fs::write(&p1, make(5, 1, 1)).unwrap();
    for threads in [1, 4] {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        let err = pool
            .install(|| harvest_fastq_files(&p1, Some(&p2), &loci, &ctxs, PureIrrParams::DEFAULT))
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("byte 1") && err.contains("record 5"),
            "{threads}: {err}"
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}

#[cfg(unix)]
#[test]
fn paired_fifo_does_not_deadlock_at_one_thread() {
    use std::io::Write as _;
    let dir = std::env::temp_dir().join(format!("tralala_fq_fifo_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let (fifo1, fifo2) = (dir.join("r1.fifo"), dir.join("r2.fifo"));
    for f in [&fifo1, &fifo2] {
        let ok = std::process::Command::new("mkfifo")
            .arg(f)
            .status()
            .unwrap();
        assert!(ok.success());
    }
    let bed = "c0\t1000\t1060\tID=A;MOTIFS=CAG;STRUC=(CAG)n\n";
    let loci = parse_trgt_catalog(bed).unwrap();
    let w = [b"A".repeat(1_000), b"CAG".repeat(20), b"T".repeat(1_000)].concat();
    let ctxs = vec![LocusRefContext::from_window(&loci[0], 0, &w).unwrap()];

    // Two writer threads synchronized every 64 records (~20 KiB) so neither FIFO can get >20 KiB
    // ahead of the other while writing >600 KiB (>9x the 64 KiB Linux pipe buffer).
    let barrier = std::sync::Arc::new(std::sync::Barrier::new(2));
    let spawn_writer =
        |path: PathBuf, base: char, mate: u8, b: std::sync::Arc<std::sync::Barrier>| {
            std::thread::spawn(move || {
                let mut w = std::fs::File::create(&path).unwrap();
                let seq: String = std::iter::repeat_n(base, 150).collect();
                let q = "I".repeat(150);
                for i in 0..2_000 {
                    writeln!(w, "@p{i}/{mate}\n{seq}\n+\n{q}").unwrap();
                    if i % 64 == 63 {
                        w.flush().unwrap();
                        b.wait();
                    }
                }
            })
        };
    let w1 = spawn_writer(fifo1.clone(), 'A', 1, std::sync::Arc::clone(&barrier));
    let w2 = spawn_writer(fifo2.clone(), 'C', 2, barrier);
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(1)
        .build()
        .unwrap();
    let res = pool.install(|| {
        harvest_fastq_files(&fifo1, Some(&fifo2), &loci, &ctxs, PureIrrParams::DEFAULT)
    });
    w1.join().unwrap();
    w2.join().unwrap();
    assert!(res.is_ok(), "{res:?}");
    let _ = std::fs::remove_dir_all(&dir);
}
