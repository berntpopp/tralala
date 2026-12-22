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
