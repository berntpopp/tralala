use super::*;
use crate::bam::{BamContig, CigarKind, CigarOp, encode_bam_header, encode_bam_record};
use crate::harvest::source::{contig_runs, fetch_jobs_in_order};
use tralala_core::rng::RngStream;

/// Coordinate-sorted records per contig; a fetch returns, like the `BAM` reader, every record
/// overlapping one of the intervals, once, in file (virtual offset) order.
#[derive(Clone)]
struct SortedReader {
    header: BamHeader,
    by_ref: Vec<Vec<BamRecord>>,
}

impl IndexedAlignments for SortedReader {
    fn header(&self) -> &BamHeader {
        &self.header
    }
    fn fetch_intervals_by_id(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
    ) -> Result<Vec<BamRecord>, IoError> {
        let recs = self.by_ref.get(ref_id).map_or(&[][..], Vec::as_slice);
        Ok(recs
            .iter()
            .filter(|r| intervals.iter().any(|&(s, e)| r.overlaps(ref_id, s, e)))
            .cloned()
            .collect())
    }
    fn for_each_unplaced<F>(&mut self, _: F) -> Result<u64, IoError>
    where
        F: FnMut(&BamRecord) -> Result<(), IoError>,
    {
        Ok(0)
    }
    fn index_sex_counts(&self) -> Option<SexIndexCounts> {
        None
    }
}

/// Six 400 kb contigs of 150 bp reads plus 20 kb reads (which straddle locus spans and runs).
fn sorted_fixture() -> SortedReader {
    let mut rng = RngStream::new(31, "LOCUS_PARALLEL_FETCH");
    let contigs: Vec<_> = (0..6)
        .map(|i| BamContig {
            name: format!("c{i}"),
            len: 400_000,
        })
        .collect();
    let mut hdr = Vec::new();
    encode_bam_header(&mut hdr, "@HD\tVN:1.6\tSO:coordinate\n", &contigs).unwrap();
    let header = BamHeader::read_from(&mut hdr.as_slice()).unwrap();
    let mut voff = 0_u64;
    let by_ref = (0..6_i32)
        .map(|ref_id| {
            let mut placed: Vec<(i32, u32)> = (0..3_000)
                .map(|_| {
                    let len = if rng.next_u64().is_multiple_of(10) {
                        20_000
                    } else {
                        150
                    };
                    (i32::try_from(rng.next_u64() % 380_000).unwrap(), len)
                })
                .collect();
            placed.sort_unstable();
            placed
                .into_iter()
                .map(|(pos0, len)| {
                    voff += 1;
                    BamRecord {
                        virtual_offset: VirtualOffset(voff),
                        ref_id,
                        pos0,
                        mapq: 60,
                        qname: format!("r{voff}").into_bytes(),
                        cigar: vec![CigarOp::new(CigarKind::Match, len).unwrap()],
                        seq: vec![b'A'; len as usize],
                        qual: vec![30; len as usize],
                        ..BamRecord::default()
                    }
                })
                .collect()
        })
        .collect();
    SortedReader { header, by_ref }
}

fn locus_reads_at(
    base: &SortedReader,
    loci: &[LocusSpec],
    threads: usize,
    window_bp: u64,
) -> Vec<Vec<RawReadRecord>> {
    let open = || Ok(base.clone());
    let mut reader = base.clone();
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .unwrap();
    pool.install(|| {
        harvest_locus_spans(
            (&mut reader, &open, usize::MAX),
            loci,
            TechMode::ShortRead,
            window_bp,
        )
    })
    .unwrap()
}

#[test]
fn parallel_locus_fetch_is_thread_count_invariant() {
    let base = sorted_fixture();
    let bed = |contigs: usize| {
        (0..36_u64)
            .map(|i| {
                // Pairs 4 kb apart share a merged interval; pairs sit 16 kb apart.
                let (c, at) = (i % contigs as u64, 10_000 + 10_000 * i - (i % 2) * 6_000);
                format!("c{c}\t{at}\t{}\tID=L{i};MOTIFS=CAG;STRUC=(CAG)n\n", at + 30)
            })
            .collect::<Vec<_>>()
            .concat()
    };
    for contigs in [1, 6] {
        let loci = tralala_core::catalog::parse_trgt_catalog(&bed(contigs)).unwrap();
        // One thread, unbounded window: one fetch per contig, the pre-parallel harvest.
        let serial = locus_reads_at(&base, &loci, 1, u64::MAX);
        assert!(serial.iter().all(|r| r.len() > 20), "{contigs}");
        for (threads, window_bp) in [
            (4, u64::MAX),
            (7, u64::MAX),
            (4, 60_000),
            (7, 20_000),
            (7, 1),
        ] {
            let got = locus_reads_at(&base, &loci, threads, window_bp);
            assert!(
                got == serial,
                "{contigs} contigs, {threads} threads, {window_bp}"
            );
        }
    }
}

#[test]
fn run_split_fetch_hands_each_record_once_in_contig_order() {
    let base = sorted_fixture();
    // 2 kb intervals 6 kb apart: a 20 kb read straddles up to four single-interval runs.
    let contigs: Vec<(usize, Vec<(u64, u64)>)> = (0..6)
        .map(|id| {
            (
                id,
                // Contig 5: one long tract, cut into pieces that 20 kb reads straddle.
                if id == 5 {
                    vec![(5_000, 395_000)]
                } else {
                    (0..40).map(|i| (i * 8_000, i * 8_000 + 2_000)).collect()
                },
            )
        })
        .collect();
    let handed = |threads: usize, window_bp: u64| {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        let (open, mut reader) = (|| Ok(base.clone()), base.clone());
        let mut out = Vec::new();
        pool.install(|| {
            let jobs = contig_runs(contigs.clone(), window_bp);
            let readers = (&mut reader, &open, usize::MAX);
            fetch_jobs_in_order(readers, &jobs, window_bp, |id, recs| {
                out.extend(recs.iter().map(|r| (id, r.virtual_offset)));
            })
        })
        .unwrap();
        out
    };
    let mut serial_reader = base.clone();
    let serial: Vec<_> = contigs
        .iter()
        .flat_map(|(id, ivs)| {
            let recs = serial_reader.fetch_intervals_by_id(*id, ivs).unwrap();
            recs.into_iter()
                .map(|r| (*id, r.virtual_offset))
                .collect::<Vec<_>>()
        })
        .collect();
    assert!(serial.len() > 1_000, "{}", serial.len());
    assert!(contig_runs(vec![(5, vec![(5_000, 395_000)])], 1).len() >= 6);
    for (threads, window_bp) in [(1, u64::MAX), (4, 30_000), (7, 6_000), (7, 1)] {
        assert!(
            handed(threads, window_bp) == serial,
            "{threads} {window_bp}"
        );
    }
}

/// Writes `reader`'s coordinate-sorted records as a `BAM` of <= 60 kB `BGZF` blocks plus a
/// `BAI` with one chunk per contig, and returns the `BAM` path.
fn write_indexed_bam(dir: &Path, reader: &SortedReader) -> std::path::PathBuf {
    use crate::bai::{BAI_DEPTH, BAI_MIN_SHIFT, reg2bin};
    use crate::bgzf::{BGZF_EOF_BLOCK, write_bgzf_block};
    let contigs = reader.header.contigs().to_vec();
    let mut hdr = Vec::new();
    encode_bam_header(&mut hdr, "@HD\tVN:1.6\tSO:coordinate\n", &contigs).unwrap();
    let mut raw = Vec::new();
    write_bgzf_block(&mut raw, &hdr).unwrap();
    let mut bai = b"BAI\x01".to_vec();
    bai.extend_from_slice(&i32::try_from(contigs.len()).unwrap().to_le_bytes());
    for recs in &reader.by_ref {
        let beg = VirtualOffset::new(raw.len() as u64, 0).raw();
        let mut block = Vec::new();
        for r in recs {
            let mut one = Vec::new();
            encode_bam_record(&mut one, r, &[]).unwrap();
            if block.len() + one.len() > 60_000 {
                write_bgzf_block(&mut raw, &block).unwrap();
                block.clear();
            }
            block.extend_from_slice(&one);
        }
        write_bgzf_block(&mut raw, &block).unwrap();
        let end = VirtualOffset::new(raw.len() as u64, 0).raw();
        let max_e = recs.iter().map(BamRecord::reference_end0).max().unwrap();
        bai.extend_from_slice(&1_i32.to_le_bytes());
        bai.extend_from_slice(&reg2bin(0, max_e, BAI_MIN_SHIFT, BAI_DEPTH).to_le_bytes());
        bai.extend_from_slice(&1_i32.to_le_bytes());
        bai.extend_from_slice(&beg.to_le_bytes());
        bai.extend_from_slice(&end.to_le_bytes());
        let tiles = (max_e >> 14) + 1;
        bai.extend_from_slice(&i32::try_from(tiles).unwrap().to_le_bytes());
        for _ in 0..tiles {
            bai.extend_from_slice(&beg.to_le_bytes());
        }
    }
    bai.extend_from_slice(&0_u64.to_le_bytes());
    raw.extend_from_slice(&BGZF_EOF_BLOCK);
    let bam = dir.join("runs.bam");
    std::fs::write(&bam, &raw).unwrap();
    std::fs::write(dir.join("runs.bam.bai"), &bai).unwrap();
    bam
}

#[test]
fn indexed_bam_sibling_readers_split_runs_like_one_fetch() {
    let mut fixture = sorted_fixture();
    for r in fixture.by_ref.iter_mut().flatten() {
        (r.next_ref_id, r.next_pos0) = (-1, -1);
    }
    let dir = std::env::temp_dir().join(format!("tralala_runs_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let bam = write_indexed_bam(&dir, &fixture);
    let bed: String = (0..36_u64)
        .map(|i| {
            let (c, at) = (i % 2, 10_000 + 10_000 * i - (i % 2) * 6_000);
            format!("c{c}\t{at}\t{}\tID=L{i};MOTIFS=CAG;STRUC=(CAG)n\n", at + 30)
        })
        .collect::<Vec<_>>()
        .concat();
    let loci = tralala_core::catalog::parse_trgt_catalog(&bed).unwrap();
    let run = |threads: usize, window_bp: u64| {
        let mut reader = BamIndexedReader::open(&bam).unwrap();
        let index = reader.index_arc();
        let open = || BamIndexedReader::from_parts(File::open(&bam)?, Arc::clone(&index));
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        pool.install(|| {
            let readers = (&mut reader, &open, usize::MAX);
            harvest_locus_spans(readers, &loci, TechMode::ShortRead, window_bp)
        })
        .unwrap()
    };
    let serial = run(1, u64::MAX);
    let split = [(4, 40_000), (4, 1)].map(|(t, w)| run(t, w));
    std::fs::remove_dir_all(&dir).unwrap();
    assert!(serial.iter().all(|r| r.len() > 20));
    for (i, got) in split.iter().enumerate() {
        assert!(*got == serial, "split run {i}");
    }
}
