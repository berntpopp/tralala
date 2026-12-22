use super::*;
use crate::bam::{BamContig, BamRecord, CigarKind, CigarOp, encode_bam_header, encode_bam_record};
use crate::bgzf::VirtualOffset;
use crate::harvest::source::{FetchMode, Fetched, contig_runs, fetch_jobs_in_order};
use std::collections::BTreeMap;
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
) -> Vec<ReadBag> {
    let open = || Ok(base.clone());
    let mut reader = base.clone();
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .unwrap();
    pool.install(|| harvest_locus_spans((&mut reader, &open), loci, TechMode::ShortRead, window_bp))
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
            let readers = (&mut reader, &open);
            fetch_jobs_in_order(
                readers,
                (&jobs, &BamRecord::clone),
                FetchMode::Full,
                window_bp,
                |id, recs| {
                    out.extend(recs.iter().map(|r| (id, r.virtual_offset)));
                },
            )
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

/// A light-fetched record the consumer drops ([`Fetched::kept`]): every other one here.
struct Odd(BamRecord);

impl Fetched for Odd {
    fn virtual_offset(&self) -> VirtualOffset {
        self.0.virtual_offset
    }
    fn reference_end0(&self) -> u64 {
        self.0.reference_end0()
    }
    fn kept(&self) -> bool {
        self.0.virtual_offset.0 % 2 == 1
    }
}

#[test]
fn light_fetch_hands_only_kept_records_once_in_contig_order() {
    let base = sorted_fixture();
    // Runs a 20 kb read straddles: a dropped straddler must not unbalance the dedup.
    let contigs: Vec<(usize, Vec<(u64, u64)>)> = (0..6)
        .map(|id| {
            (
                id,
                (0..40).map(|i| (i * 8_000, i * 8_000 + 2_000)).collect(),
            )
        })
        .collect();
    let handed = |threads: usize, window_bp: u64| {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        let (open, mut reader) = (|| Ok(base.clone()), base.clone());
        let (mut out, whole) = (Vec::new(), |_: &[u8]| true);
        pool.install(|| {
            let jobs = contig_runs(contigs.clone(), window_bp);
            let map = |r: &BamRecord| Odd(r.clone());
            fetch_jobs_in_order(
                (&mut reader, &open),
                (&jobs, &map),
                FetchMode::Lite(source::LiteFilter::whole_only(&whole)),
                window_bp,
                |id, recs| {
                    out.extend(recs.iter().map(|r| (id, r.0.virtual_offset)));
                },
            )
        })
        .unwrap();
        out
    };
    let mut serial_reader = base.clone();
    let serial: Vec<_> = (contigs.iter())
        .flat_map(|(id, ivs)| {
            let recs = serial_reader.fetch_intervals_by_id(*id, ivs).unwrap();
            recs.into_iter()
                .filter(|r| r.virtual_offset.0 % 2 == 1)
                .map(|r| (*id, r.virtual_offset))
                .collect::<Vec<_>>()
        })
        .collect();
    assert!(serial.len() > 500, "{}", serial.len());
    for (threads, window_bp) in [(1, u64::MAX), (4, 30_000), (7, 6_000), (7, 1)] {
        assert!(
            handed(threads, window_bp) == serial,
            "{threads} {window_bp}"
        );
    }
}

/// A sparse contig (far under the run budget) still splits into one run per reader, so the
/// readers work on one contig at a time instead of holding one contig each.
#[test]
fn a_sparse_contig_spreads_over_every_reader() -> Result<(), Box<dyn std::error::Error>> {
    let pool = rayon::ThreadPoolBuilder::new().num_threads(8).build()?;
    let sparse: Vec<(u64, u64)> = (0..40)
        .map(|i| (i * 1_000_000, i * 1_000_000 + 500))
        .collect();
    let jobs = pool.install(|| contig_runs(vec![(0, sparse.clone()), (1, sparse)], 500_000));
    assert!(
        jobs.iter().filter(|j| j.0 == 0).count() >= 8,
        "{}",
        jobs.len()
    );
    // A dense contig keeps the run budget: 400 kb in 62.5 kb runs.
    let dense = vec![(0, 400_000)];
    let jobs = pool.install(|| contig_runs(vec![(0, dense)], 500_000));
    assert_eq!(jobs.len(), 7);
    Ok(())
}

/// Fetches running now and the most seen at once, with a wake-up for each start.
type Busy = Arc<(std::sync::Mutex<[usize; 2]>, std::sync::Condvar)>;

/// A reader whose fetches wait (at most 2 s) until 8 have run at once, and whose fetch of an
/// interval starting at a key of `fail` fails with that error text.
#[derive(Clone)]
struct BusyReader {
    inner: SortedReader,
    busy: Option<Busy>,
    fail: Vec<(u64, &'static str)>,
}

impl BusyReader {
    fn wait_for_eight(busy: &Busy) {
        let (lock, wake) = &**busy;
        let mut s = lock.lock().unwrap();
        s[0] += 1;
        s[1] = s[1].max(s[0]);
        wake.notify_all();
        let two_s = std::time::Duration::from_secs(2);
        let (mut s, _) = wake.wait_timeout_while(s, two_s, |s| s[1] < 8).unwrap();
        s[0] -= 1;
    }
}

impl IndexedAlignments for BusyReader {
    fn header(&self) -> &BamHeader {
        self.inner.header()
    }
    fn fetch_intervals_by_id(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
    ) -> Result<Vec<BamRecord>, IoError> {
        if let Some(busy) = &self.busy {
            Self::wait_for_eight(busy);
        }
        let start = intervals.first().map_or(0, |iv| iv.0);
        if let Some(&(_, why)) = self.fail.iter().find(|f| f.0 == start) {
            if why == "job 2" {
                // The earlier job fails last.
                std::thread::sleep(std::time::Duration::from_millis(20));
            }
            return Err(IoError::MissingContig(why.to_owned()));
        }
        self.inner.fetch_intervals_by_id(ref_id, intervals)
    }
    fn for_each_unplaced<F>(&mut self, f: F) -> Result<u64, IoError>
    where
        F: FnMut(&BamRecord) -> Result<(), IoError>,
    {
        self.inner.for_each_unplaced(f)
    }
    fn index_sex_counts(&self) -> Option<SexIndexCounts> {
        None
    }
}

/// Fetches 9 jobs (job `i` at `i * 1000`) in one window on `threads` threads.
fn fetch_nine(base: &BusyReader, threads: usize) -> Result<(), IoError> {
    let jobs: Vec<_> = (0..9)
        .map(|i| (0, vec![(i * 1_000, i * 1_000 + 500)]))
        .collect();
    let (open, mut reader) = (|| Ok(base.clone()), base.clone());
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .unwrap();
    pool.install(|| {
        let readers = (&mut reader, &open);
        fetch_jobs_in_order(
            readers,
            (&jobs, &BamRecord::clone),
            FetchMode::Full,
            u64::MAX,
            |_, _| {},
        )
    })
}

#[test]
fn every_reader_fetches_while_jobs_remain() {
    // 9 jobs on 8 readers: contiguous shards of ceil(9 / 8) = 2 jobs kept 3 readers idle.
    let busy = Busy::default();
    let base = BusyReader {
        inner: sorted_fixture(),
        busy: Some(Arc::clone(&busy)),
        fail: Vec::new(),
    };
    fetch_nine(&base, 8).unwrap();
    assert_eq!(busy.0.lock().unwrap()[1], 8);
}

#[test]
fn first_error_in_job_order_wins() {
    let base = BusyReader {
        inner: sorted_fixture(),
        busy: None,
        fail: vec![(2_000, "job 2"), (5_000, "job 5")],
    };
    for threads in [1, 8] {
        let err = fetch_nine(&base, threads).unwrap_err();
        assert!(
            matches!(&err, IoError::MissingContig(m) if m == "job 2"),
            "{threads}: {err}"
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
            let readers = (&mut reader, &open);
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

/// `c0` (1 Mb): a 150 bp read every 20 kb, plus one every 4 bp over `100-120 kb`, with random
/// bases and qualities (realistic compression).
fn density_fixture() -> (BamHeader, Vec<BamRecord>) {
    let mut rng = RngStream::new(47, "ESTIMATE_RECORDS");
    let contigs = [BamContig {
        name: "c0".into(),
        len: 1_000_000,
    }];
    let mut hdr = Vec::new();
    encode_bam_header(&mut hdr, "@HD\tVN:1.6\tSO:coordinate\n", &contigs).unwrap();
    let header = BamHeader::read_from(&mut hdr.as_slice()).unwrap();
    let mut starts: Vec<i32> = (0..50).map(|i| i * 20_000).collect();
    starts.extend((100_000..120_000).step_by(4));
    starts.sort_unstable();
    let recs = starts
        .into_iter()
        .enumerate()
        .map(|(i, pos0)| BamRecord {
            pos0,
            mapq: 60,
            qname: format!("r{i}").into_bytes(),
            cigar: vec![CigarOp::new(CigarKind::Match, 150).unwrap()],
            seq: (0..150)
                .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap()])
                .collect(),
            qual: (0..150)
                .map(|_| 2 + u8::try_from(rng.below(40)).unwrap())
                .collect(),
            ..BamRecord::default()
        })
        .collect();
    (header, recs)
}

/// The contig's pseudo-bin 37450 (`raw` holds all its blocks): byte span and record counts.
fn add_pseudo_bin(bins: &mut BTreeMap<u32, Vec<(u64, u64)>>, raw: &[u8], n: usize) {
    let first = bins.values().flatten().map(|c| c.0).min().unwrap();
    let last = VirtualOffset::new(raw.len() as u64, 0).raw();
    bins.insert(37_450, vec![(first, last), (n as u64, 0)]);
}

/// Writes sorted one-contig `recs` as `BAM` blocks of `per_block` records plus a `BAI` binned
/// per record with a linear index, as `samtools index` lays it out; returns the `BAM` path.
fn write_binned_bam(dir: &Path, header: &BamHeader, recs: &[BamRecord]) -> std::path::PathBuf {
    use crate::bai::{BAI_DEPTH, BAI_MIN_SHIFT, reg2bin};
    use crate::bgzf::{BGZF_EOF_BLOCK, write_bgzf_block};
    let mut raw = Vec::new();
    let mut hdr = Vec::new();
    encode_bam_header(&mut hdr, "@HD\tVN:1.6\tSO:coordinate\n", header.contigs()).unwrap();
    write_bgzf_block(&mut raw, &hdr).unwrap();
    let (mut bins, mut linear) = (BTreeMap::<u32, Vec<(u64, u64)>>::new(), vec![0_u64; 62]);
    for block in recs.chunks(32) {
        let (base, mut body, mut spans) = (raw.len() as u64, Vec::new(), Vec::new());
        for r in block {
            let at = body.len();
            encode_bam_record(&mut body, r, &[]).unwrap();
            spans.push((at, body.len()));
        }
        write_bgzf_block(&mut raw, &body).unwrap();
        let voff = |at: usize| {
            if at == body.len() {
                VirtualOffset::new(raw.len() as u64, 0).raw()
            } else {
                VirtualOffset::new(base, u16::try_from(at).unwrap()).raw()
            }
        };
        for (r, &(a, z)) in block.iter().zip(&spans) {
            let (s, e) = (u64::try_from(r.pos0).unwrap(), r.reference_end0());
            let (beg, end) = (voff(a), voff(z));
            let chunks = bins
                .entry(reg2bin(s, e, BAI_MIN_SHIFT, BAI_DEPTH))
                .or_default();
            match chunks.last_mut() {
                Some(c) if c.1 == beg => c.1 = end,
                _ => chunks.push((beg, end)),
            }
            for t in (s >> 14)..=((e - 1) >> 14) {
                let t = usize::try_from(t).unwrap();
                linear[t] = if linear[t] == 0 { beg } else { linear[t] };
            }
        }
    }
    add_pseudo_bin(&mut bins, &raw, recs.len());
    raw.extend_from_slice(&BGZF_EOF_BLOCK);
    let mut bai = b"BAI\x01".to_vec();
    bai.extend_from_slice(&1_i32.to_le_bytes());
    bai.extend_from_slice(&i32::try_from(bins.len()).unwrap().to_le_bytes());
    for (bin, chunks) in &bins {
        bai.extend_from_slice(&bin.to_le_bytes());
        bai.extend_from_slice(&i32::try_from(chunks.len()).unwrap().to_le_bytes());
        for v in chunks.iter().flat_map(|&(b, e)| [b, e]) {
            bai.extend_from_slice(&v.to_le_bytes());
        }
    }
    bai.extend_from_slice(&i32::try_from(linear.len()).unwrap().to_le_bytes());
    for v in &linear {
        bai.extend_from_slice(&v.to_le_bytes());
    }
    bai.extend_from_slice(&0_u64.to_le_bytes());
    let bam = dir.join("density.bam");
    std::fs::write(&bam, &raw).unwrap();
    std::fs::write(dir.join("density.bam.bai"), &bai).unwrap();
    bam
}

#[test]
fn bam_estimate_records_tracks_density_and_counts_same_block_chunks() {
    use tralala_core::genotype::sink_gate::RescueGuardParams;
    use tralala_core::num::usize_to_f64;
    let (header, recs) = density_fixture();
    let dir = std::env::temp_dir().join(format!("tralala_estimate_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let reader = BamIndexedReader::open(write_binned_bam(&dir, &header, &recs)).unwrap();
    std::fs::remove_dir_all(&dir).unwrap();
    let (dense_iv, sparse_iv) = ((104_000, 106_000), (660_000, 662_000));
    let truth = |(s, e): (u64, u64)| recs.iter().filter(|r| r.overlaps(0, s, e)).count();
    assert_eq!((truth(dense_iv), truth(sparse_iv)), (537, 1));
    // The sparse window's records sit inside one BGZF block.
    let chunks = reader.index().query_intervals(0, &[sparse_iv]);
    assert_eq!(chunks.len(), 1);
    assert_eq!(chunks[0].0.block_offset(), chunks[0].1.block_offset());
    let p = RescueGuardParams::DEFAULT;
    let est = |iv| reader.estimate_records(0, iv, &p).unwrap();
    let (dense, sparse) = (est(dense_iv), est(sparse_iv));
    assert!(sparse > 0.0, "{sparse}");
    assert!(dense > 100.0 * sparse, "{dense} {sparse}");
    // Per-file bytes per record from the index (the config value is only a fallback), and only
    // the window's share of its 16 kb tiles: near the records overlapping it, not the tiles'.
    let p = reader.calibrated_guard(&RescueGuardParams {
        bam_bytes_per_record: 1e6,
        ..p
    });
    let dense = reader.estimate_records(0, dense_iv, &p).unwrap();
    let truth = usize_to_f64(truth(dense_iv));
    assert!(
        (0.5 * truth..2.0 * truth).contains(&dense),
        "{dense} vs {truth}"
    );
}

#[derive(Clone)]
struct BackpressureReader {
    inner: SortedReader,
    phase2: Busy,
}

impl IndexedAlignments for BackpressureReader {
    fn header(&self) -> &BamHeader {
        self.inner.header()
    }
    fn fetch_intervals_by_id(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
    ) -> Result<Vec<BamRecord>, IoError> {
        let start = intervals.first().map_or(0, |iv| iv.0);
        if start == 0 {
            std::thread::sleep(std::time::Duration::from_millis(60));
        } else if start >= 8_000 {
            let (lock, wake) = &*self.phase2;
            let mut s = lock.lock().unwrap();
            s[0] += 1;
            s[1] = s[1].max(s[0]);
            wake.notify_all();
            let lim = std::time::Duration::from_millis(300);
            let (mut s, _) = wake.wait_timeout_while(s, lim, |s| s[1] < 4).unwrap();
            s[0] -= 1;
        }
        self.inner.fetch_intervals_by_id(ref_id, intervals)
    }
    fn for_each_unplaced<F>(&mut self, f: F) -> Result<u64, IoError>
    where
        F: FnMut(&BamRecord) -> Result<(), IoError>,
    {
        self.inner.for_each_unplaced(f)
    }
    fn index_sex_counts(&self) -> Option<SexIndexCounts> {
        None
    }
}

#[test]
fn sliding_window_resumes_all_readers_after_budget_backpressure() {
    let jobs: Vec<_> = (0..16_u64)
        .map(|i| (0, vec![(i * 1_000, i * 1_000 + 1_000)]))
        .collect();
    let phase2 = Busy::default();
    let base = BackpressureReader {
        inner: sorted_fixture(),
        phase2: Arc::clone(&phase2),
    };
    let (open, mut reader) = (|| Ok(base.clone()), base.clone());
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .unwrap();
    pool.install(|| {
        fetch_jobs_in_order(
            (&mut reader, &open),
            (&jobs, &BamRecord::clone),
            FetchMode::Full,
            4_000,
            |_, _| {},
        )
    })
    .unwrap();
    assert_eq!(phase2.0.lock().unwrap()[1], 4);
}
