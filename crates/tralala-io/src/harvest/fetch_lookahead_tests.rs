//! A slow job must not hold the other readers back in the light fetch modes.

use std::sync::{Arc, Condvar, Mutex};

use crate::bam::{BamHeader, BamRecord, encode_bam_header};
use crate::error::IoError;
use crate::harvest::SexIndexCounts;
use crate::harvest::source::{FetchMode, IndexedAlignments, fetch_jobs_in_order};

/// Job 0 (a satellite window) returns only once `others` jobs were fetched, or after 5 s.
#[derive(Clone)]
struct SlowFirst {
    header: BamHeader,
    done: Arc<(Mutex<usize>, Condvar)>,
    others: usize,
}

impl IndexedAlignments for SlowFirst {
    fn header(&self) -> &BamHeader {
        &self.header
    }
    fn fetch_intervals_by_id(
        &mut self,
        _: usize,
        intervals: &[(u64, u64)],
    ) -> Result<Vec<BamRecord>, IoError> {
        let (lock, wake) = &*self.done;
        let mut done = lock.lock().unwrap();
        if intervals[0].0 == 0 {
            let limit = std::time::Duration::from_secs(5);
            let wait = wake.wait_timeout_while(done, limit, |n| *n < self.others);
            assert!(!wait.unwrap().1.timed_out(), "readers idle behind job 0");
        } else {
            *done += 1;
            wake.notify_all();
        }
        Ok(Vec::new())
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

#[test]
fn light_fetch_runs_past_a_slow_first_job() {
    let jobs: Vec<_> = (0..64_u64)
        .map(|i| (0, vec![(i * 1_000, i * 1_000 + 1_000)]))
        .collect();
    let mut hdr = Vec::new();
    encode_bam_header(&mut hdr, "", &[]).unwrap();
    let base = SlowFirst {
        header: BamHeader::read_from(&mut hdr.as_slice()).unwrap(),
        done: Arc::default(),
        others: 63,
    };
    let (open, mut reader) = (|| Ok(base.clone()), base.clone());
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .unwrap();
    let mut handed = 0;
    pool.install(|| {
        fetch_jobs_in_order(
            (&mut reader, &open),
            (&jobs, &BamRecord::clone),
            FetchMode::HeadersOnly,
            4_000,
            |_, _| handed += 1,
        )
    })
    .unwrap();
    assert_eq!(handed, 64);
}

/// A read behind an empty mid-file `BGZF` block that reaches past a run end is handed once: its
/// offset is the same whether it was read in sequence or reached by the index.
#[test]
fn straddler_behind_an_empty_block_is_handed_once() {
    use crate::bam::{BamContig, BamIndexedReader, CigarKind, CigarOp, encode_bam_record};
    use crate::bgzf::write_bgzf_block;
    let dir = std::env::temp_dir().join(format!("trl_empty_block_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let bam = dir.join("a.bam");
    let contig = BamContig {
        name: "c0".into(),
        len: 60_000,
    };
    let (mut file, mut raw) = (Vec::new(), Vec::new());
    encode_bam_header(&mut raw, "@HD\tVN:1.6\tSO:coordinate\n", &[contig]).unwrap();
    write_bgzf_block(&mut file, &raw).unwrap();
    for (pos0, name) in [(100, "a"), (16_370, "b")] {
        let rec = BamRecord {
            ref_id: 0,
            pos0,
            mapq: 60,
            next_ref_id: -1,
            next_pos0: -1,
            qname: name.into(),
            cigar: vec![CigarOp::new(CigarKind::Match, 60).unwrap()],
            seq: vec![b'A'; 60],
            qual: vec![30; 60],
            ..BamRecord::default()
        };
        raw.clear();
        encode_bam_record(&mut raw, &rec, &[]).unwrap();
        write_bgzf_block(&mut file, &raw).unwrap();
        write_bgzf_block(&mut file, &[]).unwrap();
    }
    std::fs::write(&bam, file).unwrap();
    crate::test_support::samtools(&["index", bam.to_str().unwrap()]).unwrap();
    let mut reader = BamIndexedReader::open(&bam).unwrap();
    let jobs = [(0, vec![(0, 16_384)]), (0, vec![(16_384, 17_000)])];
    let mut names = Vec::new();
    fetch_jobs_in_order(
        (&mut reader, &|| BamIndexedReader::open(&bam)),
        (&jobs, &|r: &BamRecord| r.clone()),
        FetchMode::Full,
        1 << 20,
        |_, recs| names.extend(recs.into_iter().map(|r| r.qname)),
    )
    .unwrap();
    std::fs::remove_dir_all(&dir).unwrap();
    assert_eq!(names, [b"a".to_vec(), b"b".to_vec()]);
}
