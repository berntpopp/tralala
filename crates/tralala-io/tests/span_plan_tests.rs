//! Planned span reads (index chunks merged under a byte gap, one large read each) return the
//! same records in the same order as unmerged and per-region fetches.

#[cfg(test)]
mod tests {
    use std::path::{Path, PathBuf};

    use tralala_core::rng::RngStream;
    use tralala_io::bai::{BAI_DEPTH, BAI_MIN_SHIFT, reg2bin};
    use tralala_io::bam::{
        BamContig, BamIndexedReader, BamRecord, CigarKind, CigarOp, encode_bam_header,
        encode_bam_record,
    };
    use tralala_io::bgzf::{BGZF_EOF_BLOCK, VirtualOffset, write_bgzf_block};

    /// Uncompressed bytes per `BGZF` block: small, so records straddle blocks and regions share them.
    const BLOCK: usize = 4_000;

    fn read_at(rng: &mut RngStream, i: usize, ref_id: i32) -> BamRecord {
        // Read 7: ~1.4 Mbp, a ~2.1 MiB record (past the 24 KiB tail and the 1 MiB read cap).
        let len = match i {
            7 => 1_400_000,
            _ if i.is_multiple_of(30) => 8_000,
            _ => 150,
        };
        let seq: Vec<u8> = (0..len)
            .map(|_| b"ACGT"[(rng.next_u64() % 4) as usize])
            .collect();
        BamRecord {
            ref_id,
            pos0: if ref_id < 0 {
                -1
            } else {
                let at = i32::try_from(rng.next_u64() % 1_900_000).unwrap();
                if i == 7 { 300_000 } else { at }
            },
            flag: if ref_id < 0 { 0x4 } else { 0 },
            mapq: 60,
            next_ref_id: -1,
            next_pos0: -1,
            qname: format!("r{i}").into_bytes(),
            cigar: if ref_id < 0 {
                Vec::new()
            } else {
                vec![CigarOp::new(CigarKind::Match, len).unwrap()]
            },
            qual: vec![30; seq.len()],
            seq,
            ..BamRecord::default()
        }
    }

    /// One-contig coordinate-sorted `BAM` (placed reads, then an unplaced tail) in small blocks,
    /// with a per-bin `BAI`. Returns the records with their virtual offsets.
    fn write_fixture(dir: &Path) -> (PathBuf, Vec<BamRecord>) {
        let mut rng = RngStream::new(7, "SPAN_PLAN_FIXTURE");
        let mut recs: Vec<BamRecord> = (0..6_000).map(|i| read_at(&mut rng, i, 0)).collect();
        recs.sort_by_key(|r| r.pos0);
        recs.extend((6_000..6_400).map(|i| read_at(&mut rng, i, -1)));
        let contigs = [BamContig {
            name: "c0".to_owned(),
            len: 2_000_000,
        }];
        let mut raw = Vec::new();
        let mut hdr = Vec::new();
        encode_bam_header(&mut hdr, "@HD\tVN:1.6\tSO:coordinate\n", &contigs).unwrap();
        write_bgzf_block(&mut raw, &hdr).unwrap();
        let mut stream = Vec::new();
        let mut starts = Vec::new();
        for r in &recs {
            starts.push(stream.len());
            encode_bam_record(&mut stream, r, &[]).unwrap();
        }
        starts.push(stream.len());
        let mut block_offs = Vec::new();
        for piece in stream.chunks(BLOCK) {
            block_offs.push(raw.len() as u64);
            write_bgzf_block(&mut raw, piece).unwrap();
        }
        block_offs.push(raw.len() as u64);
        raw.extend_from_slice(&BGZF_EOF_BLOCK);
        let voff = |u: usize| {
            let (b, o) = (u.div_euclid(BLOCK), u.rem_euclid(BLOCK));
            VirtualOffset::new(block_offs[b], u16::try_from(o).unwrap())
        };
        for (r, &s) in recs.iter_mut().zip(&starts) {
            r.virtual_offset = voff(s);
        }
        let bam = dir.join("span.bam");
        std::fs::write(&bam, &raw).unwrap();
        std::fs::write(dir.join("span.bam.bai"), bai(&recs, &starts, &voff)).unwrap();
        (bam, recs)
    }

    fn bai(recs: &[BamRecord], starts: &[usize], voff: &dyn Fn(usize) -> VirtualOffset) -> Vec<u8> {
        let mut bins: std::collections::BTreeMap<u32, Vec<(u64, u64)>> =
            std::collections::BTreeMap::default();
        let mut linear = vec![0_u64; (2_000_000 >> 14) + 1];
        for (i, r) in recs.iter().enumerate().filter(|(_, r)| r.ref_id == 0) {
            let (beg, end) = (voff(starts[i]).raw(), voff(starts[i + 1]).raw());
            let (p, e) = (u64::try_from(r.pos0).unwrap(), r.reference_end0());
            let chunks = bins
                .entry(reg2bin(p, e, BAI_MIN_SHIFT, BAI_DEPTH))
                .or_default();
            match chunks.last_mut() {
                Some(last) if last.1 == beg => last.1 = end,
                _ => chunks.push((beg, end)),
            }
            for t in (p >> 14)..=((e - 1) >> 14) {
                let slot = &mut linear[usize::try_from(t).unwrap()];
                if *slot == 0 {
                    *slot = beg;
                }
            }
        }
        let mut out = b"BAI\x01".to_vec();
        out.extend_from_slice(&1_i32.to_le_bytes());
        out.extend_from_slice(&i32::try_from(bins.len()).unwrap().to_le_bytes());
        for (bin, chunks) in &bins {
            out.extend_from_slice(&bin.to_le_bytes());
            out.extend_from_slice(&i32::try_from(chunks.len()).unwrap().to_le_bytes());
            for (b, e) in chunks {
                out.extend_from_slice(&b.to_le_bytes());
                out.extend_from_slice(&e.to_le_bytes());
            }
        }
        out.extend_from_slice(&i32::try_from(linear.len()).unwrap().to_le_bytes());
        for o in &linear {
            out.extend_from_slice(&o.to_le_bytes());
        }
        out.extend_from_slice(&400_u64.to_le_bytes());
        out
    }

    #[test]
    fn merged_span_reads_equal_unmerged_and_per_region_fetches() {
        let dir = std::env::temp_dir().join(format!("tralala_span_plan_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let (bam, recs) = write_fixture(&dir);
        // Overlapping, block-sharing, close, far, and inside-one-long-read-only intervals.
        let ivs = [
            (100_000, 101_000),
            (100_500, 102_000),
            (300_000, 300_200),
            (300_400, 300_600),
            (520_000, 530_000),
            (900_000, 900_050),
            (1_500_000, 1_560_000),
            (1_899_000, 2_000_000),
        ];
        let truth: Vec<&BamRecord> = recs
            .iter()
            .filter(|r| ivs.iter().any(|&(s, e)| r.overlaps(0, s, e)))
            .collect();
        let open = |gap: u64| {
            BamIndexedReader::open(&bam)
                .unwrap()
                .with_merge_gap_bytes(gap)
        };
        let mut per_region: Vec<BamRecord> = ivs
            .iter()
            .flat_map(|&iv| open(0).fetch_intervals_by_id(0, &[iv]).unwrap())
            .collect();
        per_region.sort_by_key(|r| r.virtual_offset);
        per_region.dedup_by_key(|r| r.virtual_offset);
        let unplaced = open(0).fetch_unplaced().unwrap();
        for (threads, gap) in [(1, 0), (1, 4_096), (4, 65_536), (7, 1 << 20), (4, u64::MAX)] {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap();
            let (got, tail) = pool.install(|| {
                let mut r = open(gap);
                (
                    r.fetch_intervals_by_id(0, &ivs).unwrap(),
                    r.fetch_unplaced().unwrap(),
                )
            });
            assert!(got == per_region, "gap {gap}, {threads} threads");
            assert!(tail == unplaced, "unplaced, gap {gap}, {threads} threads");
        }
        std::fs::remove_dir_all(&dir).unwrap();
        let key = |r: &BamRecord| (r.virtual_offset, r.qname.clone());
        assert!(truth.len() > 100 && per_region.iter().map(key).eq(truth.into_iter().map(key)));
        let tail_truth = recs.iter().filter(|r| r.ref_id < 0).map(key);
        assert!(unplaced.len() == 400 && unplaced.iter().map(key).eq(tail_truth));
    }

    /// Single and paired random intervals of 1 bp to 40 kb: the index bound loses no record.
    #[test]
    fn random_intervals_return_every_overlapping_record() {
        let dir = std::env::temp_dir().join(format!("tralala_span_rand_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let (bam, recs) = write_fixture(&dir);
        let mut rng = RngStream::new(11, "SPAN_PLAN_INTERVALS");
        let mut reader = BamIndexedReader::open(&bam).unwrap();
        for _ in 0..300 {
            let mut one = || {
                let s = rng.next_u64() % 1_999_000;
                (s, (s + 1 + rng.next_u64() % 40_000).min(2_000_000))
            };
            let pair = [one(), one()];
            for ivs in [&pair[..1], &pair[..]] {
                let got = reader.fetch_intervals_by_id(0, ivs).unwrap();
                let hit = |r: &&BamRecord| ivs.iter().any(|&(s, e)| r.overlaps(0, s, e));
                let want = recs.iter().filter(hit).map(|r| r.virtual_offset);
                assert!(got.iter().map(|r| r.virtual_offset).eq(want), "{ivs:?}");
            }
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
