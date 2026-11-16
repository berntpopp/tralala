//! Self-contained binary `BGZF` / `BAM\x01` / `.bai` / `.csi` integration tests.

use std::fs::File;
use std::io::Cursor;
use std::path::Path;

use tralala_io::IoError;
use tralala_io::bai::{BAI_DEPTH, BAI_MIN_SHIFT, BAI_PSEUDO_BIN, BamIndex, reg2bin};
use tralala_io::bam::{
    BamContig, BamIndexedReader, BamRecord, BamStreamReader, CigarKind, CigarOp, encode_bam_header,
    encode_bam_record,
};
use tralala_io::bgzf::{
    BGZF_EOF_BLOCK, DEFAULT_BGZF_WRITE_CHUNK, VirtualOffset, write_bgzf_block, write_bgzf_stream,
};

fn build_rich_aux_tags(hp: u8, rq: f32, nm: u32, sa: &str, mm_ml: (&str, &[u8])) -> Vec<u8> {
    let mut aux = Vec::new();
    aux.extend_from_slice(b"HPC");
    aux.push(hp);
    aux.extend_from_slice(b"rqf");
    aux.extend_from_slice(&rq.to_le_bytes());
    aux.extend_from_slice(b"NMI");
    aux.extend_from_slice(&nm.to_le_bytes());
    aux.extend_from_slice(b"SAZ");
    aux.extend_from_slice(sa.as_bytes());
    aux.push(0);

    let (mm, ml) = mm_ml;
    aux.extend_from_slice(b"MMZ");
    aux.extend_from_slice(mm.as_bytes());
    aux.push(0);
    aux.extend_from_slice(b"MLBC");
    let ml_len = u32::try_from(ml.len()).unwrap_or(0);
    aux.extend_from_slice(&ml_len.to_le_bytes());
    aux.extend_from_slice(ml);
    aux
}

fn make_150kb_cg_overflow_record() -> Result<(BamRecord, Vec<u8>), IoError> {
    let mut cigar_70k = Vec::with_capacity(70_000);
    for idx in 0..70_000_u32 {
        let kind = if idx % 2 == 0 {
            CigarKind::SeqMatch
        } else {
            CigarKind::SeqDiff
        };
        cigar_70k.push(CigarOp::new(kind, if idx < 10_000 { 3 } else { 2 })?);
    }
    let mut seq_150k = b"CGCGAATTCGCG".repeat(12_500);
    seq_150k.truncate(150_000);
    let aux = build_rich_aux_tags(
        1,
        0.998,
        60_000,
        "chr18,53200,+,1200M,60,4;",
        ("C+m?,0,0,0,0;", &[255, 255, 0, 255]),
    );
    let rec = BamRecord {
        ref_id: 0,
        pos0: 3_074_000,
        mapq: 60,
        flag: 0,
        next_ref_id: -1,
        next_pos0: -1,
        tlen: 0,
        qname: b"m84011_240101_0001/777/ccs".to_vec(),
        cigar: cigar_70k,
        seq: seq_150k,
        qual: vec![35_u8; 150_000],
        ..BamRecord::default()
    };
    Ok((rec, aux))
}

fn make_1_25mb_ont_record() -> Result<(BamRecord, Vec<u8>), IoError> {
    let ont_len = 1_250_000_usize;
    let ont_seq = b"ACGTACGT".repeat(ont_len >> 3);
    let ont_aux = build_rich_aux_tags(
        2,
        0.985,
        1500,
        "chr4,9000000,-,5000M,60,12;",
        ("C+m?,0,0;", &[255, 128]),
    );
    let rec = BamRecord {
        ref_id: 0,
        pos0: 5_000_000,
        mapq: 60,
        flag: 0x10,
        next_ref_id: -1,
        next_pos0: -1,
        tlen: 0,
        qname: b"ont_read_ultra_long_1_25mb".to_vec(),
        cigar: vec![CigarOp::new(
            CigarKind::Match,
            u32::try_from(ont_len).unwrap_or(0),
        )?],
        seq: ont_seq,
        qual: vec![22_u8; ont_len],
        ..BamRecord::default()
    };
    Ok((rec, ont_aux))
}

#[test]
fn decodes_150kb_cg_overflow_and_1_2mb_ont_records_across_bgzf_blocks() -> Result<(), IoError> {
    let contigs = vec![BamContig {
        name: "chr4".to_owned(),
        len: 200_000_000,
    }];
    let sam_hdr =
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr4\tLN:200000000\n@RG\tID:rg1\tSM:NA12878\n";
    let (rec_150k, aux_150k) = make_150kb_cg_overflow_record()?;
    let (rec_ont, ont_aux) = make_1_25mb_ont_record()?;

    let mut uncompressed_bam = Vec::new();
    encode_bam_header(&mut uncompressed_bam, sam_hdr, &contigs)?;
    encode_bam_record(&mut uncompressed_bam, &rec_150k, &aux_150k)?;
    encode_bam_record(&mut uncompressed_bam, &rec_ont, &ont_aux)?;

    let mut bgzf_bam = Vec::new();
    write_bgzf_stream(&mut bgzf_bam, &uncompressed_bam, DEFAULT_BGZF_WRITE_CHUNK)?;

    let mut stream = BamStreamReader::new(Cursor::new(bgzf_bam))?;
    assert_eq!(stream.header().sample_name(), Some("NA12878"));

    let mut decoded = BamRecord::default();
    assert!(stream.read_record(&mut decoded)?);
    assert_eq!(decoded.cigar, rec_150k.cigar);
    assert_eq!(decoded.reference_end0(), 3_074_000 + 150_000);
    assert_eq!(decoded.seq, rec_150k.seq);
    assert_eq!(decoded.hp, Some(1));
    assert!((decoded.rq.unwrap_or(0.0) - 0.998).abs() < 1e-6);
    assert!(decoded.has_sa);
    assert!((decoded.mean_cpg_methylation.unwrap_or(0.0) - 0.75).abs() < 1e-5);

    assert!(stream.read_record(&mut decoded)?);
    assert_eq!(decoded.seq.len(), 1_250_000);
    assert_eq!(decoded.hp, Some(2));
    assert!(!stream.read_record(&mut decoded)?);
    Ok(())
}

fn build_anchor_and_placed_irr_bytes() -> Result<(Vec<u8>, usize, Vec<u8>), IoError> {
    let anchor = BamRecord {
        ref_id: 0,
        pos0: 20_000,
        mapq: 60,
        flag: 0x1 | 0x8 | 0x40,
        next_ref_id: 0,
        next_pos0: 20_000,
        tlen: 0,
        qname: b"LH001:1:FC:1:1101:5000:6000".to_vec(),
        cigar: vec![CigarOp::new(CigarKind::Match, 150)?],
        seq: b"ACGTAC".repeat(25),
        qual: vec![37_u8; 150],
        ..BamRecord::default()
    };
    let irr_mate = BamRecord {
        ref_id: 0,
        pos0: 20_000,
        mapq: 0,
        flag: 0x1 | 0x4 | 0x80,
        next_ref_id: 0,
        next_pos0: 20_000,
        tlen: 0,
        qname: b"LH001:1:FC:1:1101:5000:6000".to_vec(),
        cigar: Vec::new(),
        seq: b"CAGCAG".repeat(25),
        qual: vec![37_u8; 150],
        ..BamRecord::default()
    };
    let unplaced_irr = BamRecord {
        ref_id: -1,
        pos0: -1,
        mapq: 0,
        flag: 0x1 | 0x4 | 0x8 | 0x40,
        next_ref_id: -1,
        next_pos0: -1,
        tlen: 0,
        qname: b"unplaced_cag_pair_1".to_vec(),
        cigar: Vec::new(),
        seq: b"CAGCAG".repeat(25),
        qual: vec![35_u8; 150],
        ..BamRecord::default()
    };

    let mut rec_pair_bytes = Vec::new();
    encode_bam_record(&mut rec_pair_bytes, &anchor, &[])?;
    let anchor_len = rec_pair_bytes.len();
    encode_bam_record(&mut rec_pair_bytes, &irr_mate, &[])?;

    let mut unplaced_bytes = Vec::new();
    encode_bam_record(&mut unplaced_bytes, &unplaced_irr, &[])?;
    Ok((rec_pair_bytes, anchor_len, unplaced_bytes))
}

fn write_straddling_and_indexed_fixture(dir: &Path) -> Result<(), IoError> {
    std::fs::create_dir_all(dir)?;
    let contigs = vec![
        BamContig {
            name: "chr4".to_owned(),
            len: 50_000_000,
        },
        BamContig {
            name: "chr18".to_owned(),
            len: 50_000_000,
        },
    ];
    let sam_hdr =
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr4\tLN:50000000\n@SQ\tSN:chr18\tLN:50000000\n";
    let mut hdr_bytes = Vec::new();
    encode_bam_header(&mut hdr_bytes, sam_hdr, &contigs)?;
    let (rec_pair_bytes, anchor_len, unplaced_bytes) = build_anchor_and_placed_irr_bytes()?;

    let split_at = anchor_len + 2;
    let mut bam_raw = Vec::new();
    let b0_comp = write_bgzf_block(&mut bam_raw, &hdr_bytes)?;
    let b1_offset = b0_comp as u64;
    let b1_comp = write_bgzf_block(&mut bam_raw, &rec_pair_bytes[..split_at])?;
    let b2_comp = write_bgzf_block(&mut bam_raw, &rec_pair_bytes[split_at..])?;
    let unplaced_block_offset = b1_offset + (b1_comp as u64) + (b2_comp as u64);
    let _b3_comp = write_bgzf_block(&mut bam_raw, &unplaced_bytes)?;
    bam_raw.extend_from_slice(&BGZF_EOF_BLOCK);
    std::fs::write(dir.join("fixture.bam"), &bam_raw)?;

    let leaf_bin = reg2bin(20_000, 20_150, BAI_MIN_SHIFT, BAI_DEPTH);
    let chunk_beg = VirtualOffset::new(b1_offset, 0);
    let chunk_end = VirtualOffset::new(unplaced_block_offset, 0);
    let mut bai = Vec::new();
    bai.extend_from_slice(b"BAI\x01");
    bai.extend_from_slice(&2_i32.to_le_bytes());
    bai.extend_from_slice(&2_i32.to_le_bytes());
    bai.extend_from_slice(&leaf_bin.to_le_bytes());
    bai.extend_from_slice(&1_i32.to_le_bytes());
    bai.extend_from_slice(&chunk_beg.raw().to_le_bytes());
    bai.extend_from_slice(&chunk_end.raw().to_le_bytes());
    bai.extend_from_slice(&BAI_PSEUDO_BIN.to_le_bytes());
    bai.extend_from_slice(&2_i32.to_le_bytes());
    bai.extend_from_slice(&chunk_beg.raw().to_le_bytes());
    bai.extend_from_slice(&chunk_end.raw().to_le_bytes());
    bai.extend_from_slice(&1_u64.to_le_bytes());
    bai.extend_from_slice(&1_u64.to_le_bytes());
    bai.extend_from_slice(&2_i32.to_le_bytes());
    bai.extend_from_slice(&0_u64.to_le_bytes());
    bai.extend_from_slice(&chunk_beg.raw().to_le_bytes());
    bai.extend_from_slice(&0_i32.to_le_bytes());
    bai.extend_from_slice(&0_i32.to_le_bytes());
    bai.extend_from_slice(&1_u64.to_le_bytes());
    std::fs::write(dir.join("fixture.bam.bai"), &bai)?;
    Ok(())
}

#[test]
fn indexed_bam_retains_placed_irr_mate_straddling_blocks_and_jumps_to_unplaced_tail()
-> Result<(), IoError> {
    let dir = std::env::temp_dir().join(format!("tralala_bam_it_{}", std::process::id()));
    write_straddling_and_indexed_fixture(&dir)?;

    let bam_path = dir.join("fixture.bam");
    let mut reader = BamIndexedReader::open(&bam_path)?;

    let hits = reader.fetch_region("chr4", 20_000, 20_010)?;
    assert_eq!(hits.len(), 2);
    assert!(!hits[0].is_unmapped());
    assert!(hits[1].is_unmapped());
    assert_eq!(hits[1].cigar, &[]);
    assert_eq!(hits[1].reference_end0(), 20_001);

    let dedup = reader.fetch_intervals_by_id(0, &[(19_950, 20_050), (20_000, 20_200)])?;
    assert_eq!(dedup.len(), 2);

    let unplaced = reader.fetch_unplaced()?;
    assert_eq!(unplaced.len(), 1);
    assert_eq!(unplaced[0].qname, b"unplaced_cag_pair_1");

    let idx = BamIndex::open(dir.join("fixture.bam.bai"))?;
    let reopened = BamIndexedReader::from_parts(File::open(&bam_path)?, idx)?;
    assert_eq!(reopened.header().contigs().len(), 2);

    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

fn encode_mm_ml_mn_duplex_fixture() -> Result<Vec<u8>, IoError> {
    let contigs = vec![BamContig {
        name: "chrX".to_owned(),
        len: 1_000_000,
    }];
    let sam_hdr = "@HD\tVN:1.6\n@SQ\tSN:chrX\tLN:1000000\n@RG\tID:r1\tPL:ONT\tSM:S1\n";
    let mut raw = Vec::new();
    encode_bam_header(&mut raw, sam_hdr, &contigs)?;

    // Record 1: Dorado duplex parent (dx:c:-1), reverse-strand read "ACGCGTAA" (5'->3' "TTACGCGT")
    // CpGs in BAM query coords: q_idx=2 (ML=0) and q_idx=4 (ML=200 > 128).
    let mut aux1 = b"dxc\xFFMMZC+m,0,0;\0MLBC\x02\x00\x00\x00".to_vec();
    aux1.extend_from_slice(&[200_u8, 0_u8]);
    let rec1 = BamRecord {
        ref_id: 0,
        pos0: 1_000,
        mapq: 60,
        flag: 0x10,
        next_ref_id: -1,
        next_pos0: -1,
        qname: b"ont_simplex_parent".to_vec(),
        cigar: vec![CigarOp::new(CigarKind::Match, 8)?],
        seq: b"ACGCGTAA".to_vec(),
        qual: vec![30_u8; 8],
        ..BamRecord::default()
    };
    encode_bam_record(&mut raw, &rec1, &aux1)?;

    // Record 2: Hard-clipped supplementary WITHOUT MN -> methylation must be None! (dx:c:1 duplex)
    let mut aux2 = b"dxc\x01MMZC+m.,0;\0MLBC\x01\x00\x00\x00\xFF".to_vec();
    let rec2 = BamRecord {
        flag: 0x800,
        qname: b"hardclipped_supp".to_vec(),
        cigar: vec![
            CigarOp::new(CigarKind::HardClip, 500)?,
            CigarOp::new(CigarKind::Match, 8)?,
        ],
        ..rec1.clone()
    };
    encode_bam_record(&mut raw, &rec2, &aux2)?;

    // Record 3: Hard-clipped supplementary WITH matching MN:C:8 -> methylation preserved!
    let mut aux3 = aux2.clone();
    aux3.extend_from_slice(b"MNC\x08");
    encode_bam_record(&mut raw, &rec2, &aux3)?;

    // Record 4: Mismatched MN:C:99 without hard-clip -> methylation must ALSO be None!
    aux2.extend_from_slice(b"MNC\x63");
    let rec4 = BamRecord {
        flag: 0,
        qname: b"bad_mn_len".to_vec(),
        cigar: vec![CigarOp::new(CigarKind::Match, 8)?],
        ..rec1
    };
    encode_bam_record(&mut raw, &rec4, &aux2)?;

    let mut gz = Vec::new();
    write_bgzf_stream(&mut gz, &raw, DEFAULT_BGZF_WRITE_CHUNK)?;
    Ok(gz)
}

fn assert_windowed_duplex_record(dec: &BamRecord) {
    assert_eq!(dec.duplex_code(), Some(-1));
    let (full_m, full_f) = dec
        .cpg_methylation_in_query_range(0, 8)
        .unwrap_or((-1.0, -1.0));
    assert!((full_m - (200.0 / 510.0)).abs() < 1e-5);
    assert!((full_f - 0.5).abs() < 1e-6);
    assert_eq!(dec.cpg_methylation_mean(), Some(full_m));
    assert_eq!(dec.cpg_methylation_in_query_range(0, 3), Some((0.0, 0.0)));
    let (right_m, right_f) = dec
        .cpg_methylation_in_query_range(3, 8)
        .unwrap_or((-1.0, -1.0));
    assert!((right_m - (200.0 / 255.0)).abs() < 1e-5);
    assert!((right_f - 1.0).abs() < 1e-6);
}

#[test]
fn mm_ml_mn_hardclip_windowed_methylation_duplex_and_platform_hint() -> Result<(), IoError> {
    let gz = encode_mm_ml_mn_duplex_fixture()?;
    let mut stream = BamStreamReader::new(Cursor::new(gz))?;
    assert_eq!(stream.header().platform_hint(), Some("ont"));

    let mut dec = BamRecord::default();
    assert!(stream.read_record(&mut dec)?);
    assert_windowed_duplex_record(&dec);

    assert!(stream.read_record(&mut dec)?);
    assert_eq!(dec.duplex_code(), Some(1));
    assert_eq!(dec.mean_cpg_methylation, None);
    assert_eq!(dec.cpg_methylation_in_query_range(0, 8), None);

    assert!(stream.read_record(&mut dec)?);
    assert!((dec.mean_cpg_methylation.unwrap() - 0.5).abs() < 1e-6);

    assert!(stream.read_record(&mut dec)?);
    assert_eq!(dec.mean_cpg_methylation, None);
    assert!(!stream.read_record(&mut dec)?);
    Ok(())
}

#[test]
fn truncated_bam_without_trailing_28_byte_bgzf_eof_is_rejected() -> Result<(), IoError> {
    let dir = std::env::temp_dir().join(format!("tralala_bam_trunc_{}", std::process::id()));
    write_straddling_and_indexed_fixture(&dir)?;
    let bam_path = dir.join("fixture.bam");
    let full_bytes = std::fs::read(&bam_path)?;
    assert!(full_bytes.ends_with(&BGZF_EOF_BLOCK));

    // Drop the trailing 28-byte BGZF EOF marker block.
    let truncated = &full_bytes[..full_bytes.len() - BGZF_EOF_BLOCK.len()];
    std::fs::write(&bam_path, truncated)?;

    // 1) BamStreamReader must read the intact records and then fail at EOF!
    let mut stream = BamStreamReader::open(&bam_path)?;
    let mut rec = BamRecord::default();
    let mut count = 0_usize;
    let stream_res = loop {
        match stream.read_record(&mut rec) {
            Ok(true) => count += 1,
            Ok(false) => break Ok(()),
            Err(e) => break Err(e),
        }
    };
    assert_eq!(count, 3);
    let err = stream_res.expect_err("truncated BAM stream must fail at EOF");
    assert!(err.to_string().contains("EOF marker"), "got: {err}");

    // 2) BamIndexedReader::fetch_region mid-file still works, while fetch_unplaced at EOF fails!
    let mut indexed = BamIndexedReader::open(&bam_path)?;
    let mid_hits = indexed.fetch_region("chr4", 20_000, 20_010)?;
    assert_eq!(mid_hits.len(), 2);
    let unp_err = indexed
        .fetch_unplaced()
        .expect_err("truncated BAM tail must fail in for_each_unplaced");
    assert!(unp_err.to_string().contains("EOF marker"), "got: {unp_err}");

    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

#[test]
fn corrupt_huge_bam_and_index_counts_and_block_size_fail_without_oom() -> Result<(), IoError> {
    // 1) Corrupt BAI n_ref = i32::MAX -> clean InvalidIndex, no 190 GB allocation
    let mut bad_bai = Vec::from(*b"BAI\x01");
    bad_bai.extend_from_slice(&i32::MAX.to_le_bytes());
    assert!(BamIndex::from_bai_reader(Cursor::new(bad_bai)).is_err());

    // 2) Corrupt CSI l_aux = i32::MAX -> clean InvalidIndex, no 2 GB allocation
    let mut bad_csi = Vec::from(*b"CSI\x01");
    bad_csi.extend_from_slice(&14_i32.to_le_bytes());
    bad_csi.extend_from_slice(&5_i32.to_le_bytes());
    bad_csi.extend_from_slice(&i32::MAX.to_le_bytes());
    assert!(BamIndex::from_raw_csi_reader(Cursor::new(bad_csi)).is_err());

    // 2b) Hostile CSI min_shift=1, depth=10 would enumerate ~10^8 bins per query -> reject
    for min_shift in [1_i32, 7] {
        let mut tiny = Vec::from(*b"CSI\x01");
        tiny.extend_from_slice(&min_shift.to_le_bytes());
        tiny.extend_from_slice(&10_i32.to_le_bytes());
        tiny.extend_from_slice(&0_i32.to_le_bytes());
        tiny.extend_from_slice(&0_i32.to_le_bytes());
        assert!(matches!(
            BamIndex::from_raw_csi_reader(Cursor::new(tiny)),
            Err(IoError::InvalidIndex(_))
        ));
    }

    // 3) Corrupt BAM l_text = i32::MAX -> clean InvalidBam
    let mut raw_hdr = Vec::from(*b"BAM\x01");
    raw_hdr.extend_from_slice(&i32::MAX.to_le_bytes());
    let mut gz_hdr = Vec::new();
    write_bgzf_stream(&mut gz_hdr, &raw_hdr, DEFAULT_BGZF_WRITE_CHUNK)?;
    assert!(BamStreamReader::new(Cursor::new(gz_hdr)).is_err());

    // 4) Corrupt BAM record block_size > (1 << 28) -> clean InvalidBam
    let mut raw_rec = Vec::new();
    encode_bam_header(&mut raw_rec, "@HD\tVN:1.6\n", &[])?;
    let huge_block_size: u32 = (1_u32 << 28) + 1;
    raw_rec.extend_from_slice(&huge_block_size.to_le_bytes());
    let mut gz_rec = Vec::new();
    write_bgzf_stream(&mut gz_rec, &raw_rec, DEFAULT_BGZF_WRITE_CHUNK)?;
    let mut stream = BamStreamReader::new(Cursor::new(gz_rec))?;
    let mut rec = BamRecord::default();
    assert!(matches!(
        stream.read_record(&mut rec),
        Err(IoError::InvalidBam(_))
    ));
    Ok(())
}

#[test]
fn csi_loffset_pruning_and_bai_tile_beyond_linear_intervals() -> Result<(), IoError> {
    // 1) CSI loffset prunes upstream chunk in parent bin 585 when querying downstream leaf bin
    let mut raw_csi = Vec::new();
    raw_csi.extend_from_slice(b"CSI\x01");
    raw_csi.extend_from_slice(&14_i32.to_le_bytes());
    raw_csi.extend_from_slice(&5_i32.to_le_bytes());
    raw_csi.extend_from_slice(&0_i32.to_le_bytes());
    raw_csi.extend_from_slice(&1_i32.to_le_bytes());

    let parent_bin = 585_u32;
    let leaf_bin = reg2bin(80_000, 80_100, 14, 5);
    raw_csi.extend_from_slice(&2_i32.to_le_bytes());
    raw_csi.extend_from_slice(&parent_bin.to_le_bytes());
    raw_csi.extend_from_slice(&VirtualOffset::new(500, 0).raw().to_le_bytes());
    raw_csi.extend_from_slice(&1_i32.to_le_bytes());
    raw_csi.extend_from_slice(&VirtualOffset::new(500, 0).raw().to_le_bytes());
    raw_csi.extend_from_slice(&VirtualOffset::new(900, 0).raw().to_le_bytes());

    raw_csi.extend_from_slice(&leaf_bin.to_le_bytes());
    raw_csi.extend_from_slice(&VirtualOffset::new(100_000, 0).raw().to_le_bytes());
    raw_csi.extend_from_slice(&1_i32.to_le_bytes());
    raw_csi.extend_from_slice(&VirtualOffset::new(100_000, 0).raw().to_le_bytes());
    raw_csi.extend_from_slice(&VirtualOffset::new(110_000, 0).raw().to_le_bytes());

    let csi = BamIndex::from_raw_csi_reader(Cursor::new(raw_csi))?;
    assert_eq!(
        csi.query_chunks(0, 80_000, 80_100),
        vec![(
            VirtualOffset::new(100_000, 0),
            VirtualOffset::new(110_000, 0)
        )]
    );

    // 2) BAI query on tile beyond linear_intervals.len() succeeds without panic
    let mut raw_bai = Vec::new();
    raw_bai.extend_from_slice(b"BAI\x01");
    raw_bai.extend_from_slice(&1_i32.to_le_bytes());
    raw_bai.extend_from_slice(&1_i32.to_le_bytes());
    raw_bai.extend_from_slice(&parent_bin.to_le_bytes());
    raw_bai.extend_from_slice(&1_i32.to_le_bytes());
    raw_bai.extend_from_slice(&VirtualOffset::new(200, 0).raw().to_le_bytes());
    raw_bai.extend_from_slice(&VirtualOffset::new(400, 0).raw().to_le_bytes());
    raw_bai.extend_from_slice(&1_i32.to_le_bytes());
    raw_bai.extend_from_slice(&VirtualOffset::new(200, 0).raw().to_le_bytes());
    let bai = BamIndex::from_bai_reader(Cursor::new(raw_bai))?;
    assert_eq!(
        bai.query_chunks(0, 80_000, 80_100),
        vec![(VirtualOffset::new(200, 0), VirtualOffset::new(400, 0))]
    );
    assert_eq!(bai.query_chunks(0, 200_000, 200_100), vec![]);
    Ok(())
}

#[test]
fn indexed_bam_two_intervals_10mb_apart_share_bin_without_duplicates() -> Result<(), IoError> {
    let dir = std::env::temp_dir().join(format!("tralala_10mb_{}", std::process::id()));
    std::fs::create_dir_all(&dir)?;
    let contigs = vec![BamContig {
        name: "chr1".to_owned(),
        len: 50_000_000,
    }];
    let mut hdr_bytes = Vec::new();
    encode_bam_header(
        &mut hdr_bytes,
        "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:50000000\n",
        &contigs,
    )?;
    let mut rec_bytes = Vec::new();
    for (qname, pos0) in [
        (b"r_100kb".as_slice(), 100_000_i32),
        (b"r_5mb_mid".as_slice(), 5_000_000_i32),
        (b"r_10_1mb".as_slice(), 10_100_000_i32),
    ] {
        let r = BamRecord {
            ref_id: 0,
            pos0,
            mapq: 60,
            next_ref_id: -1,
            next_pos0: -1,
            qname: qname.to_vec(),
            cigar: vec![CigarOp::new(CigarKind::Match, 150)?],
            seq: b"ACGTAC".repeat(25),
            qual: vec![35_u8; 150],
            ..BamRecord::default()
        };
        encode_bam_record(&mut rec_bytes, &r, &[])?;
    }
    let mut bam_raw = Vec::new();
    let b0 = write_bgzf_block(&mut bam_raw, &hdr_bytes)? as u64;
    let b1 = write_bgzf_block(&mut bam_raw, &rec_bytes)? as u64;
    bam_raw.extend_from_slice(&BGZF_EOF_BLOCK);
    let bam_path = dir.join("ten_mb.bam");
    std::fs::write(&bam_path, &bam_raw)?;

    let mut bai_10m = Vec::new();
    bai_10m.extend_from_slice(b"BAI\x01");
    bai_10m.extend_from_slice(&1_i32.to_le_bytes());
    bai_10m.extend_from_slice(&1_i32.to_le_bytes());
    bai_10m.extend_from_slice(&0_u32.to_le_bytes());
    bai_10m.extend_from_slice(&1_i32.to_le_bytes());
    bai_10m.extend_from_slice(&VirtualOffset::new(b0, 0).raw().to_le_bytes());
    bai_10m.extend_from_slice(&VirtualOffset::new(b0 + b1, 0).raw().to_le_bytes());
    bai_10m.extend_from_slice(&0_i32.to_le_bytes());
    std::fs::write(dir.join("ten_mb.bam.bai"), &bai_10m)?;

    let shared_idx = std::sync::Arc::new(BamIndex::open(dir.join("ten_mb.bam.bai"))?);
    let mut rdr =
        BamIndexedReader::from_parts(File::open(&bam_path)?, std::sync::Arc::clone(&shared_idx))?;
    let hits = rdr.fetch_intervals_by_id(0, &[(100_000, 100_100), (10_100_000, 10_100_100)])?;
    assert_eq!(hits.len(), 2);
    assert_eq!(hits[0].qname, b"r_100kb");
    assert_eq!(hits[1].qname, b"r_10_1mb");
    assert!(hits[0].virtual_offset < hits[1].virtual_offset);

    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

#[test]
fn bai_rejects_hostile_ref_count_before_allocating() {
    let mut bai = b"BAI\x01".to_vec();
    bai.extend_from_slice(&i32::MAX.to_le_bytes());
    let err = BamIndex::from_bai_reader(Cursor::new(bai));
    assert!(matches!(err, Err(IoError::InvalidIndex(msg)) if msg.contains("BAI n_ref")));
}

/// ~90-block single-contig `BAM` of `n` random 150 bp reads plus a one-chunk (bin 0) `.bai`.
fn write_many_block_bam(dir: &Path, n: u32) -> Result<(), IoError> {
    std::fs::create_dir_all(dir)?;
    let contigs = [BamContig {
        name: "chr1".to_owned(),
        len: 50_000_000,
    }];
    let mut hdr = Vec::new();
    encode_bam_header(&mut hdr, "@SQ\tSN:chr1\tLN:50000000\n", &contigs)?;
    let mut x = 0x2545_F491_4F6C_DD1D_u64;
    let mut recs = Vec::new();
    for i in 0..n {
        let seq = (0..150)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                b"ACGT"[usize::from(x.to_le_bytes()[2] & 3)]
            })
            .collect();
        let rec = BamRecord {
            pos0: i32::try_from(i * 7).unwrap_or(0),
            mapq: 60,
            qname: format!("read{i}").into_bytes(),
            cigar: vec![CigarOp::new(CigarKind::Match, 150)?],
            seq,
            qual: (0..150)
                .map(|j| 20 + u8::try_from((i + j) % 21).unwrap_or(0))
                .collect(),
            ..BamRecord::default()
        };
        encode_bam_record(&mut recs, &rec, &[])?;
    }
    let mut bam = Vec::new();
    let first = write_bgzf_block(&mut bam, &hdr)? as u64;
    write_bgzf_stream(&mut bam, &recs, DEFAULT_BGZF_WRITE_CHUNK)?;
    let eof_block = (bam.len() - BGZF_EOF_BLOCK.len()) as u64;
    std::fs::write(dir.join("many.bam"), &bam)?;
    let mut bai = b"BAI\x01".to_vec();
    for v in [1_i32, 1, 0, 1] {
        bai.extend_from_slice(&v.to_le_bytes());
    }
    bai.extend_from_slice(&VirtualOffset::new(first, 0).raw().to_le_bytes());
    bai.extend_from_slice(&VirtualOffset::new(eof_block, 0).raw().to_le_bytes());
    bai.extend_from_slice(&0_i32.to_le_bytes());
    std::fs::write(dir.join("many.bam.bai"), &bai)?;
    Ok(())
}

#[test]
fn indexed_fetch_is_identical_at_1_and_4_rayon_threads() -> Result<(), IoError> {
    let dir = std::env::temp_dir().join(format!("tralala_bam_par_{}", std::process::id()));
    write_many_block_bam(&dir, 20_000)?;
    let fetch = |threads: usize| -> Result<Vec<BamRecord>, IoError> {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .map_err(|e| IoError::InvalidBam(e.to_string()))?;
        let mut reader = BamIndexedReader::open(dir.join("many.bam"))?;
        pool.install(|| reader.fetch_intervals_by_id(0, &[(1_000, 2_000), (50_000, 120_000)]))
    };
    let serial = fetch(1)?;
    let parallel = fetch(4)?;
    // Reads overlapping [1000, 2000) and [50000, 120000) at 7 bp spacing, 150 bp long.
    assert_eq!(serial.len(), 164 + 10_021);
    assert_eq!(parallel, serial);
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}
