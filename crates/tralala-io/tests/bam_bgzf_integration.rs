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
    assert_eq!(decoded.nm, Some(60_000));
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
    assert!(hits[0].illumina_coords().is_some());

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
