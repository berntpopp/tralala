//! Targeted `CG:B,I` placeholder gating and multi-interval fetch tests.

use std::fs::File;
use std::io::Cursor;

use tralala_io::IoError;
use tralala_io::bai::BamIndex;
use tralala_io::bam::{
    BamContig, BamIndexedReader, BamRecord, BamStreamReader, CigarKind, CigarOp, encode_bam_header,
    encode_bam_record,
};
use tralala_io::bgzf::{
    BGZF_EOF_BLOCK, DEFAULT_BGZF_WRITE_CHUNK, VirtualOffset, write_bgzf_block, write_bgzf_stream,
};

fn chr1_header() -> Result<Vec<u8>, IoError> {
    let contigs = vec![BamContig {
        name: "chr1".to_owned(),
        len: 1_000_000,
    }];
    let mut hdr = Vec::new();
    encode_bam_header(
        &mut hdr,
        "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000000\n",
        &contigs,
    )?;
    Ok(hdr)
}

fn read_with_cigar(qname: &[u8], pos0: i32, cigar: Vec<CigarOp>, l_seq: usize) -> BamRecord {
    BamRecord {
        ref_id: 0,
        pos0,
        mapq: 60,
        next_ref_id: -1,
        next_pos0: -1,
        qname: qname.to_vec(),
        cigar,
        seq: b"ACGT".repeat(l_seq.div_ceil(4))[..l_seq].to_vec(),
        qual: vec![30_u8; l_seq],
        ..BamRecord::default()
    }
}

fn cg_aux(ops: &[CigarOp]) -> Vec<u8> {
    let mut aux = b"CGBI".to_vec();
    aux.extend_from_slice(&u32::try_from(ops.len()).unwrap_or(0).to_le_bytes());
    for op in ops {
        aux.extend_from_slice(&op.raw().to_le_bytes());
    }
    aux
}

#[test]
fn cg_tag_replaces_cigar_only_for_exact_soft_clip_ref_skip_placeholder() -> Result<(), IoError> {
    let real = vec![
        CigarOp::new(CigarKind::Match, 60)?,
        CigarOp::new(CigarKind::Ins, 40)?,
    ];
    let m100 = vec![CigarOp::new(CigarKind::Match, 100)?];
    let placeholder = vec![
        CigarOp::new(CigarKind::SoftClip, 100)?,
        CigarOp::new(CigarKind::RefSkip, 60)?,
    ];
    let clip_del = vec![
        CigarOp::new(CigarKind::SoftClip, 100)?,
        CigarOp::new(CigarKind::Del, 60)?,
    ];
    let cases = [
        (b"honoured".as_slice(), placeholder, real.clone()),
        (b"plain_m".as_slice(), m100.clone(), m100),
        (b"clip_then_del".as_slice(), clip_del.clone(), clip_del),
    ];
    let mut raw = chr1_header()?;
    for (qname, header_cigar, _) in &cases {
        let rec = read_with_cigar(qname, 1_000, header_cigar.clone(), 100);
        encode_bam_record(&mut raw, &rec, &cg_aux(&real))?;
    }
    let mut gz = Vec::new();
    write_bgzf_stream(&mut gz, &raw, DEFAULT_BGZF_WRITE_CHUNK)?;
    let mut stream = BamStreamReader::new(Cursor::new(gz))?;
    let mut dec = BamRecord::default();
    for (qname, _, want) in &cases {
        assert!(stream.read_record(&mut dec)?);
        assert_eq!(dec.qname, *qname);
        assert_eq!(dec.cigar, *want, "{}", String::from_utf8_lossy(qname));
    }
    assert!(!stream.read_record(&mut dec)?);
    Ok(())
}

/// Writes `recs` as one BGZF block plus a `.bai` whose bin 0 chunk spans that block.
fn write_single_bin_indexed_bam(
    dir: &std::path::Path,
    recs: &[BamRecord],
) -> Result<(std::path::PathBuf, std::path::PathBuf), IoError> {
    let mut body = Vec::new();
    for r in recs {
        encode_bam_record(&mut body, r, &[])?;
    }
    let mut bam_raw = Vec::new();
    let b0 = write_bgzf_block(&mut bam_raw, &chr1_header()?)? as u64;
    let b1 = write_bgzf_block(&mut bam_raw, &body)? as u64;
    bam_raw.extend_from_slice(&BGZF_EOF_BLOCK);
    let bam_path = dir.join("ivs.bam");
    std::fs::write(&bam_path, &bam_raw)?;

    let mut bai = b"BAI\x01".to_vec();
    for v in [1_i32, 1, 0, 1] {
        bai.extend_from_slice(&v.to_le_bytes());
    }
    bai.extend_from_slice(&VirtualOffset::new(b0, 0).raw().to_le_bytes());
    bai.extend_from_slice(&VirtualOffset::new(b0 + b1, 0).raw().to_le_bytes());
    bai.extend_from_slice(&0_i32.to_le_bytes());
    let bai_path = dir.join("ivs.bam.bai");
    std::fs::write(&bai_path, &bai)?;

    Ok((bam_path, bai_path))
}

#[test]
fn fetch_intervals_normalizes_unsorted_overlapping_intervals_and_matches_brute_force()
-> Result<(), IoError> {
    let dir = std::env::temp_dir().join(format!("tralala_ivs_{}", std::process::id()));
    std::fs::create_dir_all(&dir)?;
    let mut recs: Vec<BamRecord> = (0..20)
        .map(|k| {
            let cig = vec![CigarOp::new(CigarKind::Match, 100)?];
            Ok(read_with_cigar(
                format!("r{k}").as_bytes(),
                k * 1_000,
                cig,
                100,
            ))
        })
        .collect::<Result<_, IoError>>()?;
    // Starts before every interval but spans into two of them: must be returned exactly once.
    let long = vec![CigarOp::new(CigarKind::Match, 9_600)?];
    recs.insert(1, read_with_cigar(b"r_long", 500, long, 9_600));

    let (bam_path, bai_path) = write_single_bin_indexed_bam(&dir, &recs)?;

    let ivs = [
        (15_050, 15_060),
        (2_050, 5_000),
        (2_000, 2_100),
        (9_999, 10_000),
        (7_100, 7_101),
        (18_100, 18_100),
    ];
    let mut rdr = BamIndexedReader::from_parts(File::open(&bam_path)?, BamIndex::open(&bai_path)?)?;
    let got: Vec<Vec<u8>> = rdr
        .fetch_intervals_by_id(0, &ivs)?
        .into_iter()
        .map(|r| r.qname)
        .collect();
    let want: Vec<Vec<u8>> = recs
        .iter()
        .filter(|r| {
            let (s, e) = (u64::try_from(r.pos0).unwrap_or(0), r.reference_end0());
            ivs.iter().any(|&(a, b)| a < b && s < b && e > a)
        })
        .map(|r| r.qname.clone())
        .collect();
    assert_eq!(
        want,
        vec![
            b"r_long".to_vec(),
            b"r2".to_vec(),
            b"r3".to_vec(),
            b"r4".to_vec(),
            b"r15".to_vec()
        ]
    );
    assert_eq!(got, want);
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

fn count_records(raw: &[u8]) -> Result<usize, IoError> {
    let mut gz = Vec::new();
    write_bgzf_stream(&mut gz, raw, DEFAULT_BGZF_WRITE_CHUNK)?;
    let mut stream = BamStreamReader::new(Cursor::new(gz))?;
    let mut n = 0;
    while stream.read_record(&mut BamRecord::default())? {
        n += 1;
    }
    Ok(n)
}

#[test]
fn cigar_query_length_must_match_l_seq_after_cg_promotion() -> Result<(), IoError> {
    let huge = vec![CigarOp::new(CigarKind::Match, 268_435_455)?];
    let mut raw = chr1_header()?;
    encode_bam_record(&mut raw, &read_with_cigar(b"huge_m", 1_000, huge, 100), &[])?;
    let res = count_records(&raw);
    assert!(
        matches!(res, Err(IoError::InvalidBam(ref m)) if m.contains("l_seq")),
        "{res:?}"
    );

    // A CG-promoted 60M45I (105 query bases) behind a 100S60N placeholder is a mismatch too.
    let bad_cg = [
        CigarOp::new(CigarKind::Match, 60)?,
        CigarOp::new(CigarKind::Ins, 45)?,
    ];
    let placeholder = vec![
        CigarOp::new(CigarKind::SoftClip, 100)?,
        CigarOp::new(CigarKind::RefSkip, 60)?,
    ];
    let mut raw = chr1_header()?;
    let rec = read_with_cigar(b"bad_cg", 1_000, placeholder, 100);
    encode_bam_record(&mut raw, &rec, &cg_aux(&bad_cg))?;
    assert!(count_records(&raw).is_err());

    // SEQ '*' (l_seq == 0), CIGAR-less records and hard clips (not query-consuming) stay valid.
    let mut raw = chr1_header()?;
    let m100 = vec![CigarOp::new(CigarKind::Match, 100)?];
    encode_bam_record(&mut raw, &read_with_cigar(b"no_seq", 1_000, m100, 0), &[])?;
    encode_bam_record(
        &mut raw,
        &read_with_cigar(b"no_cig", 1_000, Vec::new(), 10),
        &[],
    )?;
    let h10m90 = vec![
        CigarOp::new(CigarKind::HardClip, 10)?,
        CigarOp::new(CigarKind::Match, 90)?,
    ];
    encode_bam_record(
        &mut raw,
        &read_with_cigar(b"h10m90", 1_000, h10m90, 90),
        &[],
    )?;
    assert_eq!(count_records(&raw)?, 3);
    Ok(())
}

#[test]
fn bai_chunk_pointing_past_truncated_bam_is_an_error_not_zero_reads() -> Result<(), IoError> {
    let dir = std::env::temp_dir().join(format!("tralala_trunc_{}", std::process::id()));
    std::fs::create_dir_all(&dir)?;
    let cig = vec![CigarOp::new(CigarKind::Match, 100)?];
    let recs = [read_with_cigar(b"r0", 1_000, cig, 100)];
    let (bam_path, bai_path) = write_single_bin_indexed_bam(&dir, &recs)?;
    // Keep only the header block: the record block the .bai chunk points at is gone.
    let mut hdr_only = Vec::new();
    write_bgzf_block(&mut hdr_only, &chr1_header()?)?;
    std::fs::write(&bam_path, &hdr_only)?;
    let mut rdr = BamIndexedReader::from_parts(File::open(&bam_path)?, BamIndex::open(&bai_path)?)?;
    let fetched = rdr.fetch_intervals_by_id(0, &[(900, 1_200)]);
    assert!(
        matches!(fetched, Err(IoError::InvalidBgzf(_))),
        "{fetched:?}"
    );
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}
