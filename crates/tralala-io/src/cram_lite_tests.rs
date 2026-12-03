//! Hand-built slices against [`super::decode_slice`]: hostile counts are errors, never aborts.

use super::*;

type TestResult = std::result::Result<(), Box<dyn std::error::Error>>;

/// A raw block: method 0, content type, id, sizes, data and its `CRC32`.
fn block(content_type: u8, id: u8, data: &[u8]) -> Vec<u8> {
    let len = u8::try_from(data.len()).unwrap_or(0);
    let mut b = vec![0, content_type, id, len, len];
    b.extend_from_slice(data);
    let mut crc = flate2::Crc::new();
    crc.update(&b);
    b.extend_from_slice(&crc.sum().to_le_bytes());
    b
}

#[test]
fn a_slice_claiming_i32_max_records_is_an_error_not_an_abort() -> TestResult {
    // Preservation map {SM}, series {BF: EXTERNAL(1)}, no tags.
    let ch = [
        &[8, 1][..],
        b"SM",
        &[0x1b; 5],
        &[6, 1],
        b"BF",
        &[1, 1, 1],
        &[1, 0],
    ]
    .concat();
    let plan = Plan::new(CompressionMap::parse(&ch)?, DecodeLevel::Light);
    // Unmapped slice (ref -1) of i32::MAX records, one block (core), no reference.
    let max = [0xf7, 0xff, 0xff, 0xff, 0x0f];
    let minus_one = [0xff, 0xff, 0xff, 0xff, 0x0f];
    let header = [
        &minus_one[..],
        &[0, 0],
        &max,
        &[0, 1, 0],
        &minus_one,
        &[0; 16],
    ]
    .concat();
    let src = [block(2, 0, &header), block(5, 0, &[])].concat();
    let contig = |_: usize, _: (u64, u64)| Err(std::io::Error::other("no reference"));
    let mut out = LiteRecords::default();
    // BF reads a block the slice lacks: the decode fails on the first record.
    assert!(decode_slice(&plan, &src, &contig, None, &mut out).is_err());
    Ok(())
}

fn itf8(v: i32) -> Vec<u8> {
    let u = v.cast_unsigned();
    if u < 0x80 {
        vec![u8::try_from(u).unwrap_or(0)]
    } else if u < 0x4000 {
        vec![
            0x80 | u8::try_from(u >> 8).unwrap_or(0),
            u8::try_from(u & 0xFF).unwrap_or(0),
        ]
    } else {
        vec![
            0xF0 | u8::try_from(u >> 28).unwrap_or(0),
            u8::try_from((u >> 20) & 0xFF).unwrap_or(0),
            u8::try_from((u >> 12) & 0xFF).unwrap_or(0),
            u8::try_from((u >> 4) & 0xFF).unwrap_or(0),
            u8::try_from(u & 0x0F).unwrap_or(0),
        ]
    }
}

fn push_map(dst: &mut Vec<u8>, count: usize, body: &[u8]) {
    let mut inner = itf8(i32::try_from(count).unwrap_or(0));
    inner.extend_from_slice(body);
    dst.extend(itf8(i32::try_from(inner.len()).unwrap_or(0)));
    dst.extend(inner);
}

fn build_multiref_ap_delta_slice() -> (Vec<u8>, Vec<u8>) {
    // Preservation map: RN=0, AP=1, RR=0, SM=[0x1b;5], TD=[0] (one empty tag line).
    let mut pm = Vec::new();
    pm.extend_from_slice(b"RN\x00AP\x01RR\x00SM");
    pm.extend_from_slice(&[0x1b; 5]);
    pm.extend_from_slice(b"TD\x01\x00");
    let series: [(&[u8; 2], u8); 10] = [
        (b"BF", 1),
        (b"CF", 2),
        (b"RI", 3),
        (b"RL", 4),
        (b"AP", 5),
        (b"RG", 6),
        (b"TL", 7),
        (b"FN", 8),
        (b"MQ", 9),
        (b"BA", 10),
    ];
    let mut ds = Vec::new();
    for (k, id) in series {
        ds.extend_from_slice(k);
        ds.extend_from_slice(&[1, 1, id]); // EXTERNAL(id)
    }
    let mut ch = Vec::new();
    push_map(&mut ch, 5, &pm);
    push_map(&mut ch, series.len(), &ds);
    push_map(&mut ch, 0, &[]);

    let ext = |vals: &[i32]| vals.iter().flat_map(|&v| itf8(v)).collect::<Vec<u8>>();
    let mut sh = Vec::new();
    for v in [-2, 0, 0, 5, 0, 11, 10] {
        sh.extend(itf8(v));
    }
    for id in 1..=10 {
        sh.extend(itf8(id));
    }
    sh.extend(itf8(-1));
    sh.extend_from_slice(&[0; 16]);
    let blocks = [
        block(2, 0, &sh),
        block(5, 0, &[]),
        block(4, 1, &ext(&[0, 0, 0, 4, 0])),          // BF
        block(4, 2, &ext(&[0, 0, 0, 0, 0])),          // CF
        block(4, 3, &ext(&[0, 0, 1, -1, 1])),         // RI
        block(4, 4, &ext(&[10, 10, 10, 10, 10])),     // RL
        block(4, 5, &ext(&[100, 50, -130, -20, 75])), // AP (delta: 100, 150, 20, 0, 75)
        block(4, 6, &ext(&[-1, -1, -1, -1, -1])),     // RG
        block(4, 7, &ext(&[0, 0, 0, 0, 0])),          // TL
        block(4, 8, &ext(&[0, 0, 0, 0])),             // FN (4 mapped reads)
        block(4, 9, &ext(&[60, 60, 60, 60])),         // MQ (4 mapped reads)
        block(4, 10, b"ACGTACGTAC"),                  // BA (1 unmapped read)
    ]
    .concat();
    (ch, blocks)
}

fn wrap_cram_container(
    ch: &[u8],
    slice_bytes: &[u8],
) -> std::result::Result<Vec<u8>, Box<dyn std::error::Error>> {
    let ch_block = block(1, 0, ch);
    let mut container_hdr = Vec::new();
    container_hdr
        .extend_from_slice(&i32::try_from(ch_block.len() + slice_bytes.len())?.to_le_bytes());
    for v in [-2, 0, 0, 5, 0, 50, 13, 1] {
        container_hdr.extend(itf8(v));
    }
    container_hdr.extend(itf8(i32::try_from(ch_block.len())?));
    let mut crc = flate2::Crc::new();
    crc.update(&container_hdr);
    container_hdr.extend_from_slice(&crc.sum().to_le_bytes());

    let mut cram = Vec::from(&b"CRAM\x03\x00"[..]);
    cram.extend_from_slice(&[0; 20]);
    let sam = b"@HD\tVN:1.6\n@SQ\tSN:c1\tLN:500\n@SQ\tSN:c2\tLN:500\n";
    let mut hdr_data = u32::try_from(sam.len())?.to_le_bytes().to_vec();
    hdr_data.extend_from_slice(sam);
    let hdr_blk = block(0, 0, &hdr_data);
    let mut sam_ch = i32::try_from(hdr_blk.len())?.to_le_bytes().to_vec();
    for v in [0, 0, 0, 0, 0, 0, 1, 0] {
        sam_ch.extend(itf8(v));
    }
    let mut hcrc = flate2::Crc::new();
    hcrc.update(&sam_ch);
    sam_ch.extend_from_slice(&hcrc.sum().to_le_bytes());
    cram.extend(sam_ch);
    cram.extend(hdr_blk);
    cram.extend(container_hdr);
    cram.extend(ch_block);
    cram.extend(slice_bytes);
    // Standard CRAM 3.0 EOF container (38 bytes, §9).
    cram.extend_from_slice(&[
        0x0f, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0x00, 0x00,
        0x00, 0x00, 0x01, 0x00, 0x05, 0xbd, 0xd9, 0x4f, 0x00, 0x01, 0x00, 0x06, 0x06, 0x01, 0x00,
        0x01, 0x00, 0x01, 0x00, 0xee, 0x63, 0x01, 0x4b,
    ]);
    Ok(cram)
}

fn test_repo() -> std::result::Result<noodles_fasta::Repository, Box<dyn std::error::Error>> {
    use std::num::NonZeroU64;
    let (s1, s2) = (b"ACGT".repeat(125), b"TGCA".repeat(125));
    let (w, lw) = (
        NonZeroU64::new(500).ok_or("nz")?,
        NonZeroU64::new(501).ok_or("nz")?,
    );
    let fa = format!(
        ">c1\n{}\n>c2\n{}\n",
        String::from_utf8_lossy(&s1),
        String::from_utf8_lossy(&s2),
    );
    let idx = vec![
        noodles_fasta::fai::Record::new("c1", 500, 4, w, lw),
        noodles_fasta::fai::Record::new("c2", 500, 509, w, lw),
    ]
    .into();
    Ok(noodles_fasta::Repository::new(
        noodles_fasta::repository::adapters::IndexedReader::new(
            noodles_fasta::io::IndexedReader::new(std::io::Cursor::new(fa), idx),
        ),
    ))
}

type RecSummary = (Option<usize>, Option<usize>, u16);

fn noodles_summary(
    cram: &[u8],
) -> std::result::Result<Vec<RecSummary>, Box<dyn std::error::Error>> {
    let mut rdr = noodles_cram::io::reader::Builder::default()
        .set_reference_sequence_repository(test_repo()?)
        .build_from_reader(std::io::Cursor::new(cram));
    let header = rdr.read_header()?;
    let mut want = Vec::new();
    for res in rdr.records(&header) {
        let r = res?;
        want.push((
            r.reference_sequence_id(),
            r.alignment_start().map(usize::from),
            r.flags().bits(),
        ));
    }
    Ok(want)
}

#[test]
fn multi_ref_slice_with_ap_delta_one_matches_noodles() -> TestResult {
    let (ch, slice_bytes) = build_multiref_ap_delta_slice();
    let cram = wrap_cram_container(&ch, &slice_bytes)?;
    let want = noodles_summary(&cram)?;
    assert_eq!(
        want,
        vec![
            (Some(0), Some(100), 0),
            (Some(0), Some(150), 0),
            (Some(1), Some(20), 0),
            (None, None, 4),
            (Some(1), Some(75), 0),
        ]
    );
    let (s1, s2) = (b"ACGT".repeat(125), b"TGCA".repeat(125));
    let contig = |id: usize, _: (u64, u64)| {
        let bases = if id == 0 { s1.clone() } else { s2.clone() };
        Ok((Arc::new(noodles_fasta::record::Sequence::from(bases)), 1))
    };
    let mut pm_rr = ch.clone();
    if let Some(p) = pm_rr.windows(3).position(|w| w == b"RR\x00") {
        pm_rr[p + 2] = 1;
    }
    for level in [DecodeLevel::Headers, DecodeLevel::Light, DecodeLevel::Full] {
        let plan = Plan::new(CompressionMap::parse(&pm_rr)?, level);
        let mut out = LiteRecords::default();
        decode_slice(&plan, &slice_bytes, &contig, None, &mut out)?;
        assert_eq!(out.recs.len(), want.len());
        for (i, &(w_rid, w_pos, w_flag)) in want.iter().enumerate() {
            let mut rec = crate::bam::BamRecord::default();
            if level == DecodeLevel::Full {
                rec = out.full_record(i)?;
            } else {
                out.fill_record(i, &mut rec).ok_or("fill")?;
            }
            let got = (
                usize::try_from(rec.ref_id).ok(),
                usize::try_from(rec.pos0).ok().map(|p| p + 1),
                rec.flag,
            );
            assert_eq!(got, (w_rid, w_pos, w_flag), "{level:?} #{i}");
        }
        if level != DecodeLevel::Headers {
            let mut filt = LiteRecords::default();
            decode_slice(
                &plan,
                &slice_bytes,
                &contig,
                Some((1, &[(15, 25)], None)),
                &mut filt,
            )?;
            assert_eq!(filt.recs.len(), want.len());
            assert_eq!(filt.full_record(2)?, out.full_record(2)?);
            assert_eq!(filt.full_record(0)?.seq, [] as [u8; 0]);
        }
    }
    Ok(())
}

#[test]
fn resolve_mates_tlen_matches_noodles_on_unsorted_pair_and_three_record_chain() -> TestResult {
    let mk = |start: u64, ref_len: u64, dist: Option<usize>| {
        let mut p = Pending::default();
        p.ref_id = Some(0);
        p.start = Some(start);
        p.ref_len = ref_len;
        p.bf = 0x1;
        p.nf = dist;
        p
    };
    let tlens = |out: &LiteRecords| -> std::result::Result<Vec<i32>, &'static str> {
        let mut rec = crate::bam::BamRecord::default();
        (0..out.recs.len())
            .map(|i| {
                out.fill_record(i, &mut rec).ok_or("fill")?;
                Ok(rec.tlen)
            })
            .collect()
    };
    // Unsorted 2-record pair: first record at 500..599, mate at 100..199 -> +500 / -500.
    let mut pair = [mk(500, 100, Some(0)), mk(100, 100, None)];
    let mut out = LiteRecords::default();
    resolve_mates(&mut pair, 1, false, &mut out)?;
    assert_eq!(tlens(&out)?, [500, -500]);
    // 3-record chain: first 100..199, middle 5000..5099, last 300..399 -> first..last span = 300.
    let mut chain = [
        mk(100, 100, Some(0)),
        mk(5000, 100, Some(0)),
        mk(300, 100, None),
    ];
    let mut out3 = LiteRecords::default();
    resolve_mates(&mut chain, 1, false, &mut out3)?;
    assert_eq!(tlens(&out3)?, [300, -300, -300]);
    Ok(())
}
