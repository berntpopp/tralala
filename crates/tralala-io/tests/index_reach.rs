//! A fetch past the end of the coordinates an index can hold (`.bai`: 512 Mbp) is an error, not
//! an empty result; a `.csi` with a larger depth holds them.

use std::path::Path;

use tralala_io::IoError;
use tralala_io::bai::reg2bin;
use tralala_io::bam::{
    BamContig, BamIndexedReader, BamRecord, CigarKind, CigarOp, encode_bam_header,
    encode_bam_record,
};
use tralala_io::bgzf::{BGZF_EOF_BLOCK, VirtualOffset, write_bgzf_block};

const CONTIG: u64 = 600_000_000;

/// A `BAM` with one read at 1 kbp and one at 550 Mbp; the block range of the records.
fn write_bam(path: &Path) -> Result<(u64, u64), IoError> {
    let contigs = [BamContig {
        name: "big".to_owned(),
        len: CONTIG,
    }];
    let (mut header, mut recs, mut raw) = (Vec::new(), Vec::new(), Vec::new());
    encode_bam_header(&mut header, "@HD\tVN:1.6\tSO:coordinate\n", &contigs)?;
    for pos0 in [1_000, 550_000_000] {
        let rec = BamRecord {
            pos0,
            mapq: 60,
            qname: pos0.to_string().into_bytes(),
            cigar: vec![CigarOp::new(CigarKind::Match, 50)?],
            seq: vec![b'A'; 50],
            qual: vec![30; 50],
            ..BamRecord::default()
        };
        encode_bam_record(&mut recs, &rec, &[])?;
    }
    let first = write_bgzf_block(&mut raw, &header)? as u64;
    let end = first + write_bgzf_block(&mut raw, &recs)? as u64;
    raw.extend_from_slice(&BGZF_EOF_BLOCK);
    std::fs::write(path, raw)?;
    Ok((first, end))
}

/// An index with one bin per `(start, end)` region, each holding the block range `at`.
fn index(
    magic: &[u8],
    (shift, depth): (u8, u8),
    regions: &[(u64, u64)],
    at: (u64, u64),
) -> Vec<u8> {
    let csi = magic == b"CSI\x01";
    let int = |v: i32| v.to_le_bytes();
    let voff = |b: u64| VirtualOffset::new(b, 0).raw().to_le_bytes();
    let mut out = magic.to_vec();
    if csi {
        out.extend([int(shift.into()), int(depth.into()), int(0)].concat());
    }
    out.extend([int(1), int(i32::try_from(regions.len()).unwrap_or(0))].concat());
    for &(s, e) in regions {
        out.extend(reg2bin(s, e, shift, depth).to_le_bytes());
        if csi {
            out.extend(voff(at.0));
        }
        out.extend([&int(1)[..], &voff(at.0), &voff(at.1)].concat());
    }
    if !csi {
        out.extend(int(0));
    }
    out
}

#[test]
fn a_fetch_past_the_reach_of_the_index_is_an_error_not_an_empty_result()
-> Result<(), Box<dyn std::error::Error>> {
    let dir = std::env::temp_dir().join(format!("tralala_reach_{}", std::process::id()));
    std::fs::create_dir_all(&dir)?;
    let bam = dir.join("big.bam");
    let at = write_bam(&bam)?;
    let bai = dir.join("big.bam.bai");
    std::fs::write(&bai, index(b"BAI\x01", (14, 5), &[(1_000, 1_050)], at))?;
    let mut rdr = BamIndexedReader::open(&bam)?;
    assert_eq!(rdr.fetch_intervals_by_id(0, &[(900, 1_100)])?.len(), 1);
    // The last bases it holds, and none of the reads there.
    assert_eq!(
        rdr.fetch_intervals_by_id(0, &[((1 << 29) - 9, 1 << 29)])?
            .len(),
        0
    );
    for iv in [(550_000_000, 550_000_100), ((1 << 29) - 9, (1 << 29) + 1)] {
        let err = rdr
            .fetch_intervals_by_id(0, &[iv])
            .err()
            .ok_or("no error")?;
        let err = err.to_string();
        assert!(err.contains("536870912") && err.contains(".csi"), "{err}");
    }
    // The same reads through a `.csi` of depth 6.
    std::fs::remove_file(&bai)?;
    let regions = [(1_000, 1_050), (550_000_000, 550_000_050)];
    std::fs::write(
        dir.join("big.bam.csi"),
        index(b"CSI\x01", (14, 6), &regions, at),
    )?;
    let mut rdr = BamIndexedReader::open(&bam)?;
    let far = rdr.fetch_intervals_by_id(0, &[(550_000_000, 550_000_100)])?;
    assert_eq!(far.len(), 1);
    // Past the contig's own end there is nothing to miss.
    assert_eq!(
        rdr.fetch_intervals_by_id(0, &[(CONTIG - 5, 1 << 40)])?
            .len(),
        0
    );
    std::fs::remove_dir_all(&dir)?;
    Ok(())
}
