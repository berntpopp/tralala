//! `BAI`/`CSI` parser tests.

use super::*;
use crate::bgzf::write_bgzf_stream;
use std::io::Cursor;

#[test]
fn parses_bai_coalesces_nearby_chunks_and_extracts_unplaced_tail_offset() {
    let mut bai = Vec::new();
    bai.extend_from_slice(b"BAI\x01");
    bai.extend_from_slice(&2_i32.to_le_bytes()); // 2 refs

    // Ref 0: leaf bin 4681 (0..16384), leaf bin 4682 (16384..32768), pseudo-bin 37450
    bai.extend_from_slice(&3_i32.to_le_bytes());
    bai.extend_from_slice(&4681_u32.to_le_bytes());
    bai.extend_from_slice(&2_i32.to_le_bytes());
    // Chunk A (pruned by linear index for start0 >= 16384), Chunk B
    bai.extend_from_slice(&VirtualOffset::new(100, 0).raw().to_le_bytes());
    bai.extend_from_slice(&VirtualOffset::new(200, 0).raw().to_le_bytes());
    bai.extend_from_slice(&VirtualOffset::new(10_000, 50).raw().to_le_bytes());
    bai.extend_from_slice(&VirtualOffset::new(12_000, 0).raw().to_le_bytes());

    bai.extend_from_slice(&4682_u32.to_le_bytes());
    bai.extend_from_slice(&2_i32.to_le_bytes());
    // Within 64 KiB of (12_000, 0) -> coalesced! Far chunk at 200_000 -> kept separate!
    bai.extend_from_slice(&VirtualOffset::new(50_000, 10).raw().to_le_bytes());
    bai.extend_from_slice(&VirtualOffset::new(60_000, 0).raw().to_le_bytes());
    bai.extend_from_slice(&VirtualOffset::new(200_000, 0).raw().to_le_bytes());
    bai.extend_from_slice(&VirtualOffset::new(210_000, 0).raw().to_le_bytes());

    bai.extend_from_slice(&BAI_PSEUDO_BIN.to_le_bytes());
    bai.extend_from_slice(&2_i32.to_le_bytes());
    bai.extend_from_slice(&VirtualOffset::new(100, 0).raw().to_le_bytes());
    bai.extend_from_slice(&VirtualOffset::new(250_000, 128).raw().to_le_bytes());
    bai.extend_from_slice(&420_u64.to_le_bytes());
    bai.extend_from_slice(&12_u64.to_le_bytes());

    // Linear index: tile 0 = (100, 0), tile 1 = (10_000, 50)
    bai.extend_from_slice(&2_i32.to_le_bytes());
    bai.extend_from_slice(&VirtualOffset::new(100, 0).raw().to_le_bytes());
    bai.extend_from_slice(&VirtualOffset::new(10_000, 50).raw().to_le_bytes());

    // Ref 1: empty
    bai.extend_from_slice(&0_i32.to_le_bytes());
    bai.extend_from_slice(&0_i32.to_le_bytes());
    // Trailing n_no_coor = 19
    bai.extend_from_slice(&19_u64.to_le_bytes());

    let idx = BamIndex::from_bai_reader(Cursor::new(bai)).unwrap();
    assert_eq!(idx.num_refs(), 2);
    assert_eq!(idx.unplaced_count(), Some(19));
    assert_eq!(
        idx.unplaced_start_offset(),
        Some(VirtualOffset::new(250_000, 128))
    );

    let chunks = idx.query_chunks(0, 16_384, 20_000);
    assert_eq!(
        chunks,
        vec![
            (
                VirtualOffset::new(50_000, 10),
                VirtualOffset::new(60_000, 0)
            ),
            (
                VirtualOffset::new(200_000, 0),
                VirtualOffset::new(210_000, 0)
            ),
        ]
    );
}

#[test]
fn parses_bgzf_compressed_csi_index_and_fallback_unplaced_offset() {
    let mut raw_csi = Vec::new();
    raw_csi.extend_from_slice(b"CSI\x01");
    raw_csi.extend_from_slice(&14_i32.to_le_bytes()); // min_shift
    raw_csi.extend_from_slice(&6_i32.to_le_bytes()); // depth=6 (supports >512M chroms)
    raw_csi.extend_from_slice(&0_i32.to_le_bytes()); // l_aux=0
    raw_csi.extend_from_slice(&1_i32.to_le_bytes()); // n_ref=1

    let leaf_bin = reg2bin(1_000_000_000, 1_000_000_150, 14, 6);
    raw_csi.extend_from_slice(&1_i32.to_le_bytes()); // n_bin=1 (no pseudo-bin -> test fallback!)
    raw_csi.extend_from_slice(&leaf_bin.to_le_bytes());
    raw_csi.extend_from_slice(&VirtualOffset::new(500, 0).raw().to_le_bytes()); // loffset
    raw_csi.extend_from_slice(&1_i32.to_le_bytes()); // n_chunk=1
    raw_csi.extend_from_slice(&VirtualOffset::new(500, 0).raw().to_le_bytes());
    raw_csi.extend_from_slice(&VirtualOffset::new(900, 42).raw().to_le_bytes());
    raw_csi.extend_from_slice(&7_u64.to_le_bytes()); // n_no_coor

    let mut gz_csi = Vec::new();
    write_bgzf_stream(&mut gz_csi, &raw_csi, 65_280).unwrap();

    let idx = BamIndex::from_csi_reader(Cursor::new(gz_csi)).unwrap();
    assert_eq!(idx.depth(), 6);
    assert_eq!(csi_pseudo_bin(5), BAI_PSEUDO_BIN);
    assert_eq!(
        idx.query_chunks(0, 1_000_000_000, 1_000_000_150),
        vec![(VirtualOffset::new(500, 0), VirtualOffset::new(900, 42))]
    );
    // Fallback when pseudo-bin is absent uses maximum chunk end!
    assert_eq!(
        idx.unplaced_start_offset(),
        Some(VirtualOffset::new(900, 42))
    );
}

#[test]
fn fetch_chunks_stop_at_the_next_occupied_bin() {
    let v = |b: u64| VirtualOffset::new(b, 0);
    let entry = |chunks: Vec<_>| BinEntry {
        loffset: v(0),
        chunks,
    };
    // Bin 585 (0..128 kb) holds reads over tile edges to the end of its span, bin 0 one far read;
    // tiles 2 and 3 are empty, tile 4 (bin 4685) is the next occupied one.
    let bins = FxHashMap::from_iter([
        (0, entry(vec![(v(90_000_000), v(90_100_000))])),
        (585, entry(vec![(v(100), v(900_000))])),
        (4_681, entry(vec![(v(200), v(300))])),
        (4_685, entry(vec![(v(500_000), v(600_000))])),
    ]);
    let idx = BamIndex {
        min_shift: BAI_MIN_SHIFT,
        depth: BAI_DEPTH,
        aux: Vec::new(),
        refs: vec![RefIndex {
            bins,
            ..RefIndex::default()
        }],
        unplaced_count: None,
    };
    assert_eq!(
        idx.query_intervals(0, &[(0, 1_000)]),
        [(v(100), v(900_000)), (v(90_000_000), v(90_100_000))]
    );
    assert_eq!(idx.fetch_chunks(0, &[(0, 1_000)]), [(v(100), v(500_000))]);
    // The interval's own tile gives no bound; nothing lies to the right of the last tile.
    for iv in [(65_536, 81_920), ((1 << 29) - 10, 1 << 29)] {
        assert_eq!(idx.fetch_chunks(0, &[iv]), idx.query_intervals(0, &[iv]));
    }
}
