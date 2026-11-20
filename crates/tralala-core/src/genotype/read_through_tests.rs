use super::RawReadRecord;

fn pair(flag: u16, len: usize, tlen: i32, clips: (u32, u32)) -> RawReadRecord {
    RawReadRecord {
        seq: vec![b'C'; len],
        flag,
        tlen,
        lead_soft_clip: clips.0,
        trail_soft_clip: clips.1,
        ..RawReadRecord::default()
    }
}

/// The real 30/500 cell read: reverse, `42S109M`, a 109 bp insert. Its first 42 bases are
/// Illumina adapter read-through, not genome.
#[test]
fn reverse_read_through_drops_its_leading_adapter() {
    assert_eq!(pair(0x93, 151, -109, (42, 0)).insert_span(), (42, 151));
}

#[test]
fn forward_read_through_drops_its_trailing_adapter() {
    assert_eq!(pair(0x63, 151, 109, (0, 42)).insert_span(), (0, 109));
}

/// Inserts at least a read long, unpaired reads, and mates elsewhere keep every base.
#[test]
fn reads_within_their_insert_keep_every_base() {
    assert_eq!(pair(0x63, 151, 400, (0, 0)).insert_span(), (0, 151));
    assert_eq!(pair(0x63, 151, 151, (0, 0)).insert_span(), (0, 151));
    assert_eq!(pair(0x0, 151, 0, (0, 0)).insert_span(), (0, 151));
    assert_eq!(pair(0x6b, 151, 109, (0, 0)).insert_span(), (0, 151));
}
