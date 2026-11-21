use super::RawReadRecord;
use crate::genotype::adapters::AdapterParams;

/// A 151 bp read of `C`s, with `adapter` written ending at (reverse) or starting at (forward) `at`.
fn read(flag: u16, clips: (u32, u32), adapter: Option<(&[u8], usize)>) -> RawReadRecord {
    let mut seq = vec![b'C'; 151];
    if let Some((a, at)) = adapter {
        let beg = if flag & 0x10 != 0 { at - a.len() } else { at };
        seq[beg..beg + a.len()].copy_from_slice(a);
    }
    RawReadRecord {
        seq,
        flag,
        lead_soft_clip: clips.0,
        trail_soft_clip: clips.1,
        ..RawReadRecord::default()
    }
}

const FWD: &[u8] = b"AGATCGGAAGAGCACACGT";
const REV: &[u8] = b"CTACACGACGCTCTTCCGATCT";

/// The real 30/500 cell read: reverse, `42S109M`; its first 42 bases are Illumina `TruSeq` adapter read-through.
#[test]
fn reverse_read_through_drops_its_leading_adapter() {
    assert_eq!(
        read(0x93, (42, 0), Some((REV, 42))).insert_span(&AdapterParams::DEFAULT),
        (42, 151)
    );
}

#[test]
fn forward_read_through_drops_its_trailing_adapter() {
    assert_eq!(
        read(0x63, (0, 42), Some((FWD, 109))).insert_span(&AdapterParams::DEFAULT),
        (0, 109)
    );
}

/// Real exome reads: a soft clip without adapter (a `47S90M` pair of trimmed 137 bp reads,
/// `TLEN` 90; a `151M` read whose mate is `82S33M35S`, `TLEN` 132) is genome, never cut.
#[test]
fn clips_without_adapter_keep_every_base() {
    assert_eq!(
        read(0x93, (47, 0), None).insert_span(&AdapterParams::DEFAULT),
        (0, 151)
    );
    assert_eq!(
        read(0x63, (0, 42), None).insert_span(&AdapterParams::DEFAULT),
        (0, 151)
    );
    assert_eq!(
        read(0xa3, (0, 0), None).insert_span(&AdapterParams::DEFAULT),
        (0, 151)
    );
}

/// Adapter never aligns: an adapter-like run in aligned bases cuts nothing, clip included.
#[test]
fn aligned_bases_are_never_adapter() {
    assert_eq!(
        read(0x63, (0, 20), Some((FWD, 109))).insert_span(&AdapterParams::DEFAULT),
        (0, 151)
    );
    assert_eq!(
        read(0x93, (20, 0), Some((REV, 42))).insert_span(&AdapterParams::DEFAULT),
        (0, 151)
    );
}

/// BWA often aligns a base or two of adapter by chance: an adapter that starts in the aligned
/// bases but runs into the clip is still read-through (the ws-17 bug otherwise returns).
#[test]
fn adapter_overlapping_the_clip_is_cut() {
    assert_eq!(
        read(0x63, (0, 20), Some((FWD, 130))).insert_span(&AdapterParams::DEFAULT),
        (0, 130)
    );
    assert_eq!(
        read(0x93, (20, 0), Some((&REV[9..], 21))).insert_span(&AdapterParams::DEFAULT),
        (21, 151)
    );
}
