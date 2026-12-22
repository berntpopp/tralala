use super::RawReadRecord;

const M: u32 = 0;
const I: u32 = 1;
const D: u32 = 2;
const S: u32 = 4;
const H: u32 = 5;

/// The query span of reference `100..130` in a read aligned at `pos0`.
fn project(pos0: i64, ops: &[(u32, u32)]) -> Option<(usize, usize)> {
    let bases = ops.iter().filter(|o| matches!(o.1, M | I | S));
    let read = RawReadRecord {
        seq: vec![b'A'; bases.map(|o| o.0 as usize).sum()],
        pos0,
        cigar_ops: ops.iter().map(|&(n, op)| (n << 4) | op).collect(),
        ..RawReadRecord::default()
    };
    read.project_ref_span_to_query(100, 130)
}

/// A read aligned from the span's end on holds the span, if at all, in its leading clip. The
/// projection ended at the read's first base, whatever the clip's length.
#[test]
fn a_read_aligned_past_the_span_projects_it_onto_its_leading_clip() {
    for pos0 in [130, 131, 180] {
        assert_eq!(project(pos0, &[(3_000, S), (200, M)]), Some((0, 3_000)));
        assert_eq!(
            project(pos0, &[(7, H), (3_000, S), (200, M)]),
            Some((0, 3_000))
        );
        assert_eq!(
            project(pos0, &[(3_000, S), (4, I), (200, M)]),
            Some((0, 3_004))
        );
        assert_eq!(project(pos0, &[(200, M)]), Some((0, 0)));
    }
}

/// Reads aligned to a base of the span, or ending at its start, project as before.
#[test]
fn a_read_aligned_to_the_span_projects_its_aligned_bases() {
    assert_eq!(project(50, &[(200, M)]), Some((50, 80)));
    assert_eq!(project(50, &[(9, S), (200, M)]), Some((59, 89)));
    assert_eq!(project(50, &[(70, M), (60, I), (100, M)]), Some((50, 140)));
    assert_eq!(project(50, &[(60, M), (12, D), (100, M)]), Some((50, 68)));
    assert_eq!(project(129, &[(300, S), (200, M)]), Some((0, 301)));
    assert_eq!(project(50, &[(50, M), (300, S)]), Some((50, 350)));
}
