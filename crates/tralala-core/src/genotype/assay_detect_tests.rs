use super::{fixed_ends, template_ends};
use crate::catalog::{LocusSpec, parse_trgt_catalog};
use crate::genotype::types::RawReadRecord;

const PAIRED: u16 = 0x1 | 0x2;

fn read(pos0: i64, len: i64, flag: u16, tlen: i32) -> RawReadRecord {
    RawReadRecord {
        pos0,
        end0: pos0 + len,
        flag,
        tlen,
        ref_id: 0,
        ..RawReadRecord::default()
    }
}

fn locus() -> Result<LocusSpec, Box<dyn std::error::Error>> {
    Ok(parse_trgt_catalog("chr1\t270\t330\tID=A;MOTIFS=CAG;STRUC=(CAG)n\n")?.remove(0))
}

/// #38: on a 400 bp 2x150 amplicon each mate shows one primer, so the 51 left mates won the modal
/// ends and the 50 right mates missed them.
#[test]
fn mates_of_a_two_primer_amplicon_share_its_ends() -> Result<(), Box<dyn std::error::Error>> {
    let left = |_| read(100, 150, PAIRED | 0x20 | 0x40, 400);
    let right = |_| read(350, 150, PAIRED | 0x10 | 0x80, -400);
    let reads: Vec<RawReadRecord> = (0..51).map(left).chain((0..50).map(right)).collect();
    assert_eq!(fixed_ends(&reads, &locus()?, 12), Some(true));
    Ok(())
}

/// A primer's coordinate may end in any digit: at 8 or 9, a few reads in the ten before it moved
/// the cluster's centre 13 or 14 bp away, and an expanded amplicon was called as whole genome.
#[test]
fn primers_at_any_coordinate_make_an_amplicon() -> Result<(), Box<dyn std::error::Error>> {
    for d in 0..10 {
        let left = |k| {
            read(
                100 + d - 4 * i64::from(k < 3),
                150,
                PAIRED | 0x20 | 0x40,
                400,
            )
        };
        let right = |k| {
            read(
                350 + d - 9 * i64::from(k < 3),
                150,
                PAIRED | 0x10 | 0x80,
                -400,
            )
        };
        let reads: Vec<RawReadRecord> = (0..50).flat_map(|k| [left(k), right(k)]).collect();
        assert_eq!(fixed_ends(&reads, &locus()?, 12), Some(true), "{d}");
    }
    Ok(())
}

/// Sheared pairs of one insert size start anywhere: whole genome.
#[test]
fn sheared_pairs_have_no_fixed_ends() -> Result<(), Box<dyn std::error::Error>> {
    let pair = |k: i64| {
        [
            read(10 * k, 150, PAIRED | 0x20 | 0x40, 400),
            read(10 * k + 250, 150, PAIRED | 0x10 | 0x80, -400),
        ]
    };
    let reads: Vec<RawReadRecord> = (0..40).flat_map(pair).collect();
    assert_eq!(fixed_ends(&reads, &locus()?, 12), Some(false));
    assert_eq!(fixed_ends(&reads[..6], &locus()?, 12), None);
    Ok(())
}

/// A het's pairs whose `TLEN` holds the molecule's length (some aligners): the primers are where
/// the mates are placed, not where the longer allele's `TLEN` points.
#[test]
fn molecule_lengths_in_tlen_do_not_hide_the_primers() -> Result<(), Box<dyn std::error::Error>> {
    let pair = |tlen: i32| {
        [
            read(200, 150, PAIRED | 0x20 | 0x40, tlen),
            read(250, 150, PAIRED | 0x10 | 0x80, -tlen),
        ]
    };
    let reads: Vec<RawReadRecord> = (0..40)
        .flat_map(|k| pair(if k % 2 == 0 { 194 } else { 281 }))
        .collect();
    assert_eq!(fixed_ends(&reads, &locus()?, 12), Some(true));
    Ok(())
}

#[test]
fn a_mate_out_of_reach_leaves_the_reads_own_ends() {
    let (fwd, rev) = (PAIRED | 0x20, PAIRED | 0x10);
    let own = (Some(100), Some(250));
    assert_eq!(template_ends(&read(100, 150, 0, 0)), own);
    for tlen in [0, 60_000, i32::MIN] {
        assert_eq!(template_ends(&read(100, 150, fwd, tlen)), own);
    }
    // Mates on one strand are no template of two primers.
    assert_eq!(template_ends(&read(100, 150, PAIRED, 400)), own);
    assert_eq!(template_ends(&read(100, 150, fwd, 400)), (Some(100), None));
    let right = read(100, 150, rev, -400);
    assert_eq!(template_ends(&right), (None, Some(250)));
}
