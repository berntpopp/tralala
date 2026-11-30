use super::{HaplotagParams, hp_tagged_counts, untagged_note};
use crate::catalog::parse_trgt_catalog;
use crate::genotype::ReadBag;
use crate::genotype::types::{RawReadRecord, TechMode};

fn read(pos0: i64, end0: i64, flag: u16, hp: Option<u8>) -> RawReadRecord {
    RawReadRecord {
        qname: b"r".to_vec(),
        seq: b"ACGT".to_vec(),
        qual: vec![30; 4],
        ref_id: 0,
        pos0,
        end0,
        mapq: 60,
        flag,
        next_ref_id: -1,
        next_pos0: -1,
        tlen: 0,
        hp,
        rq: None,
        cpg_meth: None,
        has_sa: false,
        lead_soft_clip: 0,
        trail_soft_clip: 0,
        cigar_ops: Vec::new(),
        off_target: false,
    }
}

/// Locus 5000-5030: only primary reads spanning it count; HP 1 and 2 are tagged, HP 3 is not.
#[test]
fn counts_spanning_primary_reads_and_their_hp() -> Result<(), String> {
    let loci = parse_trgt_catalog("chr1\t5000\t5030\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n")
        .map_err(|e| e.to_string())?;
    let bag = ReadBag::from(vec![
        read(4_000, 6_000, 0, Some(1)),
        read(4_000, 6_000, 0x10, Some(2)),
        read(4_000, 6_000, 0, Some(3)),
        read(4_000, 6_000, 0, None),
        read(4_000, 5_010, 0, Some(1)),     // ends in the repeat
        read(4_000, 6_000, 0x800, Some(1)), // supplementary
        read(4_000, 6_000, 0x100, Some(1)), // secondary
    ]);
    assert_eq!(hp_tagged_counts(&loci, &[bag]), (2, 4));
    Ok(())
}

#[test]
fn tagged_long_reads_and_short_reads_get_no_note() {
    let p = HaplotagParams::DEFAULT;
    assert_eq!(untagged_note(TechMode::Ont, (90, 100), &p), None);
    assert_eq!(untagged_note(TechMode::Ont, (50, 100), &p), None);
    assert_eq!(untagged_note(TechMode::ShortRead, (0, 100), &p), None);
    assert_eq!(untagged_note(TechMode::Auto, (0, 100), &p), None);
    assert_eq!(untagged_note(TechMode::Ont, (0, 0), &p), None);
    let off = HaplotagParams {
        warn_below_share: 0.0,
    };
    assert_eq!(untagged_note(TechMode::Ont, (0, 100), &off), None);
}

#[test]
fn untagged_ont_gets_the_share_and_the_stronger_advice() -> Result<(), String> {
    let p = HaplotagParams::DEFAULT;
    let ont = untagged_note(TechMode::Ont, (3, 200), &p).ok_or("no ONT note")?;
    assert!(
        ont.meta
            .starts_with("##tralala_haplotags=<TaggedShare=0.015,SpanningReads=200,Description=\"input reads are mostly not haplotagged (1.5% of 200 spanning reads"),
        "{}",
        ont.meta
    );
    assert!(ont.meta.ends_with("before calling\">"));
    assert!(ont.message.contains("missed somewhat more often"));
    let hifi = untagged_note(TechMode::HiFi, (3, 200), &p).ok_or("no HiFi note")?;
    assert!(hifi.message.contains("less reliable"));
    assert!(!hifi.message.contains("more often"));
    Ok(())
}
