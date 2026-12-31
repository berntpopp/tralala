use super::{HeldRead, ReadBag};
use crate::genotype::types::RawReadRecord;

fn read(qname: &[u8], seq: &[u8], qual: &[u8], cigar: &[u32]) -> RawReadRecord {
    RawReadRecord {
        qname: qname.to_vec(),
        seq: seq.to_vec(),
        qual: qual.to_vec(),
        ref_id: 3,
        pos0: 1_000_123,
        end0: 1_000_273,
        mapq: 60,
        flag: 0x63,
        next_ref_id: -1,
        next_pos0: 5_000_000_000,
        tlen: -350,
        hp: Some(2),
        rq: Some(0.999),
        cpg_meth: None,
        has_sa: true,
        lead_soft_clip: 4,
        trail_soft_clip: 9,
        cigar_ops: cigar.to_vec(),
        off_target: true,
    }
}

#[test]
fn held_reads_decode_exactly() {
    let reads = vec![
        read(
            b"odd_len",
            b"ACGTN=MRSVWYHKDBA",
            &[2, 12, 23, 37, 40, 0, 93],
            &[0x964, 0x14],
        ),
        read(b"even", b"ACGT", &[30, 30, 30, 30], &[0x40]),
        // Bytes outside the BAM nt16 alphabet are held verbatim.
        read(b"lower", b"acgtX*", &[1, 2, 3, 4, 5, 6], &[]),
        read(b"", b"", &[], &[]),
        // A BAM missing-quality run (0xFF) is held as is.
        read(b"noqual", b"ACG", &[0xFF, 0xFF, 0xFF], &[0x34]),
        RawReadRecord::default(),
    ];
    let mut bag = ReadBag::default();
    for r in reads.clone() {
        bag.push(r);
    }
    assert_eq!(bag.len(), reads.len());
    assert_eq!(bag.to_records(), reads);
    assert_eq!(ReadBag::from(reads.clone()).to_records(), reads);
    let heads: Vec<RawReadRecord> = reads
        .iter()
        .map(|r| RawReadRecord {
            seq: Vec::new(),
            qual: Vec::new(),
            cigar_ops: Vec::new(),
            ..r.clone()
        })
        .collect();
    assert_eq!(bag.heads(), heads);
}

#[test]
fn held_read_takes_a_new_cpg_mean() {
    let r = read(b"m", b"ACGT", &[9; 4], &[0x40]);
    let mut bag = ReadBag::default();
    bag.push_held(HeldRead::new(r.clone()).with_cpg_meth(Some(0.25)));
    assert_eq!(
        bag.to_records(),
        [RawReadRecord {
            cpg_meth: Some(0.25),
            ..r
        }]
    );
}

#[test]
fn bases_and_qualities_pack_by_their_palette() {
    // Up to 4 distinct values pack at 2 bits, up to 16 at 4 bits (each after its palette);
    // more are held verbatim. NovaSeq-binned qualities and plain ACGT take the 2-bit form.
    let cycle = |vals: &[u8]| -> Vec<u8> { (0..151).map(|i| vals[i % vals.len()]).collect() };
    let q16: Vec<u8> = (2..18).collect();
    let q17: Vec<u8> = (0..17).collect();
    let wide = b"ACGTN=MRSVWYHKDBacgt";
    for (seq, qual, held_seq, held_qual) in [
        (cycle(b"ACGT"), cycle(&[2, 12, 23, 37]), 4 + 38, 4 + 38),
        (cycle(b"ACGTN"), cycle(&q16), 5 + 76, 16 + 76),
        (cycle(wide), cycle(&q17), 151, 151),
    ] {
        let r = read(b"q", &seq, &qual, &[0x974]);
        let h = HeldRead::new(r.clone());
        assert_eq!(h.decode(), r);
        assert_eq!(h.blob.len(), 1 + held_seq + held_qual + 4);
    }
}

#[test]
fn every_palette_size_and_tail_length_round_trips() {
    // 1..=17 distinct values (2-bit, 4-bit, verbatim) at every length around the packed-byte
    // boundaries: the last packed byte may hold 1..=4 (or 1..=2) values.
    for distinct in 1..=17_u8 {
        for len in 0..=19 {
            let vals: Vec<u8> = (0..distinct).cycle().take(len).map(|i| 7 * i).collect();
            let r = read(b"t", &vals, &vals, &[]);
            assert_eq!(HeldRead::new(r.clone()).decode(), r, "{distinct} {len}");
        }
    }
}

#[test]
fn a_bag_grows_by_a_quarter_not_double() {
    let mut bag = ReadBag::default();
    let r = read(b"q", b"ACGT", &[30; 4], &[0x40]);
    for n in 1..=5_000 {
        bag.push(r.clone());
        assert!(
            bag.0.capacity() <= n + (n >> 2) + 8,
            "{n} {}",
            bag.0.capacity()
        );
    }
    assert_eq!(bag.to_records().len(), 5_000);
}

#[test]
fn copies_of_a_held_read_share_its_bytes() {
    // A read held at several loci (overlapping spans, off-target recruits) is one allocation.
    let own = HeldRead::new(read(b"name", b"ACGT", &[30; 4], &[0x40]));
    let h = own.clone().shared();
    let c = h.clone().with_cpg_meth(Some(0.5));
    let bytes = |r: &HeldRead| r.blob.as_ptr();
    assert_eq!(bytes(&h), bytes(&c));
    // A read held once owns its bytes (no reference counts), and equals its shared form.
    assert_ne!(bytes(&own), bytes(&own.clone()));
    assert_eq!(own, h);
    assert_eq!(size_of::<HeldRead>(), 96);
    assert_eq!(h.qname(), b"name");
    assert_eq!(c.decode().seq, b"ACGT");
}

#[test]
fn a_held_read_shows_its_placement_and_bases() {
    let r = RawReadRecord {
        mapq: 37,
        next_ref_id: 3,
        next_pos0: 1_234,
        ..read(b"q", b"ACGTNACG", &[30; 8], &[0x80])
    };
    let h = HeldRead::new(r.clone());
    assert_eq!((h.flag(), h.ref_id()), (r.flag, r.ref_id));
    assert_eq!(h.ref_span(), (r.pos0, r.end0));
    assert_eq!((h.mapq(), h.mate_place()), (37, (3, 1_234)));
    assert_eq!((h.seq(), h.is_off_target()), (r.seq, r.off_target));
    // A placed position without a contig (`end0` -1) and an unplaced read keep their ends.
    for (pos0, end0) in [(i64::from(i32::MAX), -1), (-1, -1), (7, 7)] {
        let r = RawReadRecord {
            pos0,
            end0,
            ..RawReadRecord::default()
        };
        assert_eq!(HeldRead::new(r.clone()).decode(), r);
    }
}

#[test]
fn absent_optional_fields_stay_absent() {
    for (hp, rq, cpg_meth) in [
        (None, Some(0.0), None),
        (Some(0), None, Some(0.0)),
        (None, None, None),
    ] {
        let r = RawReadRecord {
            hp,
            rq,
            cpg_meth,
            ..read(b"o", b"ACGT", &[30; 4], &[0x40])
        };
        assert_eq!(HeldRead::new(r.clone()).decode(), r);
        let cleared = HeldRead::new(r).with_cpg_meth(None).decode();
        assert_eq!(cleared.cpg_meth, None);
    }
}

/// `HP` 1 of another phase set may be either copy: only the main set's tags are kept.
#[test]
fn haplotags_of_a_minor_phase_set_are_dropped() {
    let held = |hp: Option<u8>, ps: u32| {
        let r = RawReadRecord {
            hp,
            ..read(b"o", b"ACGT", &[30; 4], &[0x40])
        };
        HeldRead::new(r).with_phase_set(std::num::NonZeroU32::new(ps))
    };
    let tags = |reads: &[(Option<u8>, u32)]| {
        let mut bag = ReadBag::default();
        for &(hp, ps) in reads {
            bag.push_held(held(hp, ps));
        }
        let recs = bag.to_records();
        recs.iter().map(|r| r.hp).collect::<Vec<_>>()
    };
    // Untagged reads do not vote; a tie goes to the lowest set.
    let mixed = [
        (Some(1), 9),
        (Some(2), 9),
        (Some(1), 5),
        (None, 5),
        (None, 5),
    ];
    assert_eq!(tags(&mixed), [Some(1), Some(2), None, None, None]);
    assert_eq!(tags(&[(Some(1), 9), (Some(2), 5)]), [None, Some(2)]);
    // Tags without `PS` are one set.
    assert_eq!(tags(&[(Some(1), 0), (Some(2), 0)]), [Some(1), Some(2)]);
}
