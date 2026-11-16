use super::*;
use tralala_core::rng::RngStream;

const BASES: [u8; 4] = *b"ACGT";

fn locus() -> LocusSpec {
    let cat = "c1\t1000\t1030\tID=A;MOTIFS=CAG;STRUC=(CAG)n\n";
    tralala_core::catalog::parse_trgt_catalog(cat)
        .unwrap()
        .remove(0)
}

fn random_seq(rng: &mut RngStream, n: usize) -> Vec<u8> {
    (0..n)
        .map(|_| BASES[usize::try_from(rng.next_u64() % 4).unwrap()])
        .collect()
}

/// A properly paired 150 bp read at `pos0` with its mate 300 bp downstream.
fn read(qname: String, pos0: i64, seq: Vec<u8>) -> RawReadRecord {
    RawReadRecord {
        qname: qname.into_bytes(),
        qual: vec![30; seq.len()],
        seq,
        flag: 0x1 | 0x2 | 0x40,
        mapq: 60,
        pos0,
        end0: pos0 + 150,
        next_pos0: pos0 + 300,
        ..RawReadRecord::default()
    }
}

/// Flank reads tiling the locus (normal 10-unit allele): no repeat piece, mates nearby.
fn normal_bag(rng: &mut RngStream) -> Vec<RawReadRecord> {
    (0..40_i64)
        .map(|i| read(format!("n{i}"), 600 + i * 20, random_seq(rng, 150)))
        .collect()
}

fn sinks() -> Vec<SinkTract> {
    ["AGC", "AAAG"]
        .iter()
        .map(|m| SinkTract {
            chrom: "c9".to_owned(),
            start0: 0,
            end: 100,
            motif: m.as_bytes().to_vec(),
            long_read: false,
        })
        .collect()
}

/// Tracts `gate_sinks` keeps.
fn swept(loci: &[LocusSpec], reads: &[Vec<RawReadRecord>], p: &SinkGateParams) -> usize {
    gate_sinks(loci, reads, p, &sinks()).len()
}

fn auto() -> SinkGateParams {
    SinkGateParams {
        mode: SinkSweepMode::Auto,
        ..SinkGateParams::DEFAULT
    }
}

#[test]
fn normal_locus_does_not_fire() {
    let mut rng = RngStream::new(5, "SINK_GATE_NORMAL");
    let bag = normal_bag(&mut rng);
    let ev = locus_evidence(&locus(), &bag, &auto());
    assert_eq!(ev.repeat_reads, 0);
    assert_eq!(ev.away_mates, 0);
    assert_eq!(swept(&[locus()], &[bag], &auto()), 0);
}

#[test]
fn expansion_with_in_repeat_reads_fires() {
    let mut rng = RngStream::new(5, "SINK_GATE_EXPANDED");
    let mut bag = normal_bag(&mut rng);
    bag.push(read("irr".to_owned(), 1_000, b"CAG".repeat(50)));
    let ev = locus_evidence(&locus(), &bag, &auto());
    assert_eq!(ev.repeat_reads, 1);
    assert_eq!(swept(&[locus()], &[bag], &auto()), 2);
}

#[test]
fn soft_clipped_repeat_tail_fires() {
    let mut rng = RngStream::new(5, "SINK_GATE_CLIP");
    let mut seq = random_seq(&mut rng, 90);
    seq.extend(b"CTG".repeat(20));
    let mut r = read("clip".to_owned(), 910, seq);
    r.trail_soft_clip = 60;
    let ev = locus_evidence(&locus(), &[r], &auto());
    assert_eq!(ev.repeat_reads, 1);
}

#[test]
fn away_mates_fire_only_above_count_and_share() {
    let mut rng = RngStream::new(5, "SINK_GATE_AWAY");
    let mut bag = normal_bag(&mut rng);
    for r in bag.iter_mut().take(3) {
        r.next_ref_id = 7;
    }
    let ev = locus_evidence(&locus(), &bag, &auto());
    assert_eq!((ev.away_mates, ev.anchors), (3, 40));
    assert!(ev.fires(&auto()));
    bag[0].next_ref_id = 0;
    assert!(!locus_evidence(&locus(), &bag, &auto()).fires(&auto()));
}

#[test]
fn always_and_never_ignore_the_reads() {
    let mut rng = RngStream::new(5, "SINK_GATE_MODES");
    let bag = vec![normal_bag(&mut rng)];
    let p = |mode| SinkGateParams {
        mode,
        ..SinkGateParams::DEFAULT
    };
    assert_eq!(swept(&[locus()], &bag, &p(SinkSweepMode::Always)), 2);
    assert_eq!(swept(&[locus()], &bag, &p(SinkSweepMode::Never)), 0);
}

#[test]
fn degenerate_motif_in_repeat_read_fires() {
    let cat = "c1\t1000\t1030\tID=G;MOTIFS=GCN;STRUC=(GCN)n\n";
    let loc = tralala_core::catalog::parse_trgt_catalog(cat)
        .unwrap()
        .remove(0);
    let mut rng = RngStream::new(5, "SINK_GATE_GCN");
    let seq: Vec<u8> = (0..50)
        .flat_map(|_| {
            [
                b'G',
                b'C',
                BASES[usize::try_from(rng.next_u64() % 4).unwrap()],
            ]
        })
        .collect();
    let ev = locus_evidence(&loc, &[read("gcn".to_owned(), 1_000, seq)], &auto());
    assert_eq!(ev.repeat_reads, 1);
}

#[test]
fn motif_mode_keeps_only_firing_motif_tracts() {
    let mut rng = RngStream::new(5, "SINK_GATE_MOTIF");
    let mut bag = normal_bag(&mut rng);
    let motif = SinkGateParams {
        mode: SinkSweepMode::Motif,
        ..SinkGateParams::DEFAULT
    };
    assert_eq!(swept(&[locus()], &[bag.clone()], &motif), 0);
    bag.push(read("irr".to_owned(), 1_000, b"CAG".repeat(50)));
    let all = sinks();
    let kept = gate_sinks(&[locus()], &[bag.clone()], &motif, &all);
    assert_eq!(kept.len(), 1);
    assert_eq!(kept[0].motif, b"AGC");
    assert_eq!(swept(&[locus()], &[bag], &auto()), 2);
}
