use super::*;
use tralala_core::rng::RngStream;

/// Wanted mates, a locally paired qname, other pairs; skipped flags; pure, noisy and random
/// reads; starts inside and outside the `IRR` span.
fn mixed_records() -> Vec<BamRecord> {
    let mut rng = RngStream::new(31, "SINK_SIFT_EQUIV");
    let mut pick = |n: u64| usize::try_from(rng.below(n)).unwrap_or(0);
    (0..3_000)
        .map(|i| {
            let qname = match pick(3) {
                0 => format!("a{}", i % 40),
                1 => "local".to_owned(),
                _ => format!("p{}", i % 500),
            };
            let flag = [0x41_u16, 0x81, 0x141, 0x481, 0x881, 0x281][pick(6)];
            let noise = [0_usize, 10, 100][pick(3)];
            let seq: Vec<u8> = (0..150)
                .map(|k| {
                    if pick(100) < noise {
                        b"ACGT"[pick(4)]
                    } else {
                        b"CAG"[k % 3]
                    }
                })
                .collect();
            BamRecord {
                ref_id: 1,
                pos0: i32::try_from(pick(20_000)).unwrap(),
                qname: qname.into_bytes(),
                qual: vec![30; seq.len()],
                seq,
                flag,
                ..BamRecord::default()
            }
        })
        .collect()
}

fn fresh_state<'a>(
    table: &'a CatalogMotifTable,
    spans: Option<&'a IrrSpans>,
) -> SinkSweepState<'a> {
    SinkSweepState {
        motif_table: table,
        rescued_keys: FxHashSet::default(),
        irr_tracker: PendingIrrTracker::default(),
        recovered_irr_mates: 0,
        recovered_plain_mates: 0,
        rescued_mates: 0,
        routes: Routes::default(),
        irr_spans: spans,
    }
}

type Outcome = (Vec<bool>, BTreeMap<Vec<u8>, u32>, [usize; 3], Vec<ReadBag>);

fn outcome(state: SinkSweepState<'_>, used: Vec<bool>, reads: Vec<ReadBag>) -> Outcome {
    let n = [
        state.rescued_mates,
        state.recovered_irr_mates,
        state.recovered_plain_mates,
    ];
    (used, state.irr_tracker.into_counts(|_| false), n, reads)
}

#[test]
fn sifted_ingest_equals_whole_record_ingest() {
    let cat = "c0\t1000\t1030\tID=A;MOTIFS=CAG;STRUC=(CAG)n\n";
    let loci = tralala_core::catalog::parse_trgt_catalog(cat).unwrap();
    let anchor = |qname: String, flag| RawReadRecord {
        qname: qname.into_bytes(),
        flag,
        mapq: 60,
        pos0: 900,
        end0: 1_050,
        next_ref_id: 1,
        next_pos0: 5_000,
        ..RawReadRecord::default()
    };
    let mut bag: Vec<_> = (0..40).map(|i| anchor(format!("a{i}"), 0x41)).collect();
    bag.extend([
        anchor("local".to_owned(), 0x41),
        anchor("local".to_owned(), 0x81),
    ]);
    let mut plan = build_rescue_plan(&loci, &[ReadBag::from(bag.clone())], (2, usize::MAX));
    plan.local_paired_qnames.insert(b"local".to_vec());
    let table = compile_catalog_motif_table(&loci);
    let recs = mixed_records();
    let spans: IrrSpans = BTreeMap::from([(1, vec![(0, 8_000)])]);
    for spans in [None, Some(&spans)] {
        let (mut whole, mut reads) = (fresh_state(&table, spans), vec![ReadBag::from(bag.clone())]);
        let used: Vec<bool> = recs
            .iter()
            .map(|r| {
                let local = plan.local_paired_qnames.contains(r.qname.as_slice());
                let pur = if local {
                    None
                } else {
                    irr_read_purity(r, &table)
                };
                whole.ingest_bam_record(r, pur, &plan, &mut reads)
            })
            .collect();
        let want = outcome(whole, used, reads);
        assert!(want.0.iter().any(|&u| u) && want.0.iter().any(|&u| !u));
        assert!(
            want.2[0] > 0 && !want.1.is_empty(),
            "{:?} {:?}",
            want.2,
            want.1
        );

        let (mut sifted, mut reads) =
            (fresh_state(&table, spans), vec![ReadBag::from(bag.clone())]);
        let items: Vec<_> = recs
            .iter()
            .map(|r| sift(r, &plan, (&table, spans)))
            .collect();
        let mut used = Vec::new();
        sifted.ingest_sifted(&items, &plan, &mut reads, |_, u| used.push(u));
        assert_eq!(outcome(sifted, used, reads), want);
    }
}
