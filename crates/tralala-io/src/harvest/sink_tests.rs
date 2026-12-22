use super::*;
use tralala_core::genotype::ShortModelParams;
use tralala_core::genotype::sink_gate::{RescueGuardMode, RescueGuardParams, SinkGateParams};
use tralala_core::rng::RngStream;

#[test]
fn bounded_pending_map_never_exceeds_max_capacity() {
    let mut map: FxHashMap<Vec<u8>, u32> = FxHashMap::default();
    let total = u32::try_from(MAX_PENDING_MATES + 4_096).unwrap();
    for i in 0..total {
        insert_bounded_pending(&mut map, i.to_le_bytes().to_vec(), i);
    }
    assert_eq!(map.len(), MAX_PENDING_MATES);
    let probe_key = (total - 1).to_le_bytes().to_vec();
    insert_bounded_pending(&mut map, probe_key.clone(), 999);
    assert_eq!(map.len(), MAX_PENDING_MATES);
    assert_eq!(map.get(&probe_key), Some(&999));
}

#[test]
fn sink_sweep_skips_locally_paired_irr_qnames() {
    let cat = "chr1\t1000\t1030\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n";
    let loci = tralala_core::catalog::parse_trgt_catalog(cat).unwrap();
    let irr_seq = b"CAG".repeat(20);
    let mk_raw = |flag| RawReadRecord {
        qname: b"pair_local".to_vec(),
        seq: irr_seq.clone(),
        flag,
        ..RawReadRecord::default()
    };
    let mut locus_reads = vec![ReadBag::from(vec![mk_raw(0x41), mk_raw(0x91)])];
    let mut plan = build_rescue_plan(&loci, &locus_reads, (1, usize::MAX));
    let swept = SweptWindows::new((&BTreeMap::from([(0, vec![(0, 1_000)])]), 0), false);
    let model = ShortModelParams::default();
    plan.local_paired_qnames = withheld_pairs((&loci, &locus_reads, &model), &swept);
    assert!(plan.local_paired_qnames.contains(b"pair_local".as_slice()));
    let motif_table = compile_catalog_motif_table(&loci);
    let mut state = SinkSweepState {
        motif_table: &motif_table,
        rescued_keys: FxHashSet::default(),
        irr_tracker: PendingIrrTracker::default(),
        recovered_irr_mates: 0,
        recovered_plain_mates: 0,
        rescued_mates: 0,
        routes: Routes::default(),
        irr_spans: None,
    };
    for flag in [0x41_u16, 0x81] {
        let rec = BamRecord {
            qname: b"pair_local".to_vec(),
            seq: irr_seq.clone(),
            qual: vec![37; irr_seq.len()],
            flag,
            ..BamRecord::default()
        };
        let pur = irr_read_purity(&rec, &motif_table);
        state.ingest_bam_record(&rec, pur, &plan, &mut locus_reads);
    }
    assert!(state.irr_tracker.into_counts(|_| false).is_empty());
}

#[test]
fn qc_fail_boundary_reads_are_not_expected_irr_mates() {
    let cat = "chr1\t1000\t1030\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n";
    let loci = tralala_core::catalog::parse_trgt_catalog(cat).unwrap();
    let mk = |qname: &[u8], flag| RawReadRecord {
        qname: qname.to_vec(),
        flag,
        mapq: 60,
        pos0: 900,
        end0: 1_050,
        ..RawReadRecord::default()
    };
    let plan = build_rescue_plan(
        &loci,
        &[ReadBag::from(vec![mk(b"ok", 0x41), mk(b"qc", 0x241)])],
        (1, usize::MAX),
    );
    assert_eq!(plan.expected_irr_mates, 1);
}

#[test]
fn low_mapq_locus_reads_still_rescue_their_mates() {
    // A paralogous flank gives the anchored mate MAPQ 0 while its repeat-spanning mate sits
    // elsewhere: rescue it (as the streaming path does), but keep it out of capture accounting.
    let cat = "chr1\t1000\t1030\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n";
    let loci = tralala_core::catalog::parse_trgt_catalog(cat).unwrap();
    let r = RawReadRecord {
        qname: b"para".to_vec(),
        flag: 0x41,
        mapq: 0,
        pos0: 900,
        end0: 1_050,
        next_ref_id: 1,
        next_pos0: 50_000,
        ..RawReadRecord::default()
    };
    let plan = build_rescue_plan(&loci, &[ReadBag::from(vec![r])], (2, usize::MAX));
    assert!(plan.wanted_by_qname.contains_key(b"para".as_slice()));
    assert!(plan.sink_intervals.contains_key(&1));
    assert_eq!(plan.expected_irr_mates, 0);
}

#[test]
fn weak_anchor_rescue_windows_stop_at_the_per_locus_cap() {
    let cat = "chr1\t1000\t1030\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n";
    let loci = tralala_core::catalog::parse_trgt_catalog(cat).unwrap();
    let mk = |q: &str, mapq, mate: i64| RawReadRecord {
        qname: q.as_bytes().to_vec(),
        flag: 0x41,
        mapq,
        pos0: 900,
        end0: 1_050,
        next_ref_id: 1,
        next_pos0: mate,
        ..RawReadRecord::default()
    };
    // Bag order decides: the first two weak anchors fit a cap of 2, the third does not; a
    // confident anchor past the cap still adds its window.
    let bag = vec![
        mk("w1", 0, 10_000),
        mk("w2", 3, 20_000),
        mk("w3", 0, 30_000),
        mk("ok", 60, 40_000),
    ];
    let plan = build_rescue_plan(&loci, &[ReadBag::from(bag)], (2, 2));
    let starts: Vec<u64> = plan.sink_intervals[&1].iter().map(|iv| iv.0).collect();
    assert_eq!(starts, [9_000, 19_000, 39_000]);
    assert!(!plan.wanted_by_qname.contains_key(b"w3".as_slice()));
    assert!(plan.wanted_by_qname.contains_key(b"ok".as_slice()));
}

/// Serves only an unplaced tail; nothing is placed.
struct UnplacedReader {
    header: crate::bam::BamHeader,
    unplaced: Vec<BamRecord>,
}

impl IndexedAlignments for UnplacedReader {
    fn header(&self) -> &crate::bam::BamHeader {
        &self.header
    }
    fn fetch_intervals_by_id(
        &mut self,
        _: usize,
        _: &[(u64, u64)],
    ) -> Result<Vec<BamRecord>, IoError> {
        Ok(Vec::new())
    }
    fn for_each_unplaced<F>(&mut self, mut on_record: F) -> Result<u64, IoError>
    where
        F: FnMut(&BamRecord) -> Result<(), IoError>,
    {
        self.unplaced.iter().try_for_each(&mut on_record)?;
        Ok(u64::try_from(self.unplaced.len()).unwrap_or(0))
    }
    fn index_sex_counts(&self) -> Option<crate::harvest::SexIndexCounts> {
        None
    }
}

fn noisy_repeat(rng: &mut RngStream) -> Vec<u8> {
    let pick = |rng: &mut RngStream, n: u64| usize::try_from(rng.below(n)).unwrap_or(0);
    let motif: &[u8] = [b"CAG".as_slice(), b"GGGGCC"][pick(rng, 2)];
    let noise = [0_u64, 8, 25, 100][pick(rng, 4)];
    (0..150)
        .map(|i| {
            if rng.below(100) < noise {
                b"ACGT"[pick(rng, 4)]
            } else {
                motif[i % motif.len()]
            }
        })
        .collect()
}

/// Unplaced pairs spanning several `UNPLACED_BATCH`es: pure, noisy and random reads of two motifs,
/// with the second mate of every fifth pair held back past later batch boundaries.
fn unplaced_tail() -> Vec<BamRecord> {
    let mut rng = RngStream::new(23, "SINK_UNPLACED_THREADS");
    let n_pairs = UNPLACED_BATCH + 5_000;
    let (mut first, mut late) = (Vec::with_capacity(2 * n_pairs), Vec::new());
    for i in 0..n_pairs {
        let mut mk = |flag: u16| {
            let seq = noisy_repeat(&mut rng);
            BamRecord {
                ref_id: -1,
                qname: format!("u{i}").into_bytes(),
                qual: vec![30; seq.len()],
                seq,
                flag,
                ..BamRecord::default()
            }
        };
        let (r1, r2) = (mk(0x4D), mk(0x8D));
        first.push(r1);
        if i % 5 == 0 { &mut late } else { &mut first }.push(r2);
    }
    first.extend(late);
    first
}

#[test]
fn unplaced_sweep_is_thread_count_invariant() {
    let cat = "c1\t1000\t1030\tID=A;MOTIFS=CAG;STRUC=(CAG)n\n\
               c1\t5000\t5030\tID=B;MOTIFS=GGGGCC;STRUC=(GGGGCC)n\n";
    let loci = tralala_core::catalog::parse_trgt_catalog(cat).unwrap();
    let contigs = [crate::bam::BamContig {
        name: "c1".to_owned(),
        len: 10_000,
    }];
    let mut hdr = Vec::new();
    crate::bam::encode_bam_header(&mut hdr, "@HD\tVN:1.6\n", &contigs).unwrap();
    let unplaced = unplaced_tail();
    let run = |threads: usize, from_rescue: bool| {
        let mut reader = UnplacedReader {
            header: crate::bam::BamHeader::read_from(&mut hdr.as_slice()).unwrap(),
            unplaced: unplaced.clone(),
        };
        let mut reads = vec![ReadBag::default(); loci.len()];
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        let g = gate(RescueGuardParams::DEFAULT, from_rescue);
        let sinks = no_sinks(&g, u64::MAX);
        let open =
            || -> Result<UnplacedReader, IoError> { Err(IoError::MissingContig(String::new())) };
        pool.install(|| {
            rescue_mates_and_harvest_sinks((&mut reader, &open), (&loci, &[]), &mut reads, sinks)
        })
        .unwrap()
    };
    let one = run(1, true);
    let pairs: u32 = one.counts_by_motif.values().sum();
    assert!(
        pairs > 1_000 && one.counts_by_motif.len() == 2,
        "{:?}",
        one.counts_by_motif
    );
    assert_eq!(one, run(4, true));
    assert_eq!(one, run(7, true));
    // Unplaced pure pairs do not depend on the catalogue: they still count with the pool local.
    assert_eq!(one, run(1, false));
}

#[test]
fn unplaced_tracker_counts_equal_per_pair_scoring() {
    // The tracker keeps only a motif per pending read and a count per motif: its tally must equal
    // scoring each mate pair from its sequences (`pair_pure_irr`), late mates included.
    let cat = "c1\t1000\t1030\tID=A;MOTIFS=CAG;STRUC=(CAG)n\n\
               c1\t5000\t5030\tID=B;MOTIFS=GGGGCC;STRUC=(GGGGCC)n\n";
    let loci = tralala_core::catalog::parse_trgt_catalog(cat).unwrap();
    let table = compile_catalog_motif_table(&loci);
    let tail = unplaced_tail();
    let mut tracker = PendingIrrTracker::default();
    for rec in &tail {
        tracker.ingest_bam_record(rec, irr_read_purity(rec, &table), &table, false);
    }
    let got = tracker.into_counts(|_| false);
    let mut by_qname: BTreeMap<&[u8], Vec<&BamRecord>> = BTreeMap::new();
    for rec in &tail {
        by_qname.entry(rec.qname.as_slice()).or_default().push(rec);
    }
    let mut want: BTreeMap<Vec<u8>, u32> = BTreeMap::new();
    for pair in by_qname.values() {
        let (a, b) = (pair[0], pair[1]);
        if let Some(motif) = pair_pure_irr(&a.seq, &b.seq, &table) {
            *want.entry(motif.to_vec()).or_insert(0) += 1;
        }
    }
    assert_eq!(want.len(), 2, "{want:?}");
    assert_eq!(got, want);
}

/// Serves fixed placed records per contig; every clone is an independent "file handle".
#[derive(Clone)]
struct PlacedReader {
    header: crate::bam::BamHeader,
    by_ref: BTreeMap<usize, Vec<BamRecord>>,
    /// Contig whose windows the index estimates as a pileup.
    dense_ref: Option<usize>,
}

impl IndexedAlignments for PlacedReader {
    fn header(&self) -> &crate::bam::BamHeader {
        &self.header
    }
    fn fetch_intervals_by_id(
        &mut self,
        ref_id: usize,
        _: &[(u64, u64)],
    ) -> Result<Vec<BamRecord>, IoError> {
        Ok(self.by_ref.get(&ref_id).cloned().unwrap_or_default())
    }
    fn for_each_unplaced<F>(&mut self, _: F) -> Result<u64, IoError>
    where
        F: FnMut(&BamRecord) -> Result<(), IoError>,
    {
        Ok(0)
    }
    fn index_sex_counts(&self) -> Option<crate::harvest::SexIndexCounts> {
        None
    }
    fn estimate_records(&self, ref_id: usize, _: (u64, u64), _: &RescueGuardParams) -> Option<f64> {
        Some(if self.dense_ref == Some(ref_id) {
            1e9
        } else {
            100.0
        })
    }
}

/// Locus anchors on `c0` whose mates sit on contigs `1..=11`, plus `IRR` pairs split across
/// contigs (so the pending-mate tracker sees cross-contig order), in a [`PlacedReader`].
fn placed_fixture() -> (Vec<Vec<RawReadRecord>>, PlacedReader) {
    let mut rng = RngStream::new(29, "SINK_CONCURRENT_FETCH");
    let contigs: Vec<_> = (0..12)
        .map(|i| crate::bam::BamContig {
            name: format!("c{i}"),
            len: 100_000,
        })
        .collect();
    let mut hdr = Vec::new();
    crate::bam::encode_bam_header(&mut hdr, "@HD\tVN:1.6\n", &contigs).unwrap();
    let header = crate::bam::BamHeader::read_from(&mut hdr.as_slice()).unwrap();
    let (mut anchors, mut by_ref) = (Vec::new(), BTreeMap::<usize, Vec<BamRecord>>::new());
    let mk = |qname: String, ref_id: usize, flag: u16, seq: Vec<u8>| BamRecord {
        ref_id: i32::try_from(ref_id).unwrap(),
        pos0: 50_000,
        qname: qname.into_bytes(),
        qual: vec![30; seq.len()],
        seq,
        flag,
        ..BamRecord::default()
    };
    for i in 0..400_usize {
        let m_ref = 1 + i % 11;
        anchors.push(RawReadRecord {
            qname: format!("a{i}").into_bytes(),
            flag: 0x41,
            mapq: 60,
            pos0: 900,
            end0: 1_050,
            next_ref_id: i32::try_from(m_ref).unwrap(),
            next_pos0: 50_000,
            ..RawReadRecord::default()
        });
        let mate = mk(format!("a{i}"), m_ref, 0x81, noisy_repeat(&mut rng));
        let (r1, r2) = (noisy_repeat(&mut rng), noisy_repeat(&mut rng));
        by_ref.entry(m_ref).or_default().push(mate);
        by_ref
            .entry(m_ref)
            .or_default()
            .push(mk(format!("p{i}"), m_ref, 0x41, r1));
        let r2_ref = 1 + (i * 7 + 3) % 11;
        by_ref
            .entry(r2_ref)
            .or_default()
            .push(mk(format!("p{i}"), r2_ref, 0x81, r2));
    }
    (
        vec![anchors],
        PlacedReader {
            header,
            by_ref,
            dense_ref: None,
        },
    )
}

#[test]
fn concurrent_sink_fetch_is_thread_count_invariant() {
    let cat = "c0\t1000\t1030\tID=A;MOTIFS=CAG;STRUC=(CAG)n\n\
               c0\t5000\t5030\tID=B;MOTIFS=GGGGCC;STRUC=(GGGGCC)n\n";
    let loci = tralala_core::catalog::parse_trgt_catalog(cat).unwrap();
    let (anchors, base) = placed_fixture();
    let run = |threads: usize, window_bp: u64| {
        let opened = std::sync::atomic::AtomicUsize::new(0);
        let open = || {
            opened.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            Ok(base.clone())
        };
        let (mut reader, mut reads) = (base.clone(), bags(&anchors));
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        let sinks = no_sinks(&SinkGateParams::DEFAULT, window_bp);
        let irr = pool
            .install(|| {
                rescue_mates_and_harvest_sinks(
                    (&mut reader, &open),
                    (&loci, &[]),
                    &mut reads,
                    sinks,
                )
            })
            .unwrap();
        // Each of the 11 mate contigs spans 2 kb: an 8 kb window holds 4, a 1 bp window 1.
        let widest = match window_bp {
            1 => 1,
            8_000 => 4,
            _ => 11,
        };
        assert_eq!(opened.into_inner(), threads.min(widest) - 1);
        (irr, reads)
    };
    let one = run(1, u64::MAX);
    assert!(
        one.0.counts_by_motif.values().sum::<u32>() > 20,
        "{:?}",
        one.0
    );
    assert!(one.1[0].len() > 400 + 300, "{}", one.1[0].len());
    for (threads, window_bp) in [(4, u64::MAX), (7, u64::MAX), (3, 8_000), (7, 8_000), (7, 1)] {
        assert_eq!(one, run(threads, window_bp), "{threads} {window_bp}");
    }
}

fn guard_off() -> RescueGuardParams {
    RescueGuardParams {
        mode: RescueGuardMode::Off,
        ..RescueGuardParams::DEFAULT
    }
}

fn guard_on() -> RescueGuardParams {
    RescueGuardParams {
        mode: RescueGuardMode::On,
        ..RescueGuardParams::DEFAULT
    }
}

#[test]
fn rescue_guard_drops_dense_mate_windows_and_keeps_sink_parts() {
    let cat = "chr1\t1000\t1030\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n";
    let loci = tralala_core::catalog::parse_trgt_catalog(cat).unwrap();
    let mk = |q: &str, m_ref: i32, m_pos: i64| RawReadRecord {
        qname: q.as_bytes().to_vec(),
        flag: 0x41,
        mapq: 60,
        pos0: 900,
        end0: 1_050,
        next_ref_id: m_ref,
        next_pos0: m_pos,
        ..RawReadRecord::default()
    };
    let bag = vec![
        mk("dense", 1, 50_000),
        mk("norm", 1, 500_000),
        mk("sinkm", 2, 10_000),
    ];
    let build = || {
        let mut plan = build_rescue_plan(&loci, &[ReadBag::from(bag.clone())], (3, usize::MAX));
        // A sink tract next to `sinkm`'s window: one rescue+sink merged window.
        plan.sink_intervals
            .entry(2)
            .or_default()
            .push((9_000, 12_000));
        plan.sink_origins
            .entry(2)
            .or_default()
            .push(WindowOrigin::Sink(0));
        plan
    };
    // Window around chr1:50 kb is a pileup; so is the sink window, which must survive anyway.
    let est = |_: usize, (s, _): (u64, u64)| Some(if s < 100_000 { 1e7 } else { 400.0 });
    let mut off = build();
    let dropped = apply_rescue_guard(&mut off, &guard_off(), est);
    assert_eq!(dropped, []);
    assert_eq!(off.expected_irr_mates, 3);

    let mut plan = build();
    let dropped = apply_rescue_guard(&mut plan, &guard_on(), est);
    assert_eq!(dropped.len(), 1);
    assert_eq!(
        (dropped[0].ref_id, dropped[0].start, dropped[0].mates),
        (1, 49_000, 1)
    );
    assert_eq!(plan.sink_intervals[&1], vec![(499_000, 501_000)]);
    assert_eq!(plan.sink_intervals[&2].len(), 2);
    assert_eq!(plan.sink_origins[&1].len(), 1);
    assert!(!plan.wanted_by_qname.contains_key(b"dense".as_slice()));
    assert!(plan.wanted_by_qname.contains_key(b"norm".as_slice()));
    assert!(plan.wanted_by_qname.contains_key(b"sinkm".as_slice()));
    assert_eq!((plan.expected_irr_mates, plan.dropped_near_mates), (3, 1));
}

#[test]
fn rescue_guard_keeps_dense_windows_with_enough_mates() {
    let cat = "chr1\t1000\t1030\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n";
    let loci = tralala_core::catalog::parse_trgt_catalog(cat).unwrap();
    let bag: Vec<RawReadRecord> = (0..600)
        .map(|i| RawReadRecord {
            qname: format!("s{i}").into_bytes(),
            flag: 0x41,
            mapq: 60,
            pos0: 900,
            end0: 1_050,
            next_ref_id: 1,
            next_pos0: 50_000 + i,
            ..RawReadRecord::default()
        })
        .collect();
    let mut plan = build_rescue_plan(&loci, &[ReadBag::from(bag)], (2, usize::MAX));
    // A satellite with hundreds of wanted mates: 1e7 / 600 is under the cap.
    let dropped = apply_rescue_guard(&mut plan, &guard_on(), |_, _| Some(1e7));
    assert_eq!(dropped, []);
    assert_eq!(plan.wanted_by_qname.len(), 600);
}

/// A satellite window with `keep_min_mates` wanted mates is never dropped, however dense.
#[test]
fn rescue_guard_never_drops_windows_with_keep_min_mates() {
    let cat = "chr1\t1000\t1030\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n";
    let loci = tralala_core::catalog::parse_trgt_catalog(cat).unwrap();
    let dropped_with = |n: i64| {
        let bag: Vec<RawReadRecord> = (0..n)
            .map(|i| RawReadRecord {
                qname: format!("s{i}").into_bytes(),
                flag: 0x41,
                mapq: 60,
                pos0: 900,
                end0: 1_050,
                next_ref_id: 1,
                next_pos0: 50_000 + i,
                ..RawReadRecord::default()
            })
            .collect();
        let mut plan = build_rescue_plan(&loci, &[ReadBag::from(bag)], (2, usize::MAX));
        apply_rescue_guard(&mut plan, &guard_on(), |_, _| Some(1e12)).len()
    };
    assert_eq!(guard_on().keep_min_mates, 50);
    assert_eq!((dropped_with(49), dropped_with(50)), (1, 0));
}

#[test]
fn rescue_guard_harvest_skips_mates_on_dense_contigs_only() {
    let cat = "c0\t1000\t1030\tID=A;MOTIFS=CAG;STRUC=(CAG)n\n";
    let loci = tralala_core::catalog::parse_trgt_catalog(cat).unwrap();
    let (anchors, mut base) = placed_fixture();
    let run = |reader: &PlacedReader, guard: RescueGuardParams| {
        let (mut reader, mut reads) = (reader.clone(), bags(&anchors));
        let open =
            || -> Result<PlacedReader, IoError> { Err(IoError::MissingContig(String::new())) };
        one_thread(|| {
            rescue_mates_and_harvest_sinks(
                (&mut reader, &open),
                (&loci, &[]),
                &mut reads,
                no_sinks(&gate(guard, true), u64::MAX),
            )
        })
        .unwrap();
        reads.swap_remove(0)
    };
    let all = run(&base, guard_on());
    base.dense_ref = Some(3);
    assert_eq!(run(&base, guard_off()), all);
    let guarded = run(&base, guard_on());
    // 400 anchors, mates spread over 11 contigs: contig 3 holds a{2}, a{13}, ... (37 mates).
    let lost = all.len() - guarded.len();
    assert_eq!(lost, 37, "{} {}", all.len(), guarded.len());
    assert!(guarded.to_records().iter().all(|r| r.ref_id != 3));
    assert!(all.to_records().iter().any(|r| r.ref_id == 3));
}

fn gate(rescue_guard: RescueGuardParams, irr_from_rescue: bool) -> SinkGateParams {
    SinkGateParams {
        rescue_guard,
        irr_from_rescue,
        ..SinkGateParams::DEFAULT
    }
}

/// Short `CAG` sink tracts at `pos` on every mate contig of [`placed_fixture`].
fn cag_sinks(pos: u64) -> Vec<SinkTract> {
    (1..12)
        .map(|i| SinkTract {
            chrom: format!("c{i}"),
            start0: pos,
            end: pos + 30,
            motif: tralala_core::seq::canonical_motif(b"CAG"),
            long_read: false,
        })
        .collect()
}

/// Rescue-only windows full of pure pairs: with `irr_from_rescue` off they still rescue every
/// wanted mate but feed no pure pairs; reads inside declared sink tracts still do.
#[test]
fn irr_from_rescue_off_counts_only_reads_in_sink_tracts() {
    let cat = "c0\t1000\t1030\tID=A;MOTIFS=CAG;STRUC=(CAG)n\n";
    let loci = tralala_core::catalog::parse_trgt_catalog(cat).unwrap();
    let (anchors, base) = placed_fixture();
    let run = |sinks: &[SinkTract], from_rescue: bool| {
        let (mut reader, mut reads) = (base.clone(), bags(&anchors));
        let open =
            || -> Result<PlacedReader, IoError> { Err(IoError::MissingContig(String::new())) };
        let g = gate(RescueGuardParams::DEFAULT, from_rescue);
        let irr = one_thread(|| {
            rescue_mates_and_harvest_sinks(
                (&mut reader, &open),
                (&loci, &[]),
                &mut reads,
                super::super::SinkSweep {
                    sinks,
                    ..no_sinks(&g, u64::MAX)
                },
            )
        })
        .unwrap();
        (irr.counts_by_motif, reads.swap_remove(0))
    };
    let (legacy, rescued) = run(&[], true);
    assert!(legacy.values().sum::<u32>() > 20, "{legacy:?}");
    let (local, local_reads) = run(&[], false);
    assert!(local.is_empty(), "{local:?}");
    assert_eq!(local_reads, rescued);
    // Tracts 40 kb from the reads: their windows are swept, the reads are not in them.
    let (far, _) = run(&cag_sinks(90_000), false);
    assert!(far.is_empty(), "{far:?}");
    let (near, near_reads) = run(&cag_sinks(49_990), false);
    assert_eq!(near, legacy);
    assert_eq!(near_reads, rescued);
}

/// [`placed_fixture`] plus 40 near-boundary anchors whose mates are never found, so capture
/// efficiency sits below 1; `pure_dense` makes every mate on contig 3 a pure `CAG` read.
fn eta_fixture(pure_dense: bool) -> (Vec<Vec<RawReadRecord>>, PlacedReader) {
    let (mut anchors, mut reader) = placed_fixture();
    let a0 = anchors[0][0].clone();
    let lost = (0..40).map(|i| RawReadRecord {
        qname: format!("lost{i}").into_bytes(),
        next_ref_id: 1,
        ..a0.clone()
    });
    anchors[0].extend(lost);
    if pure_dense && let Some(recs) = reader.by_ref.get_mut(&3) {
        for r in recs.iter_mut().filter(|r| r.qname.starts_with(b"a")) {
            r.seq = b"CAG".repeat(50);
        }
    }
    (anchors, reader)
}

fn capture_efficiency_with(pure_dense: bool, guard: RescueGuardParams) -> f64 {
    let cat = "c0\t1000\t1030\tID=A;MOTIFS=CAG;STRUC=(CAG)n\n";
    let loci = tralala_core::catalog::parse_trgt_catalog(cat).unwrap();
    let (reads, mut reader) = eta_fixture(pure_dense);
    let mut reads = bags(&reads);
    reader.dense_ref = Some(3);
    let open = || -> Result<PlacedReader, IoError> { Err(IoError::MissingContig(String::new())) };
    one_thread(|| {
        rescue_mates_and_harvest_sinks(
            (&mut reader, &open),
            (&loci, &[]),
            &mut reads,
            no_sinks(&gate(guard, true), u64::MAX),
        )
    })
    .unwrap()
    .capture_efficiency
}

/// Runs `f` in a 1-thread `rayon` pool: the sweep then uses one reader.
fn one_thread<T: Send>(f: impl FnOnce() -> T + Send) -> T {
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(1)
        .build()
        .unwrap();
    pool.install(f)
}

/// A dropped window's mates are never decoded: they are split IRR/plain by the share seen among
/// recovered near mates, so η stays near its guard-off value whichever kind was dropped (all-IRR
/// drops must not inflate long alleles via a lower η, plain drops must not shrink them).
#[test]
fn rescue_guard_drop_keeps_capture_efficiency_near_guard_off() {
    for pure_dense in [true, false] {
        let off = capture_efficiency_with(pure_dense, RescueGuardParams::DEFAULT);
        assert!(off < 0.95, "{off}");
        let on = capture_efficiency_with(pure_dense, guard_on());
        assert!(
            (on - off).abs() <= 0.04 * off,
            "pure_dense={pure_dense}: {on} vs {off}"
        );
    }
}

fn bags(reads: &[Vec<RawReadRecord>]) -> Vec<ReadBag> {
    reads.iter().cloned().map(ReadBag::from).collect()
}

/// A sweep of no sink tracts under `gate`, fetching `window_bp` windows.
fn no_sinks(gate: &SinkGateParams, window_bp: u64) -> super::super::SinkSweep<'static> {
    super::super::SinkSweep {
        sinks: &[],
        model: ShortModelParams {
            max_rescue_windows_per_locus: usize::MAX,
            sink_fetch_window_bp: window_bp,
            sink_gate: *gate,
            ..ShortModelParams::default()
        },
    }
}
