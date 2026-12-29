use std::collections::BTreeMap;

use tralala_core::catalog::LocusSpec;
use tralala_core::genotype::sink_gate::{RescueGuardParams, SinkGateParams};
use tralala_core::genotype::{
    GenotypeConfig, LocusRefContext, RawReadRecord, ReadBag, genotype_locus,
};
use tralala_core::rng::RngStream;

use crate::bam::{BamRecord, CigarKind, CigarOp};
use crate::error::IoError;
use crate::harvest::ref_sinks::SinkTract;
use crate::harvest::sink::rescue_mates_and_harvest_sinks;
use crate::harvest::source::IndexedAlignments;

/// Every record of a contig, whatever the interval.
#[derive(Clone)]
struct ContigReader {
    header: crate::bam::BamHeader,
    by_ref: BTreeMap<usize, Vec<BamRecord>>,
}

impl IndexedAlignments for ContigReader {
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
    fn estimate_records(&self, _: usize, _: (u64, u64), _: &RescueGuardParams) -> Option<f64> {
        Some(100.0)
    }
}

fn random_seq(len: usize, rng: &mut RngStream) -> Vec<u8> {
    (0..len)
        .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap()])
        .collect()
}

/// Contigs `c0` (the locus) and `c1` (the sink) holding `sink_recs` on `c1`.
fn sink_reader(sink_recs: Vec<BamRecord>) -> ContigReader {
    let contigs: Vec<_> = (0..2)
        .map(|i| crate::bam::BamContig {
            name: format!("c{i}"),
            len: 100_000,
        })
        .collect();
    let mut hdr = Vec::new();
    crate::bam::encode_bam_header(&mut hdr, "@HD\tVN:1.6\n", &contigs).unwrap();
    ContigReader {
        header: crate::bam::BamHeader::read_from(&mut hdr.as_slice()).unwrap(),
        by_ref: BTreeMap::from([(1, sink_recs)]),
    }
}

/// Sink pairs at `c1:50000` (both mates `MAPQ` 0, as bwa parks an expanded `C9` pair on the
/// chrX `GGCCCC` sink): `jx` holds `piece_bp` exact bp of the left flank `lf` before the repeat
/// (soft-clipped), `pp` is pure.
fn sink_pairs(lf: &[u8], piece_bp: usize) -> Vec<BamRecord> {
    let rep = b"GGCCCC".repeat(30);
    let ops = |clip: u32| {
        let m = CigarOp::new(CigarKind::Match, 150 - clip).unwrap();
        let s = CigarOp::new(CigarKind::SoftClip, clip).unwrap();
        if clip > 0 { vec![s, m] } else { vec![m] }
    };
    let mk = |q: &str, flag: u16, seq: Vec<u8>| BamRecord {
        ref_id: 1,
        pos0: 50_000,
        next_ref_id: 1,
        next_pos0: 50_000,
        qname: q.as_bytes().to_vec(),
        qual: vec![35; seq.len()],
        seq,
        flag,
        cigar: ops(0),
        ..BamRecord::default()
    };
    let anchored = [&lf[lf.len() - piece_bp..], &rep[..150 - piece_bp]].concat();
    vec![
        mk("pp", 0x61, rep[..150].to_vec()),
        mk("jx", 0xA1, rep[6..156].to_vec()),
        mk("pp", 0x91, rep[..150].to_vec()),
        BamRecord {
            cigar: ops(u32::try_from(piece_bp).unwrap()),
            ..mk("jx", 0x51, anchored)
        },
    ]
}

/// Reference pairs tiled over `window`, as the locus's own fetch holds them.
fn local_pairs(window: &[u8]) -> Vec<RawReadRecord> {
    let mut local = Vec::new();
    for (i, h) in (0..window.len() - 300).step_by(3).enumerate() {
        let raw = |pos: usize, flag| RawReadRecord {
            qname: format!("ref{i}").into_bytes(),
            seq: window[pos..pos + 100].to_vec(),
            qual: vec![35; 100],
            pos0: i64::try_from(pos).unwrap(),
            end0: i64::try_from(pos + 100).unwrap(),
            mapq: 60,
            flag,
            tlen: 300,
            cigar_ops: vec![100 << 4],
            ..RawReadRecord::default()
        };
        local.extend([raw(h, 0x63), raw(h + 200, 0x93)]);
    }
    local
}

/// The sink sweep of [`sink_pairs`] with the last `local` `jx` mates (the anchored one first)
/// also in the locus's own fetch, placed at the locus: the pooled pairs and the locus's reads.
fn sweep(
    (local, piece_bp, route): (usize, usize, bool),
) -> (u32, Vec<RawReadRecord>, (LocusSpec, LocusRefContext)) {
    let mut rng = RngStream::new(29, "WS29_JUNCTION");
    let (lf, rf) = (random_seq(300, &mut rng), random_seq(300, &mut rng));
    let cat = "c0\t300\t318\tID=C9;MOTIFS=GGCCCC;STRUC=(GGCCCC)n\n";
    let loci = tralala_core::catalog::parse_trgt_catalog(cat).unwrap();
    let window = [lf.as_slice(), &b"GGCCCC".repeat(3), &rf].concat();
    let ctxs = [LocusRefContext::from_window(&loci[0], 0, &window).unwrap()];
    let pairs = sink_pairs(&lf, piece_bp);
    let mut held = local_pairs(&window);
    for rec in pairs.iter().rev().filter(|r| r.qname == b"jx").take(local) {
        let mut raw = crate::harvest::bam_convert::bam_record_to_raw(rec);
        (raw.ref_id, raw.pos0, raw.end0, raw.mapq) = (0, 280, 430, 60);
        held.push(raw);
    }
    let mut reader = sink_reader(pairs);
    let sinks = [SinkTract {
        chrom: "c1".to_owned(),
        start0: 49_990,
        end: 50_100,
        motif: tralala_core::seq::canonical_motif(b"GGCCCC"),
        long_read: false,
    }];
    let gate = routing_gate(route);
    let mut reads = vec![ReadBag::from(held)];
    let open = || -> Result<ContigReader, IoError> { Err(IoError::MissingContig(String::new())) };
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(1)
        .build()
        .unwrap();
    let irr = pool
        .install(|| {
            let fetch = sweep_of(&sinks, &gate);
            rescue_mates_and_harvest_sinks((&mut reader, &open), (&loci, &ctxs), &mut reads, &fetch)
        })
        .unwrap();
    let locus = loci.into_iter().next().unwrap();
    let [ctx] = ctxs;
    (
        irr.counts_by_motif.values().sum(),
        reads[0].to_records(),
        (locus, ctx),
    )
}

/// A sink pair whose mate reads >= `min_anchor_bp` exact flank bases at the junction is the
/// locus's own evidence, not a pooled pair (ws-29): fragwide `C9` 2/60 lost 1.6 such pairs per
/// sweep to the pool, all with an exact 10-40 bp flank piece. A piece the read still scores pure
/// with lies within the locus's pooled flank band, so the rates class it a pure pair of the
/// locus, not an anchored IRR (ws-42e).
#[test]
fn a_sink_pair_with_an_exact_flank_piece_is_its_locus_evidence() {
    let (pooled, reads, (locus, ctx)) = sweep((0, 20, true));
    assert_eq!(pooled, 1, "only the pure pair pools");
    let jx = reads.iter().filter(|r| r.qname == b"jx").count();
    assert_eq!(jx, 2, "both jx mates go to the locus once");
    let mut cfg = GenotypeConfig::default();
    // A WGS sample with its own GC curve: the pooled band applies (ws-36c r6).
    cfg.short_model.gc_dropout.sample_survival = Some(0.70);
    let call = genotype_locus(&locus, &ctx, &reads, &cfg, None);
    // Its pure pair joins the pool as the locus's local pair, not through the sink count.
    assert_eq!(call.read_counts.anchored_irr, 0, "{:?}", call.read_counts);
}

/// A pair the locus fetch holds (both mates, or the anchored one whose mate sits on the sink)
/// that also scores pure in the sink sweep counts once: never pooled, its mates held once.
#[test]
fn a_locally_fetched_junction_pair_counts_once() {
    for local in [1, 2] {
        let (pooled, reads, _) = sweep((local, 20, true));
        let jx = reads.iter().filter(|r| r.qname == b"jx").count();
        assert_eq!((pooled, jx), (1, 2), "{local} local mates");
    }
}

/// A pure `GGCCCC` pair whose read end matches the junction of a locus of another motif stays
/// a pure pair (ws-29, sinkbg bg 2/60: `C9` and background pure pairs went to `HOXA13-I`,
/// `TCF4` and `ATXN7`, whose GC-rich flank pieces a `GGCCCC` read end can hold, 66 -> 47).
#[test]
fn a_pure_pair_never_routes_to_a_locus_of_another_motif() {
    let mut rng = RngStream::new(29, "WS29_CROSS_MOTIF");
    let (lf, mid, rf) = (
        random_seq(300, &mut rng),
        random_seq(570, &mut rng),
        random_seq(300, &mut rng),
    );
    // A `CCG` locus, and a `C9` one that makes `GGCCCC` a pool motif.
    let cat = "c0\t300\t330\tID=X;MOTIFS=CCG;STRUC=(CCG)n\n\
               c0\t900\t918\tID=C9;MOTIFS=GGCCCC;STRUC=(GGCCCC)n\n";
    let loci = tralala_core::catalog::parse_trgt_catalog(cat).unwrap();
    let window = [
        lf.as_slice(),
        &b"CCG".repeat(10),
        &mid,
        &b"GGCCCC".repeat(3),
        &rf,
    ]
    .concat();
    let ctx = |i: usize| LocusRefContext::from_window(&loci[i], 0, &window).unwrap();
    let ctxs = [ctx(0), ctx(1)];
    // `sink_pairs`' `jx` read starts with 20 bp of this CCG locus's left flank.
    let mut reader = sink_reader(sink_pairs(&lf, 20));
    let sinks = [SinkTract {
        chrom: "c1".to_owned(),
        start0: 49_990,
        end: 50_100,
        motif: tralala_core::seq::canonical_motif(b"GGCCCC"),
        long_read: false,
    }];
    let gate = routing_gate(true);
    let mut reads = vec![ReadBag::default(), ReadBag::default()];
    let open = || -> Result<ContigReader, IoError> { Err(IoError::MissingContig(String::new())) };
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(1)
        .build()
        .unwrap();
    let irr = pool
        .install(|| {
            let fetch = sweep_of(&sinks, &gate);
            rescue_mates_and_harvest_sinks((&mut reader, &open), (&loci, &ctxs), &mut reads, &fetch)
        })
        .unwrap();
    assert_eq!(
        irr.counts_by_motif.values().sum::<u32>(),
        2,
        "{:?}",
        irr.counts_by_motif
    );
    assert!(reads.iter().all(ReadBag::is_empty));
}

/// A junction piece shorter than `junction_key_bp` is not unique genome-wide: a pure read of a
/// same-motif tract elsewhere ends with it by chance, so it stays a pure pair (ws-29: HG002
/// 35x WGS with a 10 bp key routed 38,745 pairs to 158 `TC`/`AC`/`TGGA`.. loci and 0/0 calls
/// became 0/1 with 150-390 bp alleles).
#[test]
fn a_junction_piece_below_the_key_length_is_not_routed() {
    let key = tralala_core::genotype::ShortModelParams::default()
        .sink_gate
        .pure_irr
        .junction_key_bp;
    let (pooled, reads, _) = sweep((0, key - 1, true));
    assert_eq!(pooled, 2, "both pairs pool");
    assert!(reads.iter().all(|r| r.qname != b"jx"));
    let (pooled, reads, _) = sweep((0, key, true));
    assert_eq!(
        (pooled, reads.iter().filter(|r| r.qname == b"jx").count()),
        (1, 2)
    );
}

/// A sweep of `sinks` under `gate`, without rescue window or fetch window limits.
fn sweep_of<'a>(
    sinks: &'a [SinkTract],
    sink_gate: &SinkGateParams,
) -> crate::harvest::SinkSweep<'a> {
    crate::harvest::SinkSweep {
        sinks,
        model: tralala_core::genotype::ShortModelParams {
            max_rescue_windows_per_locus: usize::MAX,
            sink_fetch_window_bp: u64::MAX,
            sink_gate: *sink_gate,
            ..tralala_core::genotype::ShortModelParams::default()
        },
    }
}

/// The sweep gate of these tests: only reads in sink tracts pool, junction routing `on`.
fn routing_gate(on: bool) -> SinkGateParams {
    let mut gate = SinkGateParams {
        irr_from_rescue: false,
        ..SinkGateParams::DEFAULT
    };
    gate.pure_irr.route_junctions = on;
    gate
}

/// Junction routing is opt-in (`route_junctions`, ws-29 HG002): by default the pair pools.
#[test]
fn junction_routing_is_off_by_default() {
    let (pooled, reads, _) = sweep((0, 20, false));
    assert_eq!(pooled, 2, "both pairs pool");
    assert!(reads.iter().all(|r| r.qname != b"jx"));
}

fn run_samtools(args: &[&str]) -> bool {
    crate::test_support::samtools(args).unwrap();
    true
}

fn write_junction_sam(sam: &std::path::Path, c0_len: usize, c1_len: usize, pairs: &[BamRecord]) {
    use std::fmt::Write as _;
    let mut txt =
        format!("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c0\tLN:{c0_len}\n@SQ\tSN:c1\tLN:{c1_len}\n");
    for p in pairs {
        let mut cig = String::new();
        for op in &p.cigar {
            let c = match op.kind() {
                CigarKind::SoftClip => 'S',
                _ => 'M',
            };
            let _ = write!(cig, "{}{c}", op.len());
        }
        let q: String = p.qual.iter().map(|&b| char::from(b + 33)).collect();
        let _ = writeln!(
            txt,
            "{}\t{}\tc1\t{}\t0\t{cig}\t=\t{}\t0\t{}\t{q}",
            String::from_utf8_lossy(&p.qname),
            p.flag,
            p.pos0 + 1,
            p.next_pos0 + 1,
            String::from_utf8_lossy(&p.seq),
        );
    }
    std::fs::write(sam, txt).unwrap();
}

fn setup_junction_bam_dir(
    dir: &std::path::Path,
) -> (std::path::PathBuf, std::path::PathBuf, Vec<u8>) {
    let mut rng = RngStream::new(29, "WS29_BAM_CRAM_JUNCTION");
    let (lf, rf) = (random_seq(300, &mut rng), random_seq(300, &mut rng));
    let mut c1 = random_seq(100_000, &mut rng);
    let rep = b"GGCCCC".repeat(30);
    c1[50_000..50_000 + rep.len()].copy_from_slice(&rep);
    let c0 = [&lf[..], b"GGCCCCGGCCCC", &rf[..], &vec![b'A'; 99_000]].concat();
    let _ = std::fs::remove_dir_all(dir);
    std::fs::create_dir_all(dir).unwrap();
    let (fa, sam, bam) = (dir.join("r.fa"), dir.join("in.sam"), dir.join("in.bam"));
    std::fs::write(
        &fa,
        format!(
            ">c0\n{}\n>c1\n{}\n",
            String::from_utf8_lossy(&c0),
            String::from_utf8_lossy(&c1)
        ),
    )
    .unwrap();
    let mut pairs = sink_pairs(&lf, 20);
    for p in pairs.iter_mut().filter(|p| p.qname == b"jx") {
        p.qual = vec![12; p.seq.len()];
    }
    (pairs[1].pos0, pairs[1].next_pos0, pairs[3].next_pos0) = (70_000, 50_000, 70_000);
    pairs.sort_by_key(|p| p.pos0);
    write_junction_sam(&sam, c0.len(), c1.len(), &pairs);
    let (fa_s, sam_s, bam_s) = (
        fa.to_str().unwrap(),
        sam.to_str().unwrap(),
        bam.to_str().unwrap(),
    );
    assert!(
        run_samtools(&["faidx", fa_s])
            && run_samtools(&["view", "-b", "-o", bam_s, sam_s])
            && run_samtools(&["index", bam_s])
    );
    (fa, bam, c0)
}

fn jx_reads_of(bags: &[ReadBag]) -> Vec<RawReadRecord> {
    bags[0]
        .to_records()
        .into_iter()
        .filter(|r| r.qname == b"jx")
        .collect()
}

fn route_cram_and_check(
    (dir, fa, bam): (&std::path::Path, &std::path::Path, &std::path::Path),
    (loci, ctxs, fetch): (
        &[LocusSpec],
        &[LocusRefContext],
        crate::harvest::SinkSweep<'_>,
    ),
    want: (&BTreeMap<Vec<u8>, u32>, &[RawReadRecord]),
) {
    #[cfg(feature = "cram")]
    {
        let cram = dir.join("in.cram");
        let (fa_s, bam_s, cram_s) = (
            fa.to_str().unwrap(),
            bam.to_str().unwrap(),
            cram.to_str().unwrap(),
        );
        assert!(
            run_samtools(&["view", "-C", "-T", fa_s, "-o", cram_s, bam_s])
                && run_samtools(&["index", cram_s])
        );
        let mut cr = crate::cram::CramIndexedReader::open(&cram, fa).unwrap();
        let sib = cr.siblings();
        let (mut c_reads, c_open) = (vec![ReadBag::default()], || sib.open());
        let c_irr =
            rescue_mates_and_harvest_sinks((&mut cr, &c_open), (loci, ctxs), &mut c_reads, &fetch)
                .unwrap();
        assert_eq!(&c_irr.counts_by_motif, want.0);
        assert_eq!(jx_reads_of(&c_reads), want.1, "CRAM routed must match BAM");
    }
    let _ = (dir, fa, bam, loci, ctxs, fetch, want);
}

/// Real indexed `BAM` (and `CRAM` when `samtools` is present) with `route_junctions = true`:
/// routed junction reads keep real base qualities (not synthesized Q30 from a light decode) and
/// `CRAM` preserves `next_ref_id`/`next_pos0` so mapped mates are fetched identically to `BAM`.
#[test]
fn route_junctions_preserves_bam_qualities_and_cram_mate_parity() {
    if !crate::test_support::samtools_ready(
        "route_junctions_preserves_bam_qualities_and_cram_mate_parity",
    )
    .unwrap()
    {
        return;
    }
    let dir = std::env::temp_dir().join(format!("tralala_jx_bc_{}", std::process::id()));
    let (fa, bam, c0) = setup_junction_bam_dir(&dir);
    let loci = tralala_core::catalog::parse_trgt_catalog(
        "c0\t300\t312\tID=J;MOTIFS=GGCCCC;STRUC=(GGCCCC)n\n",
    )
    .unwrap();
    let ctxs = [LocusRefContext {
        win_start0: 0,
        win_end0: 612,
        ref_window: c0[..612].to_vec().into(),
        ref_bases: b"GGCCCCGGCCCC".to_vec(),
        has_pad_base: false,
    }];
    let sinks = [SinkTract {
        chrom: "c1".to_owned(),
        start0: 49_990,
        end: 50_100,
        motif: tralala_core::seq::canonical_motif(b"GGCCCC"),
        long_read: false,
    }];
    let fetch = sweep_of(&sinks, &routing_gate(true));
    let mut br = crate::bam::BamIndexedReader::open(&bam).unwrap();
    let (mut b_reads, b_open) = (vec![ReadBag::default()], || {
        crate::bam::BamIndexedReader::open(&bam)
    });
    let b_irr =
        rescue_mates_and_harvest_sinks((&mut br, &b_open), (&loci, &ctxs), &mut b_reads, &fetch)
            .unwrap();
    let b_jx = jx_reads_of(&b_reads);
    assert_eq!(b_irr.counts_by_motif.values().sum::<u32>(), 1);
    assert_eq!(b_jx.len(), 2, "BAM must route both jx mates");
    assert!(b_jx.iter().all(|r| r.qual.iter().all(|&q| q == 12)));
    route_cram_and_check(
        (&dir, &fa, &bam),
        (&loci, &ctxs, fetch),
        (&b_irr.counts_by_motif, &b_jx),
    );
    let _ = std::fs::remove_dir_all(&dir);
}

fn check_lite_filter_parity<R: IndexedAlignments>(rdr: &mut R, iv: &[(u64, u64)]) {
    use crate::harvest::source::LiteFilter;
    let full = rdr.fetch_intervals_by_id(1, iv).unwrap();
    assert!(full.len() >= 2);
    let whole = |q: &[u8]| q == b"jx";
    let skip = |_: usize, _: u64, _: u16, q: &[u8]| q != b"jx";
    let dropped: Vec<_> = rdr
        .fetch_intervals_lite(
            1,
            iv,
            &|r| Some(r.qname.clone()),
            LiteFilter {
                whole: &whole,
                skip: Some(&skip),
                drop_skipped: true,
            },
        )
        .unwrap();
    let kept_hdr: Vec<_> = rdr
        .fetch_intervals_lite(
            1,
            iv,
            &|r| Some((r.qname.clone(), r.pos0, r.flag, r.seq.is_empty())),
            LiteFilter {
                whole: &whole,
                skip: Some(&skip),
                drop_skipped: false,
            },
        )
        .unwrap();
    let want_dropped: Vec<_> = full
        .iter()
        .filter(|r| r.qname == b"jx")
        .map(|r| r.qname.clone())
        .collect();
    assert_eq!(dropped, want_dropped);
    assert_eq!(kept_hdr.len(), full.len());
    for ((q, pos0, flag, empty), f) in kept_hdr.iter().zip(&full) {
        assert_eq!((*pos0, *flag), (f.pos0, f.flag));
        if f.qname == b"jx" {
            assert_eq!(q, &f.qname);
            assert!(!empty);
        }
    }
}

#[test]
fn lite_filter_skip_and_drop_match_full_decode_on_bam_and_cram() {
    if !crate::test_support::samtools_ready(
        "lite_filter_skip_and_drop_match_full_decode_on_bam_and_cram",
    )
    .unwrap()
    {
        return;
    }
    let dir = std::env::temp_dir().join(format!("tralala_lite_filt_{}", std::process::id()));
    let (fa, bam, _) = setup_junction_bam_dir(&dir);
    let _ = &fa;
    let iv = [(49_990, 50_100)];
    let mut br = crate::bam::BamIndexedReader::open(&bam).unwrap();
    check_lite_filter_parity(&mut br, &iv);
    #[cfg(feature = "cram")]
    {
        let cram = dir.join("in.cram");
        assert!(
            run_samtools(&[
                "view",
                "-C",
                "-T",
                fa.to_str().unwrap(),
                "-o",
                cram.to_str().unwrap(),
                bam.to_str().unwrap()
            ]) && run_samtools(&["index", cram.to_str().unwrap()])
        );
        let mut cr = crate::cram::CramIndexedReader::open(&cram, &fa).unwrap();
        check_lite_filter_parity(&mut cr, &iv);
    }
    let _ = std::fs::remove_dir_all(&dir);
}
