//! Long-read amplicon reads harvested off-locus (`RawReadRecord::off_target`): DM2 `CCTG`
//! products with ~40 bp of genome past the repeat align to an off-target `CCTG`-like tract, so
//! only their own sequence (both locus flanks around a locus-motif repeat) places them.

use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::genotype::{
    AssayMode, GenotypeConfig, LocusCall, RawReadRecord, TechMode, genotype_locus,
};
use tralala_core::rng::RngStream;
use tralala_core::seq::revcomp_bytes;

#[path = "long_common.rs"]
mod long_common;
use long_common::*;

const FLANK_BP: usize = 40;
const SHORT_UNITS: usize = 23;
const LONG_UNITS: usize = 600;

/// `(CAGG)n` with ~1 % substitutions, deterministic per read.
fn noisy_repeat(units: usize, rng: &mut RngStream) -> Vec<u8> {
    let mut rep = b"CAGG".repeat(units);
    for b in &mut rep {
        if rng.below(100) == 0 {
            *b = if *b == b'A' { b'T' } else { b'A' };
        }
    }
    rep
}

/// A primary on-locus amplicon read: `FLANK_BP` of each flank, aligned at the locus.
fn on_locus_read(win: &SynthLongWindow, i: usize) -> TestResult<RawReadRecord> {
    let rep = b"CAGG".repeat(SHORT_UNITS);
    let seq = [
        &win.left_flank[win.left_flank.len() - FLANK_BP..],
        rep.as_slice(),
        &win.right_flank[..FLANK_BP],
    ]
    .concat();
    let len = u32::try_from(seq.len())?;
    Ok(RawReadRecord {
        qname: format!("on_{i:03}").into_bytes(),
        qual: vec![35; seq.len()],
        seq,
        ref_id: 0,
        pos0: i64::try_from(win.locus.start0)? - 40,
        end0: i64::try_from(win.locus.end)? + 40,
        mapq: 60,
        flag: if i.is_multiple_of(2) { 0 } else { 0x10 },
        next_ref_id: -1,
        next_pos0: -1,
        rq: Some(0.999),
        cigar_ops: vec![len << 4],
        ..RawReadRecord::default()
    })
}

/// An off-target read as harvest hands it over: unplaced, in the off-target alignment's orientation.
fn off_target_read(name: String, flanks: (&[u8], &[u8]), rng: &mut RngStream) -> RawReadRecord {
    let rep = noisy_repeat(LONG_UNITS, rng);
    let fwd = [
        &flanks.0[flanks.0.len() - FLANK_BP..],
        rep.as_slice(),
        &flanks.1[..FLANK_BP],
    ]
    .concat();
    let seq = if rng.below(2) == 0 {
        fwd
    } else {
        revcomp_bytes(&fwd)
    };
    RawReadRecord {
        qname: name.into_bytes(),
        qual: vec![35; seq.len()],
        seq,
        ref_id: -1,
        pos0: -1,
        end0: -1,
        flag: 0x4,
        next_ref_id: -1,
        next_pos0: -1,
        rq: Some(0.999),
        off_target: true,
        ..RawReadRecord::default()
    }
}

fn setup() -> TestResult<(SynthLongWindow, Vec<RawReadRecord>, Vec<RawReadRecord>)> {
    let specs = parse_trgt_catalog("chr3\t3000\t3092\tID=DM2_SYN;MOTIFS=CAGG;STRUC=(CAGG)n\n")?;
    let win = build_long_window(specs[0].clone(), &b"CAGG".repeat(SHORT_UNITS), 7_331)?;
    let on: Vec<RawReadRecord> = (0..20)
        .map(|i| on_locus_read(&win, i))
        .collect::<TestResult<_>>()?;
    let mut rng = RngStream::new(0x0D_A2, "DM2_OFF_TARGET");
    let off = (0..20)
        .map(|i| {
            let fl = (win.left_flank.as_slice(), win.right_flank.as_slice());
            off_target_read(format!("off_{i:03}"), fl, &mut rng)
        })
        .collect();
    Ok((win, on, off))
}

fn call(win: &SynthLongWindow, reads: &[RawReadRecord], cfg: &GenotypeConfig) -> LocusCall {
    genotype_locus(&win.locus, &win.ref_ctx, reads, cfg, None)
}

fn repcns(c: &LocusCall) -> Vec<u32> {
    c.alleles.iter().map(|a| a.repcn).collect()
}

fn hifi(assay: AssayMode) -> GenotypeConfig {
    GenotypeConfig {
        tech: TechMode::HiFi,
        assay,
        ..GenotypeConfig::default()
    }
}

#[test]
fn amplicon_recovers_expanded_allele_from_off_target_reads() -> TestResult {
    let (win, on, off) = setup()?;
    let both = [on.clone(), off].concat();
    let c = call(&win, &both, &hifi(AssayMode::Auto));
    let r = repcns(&c);
    assert_eq!(r[0], 23, "{r:?}");
    assert!((598..=602).contains(&r[1]), "{r:?}");
    assert_eq!(
        repcns(&call(&win, &on, &hifi(AssayMode::Auto))),
        vec![23, 23]
    );
    Ok(())
}

#[test]
fn off_target_reads_are_ignored_outside_amplicon_and_when_disabled() -> TestResult {
    let (win, on, off) = setup()?;
    let both = [on.clone(), off].concat();
    let wgs = hifi(AssayMode::Wgs);
    assert_eq!(call(&win, &both, &wgs), call(&win, &on, &wgs));
    let mut off_knob = hifi(AssayMode::Auto);
    off_knob.short_model.long_off_target_reads = false;
    assert_eq!(call(&win, &both, &off_knob), call(&win, &on, &off_knob));
    Ok(())
}

/// A read of a real `CCTG` locus elsewhere carries that locus's flanks, not these.
#[test]
fn off_target_reads_without_both_locus_flanks_are_rejected() -> TestResult {
    let (win, on, _) = setup()?;
    let other_l = make_flank(200, 99);
    let other_r = make_flank(200, 98);
    let mut rng = RngStream::new(0x0D_A3, "DM2_DECOY");
    let mut reads = on.clone();
    for i in 0..10 {
        let fl = (other_l.as_slice(), other_r.as_slice());
        reads.push(off_target_read(format!("decoy_{i:03}"), fl, &mut rng));
        // One true flank is not enough either.
        let fl = (win.left_flank.as_slice(), other_r.as_slice());
        reads.push(off_target_read(format!("half_{i:03}"), fl, &mut rng));
    }
    let amp = hifi(AssayMode::Auto);
    assert_eq!(repcns(&call(&win, &reads, &amp)), vec![23, 23]);
    Ok(())
}

/// WS-4D: an `Auto` run on long reads records the resolved long-read tech on the call, so the
/// VCF applies the long-read `LowGQ` floor (10), not the short-read one.
#[test]
fn auto_run_resolved_long_read_gets_long_floor() -> TestResult {
    let (win, _, _) = setup()?;
    let on = deep_spanning_reads(&win, 20, SHORT_UNITS);
    let cfg = GenotypeConfig {
        tech: TechMode::Auto,
        ..hifi(AssayMode::Wgs)
    };
    let c = call(&win, &on, &cfg);
    assert!(c.read_tech.is_long_read(), "{:?}", c.read_tech);
    let pg = tralala_core::genotype::pass_gq::PassGqParams::DEFAULT;
    assert_eq!(pg.for_tech(c.read_tech), 10);
    Ok(())
}

/// Regression (#46 BUG C2): a mapped paralog read aligned megabases upstream with a trailing
/// soft clip (carrying identical flanks around a shorter repeat) must never leak into primary
/// long-read spanning calls.
#[test]
fn megabase_distant_paralog_read_does_not_leak_into_spanning_calls() -> TestResult {
    let (win, _, _) = setup()?;
    let mut reads = deep_spanning_reads(&win, 18, SHORT_UNITS);
    let paralog_seq = [
        win.left_flank.as_slice(),
        &b"CCTG".repeat(10),
        win.right_flank.as_slice(),
    ]
    .concat();
    let len = u32::try_from(paralog_seq.len())?;
    for i in 0..6_usize {
        // Mapped 1 Mb upstream on the same contig with a trailing soft clip.
        let m_len = len >> 1;
        let s_len = len - m_len;
        reads.push(RawReadRecord {
            qname: format!("paralog_{i}").into_bytes(),
            qual: vec![35; paralog_seq.len()],
            ref_id: 0,
            pos0: 1_000_000,
            end0: 1_000_000 + i64::from(m_len),
            mapq: 60,
            flag: 0,
            next_ref_id: -1,
            next_pos0: -1,
            cigar_ops: vec![m_len << 4, (s_len << 4) | 4],
            seq: paralog_seq.clone(),
            ..RawReadRecord::default()
        });
    }
    let cfg = hifi(AssayMode::Wgs);
    let c = call(&win, &reads, &cfg);
    assert_eq!(repcns(&c), vec![23, 23], "{c:?}");
    assert_eq!(
        c.read_counts.enclosing, 18,
        "paralog reads leaked: {:?}",
        c.read_counts
    );
    Ok(())
}

/// Regression (#17): FRDA `(GAA)n` reads soft-clipped with a copy of the left flank probe 14 kb
/// upstream past a poly-A/junk tract must not inflate the called genotype or `allele_bp`.
#[test]
fn frda_14kb_upstream_polya_clip_does_not_inflate_call() -> TestResult {
    let specs = parse_trgt_catalog("chr9\t3000\t3024\tID=FRDA_FXN;MOTIFS=GAA;STRUC=(GAA)n\n")?;
    let win = build_long_window(specs[0].clone(), &b"GAA".repeat(8), 17_017)?;
    let mut reads: Vec<RawReadRecord> = (0..18_usize)
        .map(|i| {
            make_spanning_long_read(
                format!("norm_{i:02}").as_bytes(),
                &win,
                &b"GAA".repeat(8),
                None,
                (0.999, 35),
            )
        })
        .collect();
    let mut near_flank = win.left_flank[1_800..].to_vec();
    near_flank[1_136..].copy_from_slice(&make_flank(64, 991));
    let polya_junk = [vec![b'A'; 400], make_flank(13_600, 992)].concat();
    for i in 0..4_usize {
        let seq = [
            make_flank(7_000, 993 + i as u64).as_slice(),
            &win.left_flank[2_936..],
            &polya_junk,
            &near_flank,
            &b"GAA".repeat(8),
            &win.right_flank[..1_200],
        ]
        .concat();
        reads.push(RawReadRecord {
            qname: format!("frda_clip_{i}").into_bytes(),
            qual: vec![30; seq.len()],
            pos0: 1_800,
            end0: 4_224,
            mapq: 60,
            cigar_ops: vec![(21_064 << 4) | 4, 2_424 << 4],
            seq,
            ..RawReadRecord::default()
        });
    }
    let c = call(&win, &reads, &hifi(AssayMode::Wgs));
    assert_eq!(repcns(&c), vec![8, 8], "{c:?}");
    assert_eq!(
        c.alleles.iter().map(|a| a.allele_bp).collect::<Vec<_>>(),
        vec![24, 24]
    );
    Ok(())
}

/// End-to-end platform-calibrated long-read GQ checks (W1-3 / #44).
#[test]
fn long_read_gq_calibration_and_safety_caps_end_to_end() -> TestResult {
    let specs = parse_trgt_catalog("chr1\t3000\t3045\tID=GQ_E2E;MOTIFS=CAG;STRUC=(CAG)n\n")?;
    let win = build_long_window(specs[0].clone(), &b"CAG".repeat(15), 44_044)?;
    let cfg_hifi = hifi(AssayMode::Wgs);
    let cfg_ont = GenotypeConfig {
        tech: TechMode::Ont,
        assay: AssayMode::Wgs,
        ..GenotypeConfig::default()
    };

    // 30x HiFi clean hom -> GQ >= 30; ONT stays <= 15.
    let clean30 = deep_spanning_reads(&win, 30, 15);
    let c30_hifi = call(&win, &clean30, &cfg_hifi);
    assert!(c30_hifi.gq >= 30, "30x HiFi clean GQ {}", c30_hifi.gq);
    let c30_ont = call(&win, &clean30, &cfg_ont);
    assert!(c30_ont.gq <= 15, "30x ONT clean GQ {}", c30_ont.gq);

    // 2..=4 read untagged diploid hom -> GQ <= 10 (binomial dropout cap).
    for n in 2..=4 {
        let low = deep_spanning_reads(&win, n, 15);
        let c = call(&win, &low, &cfg_hifi);
        assert!(c.gq <= 10, "{n}-read untagged HiFi hom GQ {}", c.gq);
    }

    // Diploid normal + LOWER_BOUND_SIZE retains GQ >= 20 on HiFi.
    let mut lb_reads = deep_spanning_reads(&win, 15, 15);
    for i in 0..6 {
        lb_reads.push(censored_long_read(
            &win,
            &format!("cens_{i}"),
            &b"CAG".repeat(200),
        )?);
    }
    let c_lb = call(&win, &lb_reads, &cfg_hifi);
    assert!(
        c_lb.str_flags.iter().any(|f| f == "LOWER_BOUND_SIZE"),
        "{:?}",
        c_lb.str_flags
    );
    assert!(c_lb.gq >= 20, "diploid+LOWER_BOUND_SIZE GQ {}", c_lb.gq);

    // no_spanning_fallback never emits GQ = 60 (<= 12 for >= 3 censored, <= 9 below).
    let tails: Vec<_> = (0..4)
        .map(|i| censored_long_read(&win, &format!("ns_{i}"), &b"CAG".repeat(200)))
        .collect::<TestResult<_>>()?;
    let no_span_four = call(&win, &tails, &cfg_hifi);
    assert!(
        no_span_four.gq <= 12,
        "no_spanning (4) GQ {}",
        no_span_four.gq
    );
    let no_span_two = call(&win, &tails[..2], &cfg_hifi);
    assert!(no_span_two.gq <= 9, "no_spanning (2) GQ {}", no_span_two.gq);
    Ok(())
}
