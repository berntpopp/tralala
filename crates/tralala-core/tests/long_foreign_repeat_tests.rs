//! A long allele seen only by reads ending in a repeat of a motif its pack does not know is no
//! finding: neither `affected` nor `unaffected`, and never `PASS`. Synthetic error-free reads.

use tralala_core::catalog::{Karyotype, LocusSpec, load_pack_json};
use tralala_core::genotype::{GenotypeConfig, LocusCall, RawReadRecord, TechMode, genotype_locus};

#[path = "long_common.rs"]
mod long_common;
use long_common::*;

fn pack(id: &str) -> TestResult<LocusSpec> {
    let path = format!("{}/../../packs/{id}/pack.json", env!("CARGO_MANIFEST_DIR"));
    Ok(load_pack_json(&std::fs::read_to_string(path)?, "hg38")?)
}

/// The normal allele of `n` units of a pack.
fn normal(id: &str, n: usize) -> Vec<u8> {
    match id {
        "HD_HTT" => [b"CAG".repeat(n), b"CAACAGCCGCCA".to_vec(), b"CCG".repeat(7)].concat(),
        "FXS_FMR1" => [b"CGG".repeat(10), b"AGG".to_vec(), b"CGG".repeat(n - 11)].concat(),
        "FTDALS1_C9orf72" => b"GGCCCC".repeat(n),
        "CANVAS_RFC1" => b"AAAAG".repeat(n),
        "DM1_DMPK" => b"CAG".repeat(n),
        "FRDA_FXN" => b"GAA".repeat(n),
        "DM2_CNBP" => [b"CAGG".repeat(n), b"CAGA".repeat(9), b"CA".repeat(20)].concat(),
        _ => b"TAAAA".repeat(n),
    }
}

/// A read whose alignment stops `short_by` bases before the locus on one side, `tail` (read
/// outward) clipped from there on.
fn clipped(
    win: &SynthLongWindow,
    (name, tail): (&str, &[u8]),
    (left, short_by): (bool, usize),
) -> TestResult<RawReadRecord> {
    let kept = 1_600 - short_by;
    let clip = u32::try_from(tail.len())?;
    let (start, end) = (
        i64::try_from(win.locus.start0)?,
        i64::try_from(win.locus.end)?,
    );
    let off = i64::try_from(short_by)?;
    let (seq, pos0, ops) = if left {
        let flank = &win.left_flank[win.left_flank.len() - 1_600..][..kept];
        (
            [flank, tail].concat(),
            start - 1_600,
            vec![u32::try_from(kept)? << 4, (clip << 4) | 4],
        )
    } else {
        let flank = &win.right_flank[short_by..1_600];
        (
            [tail, flank].concat(),
            end + off,
            vec![(clip << 4) | 4, u32::try_from(kept)? << 4],
        )
    };
    Ok(RawReadRecord {
        qname: name.as_bytes().to_vec(),
        qual: vec![30; seq.len()],
        seq,
        pos0,
        end0: pos0 + i64::try_from(kept)?,
        mapq: 60,
        next_ref_id: -1,
        next_pos0: -1,
        rq: Some(0.999),
        lead_soft_clip: if left { 0 } else { clip },
        trail_soft_clip: if left { clip } else { 0 },
        cigar_ops: ops,
        ..RawReadRecord::default()
    })
}

/// Twelve reads over the normal allele of `n` units and one per `tails`, clipped `at`.
fn call(
    (id, n): (&str, usize),
    tails: &[Vec<u8>],
    at: (bool, usize),
    cfg: &GenotypeConfig,
) -> TestResult<LocusCall> {
    let allele = normal(id, n);
    let win = build_long_window(pack(id)?, &allele, 5)?;
    let mut reads = Vec::new();
    for i in 0..12 {
        let name = format!("s{i}");
        reads.push(make_spanning_long_read(
            name.as_bytes(),
            &win,
            &allele,
            None,
            (0.999, 35),
        ));
    }
    for (i, tail) in tails.iter().enumerate() {
        reads.push(clipped(&win, (&format!("c{i}"), tail), at)?);
    }
    Ok(genotype_locus(&win.locus, &win.ref_ctx, &reads, cfg, None))
}

fn cfg() -> GenotypeConfig {
    GenotypeConfig {
        tech: TechMode::HiFi,
        ..GenotypeConfig::default()
    }
}

/// Three reads of `bp` bases of `motif`, of slightly different length.
fn three(motif: &[u8], bp: usize) -> Vec<Vec<u8>> {
    let units = bp.div_ceil(motif.len());
    (0..3).map(|i| motif.repeat(units + 7 * i)).collect()
}

fn has(call: &LocusCall, flag: &str) -> bool {
    call.str_flags.iter().any(|f| f == flag)
}

fn show(call: &LocusCall) -> String {
    let sizes: Vec<u32> = call.alleles.iter().map(|a| a.repcn).collect();
    format!(
        "{sizes:?} {:?} {:?} GQ {} low {} censored {}",
        call.str_zyg, call.str_flags, call.gq, call.low_support, call.read_counts.censored_long
    )
}

const BANDED: [(&str, usize); 4] = [
    ("HD_HTT", 17),
    ("FTDALS1_C9orf72", 8),
    ("FXS_FMR1", 30),
    ("FRDA_FXN", 9),
];

/// Telomere, satellite or microsatellite clips (a translocation, a chimera) made these loci
/// `affected` with `PASS`, and `CLASS_UNRESOLVED` was missing where the pack has no classes.
#[test]
fn an_expansion_of_an_unknown_motif_is_no_finding() -> TestResult {
    for (id, n) in BANDED {
        for motif in [&b"TTAGGG"[..], b"CATTC", b"AC", b"TTTTA"] {
            for at in [(true, 0), (true, 3), (false, 0), (false, 3), (true, 10)] {
                let call = call((id, n), &three(motif, 1_200), at, &cfg())?;
                let what = format!("{id} {motif:?} {at:?}: {}", show(&call));
                if call.read_counts.censored_long == 0 {
                    // The flank beside the clip did not place the read: nothing is called.
                    assert_eq!(at.1, 10, "{what}");
                    continue;
                }
                assert_eq!(call.str_zyg.as_deref(), Some("inconclusive"), "{what}");
                assert!(has(&call, "CLASS_UNRESOLVED"), "{what}");
                assert!(call.low_support && call.gq <= 3, "{what}");
            }
        }
    }
    Ok(())
}

/// A microsatellite the pack lists beside the repeat it counts is foreign on its own (`CNBP`'s
/// `TG`), and no obstacle in front of the counted one.
#[test]
fn a_motif_the_pack_does_not_count_is_no_finding() -> TestResult {
    for at in [(true, 3), (false, 3)] {
        let call = call(("DM2_CNBP", 12), &three(b"CA", 1_200), at, &cfg())?;
        assert_eq!(
            call.str_zyg.as_deref(),
            Some("inconclusive"),
            "{at:?}: {}",
            show(&call)
        );
        assert!(call.low_support && has(&call, "CLASS_UNRESOLVED"));
    }
    let tails: Vec<Vec<u8>> = (three(b"CAGG", 1_200).into_iter())
        .map(|t| [t, b"CAGA".repeat(9), b"CA".repeat(20)].concat())
        .collect();
    let call = call(("DM2_CNBP", 12), &tails, (false, 3), &cfg())?;
    assert_eq!(call.str_zyg.as_deref(), Some("affected"), "{}", show(&call));
    assert!(!call.low_support);
    Ok(())
}

/// The normal allele in front of the foreign repeat does not make the repeat the pack's own.
#[test]
fn a_foreign_repeat_past_the_normal_allele_is_no_finding() -> TestResult {
    for (id, n) in BANDED {
        for bp in [160, 240, 600, 2_000] {
            let tails: Vec<Vec<u8>> = (three(b"TTAGGG", bp).iter())
                .map(|t| [normal(id, n), t.clone()].concat())
                .collect();
            let call = call((id, n), &tails, (true, 0), &cfg())?;
            let what = format!("{id} {bp} bp: {}", show(&call));
            // Reads not counted show the normal allele only; counted ones give no status.
            let counted = call.read_counts.censored_long >= 2;
            let want = if counted {
                "inconclusive"
            } else {
                "unaffected"
            };
            assert_eq!(call.str_zyg.as_deref(), Some(want), "{what}");
            assert!(call.low_support == counted, "{what}");
        }
    }
    Ok(())
}

/// Nor does a normal allele longer than the spanned one, whatever unit the repeat behind it has:
/// the size came from the whole tail, or from units of the foreign repeat.
#[test]
fn a_foreign_repeat_past_a_longer_normal_allele_is_no_finding() -> TestResult {
    for (id, n, long) in [
        ("FTDALS1_C9orf72", 8, 8),
        ("FTDALS1_C9orf72", 2, 15),
        ("DM1_DMPK", 5, 20),
        ("DM1_DMPK", 13, 30),
        ("HD_HTT", 17, 17),
        ("HD_HTT", 17, 26),
        ("HD_HTT", 17, 30),
        ("FXS_FMR1", 30, 30),
        ("FXS_FMR1", 20, 40),
    ] {
        for motif in [&b"AC"[..], b"AT", b"TTAGGG", b"CATTC"] {
            for (bp, left) in [(300, true), (900, true), (300, false), (900, false)] {
                let tails: Vec<Vec<u8>> = (three(motif, bp).into_iter())
                    .map(|t| {
                        if left {
                            [normal(id, long), t]
                        } else {
                            [t, normal(id, long)]
                        }
                    })
                    .map(|t| t.concat())
                    .collect();
                let call = call((id, n), &tails, (left, 0), &cfg())?;
                let what = format!("{id} {n}/{long} {motif:?} {bp} bp {left}: {}", show(&call));
                if call.read_counts.censored_long < 2 {
                    assert_eq!(call.str_zyg.as_deref(), Some("unaffected"), "{what}");
                    continue;
                }
                assert_eq!(call.str_zyg.as_deref(), Some("inconclusive"), "{what}");
                let flags = ["CLASS_UNRESOLVED", "SECOND_ALLELE_SUSPECT"];
                let flagged = flags.iter().any(|f| has(&call, f));
                assert!(call.low_support && flagged, "{what}");
            }
        }
    }
    Ok(())
}

/// Enough of the pack's repeat for the status stands, whatever follows it.
#[test]
fn an_expansion_with_a_foreign_repeat_behind_it_keeps_its_status() -> TestResult {
    for (id, n, long) in [
        ("DM1_DMPK", 5, 90),
        ("HD_HTT", 17, 60),
        ("FTDALS1_C9orf72", 8, 90),
        ("FXS_FMR1", 30, 260),
    ] {
        let motif = pack(id)?.motifs_ref_oriented[0].clone();
        let tails: Vec<Vec<u8>> = (0..3)
            .map(|i| [motif.repeat(long + i), b"TTAGGG".repeat(20)].concat())
            .collect();
        let call = call((id, n), &tails, (true, 0), &cfg())?;
        let what = format!("{id}: {}", show(&call));
        assert_eq!(call.str_zyg.as_deref(), Some("affected"), "{what}");
        assert!(!call.low_support, "{what}");
    }
    Ok(())
}

/// The pack's own motif counts, with foreign bases behind it or beside a foreign read. (FXN's
/// class is open without a spanning read, so its status is `inconclusive` anyway.)
#[test]
fn expansions_of_the_packs_motif_keep_their_call() -> TestResult {
    for (id, n) in BANDED {
        let motif = pack(id)?.motifs_ref_oriented[0].clone();
        let zyg = if id == "FRDA_FXN" {
            "inconclusive"
        } else {
            "affected"
        };
        let pure = three(&motif, 1_200);
        let behind: Vec<Vec<u8>> = (pure.iter())
            .map(|t| [t.clone(), b"TTAGGG".repeat(50)].concat())
            .collect();
        let mut beside = pure.clone();
        beside.extend(three(b"TTAGGG", 900).into_iter().take(1));
        for (kind, tails) in [("pure", pure), ("behind", behind), ("beside", beside)] {
            let call = call((id, n), &tails, (true, 3), &cfg())?;
            let what = format!("{id} {kind}: {}", show(&call));
            assert_eq!(call.str_zyg.as_deref(), Some(zyg), "{what}");
            assert!(!call.low_support, "{what}");
        }
    }
    Ok(())
}

/// Motifs only a pathogenic class of the pack holds are the pack's.
#[test]
fn expansions_of_a_class_motif_keep_their_call() -> TestResult {
    for (id, n, motif) in [
        ("CANVAS_RFC1", 11, &b"AAGGG"[..]),
        ("CANVAS_RFC1", 11, b"ACAGG"),
        ("FAME1_SAMD12", 21, b"TGAAA"),
        ("SCA31_BEAN1", 12, b"TGGAA"),
    ] {
        for at in [(true, 0), (false, 3)] {
            let call = call((id, n), &three(motif, 1_500), at, &cfg())?;
            let what = format!("{id} {motif:?}: {}", show(&call));
            assert!(call.read_counts.censored_long == 3, "{what}");
            assert!(!call.low_support, "{what}");
        }
    }
    Ok(())
}

/// Without a spanning read, and on a haploid X, the same.
#[test]
fn a_haploid_foreign_expansion_is_no_finding() -> TestResult {
    let male = GenotypeConfig {
        sex: Karyotype::Xy,
        ..cfg()
    };
    let foreign = call(("FXS_FMR1", 30), &three(b"TTAGGG", 1_200), (true, 0), &male)?;
    assert_eq!(foreign.str_zyg.as_deref(), Some("inconclusive"));
    assert!(foreign.low_support && has(&foreign, "CLASS_UNRESOLVED"));
    let own = call(("FXS_FMR1", 30), &three(b"CGG", 1_200), (true, 0), &male)?;
    assert_eq!(own.str_zyg.as_deref(), Some("affected"), "{}", show(&own));
    assert!(!own.low_support);
    Ok(())
}
