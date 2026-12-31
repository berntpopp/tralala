//! A one-allele long-read call says when it may have missed a second allele: reads it leaves out
//! (`SECOND_ALLELE_SUSPECT`), a status that needs an unseen second copy (`SECOND_COPY_UNSEEN`)
//! and an empty haplotype (`HAPLOTYPE_MISSING`). Synthetic error-free reads.

use tralala_core::catalog::{LocusSpec, load_pack_json, parse_trgt_catalog};
use tralala_core::genotype::{
    AssayMode, GenotypeConfig, LocusCall, RawReadRecord, TechMode, genotype_locus,
};

use crate::long_common;
use long_common::*;

const SUSPECT: &str = "SECOND_ALLELE_SUSPECT";
const UNSEEN: &str = "SECOND_COPY_UNSEEN";
const MISSING: &str = "HAPLOTYPE_MISSING";

/// `(units, reads, HP)`.
type Reads = (usize, usize, Option<u8>);

fn pack(id: &str) -> TestResult<LocusSpec> {
    let path = format!("{}/../../packs/{id}/pack.json", env!("CARGO_MANIFEST_DIR"));
    Ok(load_pack_json(&std::fs::read_to_string(path)?, "hg38")?)
}

/// Reads over `spanning` alleles and reads ending in the repeat (`censored`), built by `allele`.
fn call_with(
    (locus, ref_units): (LocusSpec, usize),
    allele: impl Fn(usize) -> Vec<u8>,
    reads: (&[Reads], &[Reads]),
    cfg: &GenotypeConfig,
) -> TestResult<LocusCall> {
    call_with_snvs((locus, ref_units), |n, _| allele(n), reads, &[], cfg)
}

/// As [`call_with`], with the read's index as `allele`'s second argument; every second spanning
/// read carries an `SNV` at each of `snvs` bp before the repeat (they are on one haplotype).
fn call_with_snvs(
    (locus, ref_units): (LocusSpec, usize),
    allele: impl Fn(usize, usize) -> Vec<u8>,
    (spanning, censored): (&[Reads], &[Reads]),
    snvs: &[usize],
    cfg: &GenotypeConfig,
) -> TestResult<LocusCall> {
    let motif = locus.motifs_ref_oriented[0].clone();
    let win = build_long_window(locus, &allele(ref_units, 0), 5)?;
    let mut reads: Vec<RawReadRecord> = Vec::new();
    for &(units, n, hp) in spanning {
        for _ in 0..n {
            let name = format!("s{}", reads.len());
            let bases = allele(units, reads.len());
            let mut r = make_spanning_long_read(name.as_bytes(), &win, &bases, None, (0.999, 35));
            r.hp = hp;
            for &d in snvs.iter().filter(|_| reads.len() % 2 == 1) {
                // 1,200 bases of flank before the repeat.
                let base = &mut r.seq[1_200 - d];
                *base = if *base == b'A' { b'C' } else { b'A' };
            }
            reads.push(r);
        }
    }
    for &(units, n, hp) in censored {
        for _ in 0..n {
            let name = format!("c{}", reads.len());
            let mut r = censored_long_read(&win, &name, &motif.repeat(units))?;
            r.hp = hp;
            reads.push(r);
        }
    }
    Ok(genotype_locus(&win.locus, &win.ref_ctx, &reads, cfg, None))
}

fn cfg(tech: TechMode, assay: AssayMode) -> GenotypeConfig {
    GenotypeConfig {
        tech,
        assay,
        ..GenotypeConfig::default()
    }
}

fn hifi() -> GenotypeConfig {
    cfg(TechMode::HiFi, AssayMode::Wgs)
}

fn ont() -> GenotypeConfig {
    cfg(TechMode::Ont, AssayMode::Wgs)
}

fn htt_allele(n: usize) -> Vec<u8> {
    [b"CAG".repeat(n), b"CAACAGCCGCCA".to_vec(), b"CCG".repeat(7)].concat()
}

fn htt(spanning: &[Reads], cfg: &GenotypeConfig) -> TestResult<LocusCall> {
    let reads = (spanning, &[][..]);
    call_with((pack("HD_HTT")?, 19), htt_allele, reads, cfg)
}

/// A pack locus of one repeated motif.
fn plain(
    id: &str,
    ref_units: usize,
    reads: (&[Reads], &[Reads]),
    cfg: &GenotypeConfig,
) -> TestResult<LocusCall> {
    let locus = pack(id)?;
    let motif = locus.motifs_ref_oriented[0].clone();
    call_with((locus, ref_units), |n| motif.repeat(n), reads, cfg)
}

fn sizes(call: &LocusCall) -> Vec<u32> {
    call.alleles.iter().map(|a| a.repcn).collect()
}

fn has(call: &LocusCall, flag: &str) -> bool {
    call.str_flags.iter().any(|f| f == flag)
}

fn no_new_flag(call: &LocusCall) -> bool {
    ![SUSPECT, UNSEEN, MISSING].iter().any(|f| has(call, f))
}

/// The status and the flags a clean call must keep: no new flag, not low support.
fn assert_plain(call: &LocusCall, zyg: &str) {
    assert!(no_new_flag(call), "{:?}", call.str_flags);
    assert_eq!(call.str_zyg.as_deref(), Some(zyg));
    assert!(!call.low_support);
}

/// Asserts the size of the call stands, but no clinical status: flagged as a single-read allele is.
fn assert_unclassified(call: &LocusCall, units: &[u32], flag: &str) {
    assert_eq!(sizes(call), units);
    assert!(has(call, flag), "{:?}", call.str_flags);
    assert_eq!(call.str_zyg.as_deref(), Some("inconclusive"));
    assert!(call.low_support && call.gq <= 3, "GQ {}", call.gq);
}

/// An untagged 17/45 het with two reads of the 45 was `PASS` 17/17 `unaffected`.
#[test]
fn two_untagged_reads_of_a_pathogenic_allele_leave_no_status() -> TestResult {
    for n in [8, 12, 20, 28] {
        let call = htt(&[(17, n, None), (45, 2, None)], &hifi())?;
        assert_unclassified(&call, &[17, 17], SUSPECT);
    }
    Ok(())
}

/// With each length on its own haplotype the two reads are an allele: 17/45, thin.
#[test]
fn two_reads_alone_on_their_haplotype_are_an_allele() -> TestResult {
    let call = htt(&[(17, 8, Some(1)), (45, 2, Some(2))], &hifi())?;
    assert_unclassified(&call, &[17, 45], "SINGLE_READ_ALLELE");
    // One read of the 45 tagged like the 17s: no longer haplotype against haplotype.
    let mixed = [(17, 8, Some(1)), (45, 1, Some(2)), (45, 1, Some(1))];
    assert_unclassified(&htt(&mixed, &hifi())?, &[17, 17], SUSPECT);
    Ok(())
}

/// The step from a dropped to a called allele stays, with a flag on its lower side.
#[test]
fn a_flag_stands_beside_the_minority_step() -> TestResult {
    let two = htt(&[(17, 8, None), (45, 2, None)], &hifi())?;
    assert_unclassified(&two, &[17, 17], SUSPECT);
    let three = htt(&[(17, 8, None), (45, 3, None)], &hifi())?;
    assert_eq!(sizes(&three), [17, 45]);
    assert_plain(&three, "affected");
    Ok(())
}

/// One read of ten may be all a het shows, one of twenty is a chimera; two of 60 or 500 as well.
#[test]
fn stray_reads_of_deep_samples_change_nothing() -> TestResult {
    let thin = htt(&[(17, 9, None), (45, 1, None)], &hifi())?;
    assert_unclassified(&thin, &[17, 17], SUSPECT);
    for (n, stray) in [(19, 1), (58, 2), (300, 2)] {
        let call = htt(&[(17, n, None), (45, stray, None)], &hifi())?;
        assert_eq!(sizes(&call), [17, 17], "{n}+{stray}");
        assert_plain(&call, "unaffected");
    }
    Ok(())
}

/// Stutter (a few units off the allele) and a second normal allele leave the status alone.
#[test]
fn near_or_harmless_minorities_keep_their_status() -> TestResult {
    let stutter = htt(&[(17, 18, None), (20, 2, None)], &hifi())?;
    assert_eq!(sizes(&stutter), [17, 17]);
    assert_plain(&stutter, "unaffected");
    // 17 and 24 are both normal: flagged, and still unaffected at the same GQ.
    let (clean, normal) = (
        htt(&[(17, 18, None)], &hifi())?,
        htt(&[(17, 18, None), (24, 2, None)], &hifi())?,
    );
    assert!(has(&normal, SUSPECT) && !normal.low_support);
    assert_eq!(normal.str_zyg.as_deref(), Some("unaffected"));
    assert_eq!(normal.gq, clean.gq);
    Ok(())
}

/// Clean homs and hets, tagged or not, at usual depths.
#[test]
fn clean_calls_carry_no_flag() -> TestResult {
    for c in [hifi(), ont()] {
        for n in [5, 10, 15] {
            for (h1, h2) in [(None, None), (Some(1), Some(2))] {
                assert_plain(&htt(&[(17, n, h1), (17, n, h2)], &c)?, "unaffected");
                assert_plain(&htt(&[(17, n, h1), (22, n, h2)], &c)?, "unaffected");
                assert_plain(&htt(&[(17, n, h1), (45, n, h2)], &c)?, "affected");
            }
        }
    }
    Ok(())
}

/// `C9orf72`: 16 reads of 2 units and three that end 900 units in were `PASS` 2/2 `unaffected`,
/// one spanning read fewer `affected`.
#[test]
fn censored_reads_under_the_calling_share_leave_no_status() -> TestResult {
    let c9 = |span, cens| {
        let reads: (&[Reads], &[Reads]) = (&[(2, span, None)], &[(900, cens, None)]);
        plain("FTDALS1_C9orf72", 3, reads, &ont())
    };
    assert_eq!(c9(15, 3)?.str_zyg.as_deref(), Some("affected"));
    assert_unclassified(&c9(16, 3)?, &[2, 2], SUSPECT);
    assert_unclassified(&c9(26, 5)?, &[2, 2], SUSPECT);
    assert_unclassified(&c9(8, 1)?, &[2, 2], SUSPECT);
    assert_plain(&c9(24, 1)?, "unaffected");
    Ok(())
}

/// Stray reads at one end of the lengths do not hide those at the other.
#[test]
fn both_ends_of_the_lengths_are_looked_at() -> TestResult {
    let reads: (&[Reads], &[Reads]) = (&[(14, 2, None), (24, 16, None)], &[(900, 3, None)]);
    let call = plain("FTDALS1_C9orf72", 3, reads, &ont())?;
    assert!(
        has(&call, SUSPECT),
        "{:?} {:?}",
        sizes(&call),
        call.str_flags
    );
    assert_eq!(call.str_zyg.as_deref(), Some("inconclusive"));
    let call = htt(&[(11, 2, None), (17, 16, None), (45, 2, None)], &hifi())?;
    assert_unclassified(&call, &[17, 17], SUSPECT);
    Ok(())
}

/// A locus without clinical bands is flagged; its call and `GQ` stand.
#[test]
fn a_locus_without_bands_is_only_flagged() -> TestResult {
    let bed = "chr1\t3000\t3060\tID=T;MOTIFS=CTTT;STRUC=(CTTT)n\n";
    let call = |spanning: &[Reads]| -> TestResult<LocusCall> {
        let locus = parse_trgt_catalog(bed)?.remove(0);
        let allele = |n| b"CTTT".repeat(n);
        call_with((locus, 15), allele, (spanning, &[]), &hifi())
    };
    let (clean, stray) = (
        call(&[(15, 10, None)])?,
        call(&[(15, 10, None), (28, 2, None)])?,
    );
    assert_eq!(sizes(&stray), [15, 15]);
    assert!(has(&stray, SUSPECT) && !stray.low_support && stray.str_zyg.is_none());
    assert_eq!(stray.gq, clean.gq);
    assert!(no_new_flag(&clean));
    Ok(())
}

/// Reads that only end in the repeat cannot show that both copies are expanded, unless they are
/// many or tagged to both haplotypes.
#[test]
fn a_biallelic_status_needs_both_copies_seen() -> TestResult {
    let cstb = |cens: &[Reads]| plain("EPM1_CSTB", 3, (&[], cens), &ont());
    for n in [1, 4, 6] {
        let call = cstb(&[(100, n, None)])?;
        assert_eq!(call.str_zyg.as_deref(), Some("inconclusive"), "{n}");
        assert!(has(&call, UNSEEN), "{n}: {:?}", call.str_flags);
    }
    assert_plain(&cstb(&[(100, 8, None)])?, "affected");
    assert_plain(&cstb(&[(100, 2, Some(1)), (100, 2, Some(2))])?, "affected");
    // A dominant disease needs one copy.
    let c9 = plain("FTDALS1_C9orf72", 3, (&[], &[(900, 4, None)]), &ont())?;
    assert_plain(&c9, "affected");
    Ok(())
}

/// `unaffected` needs both copies too, of a dominant disease as well: four reads of a 20/45 het's
/// normal copy were `PASS` 20/20 `unaffected`.
#[test]
fn few_reads_do_not_show_both_copies_unaffected() -> TestResult {
    let normal = |r: &[Reads]| htt(r, &hifi());
    for n in [4, 5, 6] {
        let call = normal(&[(20, n, None)])?;
        assert_eq!(sizes(&call), [20, 20]);
        assert_eq!(call.str_zyg.as_deref(), Some("inconclusive"), "{n}");
        assert!(has(&call, UNSEEN), "{n}: {:?}", call.str_flags);
    }
    assert_plain(&normal(&[(20, 7, None)])?, "unaffected");
    assert_plain(
        &normal(&[(20, 2, Some(1)), (20, 2, Some(2))])?,
        "unaffected",
    );
    Ok(())
}

/// 25 enriched reads of one haplotype: the call stands, the empty haplotype is flagged and leaves
/// no status.
#[test]
fn an_empty_haplotype_is_flagged() -> TestResult {
    let cas9 = cfg(TechMode::HiFi, AssayMode::Cas9);
    for (c, n) in [(cas9, 25), (hifi(), 30)] {
        let call = htt(&[(17, n, Some(1))], &c)?;
        assert!(has(&call, MISSING), "{:?}", call.str_flags);
        assert_eq!(call.str_zyg.as_deref(), Some("inconclusive"));
        assert!(!call.low_support);
        assert_plain(&htt(&[(17, n, None)], &c)?, "unaffected");
    }
    Ok(())
}

/// Flank `SNV`s that phase a clean hom say nothing against its one length: it keeps the `GQ` of
/// the same reads without them. Exactly two linked `SNV`s put the two-cluster gain at the
/// threshold (17/17 at 8 reads was `GQ` 3).
#[test]
fn flank_snvs_leave_a_clean_hom_its_gq() -> TestResult {
    let hom = |n: usize, snvs: &[usize], c: &GenotypeConfig| {
        let reads: (&[Reads], &[Reads]) = (&[(17, n, None)], &[]);
        call_with_snvs((pack("HD_HTT")?, 19), |u, _| htt_allele(u), reads, snvs, c)
    };
    for c in [hifi(), ont()] {
        for n in [8, 9, 10, 12, 16] {
            let plain = hom(n, &[], &c)?;
            assert!(plain.gq >= 10, "{n} reads: GQ {}", plain.gq);
            for snvs in [&[111_usize][..], &[111, 233], &[111, 233, 377]] {
                let call = hom(n, snvs, &c)?;
                assert_eq!(sizes(&call), [17, 17]);
                assert_eq!(call.gq, plain.gq, "{n} reads, {} SNVs", snvs.len());
                assert_plain(&call, "unaffected");
            }
        }
    }
    Ok(())
}

/// Nor do a few read errors in a long tract: 300 units each, one base lost in some reads.
#[test]
fn flank_snvs_leave_a_noisy_long_hom_its_gq() -> TestResult {
    let tract = |units: usize, i: usize| {
        let mut t = b"GAA".repeat(units);
        if units > 9 && i.is_multiple_of(3) {
            t.remove(100 + 37 * i);
        }
        t
    };
    for n in [6, 8, 10, 12] {
        let gq = |snvs: &[usize]| -> TestResult<u32> {
            let reads: (&[Reads], &[Reads]) = (&[(300, n, None)], &[]);
            let call = call_with_snvs((pack("FRDA_FXN")?, 6), tract, reads, snvs, &hifi())?;
            assert_eq!(sizes(&call), [300, 300]);
            Ok(call.gq)
        };
        let plain = gq(&[])?;
        for snvs in [&[111_usize, 233][..], &[111, 233, 377]] {
            assert_eq!(gq(snvs)?, plain, "{n} reads, {} SNVs", snvs.len());
        }
    }
    Ok(())
}

/// Reads tagged to one haplotype only show one copy, however many they are.
#[test]
fn a_biallelic_status_does_not_rest_on_one_haplotype() -> TestResult {
    let fxn = |reads: &[Reads]| plain("FRDA_FXN", 6, (reads, &[]), &hifi());
    for n in [5, 7, 8, 10, 12, 20, 40] {
        let call = fxn(&[(300, n, Some(2))])?;
        assert_eq!(sizes(&call), [300, 300]);
        assert_eq!(call.str_zyg.as_deref(), Some("inconclusive"), "{n}");
        assert!(has(&call, UNSEEN), "{n}: {:?}", call.str_flags);
    }
    // One stray tag among many is no second copy; two haplotypes and no tags are as before.
    let stray = fxn(&[(300, 24, Some(2)), (300, 1, Some(1))])?;
    assert_eq!(stray.str_zyg.as_deref(), Some("inconclusive"));
    assert_plain(&fxn(&[(300, 5, Some(2)), (300, 5, Some(1))])?, "affected");
    assert_plain(&fxn(&[(300, 10, None)])?, "affected");
    Ok(())
}

/// Six reads that flank `SNV`s part three to three come from both copies.
#[test]
fn flank_snvs_show_both_copies() -> TestResult {
    let fxn = |n: usize, snvs: &[usize]| {
        let locus = (pack("FRDA_FXN")?, 6);
        let reads: (&[Reads], &[Reads]) = (&[(300, n, None)], &[]);
        call_with_snvs(locus, |n, _| b"GAA".repeat(n), reads, snvs, &hifi())
    };
    assert_plain(&fxn(6, &[111, 233, 377])?, "affected");
    assert!(has(&fxn(6, &[])?, UNSEEN));
    Ok(())
}

/// Three of 503 reads, alone on their haplotype, are under the 1 % support floor: the allele
/// stands, the status does not.
#[test]
fn a_haplotagged_allele_under_the_support_floor_is_low_support() -> TestResult {
    for (n, k) in [(500, 3), (300, 3)] {
        let call = htt(&[(17, n, Some(2)), (45, k, Some(1))], &hifi())?;
        assert_unclassified(&call, &[17, 45], "SINGLE_READ_ALLELE");
    }
    // At the floor (3 of 60, at least 2 reads) it is an allele like any other.
    let call = htt(&[(17, 57, Some(2)), (45, 3, Some(1))], &hifi())?;
    assert_eq!(sizes(&call), [17, 45]);
    assert_plain(&call, "affected");
    Ok(())
}

/// A second allele of two reads two to four units away, which the phaser tells from noise and
/// the support rule drops, is flagged and does not leave the other's status alone.
#[test]
fn a_refused_near_second_allele_is_flagged_and_not_classified() -> TestResult {
    for (a, b, n) in [
        (35, 37, 8),
        (36, 40, 8),
        (34, 38, 8),
        (35, 39, 10),
        (38, 42, 8),
    ] {
        let c = htt(&[(a, n, None), (b, 2, None)], &hifi())?;
        let both = htt(&[(a, n, None), (b, n, None)], &hifi())?;
        let case = format!("{a}x{n} {b}x2: {:?} {:?} {}", c.str_flags, c.str_zyg, c.gq);
        assert!(has(&c, SUSPECT), "{case}");
        let same = c.str_zyg == both.str_zyg;
        assert!(
            same || c.str_zyg.as_deref() == Some("inconclusive"),
            "{case}"
        );
    }
    // One unit off is noise.
    let c = htt(&[(20, 10, None), (21, 2, None)], &hifi())?;
    assert!(!has(&c, SUSPECT), "{:?}", c.str_flags);
    Ok(())
}

/// Half the reads carry another allele without a readable repeat: the tract deleted with its
/// flank edges, or interrupted by 60 other bases. The other allele is no confident homozygote.
#[test]
fn reads_across_the_locus_without_its_repeat_are_flagged() -> TestResult {
    const UNREAD: &str = "READS_WITHOUT_REPEAT";
    let cag = |n: usize| b"CAG".repeat(n);
    let win = build_long_window(pack("HD_HTT")?, &cag(20), 5)?;
    let inserted = [&cag(10)[..], &win.left_flank[300..360], &cag(10)].concat();
    let call = |other: &dyn Fn(&mut RawReadRecord), bases: &[u8], n: usize| {
        let reads: Vec<RawReadRecord> = (0..30)
            .map(|i| {
                let alt = i < n;
                let rep = if alt { bases.to_vec() } else { cag(20) };
                let name = format!("r{i}");
                let mut r = make_spanning_long_read(name.as_bytes(), &win, &rep, None, (0.999, 35));
                if alt {
                    other(&mut r);
                }
                r
            })
            .collect();
        genotype_locus(&win.locus, &win.ref_ctx, &reads, &hifi(), None)
    };
    let delete = |r: &mut RawReadRecord| {
        r.seq.drain(1_170..1_280);
        r.qual.drain(1_170..1_280);
        r.cigar_ops = vec![1_170 << 4, 110 << 4 | 2, 1_180 << 4];
    };
    for (c, what) in [
        (call(&delete, &cag(20), 15), "deleted"),
        (call(&|_| (), &inserted, 15), "inserted"),
    ] {
        assert!(
            has(&c, UNREAD) && c.gq < 10,
            "{what}: {:?} {}",
            c.str_flags,
            c.gq
        );
        assert_eq!(c.str_zyg.as_deref(), Some("inconclusive"), "{what}");
    }
    // A few such reads are chimeras.
    let c = call(&delete, &cag(20), 3);
    assert!(!has(&c, UNREAD) && c.gq >= 10, "{:?} {}", c.str_flags, c.gq);
    Ok(())
}
