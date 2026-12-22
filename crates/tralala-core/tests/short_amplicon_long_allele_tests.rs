//! Fixed-end short reads (two-primer amplicon, `Cas9`) with an allele no read encloses (#38): its
//! templates are flanking partials or spanning pairs, and used to count for nothing, so 18/45 was
//! called 18/18 at `GQ` 99 with `FILTER=PASS`.
//!
//! Every template is synthetic: 60 bp of flank to each primer, 150 bp reads, the reference 20
//! units long.

use std::error::Error;

use tralala_core::catalog::{Karyotype, parse_trgt_catalog};
use tralala_core::genotype::{
    AssayMode, CalledAllele, GenotypeConfig, LocusCall, PcrMode, RawReadRecord, genotype_locus,
};
use tralala_core::rng::RngStream;
use tralala_core::vcf::write_vcf;

#[path = "short_common.rs"]
mod short_common;
use short_common::{SynthShortWindow, build_synth_window};

type TestResult = Result<(), Box<dyn Error>>;

const FLANK: usize = 60;
const REF_UNITS: usize = 20;
const READ: usize = 150;

/// The library: how its templates are read and how noisy they are.
#[derive(Clone, Copy)]
struct Lib {
    /// Flank to each primer, bp.
    flank: usize,
    paired: bool,
    /// Share of the templates a unit shorter (three quarters of them) or longer: `PCR` stutter.
    stutter: f64,
    /// Substitutions per base.
    err: f64,
    assay: AssayMode,
}

const SINGLE: Lib = Lib {
    flank: FLANK,
    paired: false,
    stutter: 0.08,
    err: 0.002,
    assay: AssayMode::Auto,
};
const PAIRED: Lib = Lib {
    paired: true,
    ..SINGLE
};
const CAS9: Lib = Lib {
    stutter: 0.0,
    assay: AssayMode::Cas9,
    ..SINGLE
};

/// The template of an allele of `units`, primer to primer (`flank` bp off the repeat).
fn template(win: &SynthShortWindow, units: usize, flank: usize) -> Vec<u8> {
    [
        &win.left_flank[win.left_flank.len() - flank..],
        &b"CAG".repeat(units),
        &win.right_flank[..flank],
    ]
    .concat()
}

/// A read of `seq` whose excess over `span` reference bases is soft-clipped, right end or left.
fn record(name: &str, seq: &[u8], (pos0, span): (usize, usize), flag: u16) -> RawReadRecord {
    let aligned = seq.len().min(span);
    let (m, s) = (aligned << 4, ((seq.len() - aligned) << 4) | 4);
    let mut ops = if flag & 0x10 == 0 {
        vec![m, s]
    } else {
        vec![s, m]
    };
    ops.retain(|o| o >> 4 > 0);
    let at = if flag & 0x10 == 0 {
        pos0
    } else {
        pos0 + span - aligned
    };
    let at = i64::try_from(at).unwrap_or(0);
    RawReadRecord {
        qname: name.as_bytes().to_vec(),
        seq: seq.to_vec(),
        qual: vec![36; seq.len()],
        ref_id: 0,
        pos0: at,
        end0: at + i64::try_from(aligned).unwrap_or(0),
        mapq: 60,
        flag,
        next_ref_id: if flag & 1 == 1 { 0 } else { -1 },
        next_pos0: if flag & 1 == 1 { at } else { -1 },
        cigar_ops: ops
            .into_iter()
            .map(|o| u32::try_from(o).unwrap_or(0))
            .collect(),
        ..RawReadRecord::default()
    }
}

fn sequenced(seq: &[u8], err: f64, rng: &mut RngStream) -> Vec<u8> {
    (seq.iter())
        .map(|&b| {
            if rng.unit_f64() < err {
                b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)]
            } else {
                b
            }
        })
        .collect()
}

/// `n` templates of an allele of `units` read by `lib`.
fn add_allele(
    reads: &mut Vec<RawReadRecord>,
    win: &SynthShortWindow,
    (units, n): (usize, usize),
    lib: Lib,
) {
    let mut rng = RngStream::new(7, &format!("AMP{units}"));
    let (start, span) = (
        win.left_flank.len() - lib.flank,
        2 * lib.flank + 3 * REF_UNITS,
    );
    for i in 0..n {
        let u = match rng.unit_f64() / lib.stutter.max(1e-9) {
            x if x < 0.75 => units - 1,
            x if x < 1.0 => units + 1,
            _ => units,
        };
        let t = template(win, u, lib.flank);
        let len = t.len().min(READ);
        let name = format!("t{units}_{i}");
        let r1 = sequenced(&t[..len], lib.err, &mut rng);
        if !lib.paired {
            reads.push(record(&name, &r1, (start, span), 0));
            continue;
        }
        let r2 = sequenced(&t[t.len() - len..], lib.err, &mut rng);
        let tlen = i32::try_from(span).unwrap_or(0);
        let mut mates = [
            record(&name, &r1, (start, span), 0x1 | 0x2 | 0x20 | 0x40),
            record(&name, &r2, (start, span), 0x1 | 0x2 | 0x10 | 0x80),
        ];
        (mates[0].tlen, mates[1].tlen) = (tlen, -tlen);
        (mates[0].next_pos0, mates[1].next_pos0) = (mates[1].pos0, mates[0].pos0);
        reads.extend(mates);
    }
}

fn window(chrom: &str) -> Result<SynthShortWindow, Box<dyn Error>> {
    let bed = format!("{chrom}\t2000\t2060\tID=AMP;MOTIFS=CAG;STRUC=(CAG)n\n");
    let locus = parse_trgt_catalog(&bed)?;
    build_synth_window(locus[0].clone(), &b"CAG".repeat(REF_UNITS), 909)
}

fn genotype(win: &SynthShortWindow, reads: &[RawReadRecord], assay: AssayMode) -> LocusCall {
    let cfg = GenotypeConfig {
        assay,
        pcr: PcrMode::Auto,
        ..GenotypeConfig::default()
    };
    genotype_locus(&win.locus, &win.ref_ctx, reads, &cfg, None)
}

/// The call of `alleles` (`(units, templates)`) read by `lib`.
fn call(alleles: &[(usize, usize)], lib: Lib) -> Result<LocusCall, Box<dyn Error>> {
    let win = window("chr4")?;
    let mut reads = Vec::new();
    for &a in alleles {
        add_allele(&mut reads, &win, a, lib);
    }
    Ok(genotype(&win, &reads, lib.assay))
}

/// `(units, open upper end)` of each called allele.
fn called(c: &LocusCall) -> Vec<(usize, bool)> {
    (c.alleles.iter())
        .map(|a| (a.repcn as usize, a.ci_hi == CalledAllele::OPEN_CI_HI))
        .collect()
}

/// The locus is called exactly `units`, confidently and without a flag.
#[track_caller]
fn assert_sized(c: &LocusCall, units: [usize; 2], what: &str) {
    assert_eq!(called(c), units.map(|u| (u, false)), "{what}");
    assert_eq!(c.lower_bound_bp, None, "{what}");
    assert!(c.str_flags.is_empty(), "{what}: {:?}", c.str_flags);
    assert!(c.gq >= 60, "{what}: GQ {}", c.gq);
}

/// The most units a 150 bp read, or either mate, can show behind 60 bp of flank.
const SHOWN: usize = (READ - FLANK).div_euclid(3);

/// 18 units sized, and a lower bound the reads support and the truth reaches.
#[track_caller]
fn assert_bounded(c: &LocusCall, what: &str) {
    assert_eq!(called(c), [(18, false), (SHOWN, true)], "{what}");
    let bp = u32::try_from(3 * SHOWN - 1).ok();
    assert_eq!(c.lower_bound_bp, bp, "{what}: FILTER=LowerBound");
    assert!(c.gq < 15, "{what}: GQ {}", c.gq);
}

const LIBS: [(&str, Lib); 3] = [("single", SINGLE), ("paired", PAIRED), ("cas9", CAS9)];

#[test]
fn an_allele_no_read_encloses_is_a_lower_bound() -> TestResult {
    for (name, lib) in LIBS {
        for long in [30, 36, 45, 60, 120] {
            let c = call(&[(18, 60), (long, 60)], lib)?;
            assert_bounded(&c, &format!("{name} 18/{long}"));
        }
        for long in [45, 120] {
            let c = call(&[(18, 96), (long, 24)], lib)?;
            assert_bounded(&c, &format!("{name} 18/{long}, a fifth of the templates"));
        }
        let c = call(&[(18, 8), (45, 8)], lib)?;
        assert_bounded(&c, &format!("{name} 18/45, 16 templates"));
        let c = call(&[(45, 120)], lib)?;
        assert_eq!(called(&c), [(SHOWN, true); 2], "{name} 45/45");
        assert!(c.lower_bound_bp.is_some() && c.gq < 15, "{name} 45/45");
    }
    Ok(())
}

/// #38, test 2: 30 enclosing reads at 20 units and 25 partials of at least 40.
#[test]
fn partials_of_forty_units_call_a_longer_allele() -> TestResult {
    let lib = Lib {
        flank: 30,
        stutter: 0.0,
        err: 0.0,
        ..SINGLE
    };
    let c = call(&[(20, 30), (45, 25)], lib)?;
    assert_eq!(called(&c), [(20, false), (40, true)]);
    Ok(())
}

#[test]
fn alleles_the_reads_enclose_stay_sized() -> TestResult {
    for (name, lib) in LIBS {
        for pair in [[18, 20], [18, 24], [18, 27], [18, 28]] {
            let c = call(&pair.map(|u| (u, 60)), lib)?;
            assert_sized(&c, pair, &format!("{name} {pair:?}"));
        }
        for hom in [20, 24, 28] {
            let c = call(&[(hom, 120)], lib)?;
            assert_sized(&c, [hom; 2], &format!("{name} {hom} hom"));
        }
        // One or two chimeric templates are no allele.
        for stray in [1, 2] {
            let c = call(&[(20, 120 - stray), (45, stray)], lib)?;
            assert_sized(&c, [20; 2], &format!("{name} {stray} stray"));
        }
    }
    Ok(())
}

/// Too few long templates to win a het (a tenth: a poorly amplified expansion, or chimeras) must
/// not pass as a clean homozygote.
#[test]
fn a_tenth_of_long_templates_is_no_clean_homozygote() -> TestResult {
    for (name, lib) in LIBS {
        for n in [6, 12] {
            let c = call(&[(18, 120 - n), (45, n)], lib)?;
            let flagged = c.str_flags.iter().any(|f| f == "LONGER_READS");
            assert!(flagged || c.lower_bound_bp.is_some(), "{name} {n}: {c:?}");
            assert!(c.gq < 15, "{name} {n}: GQ {}", c.gq);
        }
    }
    Ok(())
}

/// The 3' `k` bases of `r`, as sequenced.
fn tail(r: &RawReadRecord, k: usize) -> std::ops::Range<usize> {
    let n = r.seq.len();
    if r.flag & 0x10 == 0 { n - k..n } else { 0..k }
}

/// Partial reads of a homozygote (junk or trimmed 3' ends, truncated templates running into the
/// adapter) and its stutter do not make it a het.
#[test]
fn damaged_reads_of_a_homozygote_stay_a_homozygote() -> TestResult {
    const ADAPTER: &[u8] = b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCACATCACGATCTCGTATGCCGTCTTCTGCTTG";
    let win = window("chr4")?;
    for (name, base) in &LIBS[..2] {
        for units in [16_usize, 20, 24, 27] {
            let made = |lib: Lib| {
                let mut reads = Vec::new();
                add_allele(&mut reads, &win, (units, 120), lib);
                reads
            };
            let mut rng = RngStream::new(3, "TAIL");
            let mut junk = made(*base);
            for r in junk.iter_mut().step_by(3) {
                for i in tail(r, 20 + usize::try_from(rng.below(40))?) {
                    (r.seq[i], r.qual[i]) = (b"ACGT"[usize::try_from(rng.below(4))?], 2);
                }
            }
            let mut trimmed = made(*base);
            for r in trimmed.iter_mut().step_by(2) {
                let k = 10 + usize::try_from(rng.below(60))?;
                let gone = tail(r, k);
                r.seq.drain(gone.clone());
                r.qual.drain(gone);
                r.cigar_ops = vec![u32::try_from(r.seq.len() << 4)?];
                if r.flag & 0x10 == 0 {
                    r.end0 = r.pos0 + i64::try_from(r.seq.len())?;
                } else {
                    r.pos0 = r.end0 - i64::try_from(r.seq.len())?;
                }
            }
            let mut adapter = made(*base);
            for r in adapter.iter_mut().step_by(8) {
                let k = 25 + usize::try_from(rng.below(40))?;
                let at = tail(r, k);
                r.seq[at].copy_from_slice(&ADAPTER[..k]);
            }
            let stutter = made(Lib {
                stutter: 0.2,
                ..*base
            });
            let noisy = made(Lib { err: 0.02, ..*base });
            for (what, reads) in [
                ("junk ends", junk),
                ("trimmed", trimmed),
                ("adapter", adapter),
                ("stutter", stutter),
                ("errors", noisy),
            ] {
                let c = genotype(&win, &reads, base.assay);
                assert_sized(&c, [units; 2], &format!("{name} {units} {what}"));
            }
        }
    }
    Ok(())
}

#[test]
fn a_third_copy_no_read_encloses_is_a_lower_bound() -> TestResult {
    let win = window("chrX")?;
    let mut reads = Vec::new();
    for units in [18, 20, 45] {
        add_allele(&mut reads, &win, (units, 60), SINGLE);
    }
    let cfg = GenotypeConfig {
        sex: Karyotype::Xxx,
        ..GenotypeConfig::default()
    };
    let c = genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None);
    assert_eq!(called(&c), [(18, false), (20, false), (SHOWN, true)]);
    Ok(())
}

/// The `VCF` of `c`: its header and the `FILTER` of its row.
fn vcf(c: LocusCall) -> Result<(String, String), Box<dyn Error>> {
    let mut out = Vec::new();
    write_vcf(&mut out, "S", &[("chr4".to_owned(), 10_000)], &[c])?;
    let text = String::from_utf8(out)?;
    let at = text.find("\nchr4\t").ok_or("no row")?;
    let filter = text[at..].split('\t').nth(6).ok_or("no FILTER")?;
    Ok((text[..at].to_owned(), filter.to_owned()))
}

/// 18/45 read `PASS` at `GQ` 99; the flag's header line comes only with the flag.
#[test]
fn the_vcf_row_of_a_long_allele_does_not_pass() -> TestResult {
    let meta = "##tralala_str_flag=<ID=LONGER_READS,";
    let (head, filter) = vcf(call(&[(18, 60), (45, 60)], PAIRED)?)?;
    assert!(filter.split(';').any(|f| f == "LowerBound"), "{filter}");
    assert!(!head.contains(meta), "{head}");
    let (head, filter) = vcf(call(&[(18, 114), (45, 6)], PAIRED)?)?;
    assert!(filter.split(';').any(|f| f == "LowGQ"), "{filter}");
    assert!(head.contains(meta), "{head}");
    Ok(())
}
