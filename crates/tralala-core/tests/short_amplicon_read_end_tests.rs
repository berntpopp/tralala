//! Fixed-end short reads whose end falls near the far junction (#38): which lengths a tail can
//! still show there. A read a few bases past the tract encloses the shorter stutter products and
//! only partly the longer ones; a read that ends inside the fixed units after an interruption has
//! not seen all of its allele; a read that runs into the adapter saw all of it.
//!
//! Every template is synthetic: single-end or paired 150 bp reads from a primer in random flank.

use std::error::Error;

use tralala_core::catalog::{LocusSpec, load_pack_json, parse_trgt_catalog};
use tralala_core::genotype::{
    AssayMode, CalledAllele, GenotypeConfig, LocusCall, LocusRefContext, RawReadRecord,
    genotype_locus,
};

#[path = "short_common.rs"]
mod short_common;
use short_common::{SynthShortWindow, build_synth_window};

type TestResult = Result<(), Box<dyn Error>>;

const READ: usize = 150;
const ADAPTER: &[u8] =
    b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCACATCACGATCTCGTATGCCGTCTTCTGCTTGAAAAAAAAAA";
const FORWARD: u16 = 0x1 | 0x2 | 0x20 | 0x40;
const REVERSE: u16 = 0x1 | 0x2 | 0x10 | 0x80;

fn window(units: usize) -> Result<SynthShortWindow, Box<dyn Error>> {
    let locus = parse_trgt_catalog("chr4\t2000\t2060\tID=AMP;MOTIFS=CAG;STRUC=(CAG)n\n")?;
    build_synth_window(locus[0].clone(), &b"CAG".repeat(units), 909)
}

/// Reads of the template `left[-flanks.0..] + allele + right[..flanks.1]`, one per flag (forward
/// from its start, reverse from its end), running on into the adapter past a short template.
fn reads(
    win: &SynthShortWindow,
    (name, allele, flanks): (&str, &[u8], (usize, usize)),
    flags: &[u16],
) -> Vec<RawReadRecord> {
    let from = win.left_flank.len() - flanks.0;
    let template = [
        &win.left_flank[from..],
        allele,
        &win.right_flank[..flanks.1],
    ]
    .concat();
    let n = template.len().min(READ);
    let ref_bp = usize::try_from(win.locus.end - win.locus.start0).unwrap_or(0);
    let span = flanks.0 + ref_bp + flanks.1;
    let m = n.min(span);
    let clip = u32::try_from(READ.min(ADAPTER.len() + n) - m).unwrap_or(0);
    let ops = |x: usize| u32::try_from(x << 4).unwrap_or(0);
    let read = |&flag: &u16| {
        let rev = flag & 0x10 != 0;
        let mut seq = if rev {
            revcomp(&template[template.len() - n..])
        } else {
            template[..n].to_vec()
        };
        seq.extend_from_slice(&ADAPTER[..ADAPTER.len().min(READ - n)]);
        let (seq, start) = if rev {
            (revcomp(&seq), from + span - m)
        } else {
            (seq, from)
        };
        let mut cigar_ops = vec![ops(m)];
        if clip > 0 {
            cigar_ops.insert(usize::from(!rev), (clip << 4) | 4);
        }
        let pos0 = i64::try_from(start).unwrap_or(0);
        let tlen = i32::try_from(span).unwrap_or(0);
        RawReadRecord {
            qname: name.as_bytes().to_vec(),
            qual: vec![36; seq.len()],
            seq,
            ref_id: 0,
            pos0,
            end0: pos0 + i64::try_from(m).unwrap_or(0),
            mapq: 60,
            flag,
            next_ref_id: if flag & 1 == 1 { 0 } else { -1 },
            tlen: if flag & 1 == 0 {
                0
            } else if rev {
                -tlen
            } else {
                tlen
            },
            lead_soft_clip: if rev { clip } else { 0 },
            trail_soft_clip: if rev { 0 } else { clip },
            cigar_ops,
            ..RawReadRecord::default()
        }
    };
    flags.iter().map(read).collect()
}

fn revcomp(s: &[u8]) -> Vec<u8> {
    (s.iter().rev())
        .map(|b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        })
        .collect()
}

fn genotype(win: &SynthShortWindow, reads: &[RawReadRecord]) -> LocusCall {
    genotype_locus(
        &win.locus,
        &win.ref_ctx,
        reads,
        &GenotypeConfig::default(),
        None,
    )
}

/// Single-end reads that end `past` bp after a tract of `long` units, `(units, reads)` each.
fn read_edge(
    win: &SynthShortWindow,
    (long, past): (usize, usize),
    products: &[(usize, usize)],
) -> LocusCall {
    let flanks = (READ - 3 * long - past, 60);
    let one = |(units, i): (usize, usize)| {
        let allele = b"CAG".repeat(units);
        reads(win, (&format!("r{units}_{i}"), &allele, flanks), &[0])
    };
    let all: Vec<RawReadRecord> = (products.iter())
        .flat_map(|&(units, n)| (0..n).map(move |i| (units, i)))
        .flat_map(one)
        .collect();
    genotype(win, &all)
}

fn units(c: &LocusCall) -> Vec<u32> {
    c.alleles.iter().map(|a| a.repcn).collect()
}

/// `PCR` stutter of a homozygote: the products a unit shorter are enclosed, those a unit longer
/// end inside the far flank. The tails were scored without stutter, so 3 to 5 % of them made
/// 19/19 a 19/20 at `GQ` 99.
#[test]
fn a_few_percent_of_longer_stutter_tails_make_no_het() -> TestResult {
    let win = window(19)?;
    for past in 0..=12 {
        for (n, plus) in [(100, 2), (100, 3), (100, 5), (1_000, 40), (1_000, 50)] {
            let products = [(19, n - 4 * plus), (18, 3 * plus), (20, plus)];
            let c = read_edge(&win, (19, past), &products);
            assert_eq!(units(&c), [19, 19], "{plus}/{n} at +{past}: {c:?}");
        }
    }
    Ok(())
}

#[test]
fn a_het_a_unit_apart_is_found_at_the_read_edge() -> TestResult {
    let win = window(19)?;
    for past in 6..=12 {
        for (short, long) in [(50, 50), (70, 30), (500, 500)] {
            let c = read_edge(&win, (19, past), &[(19, short), (20, long)]);
            assert_eq!(units(&c), [19, 20], "{short}+{long} at +{past}");
            assert!(c.gq >= 15, "{short}+{long} at +{past}: GQ {}", c.gq);
        }
    }
    Ok(())
}

/// The general model holds the `GQ` of a het a unit apart on three reads at the `PASS` floor, and
/// the amplicon model called it at `GQ` 99. Tails that show their end are reads of it as well.
#[test]
fn a_thin_het_a_unit_apart_keeps_the_short_read_cap() -> TestResult {
    let win = window(19)?;
    let thin = |c: &LocusCall| c.str_flags.iter().any(|f| f == "THIN_PM1");
    let c = read_edge(&win, (19, 40), &[(19, 7), (20, 3)]);
    assert_eq!(units(&c), [19, 20]);
    assert!(thin(&c) && c.gq <= 15, "GQ {} {:?}", c.gq, c.str_flags);
    for past in [10, 40] {
        let c = read_edge(&win, (19, past), &[(19, 50), (20, 50)]);
        assert_eq!(units(&c), [19, 20]);
        assert!(
            !thin(&c) && c.gq > 60,
            "+{past}: GQ {} {:?}",
            c.gq,
            c.str_flags
        );
    }
    Ok(())
}

fn pack(id: &str) -> Result<LocusSpec, Box<dyn Error>> {
    let root = concat!(env!("CARGO_MANIFEST_DIR"), "/../../packs");
    let json = std::fs::read_to_string(format!("{root}/{id}/pack.json"))?;
    Ok(load_pack_json(&json, "hg38")?)
}

/// Reads that 60 units fill to the end, 5 % of the reads of a 17-unit homozygote:
/// the call stays 17/17, but an expansion may hide there, so it is not `unaffected`.
#[test]
fn reads_past_a_normal_homozygote_withdraw_its_clean_status() -> TestResult {
    let win = build_synth_window(pack("SCA6_CACNA1A")?, &b"CTG".repeat(13), 78)?;
    let made = |n: usize| {
        let mut all = Vec::new();
        for i in 0..100 {
            let units = if i < n { 60 } else { 17 };
            let allele = b"CTG".repeat(units);
            all.extend(reads(&win, (&format!("t{i}"), &allele, (60, 60)), &[0]));
        }
        genotype(&win, &all)
    };
    let clean = made(0);
    assert_eq!(units(&clean), [17, 17]);
    assert_eq!(clean.str_zyg.as_deref(), Some("unaffected"));
    let c = made(5);
    assert_eq!(units(&c), [17, 17]);
    assert!(c.str_flags.iter().any(|f| f == "LONGER_READS"), "{c:?}");
    assert_eq!(c.str_zyg.as_deref(), Some("inconclusive"));
    Ok(())
}

/// Three stray reads that enclose 28 units beside 57 that fill the read with repeat (30 units)
/// do not size the long allele (`amplicon.sized_min_share`).
#[test]
fn a_few_stray_reads_do_not_size_a_long_allele() -> TestResult {
    let win = window(20)?;
    let mut all = Vec::new();
    for (units, n) in [(18, 60), (45, 57), (28, 3)] {
        for i in 0..n {
            let allele = b"CAG".repeat(units);
            all.extend(reads(
                &win,
                (&format!("s{units}_{i}"), &allele, (60, 60)),
                &[0],
            ));
        }
    }
    let c = genotype(&win, &all);
    assert_eq!(units(&c), [18, 30]);
    assert_eq!(c.alleles[1].ci_hi, CalledAllele::OPEN_CI_HI);
    assert_eq!(c.lower_bound_bp, Some(89));
    Ok(())
}

/// `SCA3`: 8 variable `CTG`, then 6 fixed units after an interruption. A read that ends with the
/// tract of a 14-unit allele shows 14 pure units of a 74-unit one, with the 6 fixed ones still
/// to come: at least 20, not a second copy of 14.
#[test]
fn a_pure_tail_is_owed_the_fixed_units_past_the_interruption() -> TestResult {
    let after = b"TTGCTGCTTTTGCTGCTG";
    let allele = |pure: usize| [b"CTG".repeat(pure).as_slice(), after].concat();
    let win = build_synth_window(pack("SCA3_ATXN3")?, &allele(8), 77)?;
    let made = |alleles: &[usize], past: usize| {
        let flanks = (READ - 42 - past, 60);
        let mut all = Vec::new();
        for (a, &pure) in alleles.iter().enumerate() {
            for i in 0..50 {
                let name = format!("a{a}_{i}");
                all.extend(reads(&win, (&name, &allele(pure), flanks), &[0]));
            }
        }
        genotype(&win, &all)
    };
    for past in 0..=6 {
        let c = made(&[8, 68], past);
        assert_eq!(c.alleles[0].repcn, 14, "+{past}: {c:?}");
        assert!(c.alleles[1].repcn >= 20, "+{past}: {:?}", units(&c));
        assert_eq!(c.alleles[1].ci_hi, CalledAllele::OPEN_CI_HI, "+{past}");
        assert!(c.lower_bound_bp.is_some() && c.gq < 15, "+{past}");
        assert!(
            !c.low_support,
            "+{past}: 50 of 100 reads are the long allele's"
        );
        let c = made(&[8, 8], past);
        assert_eq!(units(&c), [14, 14], "+{past}");
        assert_eq!(c.lower_bound_bp, None, "+{past}");
        assert!(!c.str_flags.iter().any(|f| f == "LONGER_READS"), "+{past}");
    }
    Ok(())
}

/// `HD_HTT` counts only its `CAG` run: a mate through 26 of them that ends inside the `CCG` run
/// behind shows 26, not the 78 bp that a 17-unit allele (84 bp) would hold.
#[test]
fn a_pair_past_the_counted_repeat_shows_its_count() -> TestResult {
    let allele = |n: usize| {
        let after = b"CAACAGCCGCCACCGCCGCCGCCGCCGCCGCCG";
        [b"CAG".repeat(n).as_slice(), after].concat()
    };
    let win = build_synth_window(pack("HD_HTT")?, &allele(19), 79)?;
    for pair in [[17_u32, 17], [17, 26], [17, 27]] {
        let mut all = Vec::new();
        for (a, &u) in pair.iter().enumerate() {
            for i in 0..50 {
                let (name, seq) = (format!("a{a}_{i}"), allele(u as usize));
                all.extend(reads(&win, (&name, &seq, (40, 40)), &[FORWARD, REVERSE]));
            }
        }
        let c = genotype(&win, &all);
        assert_eq!(units(&c), pair, "{c:?}");
        assert!(c.gq >= 60 && c.lower_bound_bp.is_none(), "{c:?}");
        assert!(!c.low_support, "{c:?}");
    }
    Ok(())
}

/// One wrong base, the fifth of the adapter, in every fifth read.
fn misread_adapters(reads: &mut [RawReadRecord]) {
    for r in reads.iter_mut().step_by(5) {
        let (lead, trail) = (r.lead_soft_clip as usize, r.trail_soft_clip as usize);
        let i = match (lead, trail) {
            (5.., _) => lead - 5,
            (_, 5..) => r.seq.len() - trail + 4,
            _ => continue,
        };
        r.seq[i] = if r.seq[i] == b'A' { b'C' } else { b'A' };
    }
}

/// Reads of templates shorter than the read run on into the adapter: cut there, they enclose the
/// tract like the reads of a trimmed library. A sequencing error in the adapter changes nothing,
/// nor does an adapter that only just begins.
#[test]
fn reads_that_run_into_the_adapter_enclose_the_tract() -> TestResult {
    let win = window(20)?;
    for flags in [&[0_u16][..], &[FORWARD, REVERSE]] {
        for flanks in [(25, 30), (40, 40), (43, 43)] {
            for pair in [[18_u32, 18], [20, 20], [18, 20], [20, 21]] {
                let mut all = Vec::new();
                for (a, &u) in pair.iter().enumerate() {
                    for i in 0..50 {
                        let name = format!("a{a}_{i}");
                        all.extend(reads(
                            &win,
                            (&name, &b"CAG".repeat(u as usize), flanks),
                            flags,
                        ));
                    }
                }
                misread_adapters(&mut all);
                let c = genotype(&win, &all);
                let what = format!("{flags:?} {flanks:?}");
                assert_eq!(units(&c), pair, "{what}: {c:?}");
                assert!(c.gq >= 60 && c.str_flags.is_empty(), "{what}: {c:?}");
            }
        }
    }
    Ok(())
}

/// `OPMD_PABPN1` between its own flanks (hg38): the right one starts like the repeat, so 30 bp of
/// it before the adapter anchored nothing: no read enclosed the tract.
fn opmd() -> Result<SynthShortWindow, Box<dyn Error>> {
    const LEFT: &[u8] = b"AGCTCTCCAATCGCCGGGCGGCGGGCCCCAGTCTGAGCGGCGATG";
    const RIGHT: &[u8] = b"GGGGCTGCGGGCGGTCGGGGCTCCGGGCCGGGGCGGCGGC";
    let random = window(20)?;
    let left_flank = [random.left_flank.as_slice(), LEFT].concat();
    let right_flank = [RIGHT, random.right_flank.as_slice()].concat();
    let tract = opmd_allele(10);
    let mut locus = pack("OPMD_PABPN1")?;
    locus.start0 = left_flank.len() as u64;
    locus.end = locus.start0 + tract.len() as u64;
    let genome = [&left_flank[..], &tract, &right_flank].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &genome)?;
    Ok(SynthShortWindow {
        locus,
        ref_ctx,
        left_flank,
        right_flank,
    })
}

fn opmd_allele(units: usize) -> Vec<u8> {
    [&b"GCG".repeat(units - 4)[..], b"GCAGCAGCAGCG"].concat()
}

#[test]
fn a_repeat_like_flank_before_the_adapter_still_anchors() -> TestResult {
    let win = opmd()?;
    for flags in [&[0_u16][..], &[FORWARD, REVERSE]] {
        for flanks in [(25, 30), (40, 40)] {
            for pair in [[10_u32, 10], [10, 11], [10, 13]] {
                let mut all = Vec::new();
                for (a, &u) in pair.iter().enumerate() {
                    let allele = opmd_allele(u as usize);
                    for i in 0..50 {
                        all.extend(reads(&win, (&format!("a{a}_{i}"), &allele, flanks), flags));
                    }
                }
                misread_adapters(&mut all);
                let c = genotype(&win, &all);
                let what = format!("{flags:?} {flanks:?}: GQ {} {:?}", c.gq, c.str_flags);
                assert_eq!(units(&c), pair, "{what}");
                assert_eq!(c.read_counts.enclosing, 100, "{what}");
                assert!(c.gq >= 60 && c.lower_bound_bp.is_none(), "{what}");
            }
        }
    }
    Ok(())
}

/// Pack `id` between its own flanks (hg38) in random genome.
fn between_its_flanks(id: &str) -> Result<SynthShortWindow, Box<dyn Error>> {
    let all = include_str!("fixtures/pack_flanks_hg38.tsv");
    let line = (all.lines()).find(|l| l.split('\t').next() == Some(id));
    let parts: Vec<&[u8]> = (line.ok_or("no such pack")?.split('\t').skip(1))
        .map(str::as_bytes)
        .collect();
    let random = window(20)?;
    let left_flank = [random.left_flank.as_slice(), parts[0]].concat();
    let right_flank = [parts[2], random.right_flank.as_slice()].concat();
    let mut locus = pack(id)?;
    locus.start0 = left_flank.len() as u64;
    locus.end = locus.start0 + parts[1].len() as u64;
    let genome = [&left_flank[..], parts[1], &right_flank].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &genome)?;
    Ok(SynthShortWindow {
        locus,
        ref_ctx,
        left_flank,
        right_flank,
    })
}

/// 30 pairs of each of two `alleles` with `flank` bp on both sides.
fn pairs(win: &SynthShortWindow, alleles: [&[u8]; 2], flank: usize) -> LocusCall {
    let mut all = Vec::new();
    for (a, allele) in alleles.iter().enumerate() {
        for i in 0..30 {
            let name = format!("a{a}_{i}");
            all.extend(reads(
                win,
                (&name, allele, (flank, flank)),
                &[FORWARD, REVERSE],
            ));
        }
    }
    genotype(win, &all)
}

/// Pairs of an expansion whose mates end 5 or 6 bp past the length of the short allele: within
/// the slack of a locus with units of unequal length, all of them passed for the short allele,
/// and it was called twice, `PASS`, `unaffected`.
#[test]
fn a_pair_a_few_bases_past_the_short_allele_shows_a_longer_one() -> TestResult {
    let fame8 = |n: usize| fame8_allele(n + 13);
    let cases = [
        ("FRDA_FXN", 121, b"GAA".repeat(8), b"GAA".repeat(75), 8),
        (
            "CANVAS_RFC1",
            104,
            b"AAAAG".repeat(8),
            b"AAAAG".repeat(61),
            8,
        ),
        ("FAME8_RAI1", 36, fame8(10), fame8(68), 23),
    ];
    for (id, flank, short, long, units_short) in cases {
        let win = between_its_flanks(id)?;
        let c = pairs(&win, [&short, &long], flank);
        assert_eq!(c.alleles[0].repcn, units_short, "{id}: {c:?}");
        assert!(c.lower_bound_bp.is_some() && c.gq < 15, "{id}: {c:?}");
        // The homozygote keeps its clean call.
        let c = pairs(&win, [&short, &short], flank);
        assert_eq!(units(&c), [units_short; 2], "{id}: {c:?}");
        assert!(c.gq >= 60 && c.str_flags.is_empty(), "{id}: {c:?}");
        assert_eq!(c.str_zyg.as_deref(), Some("unaffected"), "{id}");
    }
    Ok(())
}

/// `HFG_HOXA13-I` 25/95: each mate holds 16 bp of the repeat, and its two ends look alike but for
/// one base. Merged there, the pairs of both alleles enclosed 5 units: 5/5, `GQ` 99, `PASS`.
#[test]
fn repeat_ends_that_look_alike_are_no_mate_overlap() -> TestResult {
    let win = between_its_flanks("HFG_HOXA13-I")?;
    let allele = |n: usize| {
        let parts = [
            &b"GGCAGC"[..],
            &b"CGC".repeat(n - 11),
            b"TGCAGCCGCTGCTGCAGCCGCCGCCGC",
        ];
        parts.concat()
    };
    let c = pairs(&win, [&allele(25), &allele(95)], 134);
    assert_eq!(c.read_counts.enclosing, 0, "{c:?}");
    assert!(c.lower_bound_bp.is_some() && c.gq < 15, "{c:?}");
    assert_ne!(c.str_zyg.as_deref(), Some("unaffected"));
    // Mates that do overlap, by 20 bp of flank and more, still enclose the tract.
    let c = pairs(&win, [&allele(14), &allele(16)], 90);
    assert_eq!((units(&c), c.read_counts.enclosing), (vec![14, 16], 60));
    assert!(c.gq >= 60, "{c:?}");
    Ok(())
}

/// `EPM1_CSTB` (12 bp units) 5/67: mates of 120 bp of repeat. The repeat's first 14 bases have 9
/// in common with the left flank and anchored there: 5/9, `GQ` 99, `PASS`.
#[test]
fn a_read_that_starts_in_the_repeat_has_no_flank_there() -> TestResult {
    let win = between_its_flanks("EPM1_CSTB")?;
    let allele = |n: u32| b"CGCGGGGCGGGG".repeat(n as usize);
    let c = pairs(&win, [&allele(5), &allele(67)], 30);
    assert_eq!(c.read_counts.enclosing, 30, "{c:?}");
    assert!(c.lower_bound_bp.is_some() && c.gq < 15, "{c:?}");
    for (pair, flank) in [([5_u32, 5], 30), ([3, 9], 28), ([3, 9], 40)] {
        let c = pairs(&win, [&allele(pair[0]), &allele(pair[1])], flank);
        assert_eq!(units(&c), pair, "{flank}: {c:?}");
        assert!(c.gq >= 60, "{flank}: {c:?}");
    }
    Ok(())
}

/// `SCA36_NOP56` 4/5: 13 or 19 bp of the right flank at the read end look like the repeat, but are
/// the flank to the base: they anchor, and both alleles are enclosed.
#[test]
fn a_repeat_like_flank_read_to_the_base_anchors() -> TestResult {
    let win = between_its_flanks("SCA36_NOP56")?;
    let mut all = Vec::new();
    for units in [4_usize, 5] {
        for i in 0..50 {
            let (name, allele) = (format!("s{units}_{i}"), b"GGCCTG".repeat(units));
            all.extend(reads(&win, (&name, &allele, (107, 60)), &[0]));
        }
    }
    let c = genotype(&win, &all);
    assert_eq!((units(&c), c.read_counts.enclosing), (vec![4, 5], 100));
    assert!(c.gq >= 60, "{c:?}");
    Ok(())
}

/// `FAME8_RAI1`: 13 units with two short ones among them, then pure `TTTTA`.
fn fame8_allele(units: usize) -> Vec<u8> {
    let before = b"TTTTATTTTATTTTATATTTTATTTTATTATTTTATTTTATTTTATTTTATTTTATTA";
    [&before[..], &b"TTTTA".repeat(units - 13)].concat()
}

/// Mates of `FAME8_RAI1` 24/24 end in `TTTC` of the flank, which decodes as a 25th unit; those of
/// an expansion end in `TTTT`. The one keeps its count, the other is not the same allele. Ten
/// reads of a shorter product enclose the 24 units.
#[test]
fn a_flank_that_decodes_as_a_unit_adds_none_to_a_mate() -> TestResult {
    let win = between_its_flanks("FAME8_RAI1")?;
    let short = fame8_allele(24);
    let config = GenotypeConfig {
        assay: AssayMode::Amplicon,
        ..GenotypeConfig::default()
    };
    let call = |second: &[u8]| {
        let mut all = Vec::new();
        for i in 0..20 {
            let both = &[FORWARD, REVERSE];
            all.extend(reads(&win, (&format!("a{i}"), &short, (33, 33)), both));
            all.extend(reads(&win, (&format!("b{i}"), second, (33, 33)), both));
        }
        for i in 0..10 {
            all.extend(reads(&win, (&format!("e{i}"), &short, (18, 18)), &[0]));
        }
        genotype_locus(&win.locus, &win.ref_ctx, &all, &config, None)
    };
    let c = call(&short);
    assert_eq!((units(&c), c.lower_bound_bp), (vec![24, 24], None), "{c:?}");
    assert!(c.gq >= 15 && c.str_flags.is_empty(), "{c:?}");
    let c = call(&fame8_allele(81));
    assert_eq!(c.alleles[0].repcn, 24, "{c:?}");
    assert!(c.lower_bound_bp.is_some() && c.gq < 15, "{c:?}");
    Ok(())
}
