//! Pins `populate_flank_snv_calls` output on a dense synthetic long-read window.

use super::*;
use crate::catalog::parse_trgt_catalog;
use crate::genotype::types::{LocusRefContext, RawReadRecord};
use crate::rng::RngStream;
use crate::seq::base_to_2bit;

const BASES: [u8; 4] = *b"ACGT";

struct Fixture {
    reads: Vec<RawReadRecord>,
    obs: Vec<SpanningLongObs>,
    locus: LocusSpec,
    ref_ctx: LocusRefContext,
}

fn pick(rng: &mut RngStream, lo: u64, hi: u64) -> u64 {
    lo + rng.below(hi - lo)
}

fn rand_base(rng: &mut RngStream) -> u8 {
    BASES[usize::try_from(rng.below(4)).unwrap_or(0)]
}

/// Random `CIGAR` (`S/M/=/X/I/D/N`) over `[pos0, ~ref_end)`; returns `(cigar, seq, qual)`.
fn synth_alignment(
    rng: &mut RngStream,
    ref_seq: &[u8],
    span: (u64, u64),
    planted: &[(u64, u8)],
) -> (Vec<u32>, Vec<u8>, Vec<u8>) {
    let (mut cig, mut seq) = (vec![(5 << 4) | 4], b"NNNNN".to_vec());
    let mut r = span.0;
    while r < span.1 {
        let op = [0_u32, 0, 0, 7, 8, 1, 2, 3][usize::try_from(rng.below(8)).unwrap_or(0)];
        let len = if matches!(op, 1..=3) {
            pick(rng, 1, 6)
        } else {
            pick(rng, 20, 400)
        };
        cig.push((u32::try_from(len).unwrap_or(1) << 4) | op);
        match op {
            1 => (0..len).for_each(|_| seq.push(rand_base(rng))),
            2 | 3 => r += len,
            _ => {
                for g in r..r + len {
                    let refb = ref_seq
                        .get(usize::try_from(g).unwrap_or(0))
                        .copied()
                        .unwrap_or(b'A');
                    let alt = planted.iter().find(|p| p.0 == g).map(|p| p.1);
                    seq.push(match alt {
                        Some(a) => a,
                        None if rng.below(40) == 0 => {
                            b"ACGTN"[usize::try_from(rng.below(5)).unwrap_or(0)]
                        }
                        None => refb,
                    });
                }
                r += len;
            }
        }
    }
    let qual = (0..seq.len())
        .map(|_| u8::try_from(pick(rng, 8, 42)).unwrap_or(30))
        .collect();
    (cig, seq, qual)
}

fn empty_obs(read_idx: usize) -> SpanningLongObs {
    SpanningLongObs {
        ev: None,
        read_idx,
        repeat_seq: Vec::new(),
        repeat_qual: Vec::new(),
        decomp: DecompositionResult {
            branch_idx: 0,
            branch_id: String::new(),
            repcn: 0,
            allele_bp: 0,
            segment_counts: Vec::new(),
            motif_counts: Vec::new(),
            unit_chain: Vec::new(),
            purity: 1.0,
            ln_likelihood: 0.0,
            detected_variants: Vec::new(),
        },
        unit_spans: Vec::new(),
        hp: None,
        cpg_meth: None,
        snv_calls: Vec::new(),
        flank_span_bp: None,
    }
}

/// `n_reads` reads over a `ref_len` reference; locus at `[12000, 12300)`, 14 planted alt sites
/// with staggered (and tied) minor counts on both flanks.
fn fixture(n_reads: u64, ref_len: u64) -> Fixture {
    let mut rng = RngStream::new(0xF1A2, "FLANK_PILEUP_PIN");
    let ref_seq: Vec<u8> = (0..ref_len).map(|_| rand_base(&mut rng)).collect();
    let locus = parse_trgt_catalog("chr1\t12000\t12300\tID=PIN;MOTIFS=CAG;STRUC=(CAG)n\n")
        .unwrap()
        .remove(0);
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &ref_seq).unwrap();
    let sites: Vec<(u64, u64)> = (0..14_u64).map(|k| (k, 1_500 + k * 1_877)).collect();
    let (mut reads, mut obs) = (Vec::new(), Vec::new());
    for i in 0..n_reads {
        let planted: Vec<(u64, u8)> = sites
            .iter()
            .filter(|&&(k, _)| (i + k) % (2 + k % 3) == 0)
            .map(|&(k, g)| {
                let refb = base_to_2bit(ref_seq[usize::try_from(g).unwrap_or(0)]).unwrap_or(0);
                let shift = u8::try_from(1 + k % 3).unwrap_or(1);
                (g, BASES[usize::from((refb + shift) % 4)])
            })
            .collect();
        let span = (
            pick(&mut rng, 0, 4_000),
            pick(&mut rng, ref_len - 8_000, ref_len + 1_500),
        );
        let (cigar_ops, seq, qual) = synth_alignment(&mut rng, &ref_seq, span, &planted);
        reads.push(RawReadRecord {
            qname: format!("r{i}").into_bytes(),
            seq,
            qual,
            pos0: i64::try_from(span.0).unwrap_or(0),
            flag: if rng.below(2) == 0 { 0 } else { 0x10 },
            cigar_ops,
            ..RawReadRecord::default()
        });
        obs.push(empty_obs(usize::try_from(i).unwrap_or(0)));
    }
    Fixture {
        reads,
        obs,
        locus,
        ref_ctx,
    }
}

fn render_calls(obs: &[SpanningLongObs]) -> String {
    obs.iter()
        .map(|o| {
            o.snv_calls
                .iter()
                .map(|c| c.map_or('.', |b| char::from(b'0' + b)))
                .collect::<String>()
        })
        .collect::<Vec<_>>()
        .join("|")
}

#[test]
fn flank_snv_calls_pinned_output() {
    let mut f = fixture(40, 30_000);
    populate_flank_snv_calls(&f.reads, &mut f.obs, &f.locus, &f.ref_ctx);
    // Captured from the original `BTreeMap` pileup (commit 4b93ffd).
    let pinned = concat!(
        ".1.0000.|100.0.0.|01..1011|10010..0|01100000|100.1011|011.00.0|.0..0100|011010..|",
        "10.10000|.11..0.0|100111.1|011000.0|.00.0000|0110101.|.0.1.100|01.....0|100.1011|",
        "0.10.000|1001.100|0.101.1.|10010000|.11000.0|1001.111|011.00.0|10010.00|0.1010.1|",
        "10.1010.|0.1000..|100.101.|01...0.0|1.0101..|01.01011|100100.0|0110..00|1.0111.1|",
        "01.0...0|.00..00.|0.101.11|1001010.",
    );
    assert_eq!(render_calls(&f.obs), pinned);
}

/// Timing harness: `cargo test --release -p tralala-core --lib flank_pileup_bench -- --ignored --nocapture`.
#[test]
#[ignore = "benchmark"]
fn flank_pileup_bench() {
    let f = fixture(500, 30_000);
    let start = std::time::Instant::now();
    let mut digest = 0xCBF2_9CE4_8422_2325_u64;
    for _ in 0..3 {
        let mut obs = f.obs.clone();
        populate_flank_snv_calls(&f.reads, &mut obs, &f.locus, &f.ref_ctx);
        // FNV-1a over the rendered calls so before/after runs can be compared for identity.
        for b in render_calls(&obs).bytes() {
            digest = (digest ^ u64::from(b)).wrapping_mul(0x100_0000_01B3);
        }
    }
    println!(
        "flank_pileup_bench: {:?}/iter (digest={digest:016x})",
        start.elapsed() / 3
    );
}

/// ONT-like spanning reads: each read draws a haplotype from `alleles`, then slips one unit:
/// a contraction with chance `minus`, an expansion with chance `plus`.
fn slip_obs(
    n: usize,
    alleles: [u32; 2],
    (minus, plus): (f64, f64),
    seed: u64,
) -> Vec<SpanningLongObs> {
    let mut rng = RngStream::new(seed, "tralala-caller/1\0");
    (0..n)
        .map(|i| {
            let mut o = empty_obs(i);
            let u = alleles[usize::from(rng.unit_f64() < 0.5)];
            o.decomp.repcn = match rng.unit_f64() {
                x if x < minus => u - 1,
                x if x < minus + plus => u + 1,
                _ => u,
            };
            o
        })
        .collect()
}

/// [`slip_obs`] with `slip` split one third contractions, two thirds expansions.
fn ont_like_obs(n: usize, alleles: [u32; 2], slip: f64, seed: u64) -> Vec<SpanningLongObs> {
    slip_obs(n, alleles, (slip / 3.0, slip * 2.0 / 3.0), seed)
}

/// Medians of the two phased clusters, or `None` when the reads stay homozygous.
fn ont_split_medians(obs: &[SpanningLongObs]) -> Option<(u32, u32)> {
    let locus = parse_trgt_catalog("chr1\t3000\t3051\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n")
        .ok()?
        .remove(0);
    let p = ShortModelParams::default();
    let mode = (TechMode::Ont, AssayMode::Wgs);
    let phase = phase_diploid_spanning(obs, &locus, Karyotype::Xx, mode, &p);
    if !phase.is_heterozygous {
        return None;
    }
    let med = |h0: bool| {
        let mut u: Vec<u32> = (obs.iter().zip(&phase.resp_h0))
            .filter(|&(_, &r0)| (r0 >= 0.5) == h0)
            .map(|(o, _)| o.decomp.repcn)
            .collect();
        u.sort_unstable();
        u.get(u.len() >> 1).copied().unwrap_or(0)
    };
    let (a, b) = (med(true), med(false));
    Some((a.min(b), a.max(b)))
}

/// lr2o 1-unit hets (RUNX2 17/18, OPMD 10/11 at 15-30x) collapsed onto the longer allele: the
/// fixed ONT unit sd (0.6) let one centre explain two tight modes one unit apart.
#[test]
fn ont_one_unit_het_does_not_collapse() {
    for (n, seed) in [(24, 1), (24, 2), (48, 3), (48, 4)] {
        let obs = ont_like_obs(n, [17, 18], 0.06, seed);
        assert_eq!(ont_split_medians(&obs), Some((17, 18)), "n={n} seed={seed}");
    }
}

#[test]
fn ont_homozygous_stutter_stays_homozygous() {
    for (n, slip, seed) in [(24, 0.06, 5), (48, 0.06, 6), (48, 0.2, 7), (80, 0.3, 8)] {
        let obs = ont_like_obs(n, [17, 17], slip, seed);
        assert_eq!(
            ont_split_medians(&obs),
            None,
            "n={n} slip={slip} seed={seed}"
        );
    }
}

/// One-way +1 stutter on a hom: a sample near 50/50 is a balanced 1-unit het by the reads alone.
/// The slip kernel (#106) judges lengths by real HG002 ONT p3 slips (about 2-3 % each way, little
/// per-locus skew), so at 10 % one-way, past the real p3 q95, a few samples read as hets
/// (measured 4, 4, 2 of 50 at 20, 30 and 40 reads). At 15-25 % one-way it calls most samples
/// het, as such reads would be at a real locus; the former BIC rule held 25 % at 2, 1, 1 of 50
/// but missed 40-60 % of real one-unit hets. Bound: at most 5 of 50 per depth at 10 %.
#[test]
fn ont_one_way_stutter_false_het_rate_is_bounded() {
    for n in [20, 30, 40] {
        let false_hets = (0..50)
            .filter(|&seed| ont_split_medians(&slip_obs(n, [17, 17], (0.0, 0.10), seed)).is_some())
            .count();
        assert!(false_hets <= 5, "n={n}: {false_hets}/50 false hets");
    }
}

/// somhet v3 HiFi b3 (200/600) and ONT b1 (300/450) true read lengths, each somatic component once.
const SOMHET_B3: [&[u32]; 2] = [
    &[
        46, 80, 83, 95, 101, 115, 121, 134, 141, 144, 147, 158, 180, 193, 196, 203, 220, 229, 236,
        237, 251, 252, 252, 286, 308, 310, 315, 333, 364, 390,
    ],
    &[
        464, 479, 488, 503, 514, 529, 539, 541, 542, 559, 567, 570, 576, 586, 587, 598, 599, 600,
        610, 650, 671, 678, 680, 698, 716, 720, 722, 737, 755, 761,
    ],
];
/// somhet v3 HiFi a3 (200/600, both somatic sd 100): three long reads at 429-449 sit in the gap.
const SOMHET_A3: [&[u32]; 2] = [
    &[
        20, 80, 87, 105, 134, 137, 165, 208, 212, 249, 266, 268, 323, 324, 353,
    ],
    &[
        429, 430, 449, 558, 605, 606, 607, 612, 637, 638, 657, 678, 680, 695, 785,
    ],
];
const SOMHET_ONT_B1: [&[u32]; 2] = [
    &[
        69, 188, 195, 200, 204, 211, 231, 238, 257, 268, 283, 289, 295, 327, 344, 355, 361, 370,
        398, 417, 467,
    ],
    &[450, 450, 450, 450, 450, 450],
];

/// somhet: with two expanded alleles and a wide somatic spread, the longer allele's
/// length-scaled tech sd stole the shorter allele's upper tail (HiFi 200/600 called 159).
#[test]
fn two_somatic_alleles_split_at_their_own_medians() {
    let locus = parse_trgt_catalog("chr1\t3000\t3051\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n")
        .map(|mut v| v.remove(0));
    let Ok(locus) = locus else { return };
    let p = ShortModelParams::default();
    for (haps, tech) in [
        (SOMHET_B3, TechMode::HiFi),
        (SOMHET_A3, TechMode::HiFi),
        (SOMHET_ONT_B1, TechMode::Ont),
    ] {
        let all: Vec<u32> = haps.concat();
        let mut obs = Vec::new();
        for (i, &u) in all.iter().enumerate() {
            let mut o = empty_obs(i);
            o.decomp.repcn = u;
            obs.push(o);
        }
        let phase = phase_diploid_spanning(&obs, &locus, Karyotype::Xx, (tech, AssayMode::Wgs), &p);
        assert!(phase.is_heterozygous, "{tech:?}");
        let med = |h0: bool| {
            let mut u: Vec<u32> = (obs.iter().zip(&phase.resp_h0))
                .filter(|&(_, &r0)| (r0 >= 0.5) == h0)
                .map(|(o, _)| o.decomp.repcn)
                .collect();
            u.sort_unstable();
            u.get(u.len() >> 1).copied().unwrap_or(0)
        };
        let (a, b) = (med(true), med(false));
        for (got, hap) in [(a.min(b), haps[0]), (a.max(b), haps[1])] {
            let want = hap[hap.len() >> 1];
            assert!(
                got.abs_diff(want) <= want.div_ceil(10).max(10),
                "{tech:?}: {got} vs {want}"
            );
        }
    }
}

/// Haplotagged reads (two flank `SNV`s each) with each haplotype's own length: `haps[h]` are
/// haplotype `h + 1`'s reads, each a pure `period`-bp repeat.
fn haplotype_obs(haps: [&[u32]; 2], period: u32) -> Vec<SpanningLongObs> {
    haplotype_reads(haps, period, (false, 0.0), 1)
}

/// [`haplotype_obs`] with, when `snv`, a `C>A` at repeat base 6 on every haplotype-2 read, and
/// each base miscalled with chance `err` (a deterministic stream).
fn haplotype_reads(
    haps: [&[u32]; 2],
    period: u32,
    (snv, err): (bool, f64),
    seed: u64,
) -> Vec<SpanningLongObs> {
    let mut rng = RngStream::new(seed, "tralala-caller/1\0");
    let motif = &b"CAGT"[..usize::try_from(period).unwrap_or(2)];
    let reads = haps
        .iter()
        .enumerate()
        .flat_map(|(h, us)| us.iter().map(move |&u| (h, u)));
    let mut out = Vec::new();
    for (i, (h, u)) in reads.enumerate() {
        let mut o = empty_obs(i);
        o.decomp.repcn = u;
        o.decomp.allele_bp = u * period;
        let hap = u8::try_from(h).unwrap_or(0);
        o.hp = Some(hap + 1);
        o.snv_calls = vec![Some(hap), Some(hap)];
        o.repeat_seq = motif.repeat(usize::try_from(u).unwrap_or(0));
        if snv && h == 1 {
            o.repeat_seq[6] = b'A';
        }
        for b in &mut o.repeat_seq {
            if rng.unit_f64() < err {
                *b = BASES[usize::try_from(rng.below(4)).unwrap_or(0)];
            }
        }
        out.push(o);
    }
    out
}

fn phased_het(obs: &[SpanningLongObs], tech: TechMode) -> bool {
    let locus = parse_trgt_catalog("chr1\t3000\t3020\tID=T;MOTIFS=CA;STRUC=(CA)n\n")
        .map(|mut v| v.remove(0));
    let Ok(locus) = locus else { return true };
    let p = ShortModelParams::default();
    phase_diploid_spanning(obs, &locus, Karyotype::Xx, (tech, AssayMode::Wgs), &p).is_heterozygous
}

/// Real HG002 ONT p2 hom-ref false hets (#95): 19 haplotagged reads, 13 at n and 3 each at
/// n - 1 and n + 1. The haplotag-`SNV` correlation alone won the two-cluster fit, then each
/// haplotype's few slipped reads moved its own median a unit. Both hold most reads at n: hom.
#[test]
fn haplotagged_hom_with_symmetric_slips_stays_homozygous() {
    let h1: &[u32] = &[10, 10, 10, 10, 10, 10, 10, 9, 9, 11];
    let h2: &[u32] = &[10, 10, 10, 10, 10, 10, 9, 11, 11];
    for period in 2..=4 {
        for tech in [TechMode::Ont, TechMode::HiFi] {
            let obs = haplotype_obs([h1, h2], period);
            assert!(!phased_het(&obs, tech), "p{period} {tech:?}");
            let swapped = haplotype_obs([h2, h1], period);
            assert!(!phased_het(&swapped, tech), "p{period} {tech:?} swapped");
        }
    }
}

/// A true one-unit het (10/9 reads at 10 and 9 units) with ONT slips stays het, at p2-p4 and on
/// HiFi: each haplotype's mode is its own length.
#[test]
fn haplotagged_one_unit_het_stays_heterozygous() {
    let h1: &[u32] = &[10, 10, 10, 10, 10, 10, 10, 10, 9, 11];
    let h2: &[u32] = &[9, 9, 9, 9, 9, 9, 9, 10, 8];
    for period in 2..=4 {
        for tech in [TechMode::Ont, TechMode::HiFi] {
            assert!(
                phased_het(&haplotype_obs([h1, h2], period), tech),
                "p{period} {tech:?}"
            );
        }
    }
}

/// rw2k HiFi sequence hets (#95 rework): both haplotypes 13 units, one with a `C>A` inside
/// the repeat, stay het on HiFi and on ONT with 4 % base errors; the ONT p2 slip hom with the
/// same base errors still collapses.
#[test]
fn equal_length_sequence_het_stays_heterozygous() {
    let same: &[u32] = &[13, 13, 13, 13, 13, 13, 13, 13, 13];
    for (tech, err) in [(TechMode::HiFi, 0.0), (TechMode::Ont, 0.04)] {
        for seed in 1..=4 {
            let obs = haplotype_reads([same, same], 2, (true, err), seed);
            assert!(phased_het(&obs, tech), "{tech:?} seed {seed}");
        }
    }
    let h1: &[u32] = &[10, 10, 10, 10, 10, 10, 10, 9, 9, 11];
    let h2: &[u32] = &[10, 10, 10, 10, 10, 10, 9, 11, 11];
    for seed in 1..=4 {
        let obs = haplotype_reads([h1, h2], 2, (false, 0.04), seed);
        assert!(!phased_het(&obs, TechMode::Ont), "slip hom seed {seed}");
    }
}

/// A noisy long haplotagged het (40/41 units, per-read spread ~1 unit) whose haplotypes' modes
/// fall on the same length without a majority there keeps the two-cluster call.
#[test]
fn haplotagged_noisy_het_without_shared_majority_mode_stays_heterozygous() {
    let h1: &[u32] = &[39, 39, 40, 40, 40, 40, 41, 41, 41, 42];
    let h2: &[u32] = &[40, 40, 40, 40, 41, 41, 41, 42, 42, 43];
    assert!(phased_het(&haplotype_obs([h1, h2], 2), TechMode::Ont));
}

/// Real HG002 ONT short p2 hom-ref false hets (#95, holdout): reads so noisy that neither
/// haplotype holds half its reads at the shared mode, but both haplotypes share the mode and
/// the median: hom.
#[test]
fn noisy_haplotagged_hom_with_shared_mode_and_median_stays_homozygous() {
    let h1: &[u32] = &[8, 8, 9, 9, 9, 10, 10, 10, 10, 10, 11, 11, 12];
    let h2: &[u32] = &[8, 9, 9, 10, 10, 10, 10, 11, 11, 12, 13];
    for swap in [false, true] {
        let haps = if swap { [h2, h1] } else { [h1, h2] };
        assert!(
            !phased_het(&haplotype_obs(haps, 2), TechMode::Ont),
            "swap {swap}"
        );
    }
}

/// #44: `GQ` rises with the margin from 3 (either genotype) and, from 3.5 nats on, reaches the
/// 15 the size cap allows; a scale of 0 keeps the former floor of 20.
#[test]
fn margin_gq_is_the_phred_of_the_decision() {
    let gq = |m: f64| margin_gq(m, 1.0);
    assert_eq!([0.0, 2.0, 3.5, 22.0].map(gq), [3, 9, 15, 96]);
    let rising: Vec<u32> = (0..60).map(|i| gq(0.5 * f64::from(i))).collect();
    assert!(rising.is_sorted(), "{rising:?}");
    for m in [0.0, 1.0, 5.0, 30.0] {
        assert_eq!(gq(m), gq(-m));
        assert!(gq(m) <= margin_gq(m, 0.0));
    }
    assert_eq!([0.0, 22.0].map(|m| margin_gq(m, 0.0)), [20, 99]);
}

/// Regression (#13b): a homopolymer site outside `ref_ctx.ref_window` (within the 20 kb flank)
/// must still be filtered by `populate_flank_snv_calls` using the pileup consensus.
#[test]
fn homopolymer_outside_ref_window_is_filtered_from_phase_snvs()
-> Result<(), Box<dyn std::error::Error>> {
    let locus =
        parse_trgt_catalog("chr1\t10000\t10030\tID=HP;MOTIFS=CAG;STRUC=(CAG)n\n")?.remove(0);
    // Small ref_window [9500, 10500); reads cover [6500, 10500), with an AAAAA homopolymer at 7000.
    let mut ref_full = vec![b'C'; 11_000];
    for (i, b) in ref_full.iter_mut().enumerate() {
        *b = BASES[i % 4];
    }
    ref_full[6_998..7_003].fill(b'A');
    ref_full[7_048..7_053].fill(b'T');
    ref_full[7_098..7_103].fill(b'T');
    let ref_ctx = LocusRefContext::from_window(&locus, 9_500, &ref_full[9_500..10_500])?;
    let mut reads = Vec::new();
    let mut obs = Vec::new();
    for i in 0..12_usize {
        let mut seq = ref_full[6_500..10_500].to_vec();
        if i % 2 == 0 {
            seq[7_000 - 6_500] = b'G'; // fake 50/50 error inside AAAAA
            seq[7_050 - 6_500] = b'A'; // fake 50/50 A/T tie inside TTTTT (A < T tie-break)
        }
        if i < 7 {
            seq[7_100 - 6_500] = b'A'; // fake 7A/5T error-majority inside TTTTT
        }
        let len = u32::try_from(seq.len())?;
        reads.push(RawReadRecord {
            qname: format!("r{i}").into_bytes(),
            qual: vec![30; seq.len()],
            pos0: 6_500,
            end0: 10_500,
            mapq: 60,
            flag: if i % 3 == 0 { 0x10 } else { 0 },
            cigar_ops: vec![len << 4],
            seq,
            ..RawReadRecord::default()
        });
        obs.push(empty_obs(i));
    }
    populate_flank_snv_calls(&reads, &mut obs, &locus, &ref_ctx);
    assert!(
        obs[0].snv_calls.is_empty(),
        "homopolymer outside ref_window should be filtered: {:?}",
        obs[0].snv_calls
    );
    Ok(())
}

/// Regression (#46 BUG B): high-depth HiFi homozygote with ~3% +-1u stutter (`DM1_DMPK` 324x)
/// must keep `GQ >= 10` (`PASS`), while a borderline unphased ~25% 1-unit het stays `LowGQ`.
#[test]
fn high_depth_stutter_veto_keeps_pass_gq_while_borderline_het_stays_low_gq()
-> Result<(), Box<dyn std::error::Error>> {
    let locus =
        parse_trgt_catalog("chr19\t3000\t3033\tID=DM1;MOTIFS=CAG,CTG;STRUC=(CAG)n\n")?.remove(0);
    let make_obs = |counts: &[(u32, usize)]| -> Vec<SpanningLongObs> {
        let mut out = Vec::new();
        for &(u, n) in counts {
            for _ in 0..n {
                let mut o = empty_obs(out.len());
                o.decomp.repcn = u;
                o.decomp.allele_bp = u * 3;
                out.push(o);
            }
        }
        out
    };
    let p = ShortModelParams::default();
    let mode = (TechMode::HiFi, AssayMode::Wgs);
    let dm1 = make_obs(&[(10, 10), (11, 304), (12, 10)]);
    let ph_dm1 = phase_diploid_spanning(&dm1, &locus, Karyotype::Xx, mode, &p);
    assert!(!ph_dm1.is_heterozygous, "324x 3% stutter must be hom");
    assert!(ph_dm1.gq >= 10, "324x DM1 hom GQ {} < 10", ph_dm1.gq);

    let dm1_asym = make_obs(&[(10, 18), (11, 298), (12, 8)]);
    let ph_asym = phase_diploid_spanning(&dm1_asym, &locus, Karyotype::Xx, mode, &p);
    assert!(!ph_asym.is_heterozygous, "324x asym stutter must be hom");
    assert!(ph_asym.gq >= 10, "324x DM1 asym hom GQ {} < 10", ph_asym.gq);

    let borderline = make_obs(&[(11, 15), (12, 5)]);
    let ph_b = phase_diploid_spanning(&borderline, &locus, Karyotype::Xx, mode, &p);
    assert!(!ph_b.is_heterozygous);
    assert!(ph_b.gq < 10, "borderline 25% 1u het GQ {} >= 10", ph_b.gq);

    // Overlapping ONT/CLR clusters (soft minor share 0.28, all resp >= 0.5) must not inflate GQ.
    assert!(
        stutter_veto_margin(&vec![0.72; 50]) < 1.0,
        "soft 28% minor share inflated margin: {}",
        stutter_veto_margin(&vec![0.72; 50])
    );
    Ok(())
}

/// Regression (#73): high-depth `PureTarget` `DM1_DMPK` homozygote with a single 3-unit outlier
/// read (`[(8, 1), (10, 14), (11, 301), (12, 8)]`, `N=324`, `ALLR=8-12`) must keep `GQ >= 10`
/// across all assay modes (including `Cas9`/`Wgs`/`Capture`), while a low-depth 1-of-10 outlier
/// (`[(8, 1), (11, 9)]`) stays `LowGQ` (`GQ < 10`).
#[test]
fn high_depth_single_outlier_keeps_pass_gq_while_low_depth_outlier_stays_low_gq()
-> Result<(), Box<dyn std::error::Error>> {
    let dm1_locus =
        parse_trgt_catalog("chr19\t3000\t3033\tID=DM1;MOTIFS=CAG,CTG;STRUC=(CAG)n\n")?.remove(0);
    let single_motif =
        parse_trgt_catalog("chr19\t3000\t3033\tID=DM1S;MOTIFS=CAG;STRUC=(CAG)n\n")?.remove(0);
    let make_obs = |counts: &[(u32, usize)]| -> Vec<SpanningLongObs> {
        let mut out = Vec::new();
        for &(u, n) in counts {
            for _ in 0..n {
                let mut o = empty_obs(out.len());
                o.decomp.repcn = u;
                o.decomp.allele_bp = u * 3;
                out.push(o);
            }
        }
        out
    };
    let p = ShortModelParams::default();
    let dm1 = make_obs(&[(8, 1), (10, 14), (11, 301), (12, 8)]);
    for assay in [
        AssayMode::Cas9,
        AssayMode::Wgs,
        AssayMode::Capture,
        AssayMode::Amplicon,
    ] {
        for locus in [&dm1_locus, &single_motif] {
            let ph =
                phase_diploid_spanning(&dm1, locus, Karyotype::Xy, (TechMode::HiFi, assay), &p);
            assert!(
                !ph.is_heterozygous,
                "{} {assay:?}: 324x hom with 1 outlier must be hom",
                locus.id
            );
            assert!(
                ph.gq >= 10,
                "{} {assay:?}: 324x hom with 1 outlier GQ {} < 10",
                locus.id,
                ph.gq
            );
        }
    }
    let low_depth = make_obs(&[(8, 1), (11, 9)]);
    let ph_low = phase_diploid_spanning(
        &low_depth,
        &dm1_locus,
        Karyotype::Xy,
        (TechMode::HiFi, AssayMode::Cas9),
        &p,
    );
    assert!(!ph_low.is_heterozygous);
    assert!(
        ph_low.gq < 10,
        "low-depth 1/10 outlier GQ {} >= 10",
        ph_low.gq
    );
    Ok(())
}
