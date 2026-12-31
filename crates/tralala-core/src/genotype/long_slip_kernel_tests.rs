//! The slip-kernel length test on reads drawn from the fitted real HG002 kernels (#106).

use super::*;
use crate::automaton::DecompositionResult;
use crate::catalog::{Karyotype, parse_trgt_catalog};
use crate::genotype::long_phase::phase_diploid_spanning;
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::AssayMode;
use crate::rng::RngStream;

fn obs(read_idx: usize, units: u32, period: u32) -> SpanningLongObs {
    SpanningLongObs {
        ev: None,
        read_idx,
        repeat_seq: Vec::new(),
        repeat_qual: Vec::new(),
        decomp: DecompositionResult {
            branch_idx: 0,
            branch_id: String::new(),
            repcn: units,
            allele_bp: units * period,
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

fn locus(motif: &str, units: u32) -> Option<LocusSpec> {
    let end = 3000 + units * u32::try_from(motif.len()).ok()?;
    let line = format!("chr1\t3000\t{end}\tID=T;MOTIFS={motif};STRUC=({motif})n\n");
    parse_trgt_catalog(&line).ok()?.into_iter().next()
}

/// `n` reads, each from one of `alleles` with chance 1/2, slipped by the default kernel row of
/// its allele (`<= -4` / `>= 4` buckets draw exactly -4 / +4).
fn kernel_reads(
    tech: TechMode,
    motif: &str,
    alleles: [u32; 2],
    n: usize,
    seed: u64,
) -> Vec<SpanningLongObs> {
    let p = LongSlipParams::DEFAULT;
    let period = u32::try_from(motif.len()).unwrap_or(2);
    let mut rng = RngStream::new(seed, "tralala-caller/1\0");
    let mut out = Vec::new();
    for i in 0..n {
        let a = alleles[usize::from(rng.unit_f64() < 0.5)];
        let Some(row) = p.row_for(tech, motif.as_bytes(), a) else {
            return Vec::new();
        };
        let x = rng.unit_f64();
        let mut acc = 0.0;
        let bucket = row.probs.iter().position(|&q| {
            acc += q;
            x < acc
        });
        let slip = i64::try_from(bucket.unwrap_or(4)).unwrap_or(4) - 4;
        let units = u32::try_from((i64::from(a) + slip).max(0)).unwrap_or(0);
        out.push(obs(i, units, period));
    }
    out
}

fn is_het(obs: &[SpanningLongObs], motif: &str, tech: TechMode, p: &ShortModelParams) -> bool {
    let Some(locus) = locus(motif, 14) else {
        return true;
    };
    let mode = (tech, AssayMode::Wgs);
    phase_diploid_spanning(obs, &locus, Karyotype::Xx, mode, p).is_heterozygous
}

fn het_count(tech: TechMode, motif: &str, alleles: [u32; 2], n: usize) -> usize {
    let p = ShortModelParams::default();
    (0..40)
        .filter(|&seed| {
            is_het(
                &kernel_reads(tech, motif, alleles, n, seed),
                motif,
                tech,
                &p,
            )
        })
        .count()
}

/// (i) An ONT p2 hom with real HG002 slip noise stays hom: offline (2-fold CV on the train loci)
/// the kernel test calls ~1-2 % of such homs het, the former BIC rule 15-21 % at 20-45 reads.
#[test]
fn ont_p2_hom_with_fitted_slips_stays_homozygous() {
    for n in [20, 30, 45] {
        let false_hets = het_count(TechMode::Ont, "AC", [14, 14], n);
        assert!(false_hets <= 2, "n={n}: {false_hets}/40 false hets");
    }
}

/// (ii) An ONT p2 one-unit het with the same noise is het at 20 and 30 reads (offline recall
/// .85 / .93; the former rule .46 / .62).
#[test]
fn ont_p2_one_unit_het_is_heterozygous() {
    for (n, min) in [(20, 30), (30, 34)] {
        let hets = het_count(TechMode::Ont, "AC", [14, 15], n);
        assert!(hets >= min, "n={n}: {hets}/40 hets");
    }
}

/// (iii) A long HiFi p2 hom, deletion-biased (-1 at 18 %, +1 at 6 %), stays hom.
#[test]
fn hifi_long_p2_deletion_biased_hom_stays_homozygous() {
    for n in [20, 30, 45] {
        let false_hets = het_count(TechMode::HiFi, "AC", [23, 23], n);
        assert!(false_hets <= 1, "n={n}: {false_hets}/40 false hets");
    }
}

/// (iv) Wide phased splits (`|mu0 - mu1| > 2`) ignore the slip kernel: the same phase whatever
/// the kernel threshold.
#[test]
fn wide_phased_split_ignores_the_slip_kernel() {
    let mut off = ShortModelParams::default();
    off.long_slip.ont_tau = 1e9;
    off.long_slip.hifi_tau = -1e9;
    let haps: [&[u32]; 2] = [
        &[10, 10, 10, 10, 10, 10, 10, 10, 9, 11],
        &[13, 13, 13, 13, 13, 13, 13, 14, 12],
    ];
    let Some(locus) = locus("AC", 10) else { return };
    let mut reads = Vec::new();
    for (h, us) in haps.into_iter().enumerate() {
        for &u in us {
            let mut o = obs(reads.len(), u, 2);
            let hap = u8::try_from(h).unwrap_or(0);
            o.hp = Some(hap + 1);
            o.snv_calls = vec![Some(hap), Some(hap)];
            reads.push(o);
        }
    }
    for tech in [TechMode::Ont, TechMode::HiFi] {
        let mode = (tech, AssayMode::Wgs);
        let a = phase_diploid_spanning(
            &reads,
            &locus,
            Karyotype::Xx,
            mode,
            &ShortModelParams::default(),
        );
        let b = phase_diploid_spanning(&reads, &locus, Karyotype::Xx, mode, &off);
        assert_eq!(
            (a.is_heterozygous, a.gq, &a.resp_h0),
            (b.is_heterozygous, b.gq, &b.resp_h0),
            "{tech:?}"
        );
    }
}

/// Phased hom with ONT p2 slip noise stays homozygous (`0/0`) through the unified `<= 2u` kernel.
#[test]
fn phased_hom_with_ont_p2_slip_stays_homozygous() {
    let h1: &[u32] = &[14, 14, 14, 14, 14, 14, 14, 13, 13, 15, 15, 15];
    let h2: &[u32] = &[14, 14, 14, 14, 14, 14, 13, 13, 15, 15, 15, 16];
    let Some(locus) = locus("AC", 14) else { return };
    let mut reads = Vec::new();
    for (h, us) in [h1, h2].into_iter().enumerate() {
        for &u in us {
            let mut o = obs(reads.len(), u, 2);
            let hap = u8::try_from(h).unwrap_or(0);
            o.hp = Some(hap + 1);
            o.snv_calls = vec![Some(hap), Some(hap)];
            reads.push(o);
        }
    }
    let p = ShortModelParams::default();
    let ph = phase_diploid_spanning(
        &reads,
        &locus,
        Karyotype::Xx,
        (TechMode::Ont, AssayMode::Wgs),
        &p,
    );
    assert!(
        !ph.is_heterozygous,
        "phased ONT p2 slip hom must stay 0/0: {ph:?}"
    );
}

/// A 15x ONT p2 hom with contraction-heavy slips (sim ld250 round 199): 9 reads at 14, 6 at 13.
/// Untagged, the lengths alone read as a 13/14 het. Haplotagged with both haplotypes holding the
/// same mix, no haplotype holds its own length, so the reads are hom.
#[test]
fn haplotagged_hom_with_alike_slips_on_both_haplotypes_stays_homozygous() {
    let Some(locus) = locus("AC", 14) else { return };
    let haps: [&[u32]; 2] = [
        &[14, 14, 14, 14, 14, 13, 13, 13],
        &[14, 14, 14, 14, 13, 13, 13],
    ];
    let reads = |tagged: bool| -> Vec<SpanningLongObs> {
        let all = haps
            .iter()
            .enumerate()
            .flat_map(|(h, us)| us.iter().map(move |&u| (h, u)));
        all.enumerate()
            .map(|(i, (h, u))| {
                let mut o = obs(i, u, 2);
                o.hp = tagged.then(|| u8::try_from(h + 1).unwrap_or(1));
                o
            })
            .collect()
    };
    let p = ShortModelParams::default();
    let mode = (TechMode::Ont, AssayMode::Wgs);
    let untagged = phase_diploid_spanning(&reads(false), &locus, Karyotype::Xx, mode, &p);
    let tagged = phase_diploid_spanning(&reads(true), &locus, Karyotype::Xx, mode, &p);
    assert!(untagged.is_heterozygous, "lengths alone: het");
    assert!(!tagged.is_heterozygous, "alike haplotypes: hom");
}

/// A one-motif `AC` locus maps to its `AC` rows, `GA` to `AG`, a triplet to its period's rows,
/// `p5`/`p6` to `p4`, and the kernel covers strictly `<= 60` units (`> 60` stays on somatic EM).
#[test]
fn row_lookup_covers_the_extended_60u_domain_only() {
    let p = LongSlipParams::DEFAULT;
    let row = |m: &str, u| {
        p.row_for(TechMode::Ont, m.as_bytes(), u)
            .map(|r| (r.period, r.motif, r.min_units))
    };
    assert_eq!(row("TG", 14), Some((2, SlipMotif::Ac, 14)));
    assert_eq!(row("GA", 8), Some((2, SlipMotif::Ag, 1)));
    assert_eq!(row("CAG", 30), Some((3, SlipMotif::Any, 13)));
    assert_eq!(row("CAGCC", 10), Some((4, SlipMotif::Any, 10)));
    assert_eq!(row("GGGGCC", 30), Some((4, SlipMotif::Any, 13)));
    assert_eq!(row("CAGCCAA", 10), None);
    assert!(p.row_for(TechMode::Clr, b"AC", 10).is_none());
    assert!(p.in_domain(TechMode::Ont, b"AC", 60));
    assert!(!p.in_domain(TechMode::Ont, b"AC", 61));
    assert!(p.in_domain(TechMode::Ont, b"CAG", 60));
    assert!(!p.in_domain(TechMode::Ont, b"CAG", 61));
    assert!(p.in_domain(TechMode::HiFi, b"AAAAT", 60));
    assert!(!p.in_domain(TechMode::HiFi, b"AAAAT", 61));
}

#[test]
fn default_kernel_rows_are_valid() {
    let p = LongSlipParams::DEFAULT;
    assert!(p.rules().iter().all(|r| r.1), "{:?}", p.rules());
    let mut bad = p;
    bad.ont[0].probs[4] = 2.0;
    assert!(bad.rules().iter().any(|r| !r.1));
}

/// `(calls, GQ under the long-read PASS floor of 10)` of the right and of the wrong het/hom
/// decisions on 40 untagged samples of `alleles` for each technology and motif.
fn decisions_under_floor(alleles: [u32; 2], n: usize) -> [(u32, u32); 2] {
    let p = ShortModelParams::default();
    let mut out = [(0, 0); 2];
    for tech in [TechMode::HiFi, TechMode::Ont] {
        for motif in ["AC", "CAG", "CTTT"] {
            let Some(locus) = locus(motif, 14) else {
                continue;
            };
            for seed in 0..40 {
                let reads = kernel_reads(tech, motif, alleles, n, seed);
                let mode = (tech, AssayMode::Wgs);
                let ph = phase_diploid_spanning(&reads, &locus, Karyotype::Xx, mode, &p);
                let wrong = ph.is_heterozygous != (alleles[0] != alleles[1]);
                let (calls, low) = &mut out[usize::from(wrong)];
                *calls += 1;
                *low += u32::from(ph.gq < 10);
            }
        }
    }
    out
}

/// #44: `GQ` knows a het/hom decision from a guess. Most wrong decisions on one-unit hets fall
/// under the floor; homs at 20 reads and more keep their `GQ`.
#[test]
fn wrong_one_unit_decisions_get_a_low_gq() {
    for n in [20, 30] {
        let [(right, low), _] = decisions_under_floor([14, 14], n);
        assert!(20 * low <= right, "{n} reads: {low}/{right} homs under 10");
    }
    let [_, (wrong, low)] = decisions_under_floor([14, 15], 10);
    assert!(
        wrong >= 20 && 2 * low > wrong,
        "{low}/{wrong} wrong calls under 10"
    );
}

/// Regression (#16a): untagged ONT dinucleotide homs phased by flank `o.snv_calls` must get the
/// same false-het suppression in `HpTerms` as haplotagged homs.
#[test]
fn flank_snv_calls_suppress_false_het_on_untagged_hom() {
    let p = ShortModelParams::default();
    let Some(loc) = locus("AC", 14) else {
        return;
    };
    let mut reads = Vec::new();
    for i in 0..30_usize {
        let mut o = obs(i, if i % 2 == 0 { 14 } else { 15 }, 2);
        // Balanced across both alleles on the flank SNV: each haplotype has the same 50/50 split.
        o.snv_calls = vec![Some(u8::from(((i >> 1) & 1) == 1))];
        reads.push(o);
    }
    let untagged: Vec<SpanningLongObs> = reads
        .iter()
        .map(|o| SpanningLongObs {
            snv_calls: Vec::new(),
            flank_span_bp: None,
            ..o.clone()
        })
        .collect();
    let mode = (TechMode::Ont, AssayMode::Wgs);
    let without_snv = kernel_phase(&untagged, &loc, (mode, (14.0, 15.0), false), &p);
    let with_snv = kernel_phase(&reads, &loc, (mode, (14.0, 15.0), false), &p);
    assert!(without_snv.is_some_and(|x| x.is_heterozygous));
    assert!(
        with_snv.as_ref().is_some_and(|x| !x.is_heterozygous),
        "{with_snv:?}"
    );
}

/// Draws `n` reads from `alleles` with slip-odds multiplier `theta` applied to the fitted kernel.
fn kernel_reads_theta(
    tech: TechMode,
    motif: &str,
    alleles: [u32; 2],
    theta: f64,
    (n, seed): (usize, u64),
) -> Vec<SpanningLongObs> {
    let p = LongSlipParams::DEFAULT;
    let period = u32::try_from(motif.len()).unwrap_or(2);
    let mut rng = RngStream::new(seed, "tralala-caller/1\0");
    let mut out = Vec::new();
    for i in 0..n {
        let a = alleles[usize::from(rng.unit_f64() < 0.5)];
        let Some(row) = p.row_for(tech, motif.as_bytes(), a) else {
            return Vec::new();
        };
        let probs: Vec<f64> = (-4_i64..=4)
            .map(|s| p.ln_pmf((tech, row), (a, s), theta).exp())
            .collect();
        let tot: f64 = probs.iter().sum();
        let x = rng.unit_f64() * tot;
        let mut acc = 0.0;
        let bucket = probs.iter().position(|&q| {
            acc += q;
            x < acc
        });
        let slip = i64::try_from(bucket.unwrap_or(4)).unwrap_or(4) - 4;
        let units = u32::try_from((i64::from(a) + slip).max(0)).unwrap_or(0);
        out.push(obs(i, units, period));
    }
    out
}

/// Extended `<= 60u` domain: untagged 30x ONT `28/29` and `34/35` hets call heterozygous (`1/2`).
#[test]
fn extended_domain_untagged_ont_30x_28_29_and_34_35_call_het() {
    for alleles in [[28, 29], [34, 35]] {
        let hets = het_count(TechMode::Ont, "AC", alleles, 30);
        assert!(hets >= 28, "alleles={alleles:?}: {hets}/40 hets");
    }
}

/// A noisy `theta = 3` hom in the extended domain (`30/30` ONT `CAG`/`AT` and HiFi `CAG`) stays
/// homozygous (`1/1`).
#[test]
fn theta3_hom_in_extended_domain_stays_homozygous() {
    let p = ShortModelParams::default();
    for (tech, motif, max_fh) in [
        (TechMode::Ont, "CAG", 1),
        (TechMode::Ont, "CTTT", 1),
        (TechMode::Ont, "AT", 6),
        (TechMode::HiFi, "CAG", 4),
    ] {
        let false_hets = (0..40)
            .filter(|&seed| {
                let reads = kernel_reads_theta(tech, motif, [30, 30], 3.0, (30, seed));
                is_het(&reads, motif, tech, &p)
            })
            .count();
        assert!(
            false_hets <= max_fh,
            "theta=3 {tech:?} {motif} 30/30 hom: {false_hets}/40 false hets"
        );
    }
}

/// `80 +- 3u` somatic mosaic stays strictly outside the `<= 60u` slip kernel (handled by somatic
/// `EM`/`BIC` as `1/1` with `SOM_SD`, never shattered into a fake germline het).
#[test]
fn somatic_80u_mosaic_stays_outside_kernel_and_homozygous() {
    let Some(loc) = locus("CAG", 80) else { return };
    let p = ShortModelParams::default();
    let mut rng = RngStream::new(0x50A7, "tralala-caller/1\0");
    // 40 reads sampled from a Gaussian-like 80 +- 3u somatic smear.
    let offsets: [i64; 40] = [
        -6, -5, -4, -4, -3, -3, -3, -2, -2, -2, -2, -1, -1, -1, -1, -1, 0, 0, 0, 0, 0, 0, 0, 0, 1,
        1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 4, 4, 5, 6,
    ];
    let reads: Vec<SpanningLongObs> = offsets
        .iter()
        .enumerate()
        .map(|(i, &d)| {
            let _ = rng.unit_f64();
            obs(i, u32::try_from(80 + d).unwrap_or(80), 3)
        })
        .collect();
    let mode = (TechMode::Ont, AssayMode::Wgs);
    assert!(
        kernel_phase(&reads, &loc, (mode, (78.0, 82.0), false), &p).is_none(),
        "80u must stay outside <=60u kernel"
    );
    let ph = phase_diploid_spanning(&reads, &loc, Karyotype::Xx, mode, &p);
    assert!(!ph.is_heterozygous, "80+-3u mosaic must stay hom (1/1)");
}

/// Multi-SNV `HpTerms` sums log-likelihoods across all phase-linked `o.snv_calls`: a single base
/// error on SNV 0 is outvoted by concordant SNVs 1 and 2, keeping a phased 1-unit het heterozygous
/// and a phased hom homozygous.
#[test]
fn multi_snv_hp_terms_sums_all_linked_snvs() {
    let p = ShortModelParams::default();
    let Some(loc) = locus("AC", 14) else { return };
    let mut reads = Vec::new();
    for i in 0..24_usize {
        let hap = u8::from(i >= 12);
        let u = if hap == 0 { 14 } else { 15 };
        let mut o = obs(i, u, 2);
        // Corrupt primary SNV 0 on 4 reads per haplotype, while SNVs 1 and 2 stay true.
        let s0 = if i % 3 == 0 { 1 - hap } else { hap };
        o.snv_calls = vec![Some(s0), Some(hap), Some(hap)];
        reads.push(o);
    }
    let hp = HpTerms::new(&reads, p.long_slip.hp_mismatch);
    // Every read on hap 0 (even those with corrupted SNV 0) must still favor hap 0 (lq0 > lq1).
    for (i, &(lq0, lq1)) in hp.ln_q.iter().enumerate() {
        if i < 12 {
            assert!(lq0 > lq1, "read {i} should favor hap 0: ({lq0}, {lq1})");
        } else {
            assert!(lq1 > lq0, "read {i} should favor hap 1: ({lq0}, {lq1})");
        }
    }
    let ph = phase_diploid_spanning(
        &reads,
        &loc,
        Karyotype::Xx,
        (TechMode::Ont, AssayMode::Wgs),
        &p,
    );
    assert!(ph.is_heterozygous, "3-SNV phased 14/15 het must call het");
}

/// HiFi linear tail grows off-rate past `max_units` (`30u > 25u`), while ONT stays flat.
#[test]
fn hifi_tail_grows_linearly_while_ont_stays_flat() {
    let p = LongSlipParams::DEFAULT;
    let Some(h_row) = p.row_for(TechMode::HiFi, b"AC", 30) else {
        return;
    };
    let Some(o_row) = p.row_for(TechMode::Ont, b"AC", 30) else {
        return;
    };
    let h_off25 = p.base_off(TechMode::HiFi, h_row, 25);
    let h_off30 = p.base_off(TechMode::HiFi, h_row, 30);
    let o_off25 = p.base_off(TechMode::Ont, o_row, 25);
    let o_off30 = p.base_off(TechMode::Ont, o_row, 30);
    assert!(
        h_off30 > h_off25 + 0.05,
        "HiFi tail: {h_off25} -> {h_off30}"
    );
    assert!(
        (o_off30 - o_off25).abs() < 1e-12,
        "ONT plateau: {o_off25} vs {o_off30}"
    );
}

/// Review regression 1: partially-haplotagged BAM where `HP=1` carries `SNV=1` (ALT) and `HP=2`
/// carries `SNV=0` (REF) must flip `snv_odds` sign to align untagged reads with `HP=1/2` rather
/// than anti-phasing them.
#[test]
fn partially_haplotagged_anti_phased_snv_aligns_with_hp_tags() {
    let p = ShortModelParams::default();
    let Some(loc) = locus("AC", 20) else { return };
    let mut reads = Vec::new();
    for i in 0..24_usize {
        let is_h1 = i < 12;
        let mut o = obs(i, if is_h1 { 20 } else { 21 }, 2);
        // Half tagged, half untagged; HP=1 carries SNV=1 (anti-phased with default SNV=0 -> +).
        o.hp = (i % 2 == 0).then_some(if is_h1 { 1 } else { 2 });
        o.snv_calls = vec![Some(u8::from(is_h1))];
        reads.push(o);
    }
    let hp = HpTerms::new(&reads, p.long_slip.hp_mismatch);
    for (i, &(lq0, lq1)) in hp.ln_q.iter().enumerate() {
        if i < 12 {
            assert!(lq0 > lq1, "hap 1 read {i} anti-phased: ({lq0}, {lq1})");
        } else {
            assert!(lq1 > lq0, "hap 2 read {i} anti-phased: ({lq0}, {lq1})");
        }
    }
    let ph = phase_diploid_spanning(
        &reads,
        &loc,
        Karyotype::Xx,
        (TechMode::Ont, AssayMode::Wgs),
        &p,
    );
    assert!(
        ph.is_heterozygous,
        "partially-haplotagged anti-phased 20/21 het must call het"
    );
}

/// Review regression 2: when `has_phase_evidence` is true (e.g. from `CpG` methylation or a 1-read
/// SNV) but `HpTerms` has `phased == false`, `kernel_phase` must enforce `unphased_tau` (`2.5`),
/// never lowering the threshold to `phased_tau` (`0.5`).
#[test]
fn unphased_hp_terms_keeps_unphased_tau_even_when_flag_is_set() {
    let mut p = ShortModelParams::default();
    let Some(loc) = locus("AC", 14) else { return };
    // Untagged reads whose unphased LBF lies strictly between phased_tau (0.5) and ont_tau (2.5):
    // 12 reads at 14, 8 reads at 15 -> borderline unphased split (~1.0-2.0 nats).
    let reads: Vec<SpanningLongObs> = (0..20)
        .map(|i| obs(i, if i < 12 { 14 } else { 15 }, 2))
        .collect();
    let mode = (TechMode::Ont, AssayMode::Wgs);
    let as_unphased = kernel_phase(&reads, &loc, (mode, (14.0, 15.0), false), &p);
    let with_flag = kernel_phase(&reads, &loc, (mode, (14.0, 15.0), true), &p);
    assert_eq!(
        as_unphased.as_ref().map(|x| (x.is_heterozygous, x.gq)),
        with_flag.as_ref().map(|x| (x.is_heterozygous, x.gq)),
        "unphased HpTerms must match unphased_tau"
    );
    // Confirm the LBF is strictly above phased_tau (0.5) so the test actually exercises the guard.
    p.long_slip.ont_tau = p.long_slip.phased_tau;
    let if_lowered = kernel_phase(&reads, &loc, (mode, (14.0, 15.0), true), &p);
    assert!(
        as_unphased.is_some_and(|x| !x.is_heterozygous),
        "must stay hom at ont_tau=2.5"
    );
    assert!(
        if_lowered.is_some_and(|x| x.is_heterozygous),
        "fixture must have LBF > phased_tau (0.5) to verify the guard"
    );
}
