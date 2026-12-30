//! A long-read `<VNTRMUT>` `not_detected` needs reads that would have shown a carrier, and
//! haplotags count for alleles of one length. Synthetic MUC1 `dupC` samples.

use crate::repeat_mut_common;

use std::error::Error;

use repeat_mut_common::{
    LocusFixture, build_muc1_pack_array, load_bundled_muc1, make_locus_window, muc1_unit_map,
};
use tralala_core::genotype::{
    AssayMode, GenotypeConfig, LocusCall, PcrMode, RawReadRecord, TechMode, genotype_locus,
};
use tralala_core::repeat_mut::{RepeatMutReport, RepeatMutStatus, VntrMutFilter};
use tralala_core::rng::RngStream;
use tralala_core::seq::revcomp_bytes;

type TestResult = Result<(), Box<dyn Error>>;

const DUP_AT: usize = 9;

/// Two 22-unit alleles, wild type and `dupC`, in one reference window.
struct Sample {
    fx: LocusFixture,
    wt: Vec<u8>,
    dup_c: Vec<u8>,
}

/// Per mille substitutions, insertions and deletions.
type Rates = (u64, u64, u64);
const HIFI: Rates = (1, 0, 1);
const ONT: Rates = (5, 5, 5);

fn sample(units: usize) -> Result<Sample, Box<dyn Error>> {
    let muc1 = load_bundled_muc1()?;
    let umap = muc1_unit_map(&muc1);
    let var = (muc1.variants.iter())
        .find(|v| v.id == "dupC")
        .ok_or("dupC missing")?;
    let mutated = var.apply_to_unit(&umap["X"])?;
    let array = |at| revcomp_bytes(&build_muc1_pack_array(&umap, units, at));
    let (wt, dup_c) = (array(None), array(Some((DUP_AT, "X", &mutated[..]))));
    let fx = make_locus_window(muc1, &wt, 1200, 77)?;
    Ok(Sample { fx, wt, dup_c })
}

fn push_op(cigar: &mut Vec<u32>, op: u32) {
    match cigar.last_mut() {
        Some(last) if *last & 0xF == op => *last += 1 << 4,
        _ => cigar.push((1 << 4) | op),
    }
}

/// A noisy copy of `mol` with its true alignment to the window; base `extra` of `mol`, if any, is
/// an insertion there. (Aligned as a match it would shift the right flank into false SNVs, which
/// phase the reads.)
fn noisy_read(
    rng: &mut RngStream,
    (mol, extra): (&[u8], Option<usize>),
    (sub, ins, del): Rates,
) -> (Vec<u8>, Vec<u32>) {
    let (mut seq, mut cigar) = (Vec::new(), Vec::new());
    for (i, &b) in mol.iter().enumerate() {
        let op = u32::from(extra == Some(i));
        let any = b"ACGT"[(rng.next_u64() & 3) as usize];
        let roll = rng.below(1000);
        if roll < del {
            if op == 0 {
                push_op(&mut cigar, 2);
            }
            continue;
        }
        seq.push(if roll >= 1000 - sub { any } else { b });
        push_op(&mut cigar, op);
        if roll < del + ins {
            seq.push(any);
            push_op(&mut cigar, 1);
        }
    }
    (seq, cigar)
}

impl Sample {
    /// Spanning reads, one per entry of `haps`: `(carries dupC, HP tag)`.
    fn reads(&self, haps: &[(bool, Option<u8>)], rates: Rates, seed: u64) -> Vec<RawReadRecord> {
        let mut rng = RngStream::new(seed, "mut-power");
        (haps.iter().enumerate())
            .map(|(i, &(carrier, hp))| {
                let rep = if carrier { &self.dup_c } else { &self.wt };
                let mol = [&self.fx.lf[600..], rep, &self.fx.rf[..600]].concat();
                let (seq, cigar_ops) = noisy_read(&mut rng, (&mol, carrier.then_some(600)), rates);
                RawReadRecord {
                    qname: format!("r{i}").into_bytes(),
                    qual: vec![if rates.1 == 0 { 35 } else { 18 }; seq.len()],
                    seq,
                    pos0: 600,
                    end0: 1800 + i64::try_from(self.wt.len()).unwrap_or(0),
                    mapq: 60,
                    flag: if (i & 2) != 0 { 0x10 } else { 0 },
                    cigar_ops,
                    hp,
                    ..RawReadRecord::default()
                }
            })
            .collect()
    }

    fn call(&self, reads: &[RawReadRecord], tech: TechMode) -> LocusCall {
        let cfg = GenotypeConfig {
            tech,
            assay: AssayMode::Wgs,
            pcr: PcrMode::PcrFree,
            ..GenotypeConfig::default()
        };
        genotype_locus(&self.fx.spec, &self.fx.ref_ctx, reads, &cfg, None)
    }
}

/// `n` reads, every second one from the other haplotype.
fn balanced(n: usize, carrier: bool, tagged: bool) -> Vec<(bool, Option<u8>)> {
    (0..n)
        .map(|i| {
            let hp = if i % 2 == 0 { 1 } else { 2 };
            (carrier && hp == 2, tagged.then_some(hp))
        })
        .collect()
}

fn state(r: &RepeatMutReport) -> (RepeatMutStatus, &[VntrMutFilter]) {
    (r.status, &r.filters)
}

const NOT_DETECTED: (RepeatMutStatus, &[VntrMutFilter]) = (RepeatMutStatus::NotDetected, &[]);

/// Reads that end inside the array never reach its middle: a homozygous `dupC` there was
/// reported `not_detected` from 24 of them.
#[test]
fn reads_that_do_not_span_cannot_rule_a_mutation_out() -> TestResult {
    let s = sample(60)?;
    for tech in [TechMode::HiFi, TechMode::Ont] {
        let mut reads = s.reads(&[(false, None); 24], (0, 0, 0), 1);
        for r in &mut reads {
            r.seq.truncate(1500);
            r.qual.truncate(1500);
            r.end0 = r.pos0 + 1500;
            r.cigar_ops = vec![1500 << 4];
        }
        let call = s.call(&reads, tech);
        assert_eq!(call.repeat_mut.spanning_reads, 0);
        assert_eq!(
            state(&call.repeat_mut),
            (
                RepeatMutStatus::Inconclusive,
                &[VntrMutFilter::LowDepth][..]
            ),
            "{tech:?}"
        );
    }
    Ok(())
}

/// Untagged ONT reads of a `dupC` het whose alleles have one length: the mutation cannot clear
/// the homopolymer null, so it must not be reported absent.
#[test]
fn an_underpowered_het_carrier_is_never_not_detected() -> TestResult {
    let s = sample(22)?;
    for n in [12, 30] {
        for seed in 0..2 {
            let reads = s.reads(&balanced(n, true, false), ONT, seed);
            let call = s.call(&reads, TechMode::Ont);
            assert_ne!(
                call.repeat_mut.status,
                RepeatMutStatus::NotDetected,
                "n {n} seed {seed}"
            );
        }
    }
    Ok(())
}

/// Clean wild types stay `not_detected` at the depths that can show a carrier.
#[test]
fn clean_wild_types_stay_not_detected() -> TestResult {
    let s = sample(22)?;
    for (tech, rates, n) in [
        (TechMode::HiFi, HIFI, 8),
        (TechMode::HiFi, HIFI, 30),
        (TechMode::Ont, (5, 0, 0), 15),
        (TechMode::Ont, ONT, 40),
    ] {
        for tagged in [false, true] {
            let reads = s.reads(&balanced(n, false, tagged), rates, 5);
            let call = s.call(&reads, tech);
            assert_eq!(
                state(&call.repeat_mut),
                NOT_DETECTED,
                "{tech:?} {rates:?} n {n} tagged {tagged}"
            );
        }
    }
    Ok(())
}

/// Haplotags split the reads of two 22-unit alleles: all of haplotype 2's reads carry `dupC`,
/// which half of the pooled reads could not show. Sizing still calls one length.
#[test]
fn haplotags_find_the_carrier_among_equal_lengths() -> TestResult {
    let s = sample(22)?;
    for seed in 0..3 {
        let reads = s.reads(&balanced(30, true, true), (3, 1, 1), seed);
        let call = s.call(&reads, TechMode::Ont);
        let sizes: Vec<u32> = call.alleles.iter().map(|a| a.repcn).collect();
        assert_eq!(sizes, vec![22, 22]);
        assert_eq!(call.repeat_mut.status, RepeatMutStatus::Detected, "{seed}");
        let top = call.repeat_mut.calls.first().ok_or("no call")?;
        assert_eq!(top.catalog_id.as_deref(), Some("dupC"));
        assert_eq!((top.haplotype, top.copy_state), (Some(2), 1));
        assert_eq!(call.repeat_mut.minor_hap_reads, Some(15));
    }
    Ok(())
}

/// #108: haplotags show that one copy gave no reads (or one), so its mutation is not absent; a
/// starved but present copy, few tags and an even split are no dropout.
#[test]
fn a_tagged_copy_without_reads_is_allele_dropout() -> TestResult {
    let s = sample(22)?;
    let dropout = [VntrMutFilter::AlleleDropout];
    for (n1, n2, untagged, expect) in [
        (12, 0, 0, &dropout[..]),
        (0, 15, 0, &dropout[..]),
        (20, 1, 0, &dropout[..]),
        (10, 9, 0, &[][..]),
        (15, 4, 0, &[][..]),
        // Too few tags to speak for the sample.
        (7, 0, 5, &[][..]),
        (8, 0, 20, &[][..]),
    ] {
        let mut haps = vec![(false, Some(1)); n1];
        haps.extend(vec![(false, Some(2)); n2]);
        haps.extend(vec![(false, None); untagged]);
        let call = s.call(&s.reads(&haps, HIFI, 3), TechMode::HiFi);
        let status = if expect.is_empty() {
            RepeatMutStatus::NotDetected
        } else {
            RepeatMutStatus::Inconclusive
        };
        assert_eq!(
            state(&call.repeat_mut),
            (status, expect),
            "{n1} HP1, {n2} HP2, {untagged} untagged"
        );
    }
    Ok(())
}

/// Realistic ONT read with base sub/ins/del + homopolymer del/ins (`native_ont.toml` rates).
fn noisy_ont_hp_read(rng: &mut RngStream, mol: &[u8], extra: Option<usize>) -> (Vec<u8>, Vec<u32>) {
    let mult = if rng.below(100) < 8 {
        6.0
    } else {
        match rng.below(4) {
            0 => 0.4,
            1 | 2 => 1.0,
            _ => 2.2,
        }
    };
    let (mut seq, mut cigar, mut i) = (Vec::new(), Vec::new(), 0);
    while i < mol.len() {
        let b = mol[i];
        let mut run = 1;
        while i + run < mol.len() && mol[i + run] == b {
            run += 1;
        }
        let (hdel, hins) = match run {
            0..=4 => (0.0021, 0.0006),
            5 => (0.0055, 0.0019),
            6 => (0.0080, 0.0027),
            7 => (0.0089, 0.0051),
            _ => (0.0142, 0.0151),
        };
        let (sub_p, ins_p, del_p) = (0.0026 * mult, hins * mult, hdel * mult);
        for k in 0..run {
            let op = u32::from(extra == Some(i + k));
            let any = b"ACGT"[(rng.next_u64() & 3) as usize];
            let roll = tralala_core::num::u64_to_f64(rng.below(1_000_000)) / 1_000_000.0;
            if roll < del_p {
                if op == 0 {
                    push_op(&mut cigar, 2);
                }
                continue;
            }
            seq.push(if roll >= 1.0 - sub_p { any } else { b });
            push_op(&mut cigar, op);
            if roll < del_p + ins_p {
                seq.push(if run >= 5 { b } else { any });
                push_op(&mut cigar, 1);
            }
        }
        i += run;
    }
    (seq, cigar)
}

fn ont_40u_reads(
    fx: &LocusFixture,
    (wt, dup_c): (&[u8], &[u8]),
    carriers: (bool, bool),
    seed: u64,
) -> Vec<RawReadRecord> {
    let mut rng = RngStream::new(seed, "repro108");
    (0..38_usize)
        .map(|i| {
            let hp = if i % 2 == 0 { 1 } else { 2 };
            let carrier = if hp == 1 { carriers.0 } else { carriers.1 };
            let rep = if carrier { dup_c } else { wt };
            let mol = [&fx.lf[600..], rep, &fx.rf[..600]].concat();
            let (seq, cigar_ops) = noisy_ont_hp_read(&mut rng, &mol, carrier.then_some(600));
            RawReadRecord {
                qname: format!("r{i}").into_bytes(),
                qual: vec![20; seq.len()],
                seq,
                pos0: 600,
                end0: 1800 + i64::try_from(wt.len()).unwrap_or(0),
                mapq: 60,
                flag: if (i & 2) != 0 { 0x10 } else { 0 },
                cigar_ops,
                hp: Some(hp),
                ..RawReadRecord::default()
            }
        })
        .collect()
}

/// #108 item 3: 40-unit ONT 30x haplotagged MUC1 `dupC` het achieves >= 90% sensitivity over
/// 25 seeds with 0 `not_detected` FNs, 0/25 WT false positives, and calls hom `dupC/dupC` as 2.
#[test]
fn ont_40u_30x_dupc_het_sensitivity_and_wt_specificity_over_25_seeds() -> TestResult {
    let muc1 = load_bundled_muc1()?;
    let umap = muc1_unit_map(&muc1);
    let var = muc1
        .variants
        .iter()
        .find(|v| v.id == "dupC")
        .ok_or("dupC")?;
    let mutated = var.apply_to_unit(&umap["X"])?;
    let wt = revcomp_bytes(&build_muc1_pack_array(&umap, 40, None));
    let dup_c = revcomp_bytes(&build_muc1_pack_array(&umap, 40, Some((17, "X", &mutated))));
    let fx = make_locus_window(muc1, &wt, 1200, 77)?;
    let cfg = GenotypeConfig {
        tech: TechMode::Ont,
        assay: AssayMode::Wgs,
        pcr: PcrMode::PcrFree,
        ..GenotypeConfig::default()
    };
    let (mut het_det, mut het_not_det, mut wt_fp) = (0_usize, 0_usize, 0_usize);
    for seed in 0..25_u64 {
        let het = ont_40u_reads(&fx, (&wt, &dup_c), (true, false), seed);
        let rm_het = genotype_locus(&fx.spec, &fx.ref_ctx, &het, &cfg, None).repeat_mut;
        het_det += usize::from(rm_het.status == RepeatMutStatus::Detected);
        het_not_det += usize::from(rm_het.status == RepeatMutStatus::NotDetected);

        let wt_reads = ont_40u_reads(&fx, (&wt, &dup_c), (false, false), 1000 + seed);
        let rm_wt = genotype_locus(&fx.spec, &fx.ref_ctx, &wt_reads, &cfg, None).repeat_mut;
        wt_fp += usize::from(rm_wt.status == RepeatMutStatus::Detected);
    }
    assert!(het_det >= 23, "ONT 40u 30x het detected {het_det}/25");
    assert_eq!(
        het_not_det, 0,
        "ONT 40u 30x het false not_detected {het_not_det}/25"
    );
    assert_eq!(wt_fp, 0, "ONT 40u 30x WT false positives {wt_fp}/25");

    let hom = ont_40u_reads(&fx, (&wt, &dup_c), (true, true), 42);
    let rm_hom = genotype_locus(&fx.spec, &fx.ref_ctx, &hom, &cfg, None).repeat_mut;
    assert_eq!(rm_hom.status, RepeatMutStatus::Detected, "{rm_hom:?}");
    assert_eq!(
        rm_hom
            .calls
            .first()
            .map(|c| (c.catalog_id.as_deref(), c.copy_state)),
        Some((Some("dupC"), 2)),
        "{rm_hom:?}"
    );
    Ok(())
}
