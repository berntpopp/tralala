use super::{single_motif_purity, single_phase_purity};
use crate::num::u32_to_f64;
use crate::rng::RngStream;
use crate::seq::{normalize_base, revcomp_bytes};

/// The original O(p·L) scan, kept as the parity reference for the counting-table version.
fn reference(seq: &[u8], motif: &[u8]) -> f64 {
    let p = motif.len();
    if p == 0 || seq.len() < p * 2 {
        return 0.0;
    }
    let valid = seq
        .iter()
        .filter(|&&b| matches!(normalize_base(b), b'A' | b'C' | b'G' | b'T'))
        .count();
    if valid < 24 {
        return 0.0;
    }
    let rc = revcomp_bytes(motif);
    let mut best = 0_u32;
    for cand in [motif, rc.as_slice()] {
        for phase in 0..p {
            let m = seq
                .iter()
                .enumerate()
                .filter(|&(i, &b)| normalize_base(b) == cand[(i + phase) % p])
                .count();
            best = best.max(u32::try_from(m).unwrap_or(0));
        }
    }
    u32_to_f64(best) / u32_to_f64(u32::try_from(valid).unwrap_or(1))
}

/// Bit-exact against the reference on random reads (with N and lowercase) and motifs 1–60 bp,
/// plus near-pure repeats where the phase choice matters.
#[test]
fn counting_table_purity_matches_the_reference_scan() {
    let mut rng = RngStream::new(7, "PURITY_PARITY");
    let alphabet = b"ACGTNacgt";
    for case in 0..400_u32 {
        let p = 1 + usize::try_from(rng.below(60)).unwrap_or(0);
        let motif: Vec<u8> = (0..p)
            .map(|_| alphabet[usize::try_from(rng.below(9)).unwrap_or(0)])
            .collect();
        let len = 20 + usize::try_from(rng.below(160)).unwrap_or(0);
        let seq: Vec<u8> = if case % 2 == 0 {
            (0..len)
                .map(|_| alphabet[usize::try_from(rng.below(9)).unwrap_or(0)])
                .collect()
        } else {
            (0..len)
                .map(|i| {
                    if rng.below(20) == 0 {
                        b'T'
                    } else {
                        motif[(i + 3) % p]
                    }
                })
                .collect()
        };
        let (got, want) = (single_phase_purity(&seq, &motif), reference(&seq, &motif));
        assert!(
            got.to_bits() == want.to_bits(),
            "case {case}: p {p} got {got} want {want}"
        );
    }
}

/// A 1 bp indel 1.2 kb into a 3 kb CCG run (HiFi) shifts the global phase; per-window
/// phases keep it pure (lr2n FRA2A). Inputs up to 2 windows score exactly as before.
#[test]
fn long_runs_score_per_window_phase() {
    let seq = [b"CCG".repeat(400), b"C".to_vec(), b"CCG".repeat(600)].concat();
    assert!(single_phase_purity(&seq, b"CCG") < 0.75);
    assert!(single_motif_purity(&seq, b"CCG", 150) > 0.99);
    let short = b"CCG".repeat(100);
    let (a, b) = (
        single_motif_purity(&short, b"CCG", 150),
        single_phase_purity(&short, b"CCG"),
    );
    assert_eq!(a.to_bits(), b.to_bits());
}

/// RUNX2's five 3 bp units make ~3,900 chains to 15 bp, past the 2,048 cap: every
/// four-unit run must still be scored, the first unit's included.
#[test]
fn five_codon_units_keep_every_four_unit_run() {
    let units: Vec<Vec<u8>> = ["CAA", "CAG", "GCA", "GCG", "GCT"]
        .iter()
        .map(|u| u.as_bytes().to_vec())
        .collect();
    let mut kmers = super::short_unit_tuple_kmers(&units);
    kmers.sort_unstable();
    let mut missing = 0_usize;
    for n in 0..625_usize {
        let run: Vec<u8> = (0..4)
            .flat_map(|d| units[n.div_euclid(5_usize.pow(d)) % 5].clone())
            .collect();
        crate::seq::for_each_canonical_kmer(&run, 12, |_, k, _| {
            let found = u32::try_from(k).is_ok_and(|k| kmers.binary_search(&k).is_ok());
            missing += usize::from(!found);
        });
    }
    assert_eq!(missing, 0);
}

#[test]
fn cached_best_irr_purity_matches_uncached_scan_on_muc1_and_switch_motifs() -> Result<(), String> {
    use crate::catalog::load_pack_json;
    let muc1 = load_pack_json(
        include_str!("../../../../packs/ADTKD_MUC1/pack.json"),
        "hg38",
    )
    .map_err(|e| e.to_string())?;
    let uk = super::UnitKmers::from_locus(&muc1);
    let mut rng = RngStream::new(99, "MUC1_IRR_PARITY");
    let unit = &muc1.canonical_motifs[0];
    let mut samples = vec![
        unit.repeat(3),
        b"AAGGG".repeat(30),
        b"CCCTCT".repeat(25),
        [&unit[..40], b"ACGTACGTACGT", &unit[..60], &unit[..40]].concat(),
    ];
    for _ in 0..80 {
        let s: Vec<u8> = (0..150)
            .map(|i| {
                if rng.below(10) == 0 {
                    b"ACGTN"[usize::try_from(rng.below(5)).unwrap_or(0)]
                } else if rng.below(3) == 0 {
                    unit[i % unit.len()]
                } else {
                    b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)]
                }
            })
            .collect();
        samples.push(s);
    }
    for seq in &samples {
        let got = super::best_irr_motif_purity_with_kmers(seq, &muc1, Some(&uk), 150);
        let mut want: Option<(Vec<u8>, f64)> = None;
        for cm in &muc1.canonical_motifs {
            let pur = single_phase_purity(seq, cm);
            if pur >= 0.75 && want.as_ref().is_none_or(|(_, bp)| pur > *bp) {
                want = Some((cm.clone(), pur));
            }
        }
        for &sw in super::NOVEL_SWITCH_CANDIDATES {
            let pur = single_phase_purity(seq, sw);
            if pur >= 0.85 && want.as_ref().is_none_or(|(_, bp)| pur > *bp + 0.05) {
                want = Some((crate::seq::canonical_motif(sw), pur));
            }
        }
        if want.as_ref().is_none_or(|(_, bp)| *bp < 0.88)
            && let Some(cm0) = muc1.canonical_motifs.first()
        {
            let cov = uk.base_coverage(seq);
            if cov >= 0.78 && want.as_ref().is_none_or(|(_, bp)| cov > *bp) {
                want = Some((cm0.clone(), cov));
            }
        }
        assert_eq!(
            got.as_ref().map(|(m, p)| (m.as_slice(), p.to_bits())),
            want.as_ref().map(|(m, p)| (m.as_slice(), p.to_bits()))
        );
    }
    Ok(())
}
