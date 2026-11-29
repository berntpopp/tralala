//! #101: a het `SNV` inside a short-read tract keeps the allele length, so both alleles sit on
//! one length state and were built from the same reads: one sequence twice, `1/1` or `0/0`.

#[path = "short_common.rs"]
mod short_common;
use short_common::{
    SynthShortWindow, add_flank_background_pairs, make_non_repetitive_flank,
    tile_haplotype_short_pairs,
};

use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::genotype::{GenotypeConfig, LocusRefContext, genotype_locus};

type TestResult = Result<(), Box<dyn std::error::Error>>;

/// A GIAB HG002 het-`SNV` locus with its hg38 junctions: the tract and its `SNV` allele.
struct Case {
    motif: &'static str,
    tract: &'static [u8],
    snv: (usize, u8),
    edges: (&'static [u8], &'static [u8]),
}

impl Case {
    fn snv_allele(&self) -> Vec<u8> {
        let mut a = self.tract.to_vec();
        a[self.snv.0] = self.snv.1;
        a
    }
}

const CASES: [Case; 2] = [
    // chr1_2843226 (AT)8, A>T at the last A.
    Case {
        motif: "AT",
        tract: b"ATATATATATATATAT",
        snv: (14, b'T'),
        edges: (b"TAGGCATGCTTGCA", b"TTTTGAGACGGAGT"),
    },
    // chr1_45352731 (TG)9, G>A at the last base.
    Case {
        motif: "TG",
        tract: b"TGTGTGTGTGTGTGTGTG",
        snv: (17, b'A'),
        edges: (b"GTATAGGAGACACT", b"GGGGGAGTATCTGT"),
    },
];

fn window(case: &Case) -> Result<SynthShortWindow, Box<dyn std::error::Error>> {
    let left_flank = [make_non_repetitive_flank(1_986, 101), case.edges.0.to_vec()].concat();
    let right_flank = [case.edges.1.to_vec(), make_non_repetitive_flank(1_986, 7)].concat();
    let (m, end) = (case.motif, 2_000 + case.tract.len());
    let bed = format!("chr1\t2000\t{end}\tID=SH;MOTIFS={m};STRUC=({m})n\n");
    let locus = parse_trgt_catalog(&bed)?.remove(0);
    let seq = [left_flank.as_slice(), case.tract, &right_flank].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &seq)?;
    Ok(SynthShortWindow {
        locus,
        ref_ctx,
        left_flank,
        right_flank,
    })
}

/// The called alleles' sequences, sorted, for two haplotypes at even read support, the second
/// read at base quality `q2`.
fn call(
    case: &Case,
    haps: [&[u8]; 2],
    q2: u8,
) -> Result<Vec<Option<Vec<u8>>>, Box<dyn std::error::Error>> {
    let win = window(case)?;
    let mut reads = Vec::new();
    add_flank_background_pairs(&mut reads, &win, 100, 420);
    for (i, hap) in haps.iter().enumerate() {
        tile_haplotype_short_pairs(&mut reads, &win, hap, &format!("h{i}"), (20, 420));
    }
    for r in reads.iter_mut().filter(|r| r.qname.starts_with(b"h1")) {
        r.qual.fill(q2);
    }
    let cfg = GenotypeConfig::default();
    let c = genotype_locus(&win.locus, &win.ref_ctx, &reads, &cfg, None);
    let mut got: Vec<_> = c.alleles.iter().map(|a| a.alt_seq.clone()).collect();
    got.sort();
    Ok(got)
}

fn sorted(mut v: Vec<Option<Vec<u8>>>) -> Vec<Option<Vec<u8>>> {
    v.sort();
    v
}

/// A het `SNV`: one reference allele and one `SNV` allele, both at the reference length.
#[test]
fn het_snv_keeps_both_sequences() -> TestResult {
    for case in &CASES {
        let snv = case.snv_allele();
        let want = sorted(vec![Some(case.tract.to_vec()), Some(snv.clone())]);
        assert_eq!(call(case, [case.tract, &snv], 35)?, want, "{}", case.motif);
    }
    Ok(())
}

/// A hom `SNV` stays two `SNV` alleles, and a reference sample two reference alleles.
#[test]
fn hom_snv_and_reference_stay_homozygous() -> TestResult {
    for case in &CASES {
        let snv = case.snv_allele();
        let m = case.motif;
        assert_eq!(
            call(case, [&snv, &snv], 35)?,
            vec![Some(snv.clone()); 2],
            "{m}"
        );
        let tract = Some(case.tract.to_vec());
        assert_eq!(call(case, [case.tract; 2], 35)?, vec![tract; 2], "{m}");
    }
    Ok(())
}

/// An `SNV` read only at `Q11`, the bin real HG002 strand-specific errors fell in, is no het.
#[test]
fn low_quality_snv_reads_stay_reference() -> TestResult {
    for case in &CASES {
        let tract = Some(case.tract.to_vec());
        let got = call(case, [case.tract, &case.snv_allele()], 11)?;
        assert_eq!(got, vec![tract; 2], "{}", case.motif);
    }
    Ok(())
}
