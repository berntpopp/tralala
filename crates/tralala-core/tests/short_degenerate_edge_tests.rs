//! WS-2K: a degenerate motif absorbs junk read bases as units. A `GCN` unit matches any third
//! base, so random GC-rich sequence fits it 1 in 8 times per unit; read ends replaced by such
//! junk (at Q30, as real mismatching read ends are) extended partials and enclosing reads past
//! the allele, and a homozygous polyalanine tract (HPE5 ZIC2 prime3) was called heterozygous.

use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::genotype::{GenotypeConfig, LocusRefContext, RawReadRecord, genotype_locus};
use tralala_core::rng::RngStream;

type TestResult = Result<(), Box<dyn std::error::Error>>;

const FLANK: usize = 2_000;
const READ_LEN: usize = 150;
const UNITS: usize = 15;

/// GC-rich random sequence (`G`/`C` 0.35 each), like the polyalanine flanks.
fn gc_rich(len: usize, rng: &mut RngStream) -> Vec<u8> {
    (0..len)
        .map(|_| match rng.below(20) {
            0..=6 => b'G',
            7..=13 => b'C',
            14..=16 => b'A',
            _ => b'T',
        })
        .collect()
}

/// A `GCN` tract of `n` units, mostly `GCG` with the other codons sprinkled in.
fn poly_ala(n: usize, rng: &mut RngStream) -> Vec<u8> {
    (0..n)
        .flat_map(|_| {
            let third = *b"GGGACT";
            [
                b'G',
                b'C',
                third[usize::try_from(rng.below(6)).unwrap_or(0)],
            ]
        })
        .collect()
}

fn read(seq: &[u8], pos0: i64, flag: u16, mate: (i64, i32)) -> RawReadRecord {
    let len = u32::try_from(seq.len()).unwrap_or(150);
    RawReadRecord {
        seq: seq.to_vec(),
        qual: vec![30; seq.len()],
        pos0,
        end0: pos0 + i64::from(len),
        mapq: 60,
        flag,
        next_pos0: mate.0,
        tlen: mate.1,
        cigar_ops: vec![len << 4],
        ..RawReadRecord::default()
    }
}

/// FR pairs (1-30 bp steps, insert 340-459 bp) over one haplotype of the reference allele.
fn tile(hap: &[u8], tag: &str, rng: &mut RngStream) -> Vec<RawReadRecord> {
    let mut out = Vec::new();
    let mut h = 200_usize;
    while h + 460 < hap.len() - 200 {
        let ins = 340 + usize::try_from(rng.below(120)).unwrap_or(0);
        let r2s = h + ins - READ_LEN;
        let (p1, p2) = (
            i64::try_from(h).unwrap_or(0),
            i64::try_from(r2s).unwrap_or(0),
        );
        let tlen = i32::try_from(ins).unwrap_or(400);
        let mut a = read(&hap[h..h + READ_LEN], p1, 0x63, (p2, tlen));
        let mut b = read(&hap[r2s..r2s + READ_LEN], p2, 0x93, (p1, -tlen));
        a.qname = format!("{tag}_{h}").into_bytes();
        b.qname.clone_from(&a.qname);
        out.extend([a, b]);
        h += 1 + usize::try_from(rng.below(30)).unwrap_or(0);
    }
    out
}

/// 3'-degraded reads. A read whose sequenced 3' end (the last bases of a forward read, the first
/// of a reverse one) lies within 45 bp past the repeat mostly (85 %) has every base past the
/// repeat replaced by GC-rich junk at Q30, as real mismatching read ends are; a third of the
/// others get a Q2-Q11 tail of 15-40 bp with 20 % substitutions.
fn degrade(r: &mut RawReadRecord, rng: &mut RngStream) {
    let n = r.seq.len();
    let pos0 = usize::try_from(r.pos0).unwrap_or(0);
    let rev = r.flag & 0x10 != 0;
    let past = if rev {
        FLANK.checked_sub(pos0)
    } else {
        (pos0 + n).checked_sub(FLANK + 3 * UNITS)
    };
    if let Some(len) = past.filter(|&l| (1..=45).contains(&l))
        && rng.unit_f64() < 0.85
    {
        let junk = gc_rich(len, rng);
        let at = if rev { 0 } else { n - len };
        r.seq[at..at + len].copy_from_slice(&junk);
    } else if rng.unit_f64() < 0.33 {
        let len = 15 + usize::try_from(rng.below(26)).unwrap_or(0);
        for from3 in 0..len {
            let i = if rev { from3 } else { n - 1 - from3 };
            r.qual[i] = 2 + u8::try_from(rng.below(10)).unwrap_or(0);
            if rng.unit_f64() < 0.2 {
                r.seq[i] = b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)];
            }
        }
    }
}

fn call(
    seed: u64,
    edge_chance_min_llr: Option<f64>,
) -> Result<Vec<u32>, Box<dyn std::error::Error>> {
    let end = FLANK + 3 * UNITS;
    let bed = format!("chr13\t{FLANK}\t{end}\tID=ZIC2_LIKE;MOTIFS=GCN;STRUC=(GCN)n\n");
    let mut locus = parse_trgt_catalog(&bed)?.remove(0);
    locus.start0 = FLANK as u64;
    locus.end = end as u64;
    let mut rng = RngStream::new(seed, "WS2K_GCN");
    let (left, right) = (gc_rich(FLANK, &mut rng), gc_rich(FLANK, &mut rng));
    let (h1, h2) = (poly_ala(UNITS, &mut rng), poly_ala(UNITS, &mut rng));
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &[&left[..], &h1, &right].concat())?;
    let mut reads = tile(&[&left[..], &h1, &right].concat(), "h1", &mut rng);
    reads.extend(tile(&[&left[..], &h2, &right].concat(), "h2", &mut rng));
    for r in &mut reads {
        degrade(r, &mut rng);
    }
    let mut cfg = GenotypeConfig::default();
    if let Some(x) = edge_chance_min_llr {
        cfg.short_model.edge_chance_min_llr = x;
        // The ws-7p unenclosed-allele rule also drops those tails' allele: off for the control.
        cfg.short_model
            .sink_gate
            .no_reads
            .unenclosed_allele_min_expected = 0.0;
    }
    let got = genotype_locus(&locus, &ref_ctx, &reads, &cfg, None);
    let mut units: Vec<u32> = got.alleles.iter().map(|a| a.repcn).collect();
    units.sort_unstable();
    Ok(units)
}

/// Seeds of the panel whose call is not 15/15.
fn het_seeds(edge_chance_min_llr: Option<f64>) -> Result<Vec<String>, Box<dyn std::error::Error>> {
    let mut wrong = Vec::new();
    for seed in 9_000..9_012_u64 {
        let got = call(seed, edge_chance_min_llr)?;
        if got != [15, 15] {
            wrong.push(format!("seed {seed}: {got:?}"));
        }
    }
    Ok(wrong)
}

/// R36 277a2ab (no edge test, as `edge_chance_min_llr = inf`): 4 of 12 seeds heterozygous,
/// 15/22-15/25 from junk-extended tails (with `unenclosed_allele_min_expected = 0`, ws-7p). Since WS-3G (spanning bounds drop far bases the flank
/// explains) 2 of 12 remain without the edge test.
#[test]
fn gcn_homozygote_with_junk_read_ends_stays_homozygous() -> TestResult {
    let wrong = het_seeds(None)?;
    assert!(wrong.is_empty(), "15/15 called {wrong:?}");
    let off = het_seeds(Some(f64::INFINITY))?;
    assert!(
        off.len() >= 2,
        "panel no longer shows the junk absorption: {off:?}"
    );
    Ok(())
}

/// Review of b36d03e: an allele that really carries a non-motif insertion next to its flank
/// (8 bp `TTATCTAT` after the repeat) keeps its enclosing reads, trimmed to the repeat, so its
/// count holds; demoting them to partials made CAG 12/20 read 20/21 and 20/20 a false het.
#[test]
fn flank_insertion_keeps_enclosing_counts() -> TestResult {
    for (motif, unit) in [("CAG", b"CAG"), ("GCN", b"GCG")] {
        for (a, b) in [(12_usize, 20_usize), (20, 20)] {
            let end = FLANK + 3 * 15;
            let bed = format!("chr1\t{FLANK}\t{end}\tID=INS;MOTIFS={motif};STRUC=({motif})n\n");
            let mut locus = parse_trgt_catalog(&bed)?.remove(0);
            locus.start0 = FLANK as u64;
            locus.end = end as u64;
            let mut rng = RngStream::new(u64::try_from(a * 100 + b)?, "WS2K_INS");
            let (left, right) = (gc_rich(FLANK, &mut rng), gc_rich(FLANK, &mut rng));
            let window = [&left[..], &unit.repeat(15), &right].concat();
            let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
            let hap = |n: usize| [&left[..], &unit.repeat(n), b"TTATCTAT", &right].concat();
            let mut reads = tile(&hap(a), "h1", &mut rng);
            reads.extend(tile(&hap(b), "h2", &mut rng));
            let cfg = GenotypeConfig::default();
            let call = genotype_locus(&locus, &ref_ctx, &reads, &cfg, None);
            let mut got: Vec<u32> = call.alleles.iter().map(|x| x.repcn).collect();
            got.sort_unstable();
            let want = [u32::try_from(a)?, u32::try_from(b)?];
            assert_eq!(got, want, "{motif} {a}/{b}");
        }
    }
    Ok(())
}

/// Review of 8d83d90: PCR copies of an enclosing pair whose first 18 repeat bases are junk are one
/// molecule, flagged `0x400` or not, so their identical cut is no recurring insertion: the
/// trimmed reads must not add a short allele to a 15/15 homozygote (8d83d90: 9/15).
#[test]
fn pcr_copies_of_a_junk_read_are_one_molecule() -> TestResult {
    for flag_dup in [true, false] {
        let end = FLANK + 3 * UNITS;
        let bed = format!("chr13\t{FLANK}\t{end}\tID=PCR;MOTIFS=GCN;STRUC=(GCN)n\n");
        let mut locus = parse_trgt_catalog(&bed)?.remove(0);
        locus.start0 = FLANK as u64;
        locus.end = end as u64;
        let mut rng = RngStream::new(77, "WS2K_PCR");
        let (left, right) = (gc_rich(FLANK, &mut rng), gc_rich(FLANK, &mut rng));
        let rep = poly_ala(UNITS, &mut rng);
        let hap = [&left[..], &rep, &right].concat();
        let ref_ctx = LocusRefContext::from_window(&locus, 0, &hap)?;
        let mut reads = tile(&hap, "h1", &mut rng);
        reads.extend(tile(&hap, "h2", &mut rng));
        let (s1, s2) = (FLANK - 40, FLANK + 200);
        let mut seq = hap[s1..s1 + READ_LEN].to_vec();
        seq[40..58].copy_from_slice(&gc_rich(18, &mut rng));
        let (p1, p2) = (i64::try_from(s1)?, i64::try_from(s2)?);
        for copy in 0..8_u16 {
            let dup = if flag_dup && copy > 0 { 0x400 } else { 0 };
            let mut a = read(&seq, p1, 0x63 | dup, (p2, 350));
            let mut b = read(&hap[s2..s2 + READ_LEN], p2, 0x93 | dup, (p1, -350));
            a.qname = format!("pcr_{copy}").into_bytes();
            b.qname.clone_from(&a.qname);
            reads.extend([a, b]);
        }
        let call = genotype_locus(&locus, &ref_ctx, &reads, &GenotypeConfig::default(), None);
        let mut got: Vec<u32> = call.alleles.iter().map(|x| x.repcn).collect();
        got.sort_unstable();
        assert_eq!(got, [15, 15], "dup flagged: {flag_dup}");
    }
    Ok(())
}
