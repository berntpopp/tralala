//! PCR-free stutter on short-read hets and normals (v3 sim: 0.002 slips per unit, 35% of them
//! expansions, one slip per molecule). Few reads enclose a ~120 bp long allele, so one slipped
//! enclosing molecule can move it a unit (v3/tune `FRA2A_AFF3` 20/38: enclosing 38 and a
//! stutter-plus 39, called 39). Over 800 calls (seeds 1-200) the MAP is exact on 765 with
//! stutter vs 790 without; most of that gap is one stutter read among one or two enclosing
//! reads, which no length model can tell from the allele (WS-3E).

use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::genotype::{GenotypeConfig, LocusRefContext, RawReadRecord, genotype_locus};
use tralala_core::rng::RngStream;

type TestResult = Result<(), Box<dyn std::error::Error>>;

const FLANK: usize = 2_000;
const READ_LEN: usize = 150;
const REF_UNITS: usize = 30;
const UNIT: &[u8] = b"CAG";
const SLIP_PER_UNIT: f64 = 0.002;
const EXPANSION_SHARE: f64 = 0.35;

fn random_seq(len: usize, rng: &mut RngStream) -> Vec<u8> {
    (0..len)
        .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
        .collect()
}

fn read(seq: &[u8], pos0: i64, flag: u16, mate: (i64, i32)) -> RawReadRecord {
    let len = u32::try_from(seq.len()).unwrap_or(150);
    RawReadRecord {
        seq: seq.to_vec(),
        qual: vec![37; seq.len()],
        ref_id: 0,
        pos0,
        end0: pos0 + i64::from(len),
        mapq: 60,
        flag,
        next_ref_id: 0,
        next_pos0: mate.0,
        tlen: mate.1,
        cigar_ops: vec![len << 4],
        ..RawReadRecord::default()
    }
}

/// The molecule's unit count: one slip of one unit with chance `units * SLIP_PER_UNIT`.
fn slipped(units: usize, rng: &mut RngStream) -> usize {
    let p = SLIP_PER_UNIT * f64::from(u32::try_from(units).unwrap_or(0));
    if rng.unit_f64() >= p {
        units
    } else if rng.unit_f64() < EXPANSION_SHARE {
        units + 1
    } else {
        units - 1
    }
}

/// One error-free pair (insert 380-459 bp) from a molecule of `units`, starting `h` bp into it;
/// reads starting inside the repeat are placed at the repeat start, as an aligner would.
fn pair(
    flanks: (&[u8], &[u8]),
    (units, h): (usize, usize),
    tag: &str,
    ins: usize,
) -> Vec<RawReadRecord> {
    let hap = [flanks.0, &UNIT.repeat(units), flanks.1].concat();
    let rep = (FLANK, FLANK + UNIT.len() * units);
    let to_ref = |h: usize| {
        let r = if h < rep.0 {
            h
        } else if h >= rep.1 {
            h - rep.1 + FLANK + UNIT.len() * REF_UNITS
        } else {
            rep.0
        };
        i64::try_from(r).unwrap_or(0)
    };
    let r2s = h + ins - READ_LEN;
    let (p1, p2) = (to_ref(h), to_ref(r2s));
    let tlen = i32::try_from(p2 + 150 - p1).unwrap_or(400);
    let mut a = read(
        &hap[h..h + READ_LEN],
        p1,
        0x1 | 0x2 | 0x20 | 0x40,
        (p2, tlen),
    );
    let mut b = read(
        &hap[r2s..r2s + READ_LEN],
        p2,
        0x1 | 0x2 | 0x10 | 0x80,
        (p1, -tlen),
    );
    a.qname = format!("{tag}_{h}").into_bytes();
    b.qname.clone_from(&a.qname);
    vec![a, b]
}

/// Pairs every 1-40 bp over one haplotype of `units`, each from its own (maybe slipped) molecule.
fn tile(
    flanks: (&[u8], &[u8]),
    units: usize,
    tag: &str,
    rng: &mut RngStream,
) -> Vec<RawReadRecord> {
    let mut out = Vec::new();
    let mut h = 200_usize;
    while h + 460 < 2 * FLANK + UNIT.len() * units - 200 {
        let ins = 380 + usize::try_from(rng.below(80)).unwrap_or(0);
        let mol = slipped(units, rng);
        out.extend(pair(flanks, (mol, h), tag, ins));
        h += 1 + usize::try_from(rng.below(40)).unwrap_or(0);
    }
    out
}

fn call(truth: (usize, usize), seed: u64) -> Result<Vec<u32>, Box<dyn std::error::Error>> {
    let end = FLANK + UNIT.len() * REF_UNITS;
    let bed = format!("chr8\t{FLANK}\t{end}\tID=STU;MOTIFS=CAG;STRUC=(CAG)n\n");
    let mut locus = parse_trgt_catalog(&bed)?.remove(0);
    let mut rng = RngStream::new(seed, "STUTTER_FLANK");
    let (left, right) = (random_seq(FLANK, &mut rng), random_seq(FLANK, &mut rng));
    locus.start0 = FLANK as u64;
    locus.end = end as u64;
    let window = [left.as_slice(), &UNIT.repeat(REF_UNITS), &right].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    let mut rr = RngStream::new(seed, "STUTTER_READS");
    let mut reads = tile((&left, &right), truth.0, "h1", &mut rr);
    reads.extend(tile((&left, &right), truth.1, "h2", &mut rr));
    let c = genotype_locus(&locus, &ref_ctx, &reads, &GenotypeConfig::default(), None);
    let mut got: Vec<u32> = c.alleles.iter().map(|a| a.repcn).collect();
    got.sort_unstable();
    Ok(got)
}

#[test]
fn stutter_molecules_do_not_move_a_long_het_allele() -> TestResult {
    let mut misses = Vec::new();
    let mut n = 0;
    for truth in [(25, 39), (24, 40), (20, 38), (19, 36)] {
        for seed in 1_u64..=12 {
            let got = call(truth, seed)?;
            let want = [u32::try_from(truth.0)?, u32::try_from(truth.1)?];
            n += 1;
            if got != want {
                misses.push(format!("{truth:?} seed {seed}: {got:?}"));
            }
        }
    }
    assert!(misses.len() <= 4, "misses {}/{n}: {misses:?}", misses.len());
    Ok(())
}

/// Short normals (v3/tune OPMD 10/10, SPD1 15/15, HOXA13-II 12/12 called 10/11, 15/16, 12/15 at
/// the `5e-4` prior): one or two stutter-plus reads must not make a homozygote a het. A 9:1
/// contraction split prices each expansion read 3.5x below the 35% the sim (an HG002 PCR-free
/// fit) uses.
#[test]
fn stutter_plus_reads_do_not_make_a_short_normal_het() -> TestResult {
    let mut hets = Vec::new();
    for units in [10, 12, 15] {
        for seed in 1_u64..=300 {
            let got = call((units, units), seed)?;
            if got.first() != got.last() {
                hets.push(format!("{units} seed {seed}: {got:?}"));
            }
        }
    }
    assert!(hets.len() <= 7, "hom->het {}/900: {hets:?}", hets.len());
    Ok(())
}
