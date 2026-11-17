//! A spanning pair's repeat-side read that reads through the repeat into a near-motif far flank
//! bounds the allele from above, as a flanking partial's tail does (WS-3L, TCF4 v3 25/39 called
//! 25/41: `(GAG)n` before `(CAG)n` anchors no read, so the long allele has no enclosing read).

use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::genotype::{
    GenotypeConfig, LocusCall, LocusRefContext, RawReadRecord, ShortModelParams, genotype_locus,
};
use tralala_core::rng::RngStream;

type TestResult = Result<(), Box<dyn std::error::Error>>;

const FLANK: usize = 2_000;
const READ_LEN: usize = 150;
const REF_UNITS: usize = 25;
const UNIT: &[u8] = b"CAG";
/// TCF4's left flank end: a near-motif piece no read end anchors in.
const NEAR: &[u8] = b"GAGGAGGAGGAGGAGAAGGAGGAGGAGGAGGAGGAG";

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

/// Error-free pairs (1–40 bp steps, insert 380–459 bp, ~15x per copy) over one haplotype;
/// reads starting inside the repeat are placed at the repeat start, as an aligner would.
fn tile(
    flanks: (&[u8], &[u8]),
    units: usize,
    tag: &str,
    rng: &mut RngStream,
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
    let mut out = Vec::new();
    let mut h = 200_usize;
    while h + 460 < hap.len() - 200 {
        let ins = 380 + usize::try_from(rng.below(80)).unwrap_or(0);
        let r2s = h + ins - READ_LEN;
        let (p1, p2) = (to_ref(h), to_ref(r2s));
        let tlen = i32::try_from(p2 + 150 - p1).unwrap_or(400);
        let mut a = read(&hap[h..h + READ_LEN], p1, 0x63, (p2, tlen));
        let mut b = read(&hap[r2s..r2s + READ_LEN], p2, 0x93, (p1, -tlen));
        // As bwa does (TCF4 v3 `56S95M`): an expanded read opening in the near-motif piece
        // clips it and starts at the repeat, so no coordinate places its junction.
        for (r, s) in [(&mut a, h), (&mut b, r2s)] {
            if units > REF_UNITS && (FLANK - NEAR.len()..FLANK).contains(&s) {
                let clip = u32::try_from(FLANK - s).unwrap_or(0);
                (r.pos0, r.lead_soft_clip) = (to_ref(FLANK), clip);
                r.cigar_ops = vec![(clip << 4) | 4, (150 - clip) << 4];
            }
        }
        a.qname = format!("{tag}_{h}").into_bytes();
        b.qname.clone_from(&a.qname);
        out.extend([a, b]);
        h += 1 + usize::try_from(rng.below(40)).unwrap_or(0);
    }
    out
}

fn call(
    units: (usize, usize),
    seed: u64,
    cfg: &GenotypeConfig,
) -> Result<LocusCall, Box<dyn std::error::Error>> {
    let end = FLANK + UNIT.len() * REF_UNITS;
    let bed = format!("chr18\t{FLANK}\t{end}\tID=NEAR;MOTIFS=CAG;STRUC=(CAG)n\n");
    let locus = parse_trgt_catalog(&bed)?.remove(0);
    let mut rng = RngStream::new(seed, "tralala-caller/1\0");
    let left = [random_seq(FLANK - NEAR.len(), &mut rng), NEAR.to_vec()].concat();
    let right = [b"T".to_vec(), random_seq(FLANK - 1, &mut rng)].concat();
    let window = [left.as_slice(), &UNIT.repeat(REF_UNITS), &right].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    let mut rr = RngStream::new(seed, "FAR_SPAN_READS");
    let fl = (left.as_slice(), right.as_slice());
    let mut reads = tile(fl, units.0, "c1", &mut rr);
    reads.extend(tile(fl, units.1, "c2", &mut rr));
    Ok(genotype_locus(&locus, &ref_ctx, &reads, cfg, None))
}

/// Seeds `1..=n` whose call is not 25/39, junction refinement off (this tests the far tail) and
/// the R10 posterior median on at its old `0.20` gate: WS-7B turned it off by default, and with
/// it off both arms call 24/24 here, so the far tail's bound has nothing left to fix.
fn off_seeds(n: u64, far_min_llr: f64) -> Result<Vec<String>, Box<dyn std::error::Error>> {
    let mut cfg = GenotypeConfig::default();
    cfg.short_model.junction_refine_max_units = 0;
    cfg.short_model.median_min_map_mass = 0.20;
    cfg.short_model.spanning_far_min_llr = far_min_llr;
    let mut got = Vec::new();
    for seed in 1..=n {
        let r: Vec<u32> = call((25, 39), seed, &cfg)?
            .alleles
            .iter()
            .map(|a| a.repcn)
            .collect();
        if r != [25, 39] {
            got.push(format!("seed {seed}: {r:?}"));
        }
    }
    Ok(got)
}

/// The 39-unit allele (117 bp) fits no read with both anchors; its repeat-side reads show the
/// `GAG` flank past 39 units, which a 40-unit or longer allele cannot explain. With junction
/// refinement off, 24 seeds: the far tail on misses 2 (12, 21), off misses 3 (13: 25/40).
#[test]
fn far_flank_in_spanning_read_bounds_the_long_allele() -> TestResult {
    let on = off_seeds(24, ShortModelParams::default().spanning_far_min_llr)?;
    let off = off_seeds(24, f64::INFINITY)?;
    assert!(on.len() < off.len(), "far tail on {on:?} vs off {off:?}");
    Ok(())
}
