//! Two loci sharing a canonical motif split one pool of unplaced pure in-repeat pairs. Anchored
//! IRRs saturate once the repeat outgrows the fragment, so a long and a moderately long
//! expansion look alike in pass 1; the allocation must still end proportional to the pure pairs
//! each locus really produced (sim GLS 300 + TCF4 90: GLS −49, TCF4 +44 before the fix).

use tralala_core::catalog::{LocusSpec, parse_trgt_catalog};
use tralala_core::genotype::{
    AssayMode, GenotypeConfig, GlobalIrrPool, LocusHarvestInput, LocusRefContext, RawReadRecord,
    SampleProfile, deconvolve_global_irr_pool, genotype_locus,
};
use tralala_core::rng::RngStream;
use tralala_core::seq::canonical_motif;

type TestResult = Result<(), Box<dyn std::error::Error>>;

const FLANK: usize = 2_000;
const READ_LEN: usize = 150;

fn read(seq: &[u8], pos0: i64, flag: u16, mate: (i64, i32)) -> RawReadRecord {
    let len = u32::try_from(seq.len()).unwrap_or(150);
    RawReadRecord {
        seq: seq.to_vec(),
        qual: vec![35; seq.len()],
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

/// A read inside the expanded repeat maps to the reference repeat start; one wholly inside it
/// is unmapped and placed at its mate, as bwa leaves it.
fn place(h: usize, rep: (usize, usize), shift: usize) -> (i64, bool) {
    let pure = h >= rep.0 && h + READ_LEN <= rep.1;
    let r = if h < rep.0 {
        h
    } else if h >= rep.1 {
        h - shift
    } else {
        rep.0
    };
    (i64::try_from(r).unwrap_or(0), pure)
}

/// Tiles one haplotype with 300..=500 bp inserts; returns the pure (both mates in-repeat) pairs
/// it did not emit: those reach the sample pool, not the locus.
fn tile(reads: &mut Vec<RawReadRecord>, hap: &[u8], units: usize, tag: &str) -> u32 {
    let rep = (FLANK, FLANK + 3 * units);
    let shift = 3 * units - 60;
    let mut rng = RngStream::new(units as u64, tag);
    let mut pure_pairs = 0;
    for h in (0..hap.len() - 500).step_by(10) {
        let ins = 300 + usize::try_from(rng.below(201)).unwrap_or(0);
        let r2 = h + ins - READ_LEN;
        let ((p1, pure1), (p2, pure2)) = (place(h, rep, shift), place(r2, rep, shift));
        if pure1 && pure2 {
            pure_pairs += 1;
            continue;
        }
        let (s1, s2) = (&hap[h..h + READ_LEN], &hap[r2..r2 + READ_LEN]);
        let (q1, q2) = (if pure1 { p2 } else { p1 }, if pure2 { p1 } else { p2 });
        let tlen = if pure1 || pure2 {
            0
        } else {
            i32::try_from(q2 + 150 - q1).unwrap_or(0)
        };
        let mut m1 = read(
            s1,
            q1,
            0x1 | 0x20 | 0x40 | if pure1 { 0x4 } else { 0 },
            (q2, tlen),
        );
        let mut m2 = read(
            s2,
            q2,
            0x1 | 0x10 | 0x80 | if pure2 { 0x4 } else { 0 },
            (q1, -tlen),
        );
        for (m, pure) in [(&mut m1, pure1), (&mut m2, pure2)] {
            m.qname = format!("{tag}_{h}").into_bytes();
            if pure {
                (m.mapq, m.cigar_ops) = (0, Vec::new());
            }
        }
        reads.extend([m1, m2]);
    }
    pure_pairs
}

type Locus = (LocusSpec, LocusRefContext, [Vec<u8>; 2]);

fn locus(id: &str, seed: u64) -> Result<Locus, String> {
    locus_on("chr1", id, seed)
}

fn locus_on(chrom: &str, id: &str, seed: u64) -> Result<Locus, String> {
    let mut rng = RngStream::new(seed, "SHARED_POOL_FLANK");
    let mut flank = || -> Vec<u8> {
        (0..FLANK)
            .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
            .collect()
    };
    let (lf, rf) = (flank(), flank());
    let bed = format!(
        "{chrom}\t{FLANK}\t{}\tID={id};MOTIFS=CAG;STRUC=(CAG)n\n",
        FLANK + 60
    );
    let spec = parse_trgt_catalog(&bed)
        .map_err(|e| e.to_string())?
        .remove(0);
    let window = [lf.as_slice(), &b"CAG".repeat(20), &rf].concat();
    let ctx = LocusRefContext::from_window(&spec, 0, &window).map_err(|e| e.to_string())?;
    Ok((spec, ctx, [lf, rf]))
}

/// Long-locus share of the pooled pure pairs: (allocated, true).
fn long_share(short_units: usize) -> Result<(f64, f64), String> {
    let mut pool = GlobalIrrPool::default();
    let mut truth = Vec::new();
    let mut loci = Vec::new();
    for (id, seed, long) in [("LONG", 11, 300), ("SHORT", 12, short_units)] {
        let (spec, ctx, [lf, rf]) = locus(id, seed)?;
        let mut reads = Vec::new();
        let mut pure = 0;
        for (k, units) in [20, long].into_iter().enumerate() {
            let hap = [lf.as_slice(), &b"CAG".repeat(units), &rf].concat();
            pure += tile(&mut reads, &hap, units, &format!("{id}{k}"));
        }
        truth.push(pure);
        loci.push((spec, ctx, reads));
    }
    pool.counts_by_motif
        .insert(canonical_motif(b"CAG"), truth.iter().sum());
    let inputs: Vec<LocusHarvestInput<'_>> = loci
        .iter()
        .map(|(locus, ref_ctx, reads)| LocusHarvestInput {
            locus,
            ref_ctx,
            reads,
        })
        .collect();
    let cfg = GenotypeConfig::default();
    let allocs = deconvolve_global_irr_pool(&inputs, &cfg, &pool);
    let key = canonical_motif(b"CAG");
    let got: Vec<u32> = allocs
        .iter()
        .map(|a| a.get(&key).copied().unwrap_or(0))
        .collect();
    // The deconvolver also pools pairs the classifier finds pure inside each window: since
    // ws-42e they hold the junction reads anchored within the pooled flank band, each locus's
    // own pure pairs.
    let local: Vec<u32> = loci
        .iter()
        .map(|(l, c, r)| genotype_locus(l, c, r, &cfg, None).read_counts.paired_irr)
        .collect();
    let pooled = truth.iter().sum::<u32>() + local.iter().sum::<u32>();
    if got.iter().sum::<u32>() != pooled {
        return Err(format!(
            "alloc {got:?} does not sum to the pool total {pooled}"
        ));
    }
    let got: Vec<f64> = got.into_iter().map(f64::from).collect();
    let own = |i: usize| f64::from(truth[i] + local[i]);
    let want = own(0) / (own(0) + own(1));
    Ok((got[0] / (got[0] + got[1]), want))
}

#[test]
fn shared_motif_pool_ends_proportional_to_true_pure_pairs() -> TestResult {
    // GLS 300 + TCF4 90 and GLS 300 + GLS-like 150: the shorter locus has spanning evidence.
    for short_units in [90, 150] {
        let (have, want) = long_share(short_units)?;
        assert!(
            (want - have).abs() < 0.08,
            "300 vs {short_units}: long-locus share {have:.3}, true {want:.3}"
        );
    }
    Ok(())
}

/// Pure CAG pairs bwa parks on another CAG tract: mapped, clipped to its 60 bp reference repeat
/// with a few flank bases, and no flank read beside them (GLS pairs at `FECD3_TCF4`).
fn parked_pairs(n: usize) -> Vec<RawReadRecord> {
    let seq = b"CAG".repeat(50);
    let pos0 = i64::try_from(FLANK).unwrap_or(0) - 6;
    (0..n)
        .flat_map(|k| {
            let mut m1 = read(&seq, pos0, 0x1 | 0x2 | 0x20 | 0x40, (pos0, 0));
            let mut m2 = read(&seq, pos0, 0x1 | 0x2 | 0x10 | 0x80, (pos0, 0));
            for m in [&mut m1, &mut m2] {
                m.qname = format!("parked_{k}").into_bytes();
                (m.end0, m.cigar_ops) = (pos0 + 66, vec![66 << 4, (84 << 4) | 4]);
            }
            [m1, m2]
        })
        .collect()
}

/// `LONG` (20/300 CAG)'s allocation from a pool of the pure pairs it lost, next to an optional
/// same-motif locus on `parked_chrom` whose window holds only `parked` pure pairs.
fn long_alloc(parked_chrom: Option<&str>, parked: usize) -> Result<u32, String> {
    let (spec, ctx, [lf, rf]) = locus("LONG", 11)?;
    let mut reads = Vec::new();
    let mut lost = 0;
    for (k, units) in [20, 300].into_iter().enumerate() {
        let hap = [lf.as_slice(), &b"CAG".repeat(units), &rf].concat();
        lost += tile(&mut reads, &hap, units, &format!("LONG{k}"));
    }
    let mut loci = vec![(spec, ctx, reads)];
    if let Some(chrom) = parked_chrom {
        let (spec, ctx, _) = locus_on(chrom, "PARKED", 12)?;
        loci.push((spec, ctx, parked_pairs(parked)));
    }
    let mut pool = GlobalIrrPool::default();
    pool.counts_by_motif.insert(canonical_motif(b"CAG"), lost);
    let inputs: Vec<LocusHarvestInput<'_>> = loci
        .iter()
        .map(|(locus, ref_ctx, reads)| LocusHarvestInput {
            locus,
            ref_ctx,
            reads,
        })
        .collect();
    let allocs = deconvolve_global_irr_pool(&inputs, &GenotypeConfig::default(), &pool);
    Ok(allocs[0]
        .get(&canonical_motif(b"CAG"))
        .copied()
        .unwrap_or(0))
}

#[test]
fn pure_pairs_parked_at_a_flankless_same_motif_locus_reach_the_anchored_locus() -> TestResult {
    // The parked window looks like an amplicon (every read starts alike) on chr1 and is not
    // genotyped at all on chrY in an XX sample; either way its pairs belong to the pool.
    let alone = long_alloc(None, 0)?;
    for chrom in ["chr1", "chrY"] {
        let with = long_alloc(Some(chrom), 12)?;
        assert_eq!(
            with,
            alone + 12,
            "{chrom}: LONG {alone} alone, {with} beside parked"
        );
    }
    Ok(())
}

#[test]
fn fixed_ends_only_mark_an_amplicon_when_they_reach_the_flanks() -> TestResult {
    let (spec, ctx, [lf, rf]) = locus("AMP", 13)?;
    let cfg = GenotypeConfig::default();
    let assay =
        |reads: &[RawReadRecord]| SampleProfile::calibrate(reads, &spec, &ctx, 2, &cfg).assay;
    // Primer to primer, 40 bp of flank on each side of the 60 bp repeat.
    let amplicon =
        [lf.as_slice(), &b"CAG".repeat(20), &rf].concat()[FLANK - 40..FLANK + 100].to_vec();
    let pos0 = i64::try_from(FLANK).unwrap_or(0) - 40;
    let reads: Vec<RawReadRecord> = (0..12)
        .flat_map(|k| {
            [0x1 | 0x2 | 0x20 | 0x40, 0x1 | 0x2 | 0x10 | 0x80].map(|flag| RawReadRecord {
                qname: format!("amp_{k}").into_bytes(),
                ..read(&amplicon, pos0, flag, (pos0, 140))
            })
        })
        .collect();
    assert_eq!(assay(&reads), AssayMode::Amplicon);
    assert_eq!(assay(&parked_pairs(12)), AssayMode::Wgs);
    Ok(())
}
