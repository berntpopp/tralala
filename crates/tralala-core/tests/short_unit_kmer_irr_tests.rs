//! Unit-k-mer in-repeat mates on a mixed-unit pack (`RCPS_EIF4A3`: `B`/`A` reference branch,
//! `C`-unit pathogenic class; `A` and `C` differ by one base).
//!
//! Such a mate carries the locus's first motif (`C`) as its label whatever its units. A `C`
//! mate is ~0.9 covered by the reference branch's 12-mers too, so placing every covered mate on
//! the reference branch let it absorb a real expansion's mates (sim: 2 of 3 carriers missed).
//! Only a branch within `kmer_cover_tolerance` of the mate's best coverage places it.

use std::{fs, path::PathBuf};

use tralala_core::catalog::load_pack_json;
use tralala_core::genotype::{GenotypeConfig, LocusRefContext, RawReadRecord, genotype_locus};
use tralala_core::rng::RngStream;

type TestResult = Result<(), Box<dyn std::error::Error>>;

const FLANK: usize = 2_000;
const READ_LEN: usize = 151;
const A: &[u8] = b"CCTCGCTGTGCCGCTGCCGA";
const B: &[u8] = b"CCTCGCTGCCGCTGCCGA";
const C: &[u8] = b"CCTCGCTGCGCCGCTGCCGA";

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

/// Error-free pairs (1-60 bp steps, insert 380-459 bp) over one haplotype; reads starting
/// inside the repeat are placed at the repeat start, as an aligner would.
fn tile(
    (left, right): (&[u8], &[u8]),
    (body, ref_len): (&[u8], usize),
    tag: &str,
    rng: &mut RngStream,
) -> Vec<RawReadRecord> {
    let hap = [left, body, right].concat();
    let rep = (FLANK, FLANK + body.len());
    let to_ref = |h: usize| {
        let r = if h < rep.0 {
            h
        } else if h >= rep.1 {
            h - rep.1 + FLANK + ref_len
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
        let tlen = i32::try_from(p2 + 151 - p1).unwrap_or(400);
        let mut a = read(&hap[h..h + READ_LEN], p1, 0x63, (p2, tlen));
        let mut b = read(&hap[r2s..r2s + READ_LEN], p2, 0x93, (p1, -tlen));
        a.qname = format!("{tag}_{h}").into_bytes();
        b.qname.clone_from(&a.qname);
        out.extend([a, b]);
        h += 1 + usize::try_from(rng.below(60)).unwrap_or(0);
    }
    out
}

/// One string per seed whose larger called allele is below 14 units, for a het `short` / `long`
/// body over the 7-unit reference (`B A B A A A A`).
fn expansion_misses(short: &[u8], long: &[u8], tag: &str) -> Result<Vec<String>, String> {
    let pack = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../packs/RCPS_EIF4A3/pack.json");
    let json = fs::read_to_string(pack).map_err(|e| e.to_string())?;
    let mut locus = load_pack_json(&json, "hg38").map_err(|e| e.to_string())?;
    let ref_body = [B, A, B, A, A, A, A].concat();
    locus.start0 = FLANK as u64;
    locus.end = (FLANK + ref_body.len()) as u64;
    let mut misses = Vec::new();
    for seed in [1_u64, 2, 3] {
        let mut rng = RngStream::new(seed, &format!("{tag}_FLANK"));
        let (left, right) = (random_seq(FLANK, &mut rng), random_seq(FLANK, &mut rng));
        let window = [left.as_slice(), &ref_body, &right].concat();
        let ref_ctx =
            LocusRefContext::from_window(&locus, 0, &window).map_err(|e| e.to_string())?;
        let mut rr = RngStream::new(seed, &format!("{tag}_READS"));
        let flanks = (left.as_slice(), right.as_slice());
        let mut reads = tile(flanks, (short, ref_body.len()), "h1", &mut rr);
        reads.extend(tile(flanks, (long, ref_body.len()), "h2", &mut rr));
        let c = genotype_locus(&locus, &ref_ctx, &reads, &GenotypeConfig::default(), None);
        let n: Vec<u32> = c.alleles.iter().map(|a| a.repcn).collect();
        if n.iter().max().copied().unwrap_or(0) < 14 {
            misses.push(format!("seed {seed}: {n:?} GQ {}", c.gq));
        }
    }
    Ok(misses)
}

/// (i) A het `c_expanded` allele (`B A C13 A`, 16 units) over a 7-unit one is called expanded.
#[test]
fn a_c_unit_expansion_is_not_absorbed_by_the_reference_branch() -> TestResult {
    let normal = [B, A, B, A, A, A, A].concat();
    let expanded = [B, A, &C.repeat(13), A].concat();
    let misses = expansion_misses(&normal, &expanded, "EIF_C")?;
    assert!(misses.is_empty(), "C expansion misses: {misses:?}");
    Ok(())
}

/// (ii) A default-class `A` expansion (`B A B A13 A`, 17 units) over a 10-unit allele still
/// reaches the pathogenic band: the `C` class must not take its `A` mates (sim 10/16 → 8/17).
#[test]
fn an_a_unit_expansion_is_not_absorbed_by_the_c_class() -> TestResult {
    let normal = [B, A, B, &A.repeat(6), A].concat();
    let expanded = [B, A, B, &A.repeat(13), A].concat();
    let misses = expansion_misses(&normal, &expanded, "EIF_A")?;
    assert!(misses.is_empty(), "A expansion misses: {misses:?}");
    Ok(())
}
