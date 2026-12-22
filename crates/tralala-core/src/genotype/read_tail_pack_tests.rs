//! No shipped pack's own repeat or flanks are cut from a read as an adapter.

use std::error::Error;

use super::without_adapters;
use crate::catalog::{LocusSpec, load_pack_json};
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::{LocusRefContext, RawReadRecord};
use crate::seq::revcomp_bytes;

type TestResult = Result<(), Box<dyn Error>>;

const FLANKS: &str = include_str!("../../tests/fixtures/pack_flanks_hg38.tsv");

/// A pack's locus on its reference window, and `[left flank, tract, right flank]`.
type Placed<'a> = (LocusSpec, LocusRefContext, [&'a [u8]; 3]);

/// The pack of fixture row `line`, placed on the row's bases.
fn placed(line: &str) -> Result<Placed<'_>, Box<dyn Error>> {
    let f: Vec<&str> = line.split('\t').collect();
    let &[id, left, tract, right] = f.as_slice() else {
        return Err(format!("bad line: {line}").into());
    };
    let root = concat!(env!("CARGO_MANIFEST_DIR"), "/../../packs");
    let json = std::fs::read_to_string(format!("{root}/{id}/pack.json"))?;
    let mut locus = load_pack_json(&json, "hg38")?;
    assert_eq!(
        locus.end - locus.start0,
        tract.len() as u64,
        "{id}: the pack moved, refresh the fixture"
    );
    locus.start0 = left.len() as u64;
    locus.end = locus.start0 + tract.len() as u64;
    let window = [left, tract, right].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, window.as_bytes())?;
    let parts = [left.as_bytes(), tract.as_bytes(), right.as_bytes()];
    Ok((locus, ref_ctx, parts))
}

/// `tract` with `n` more copies of the unit of its longest pure run, inside that run.
fn expanded(tract: &[u8], locus: &LocusSpec, n: usize) -> Vec<u8> {
    let run = |at: usize, m: &[u8]| tract[at..].chunks(m.len()).take_while(|c| *c == m).count();
    let longest = (locus.motifs_ref_oriented.iter())
        .filter(|m| !m.is_empty())
        .flat_map(|m| (0..tract.len()).map(move |at| (run(at, m) * m.len(), at, m)))
        .max_by_key(|&(bp, at, _)| (bp, std::cmp::Reverse(at)));
    longest.map_or_else(
        || tract.to_vec(),
        |(_, at, m)| [&tract[..at], &m.repeat(n), &tract[at..]].concat(),
    )
}

/// A read (as sequenced) whose last 20 bases the aligner clipped.
fn clipped(seq: &[u8], reverse: bool) -> RawReadRecord {
    RawReadRecord {
        seq: if reverse {
            revcomp_bytes(seq)
        } else {
            seq.to_vec()
        },
        qual: vec![37; seq.len()],
        flag: if reverse { 0x10 } else { 0 },
        lead_soft_clip: if reverse { 20 } else { 0 },
        trail_soft_clip: if reverse { 0 } else { 20 },
        ..RawReadRecord::default()
    }
}

/// Bases cut from adapter-free reads of `line`'s locus, at every read end from 30 bp before the
/// tract to 130 bp past it: `(reverse, expansion, read end, bases cut)`.
fn cuts(line: &str, p: &ShortModelParams) -> Result<Vec<(bool, usize, usize, usize)>, String> {
    let (locus, ref_ctx, [left, tract, right]) = placed(line).map_err(|e| e.to_string())?;
    let mut cut = Vec::new();
    for more in [0, 20] {
        let allele = expanded(tract, &locus, more);
        let hap = [left, &allele, right].concat();
        for reverse in [false, true] {
            let sequenced = if reverse {
                revcomp_bytes(&hap)
            } else {
                hap.clone()
            };
            let ends = 130..=(290 + allele.len()).min(sequenced.len());
            let reads: Vec<RawReadRecord> = (ends.clone())
                .map(|end| clipped(&sequenced[end.saturating_sub(100)..end], reverse))
                .collect();
            let kept = without_adapters(&reads, &ref_ctx, p);
            cut.extend(
                (reads.iter().zip(kept.iter()).zip(ends))
                    .map(|((a, b), end)| (reverse, more, end, a.seq.len() - b.seq.len()))
                    .filter(|c| c.3 > 0),
            );
        }
    }
    Ok(cut)
}

/// `SCA3` `CTG|TCTGAAAC` starts like the `CTGTCTCTTATAC` adapter, and so do `SCA36` and `DM2` on
/// the reverse strand: with 5 matching bases a read lost the end of its repeat (14/39 called
/// 14/40, `PASS`). Both guards hold alone: the length of a piece, and the reference reading on.
#[test]
fn no_pack_loses_its_own_bases_to_an_adapter() -> TestResult {
    let default = ShortModelParams::default();
    let mut short_pieces = ShortModelParams::default();
    short_pieces.amplicon.adapter_min_bp = 5;
    let mut n = 0;
    for line in FLANKS.lines().filter(|l| !l.starts_with('#')) {
        for p in [&default, &short_pieces] {
            let cut = cuts(line, p)?;
            assert!(
                cut.is_empty(),
                "{:?}, adapter_min_bp {}: {cut:?}",
                line.split('\t').next(),
                p.amplicon.adapter_min_bp
            );
        }
        n += 1;
    }
    let packs = std::fs::read_dir(concat!(env!("CARGO_MANIFEST_DIR"), "/../../packs"))?;
    let shipped = packs
        .filter_map(Result::ok)
        .filter(|e| e.path().join("pack.json").is_file())
        .count();
    assert_eq!(n, shipped, "a pack has no flanks in the fixture");
    Ok(())
}
