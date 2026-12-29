//! How much of a long read is searched for the flanks.

use super::select_anchor_search_slice;
use crate::catalog::parse_trgt_catalog;
use crate::genotype::types::RawReadRecord;
use crate::rng::RngStream;

fn rand_bases(n: usize, label: &str) -> Vec<u8> {
    let mut rng = RngStream::new(3, label);
    (0..n)
        .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
        .collect()
}

/// `(offset, length)` searched of a read with 2,000 bases aligned up to (`left`) or from `away`
/// bases beside the locus, and `clip` there.
fn searched(clip: &[u8], away: i64, left: bool) -> Result<(usize, usize), String> {
    let locus = parse_trgt_catalog("chr1\t5000\t5030\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n")
        .map_err(|e| e.to_string())?
        .remove(0);
    let aligned = rand_bases(2_000, "A");
    let n = u32::try_from(clip.len()).map_err(|e| e.to_string())?;
    let (seq, pos0, cigar_ops) = if left {
        let ops = vec![2_000 << 4, (n << 4) | 4];
        ([&aligned, clip].concat(), 3_000 - away, ops)
    } else {
        let ops = vec![(n << 4) | 4, 2_000 << 4];
        ([clip, &aligned].concat(), 5_030 + away, ops)
    };
    let read = RawReadRecord {
        seq: seq.clone(),
        pos0,
        end0: pos0 + 2_000,
        cigar_ops,
        ..RawReadRecord::default()
    };
    let (lp, rp) = (rand_bases(50, "L"), rand_bases(50, "R"));
    let (off, part) = select_anchor_search_slice(&seq, &read, (&locus, (&lp, &rp), 0.15));
    Ok((off, part.len()))
}

/// A 60 kb clip without the flank costs the search a bounded part, not all of it.
#[test]
fn a_long_clip_without_the_flank_is_searched_near_its_alignment_only() -> Result<(), String> {
    let junk = rand_bases(60_000, "J");
    for away in [0, 300, 1_400] {
        assert_eq!(searched(&junk, away, true)?, (500, 21_500));
        assert_eq!(searched(&junk, away, false)?, (40_000, 21_500));
        // A usual clip is searched whole: a variant beside the repeat may have moved the flank it
        // left off, and the other one still places the read.
        for clip in [900, 9_000, 20_000] {
            assert_eq!(searched(&junk[..clip], away, true)?, (500, clip + 1_500));
            assert_eq!(searched(&junk[..clip], away, false)?, (0, clip + 1_500));
        }
    }
    Ok(())
}

/// With the rest of the flank next to the alignment all of the clip counts: the other flank, or
/// the end of the repeat, may be anywhere in it.
#[test]
fn a_long_clip_that_goes_on_with_the_flank_is_searched_whole() -> Result<(), String> {
    let repeat = b"CAG".repeat(20_000);
    for away in [50, 300, 1_400] {
        let gap = rand_bases(
            usize::try_from(away).map_err(|e: std::num::TryFromIntError| e.to_string())? - 50,
            "G",
        );
        let left = [&gap[..], &rand_bases(50, "L"), &repeat].concat();
        assert_eq!(searched(&left, away, true)?, (500, left.len() + 1_500));
        let right = [&repeat[..], &rand_bases(50, "R"), &gap].concat();
        assert_eq!(searched(&right, away, false)?, (0, right.len() + 1_500));
    }
    Ok(())
}
