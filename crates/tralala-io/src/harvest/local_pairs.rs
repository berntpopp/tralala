//! Which pure in-repeat pairs held at a locus stay out of the sample pool.
//!
//! The genotyper hands a locus's own pure pairs back to the pool; any other pair it holds (a
//! neighbour's `GAA` pair next to a `CAG` locus) it never does. So a held pair counts here
//! unless a locus holding both mates keeps it by [`LocusPairRule`], the genotyper's own rule: as
//! such a pure pair, or as an anchored in-repeat read. Either way it is in-repeat evidence once.
//! The indexed sweep, its body skip and the stream path all ask here.

use std::collections::BTreeMap;

use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use tralala_core::catalog::LocusSpec;
use tralala_core::genotype::{HeldRead, LocusPairRule, LocusRefContext, ReadBag, ShortModelParams};

use crate::harvest::sink::coalesce_genomic_intervals;

/// The loci, their reference contexts and read bags, and the model whose pair rule applies.
#[derive(Clone, Copy)]
pub(crate) struct HeldLoci<'a> {
    pub(crate) loci: &'a [LocusSpec],
    pub(crate) ref_contexts: &'a [LocusRefContext],
    pub(crate) bags: &'a [ReadBag],
    pub(crate) model: &'a ShortModelParams,
}

impl<'a> HeldLoci<'a> {
    pub(crate) const fn with_bags(self, bags: &'a [ReadBag]) -> Self {
        Self { bags, ..self }
    }

    /// The pair rule of locus `i`, with its reads.
    fn rule(self, i: usize) -> Option<(&'a ReadBag, LocusPairRule<'a>)> {
        let (locus, bag) = (self.loci.get(i)?, self.bags.get(i)?);
        let at = (locus, self.ref_contexts.get(i));
        Some((bag, LocusPairRule::new(at, bag, self.model)))
    }
}

/// `[start, end)` intervals per contig id.
type Intervals = BTreeMap<usize, Vec<(u64, u64)>>;

/// Per contig, the merged windows a sweep fetches.
pub(super) struct SweptWindows {
    merged: Intervals,
    /// The sweep may meet a held read at another place than the held one: pooled inputs
    /// aligned apart, or a junction pair a locus took from a sink.
    moved_reads: bool,
}

impl SweptWindows {
    pub(super) fn new((intervals, gap_bp): (&Intervals, u64), moved_reads: bool) -> Self {
        let merged = intervals
            .iter()
            .map(|(&id, ivs)| (id, coalesce_genomic_intervals(ivs, gap_bp)));
        Self {
            merged: merged.collect(),
            moved_reads,
        }
    }

    /// Whether the sweep fetches `r` (an unplaced read may be in the unplaced tail).
    fn hold(&self, r: &HeldRead) -> bool {
        let (pos0, end0) = r.ref_span();
        let (Ok(id), Ok(beg)) = (usize::try_from(r.ref_id()), u64::try_from(pos0)) else {
            return true;
        };
        let end = u64::try_from(end0).unwrap_or(0).max(beg + 1);
        let ivs = self.merged.get(&id).map_or(&[][..], Vec::as_slice);
        let at = ivs.partition_point(|iv| iv.1 <= beg);
        ivs.get(at).is_some_and(|iv| iv.0 < end)
    }
}

/// Calls `f` with both mates of every complete primary pair of `bag` whose name `wanted` takes.
fn for_each_pair<'b>(
    bag: &'b ReadBag,
    wanted: impl Fn(&[u8]) -> bool,
    mut f: impl FnMut(&'b HeldRead, &'b HeldRead),
) {
    let mut first: FxHashMap<&[u8], (&HeldRead, bool)> = FxHashMap::default();
    for r in bag {
        // Paired, and neither secondary, QC-fail nor supplementary.
        if r.flag() & (0x1 | 0x100 | 0x200 | 0x800) != 0x1 || !wanted(r.qname()) {
            continue;
        }
        let (prev, done) = first.entry(r.qname()).or_insert((r, false));
        if !*done && (prev.flag() ^ r.flag()) & 0x80 != 0 {
            *done = true;
            f(prev, r);
        }
    }
}

/// The names a sweep of `windows` must pass over: complete pairs a locus keeps, and pairs with
/// one mate outside the windows, which cannot complete there. Pairs entirely outside need no
/// name, as the sweep never meets them, unless reads may have moved.
pub(super) fn withheld_pairs(held: HeldLoci<'_>, windows: &SweptWindows) -> FxHashSet<Vec<u8>> {
    let per_locus: Vec<Vec<Vec<u8>>> = (0..held.loci.len())
        .into_par_iter()
        .map(|i| {
            let mut out = Vec::new();
            let Some((bag, rule)) = held.rule(i) else {
                return out;
            };
            for_each_pair(
                bag,
                |_| true,
                |a, b| {
                    let withheld = match (windows.hold(a), windows.hold(b)) {
                        (false, false) => windows.moved_reads,
                        (true, true) => rule.keeps(a, b),
                        _ => true,
                    };
                    if withheld {
                        out.push(a.qname().to_vec());
                    }
                },
            );
            out
        })
        .collect();
    per_locus.into_iter().flatten().collect()
}

/// Of the names listed per locus index in `at`, those whose pair that locus holds and keeps.
pub(crate) fn kept_pairs<'n>(
    held: HeldLoci<'_>,
    at: &BTreeMap<usize, FxHashSet<&'n [u8]>>,
) -> FxHashSet<&'n [u8]> {
    let kept: Vec<Vec<&'n [u8]>> = at
        .par_iter()
        .map(|(&i, names)| {
            let mut out = Vec::new();
            let Some((bag, rule)) = held.rule(i) else {
                return out;
            };
            for_each_pair(
                bag,
                |q| names.contains(q),
                |a, b| {
                    if rule.keeps(a, b) {
                        out.extend(names.get(a.qname()).copied());
                    }
                },
            );
            out
        })
        .collect();
    kept.into_iter().flatten().collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use tralala_core::genotype::RawReadRecord;

    #[test]
    fn only_pairs_the_sweep_meets_need_a_name() {
        let loci = tralala_core::catalog::parse_trgt_catalog(
            "c0\t1000\t1030\tID=A;MOTIFS=CAG;STRUC=(CAG)n\n",
        )
        .unwrap();
        let read = |name: &str, unit: &[u8], flag, pos0| RawReadRecord {
            qname: name.as_bytes().to_vec(),
            seq: unit.iter().copied().cycle().take(150).collect(),
            flag,
            ref_id: 0,
            pos0,
            end0: pos0 + 150,
            ..RawReadRecord::default()
        };
        let mut bag = Vec::new();
        for (name, unit, at) in [
            ("own", &b"CAG"[..], [600, 800]),
            ("foreign", b"GAA", [600, 800]),
            ("half", b"GAA", [600, 1_800]),
            ("far", b"CAG", [1_500, 1_800]),
        ] {
            bag.extend([read(name, unit, 0x41, at[0]), read(name, unit, 0x81, at[1])]);
        }
        // Neither a lone mate nor a QC-fail pair is a pair of the locus.
        bag.push(read("lone", b"CAG", 0x41, 600));
        bag.extend([
            read("bad", b"CAG", 0x241, 600),
            read("bad", b"CAG", 0x281, 800),
        ]);
        let (bags, model) = ([ReadBag::from(bag)], ShortModelParams::default());
        let windows = BTreeMap::from([(0, vec![(500, 900)])]);
        let held = HeldLoci {
            loci: &loci,
            ref_contexts: &[],
            bags: &bags,
            model: &model,
        };
        let names = |moved: bool| {
            let swept = SweptWindows::new((&windows, 0), moved);
            let mut v: Vec<_> = withheld_pairs(held, &swept)
                .into_iter()
                .map(|n| String::from_utf8(n).unwrap())
                .collect();
            v.sort();
            v
        };
        assert_eq!(names(false), ["half", "own"]);
        assert_eq!(names(true), ["far", "half", "own"]);
    }
}
