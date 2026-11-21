//! Sink pure-scoring reads that carry a locus junction (ws-29).
//!
//! bwa parks a pair whose mate reads 10-40 bp of flank and then an expanded repeat on a sink
//! tract of the motif with `MAPQ` 0 (fragwide `C9` 2/60: chrX `GGCCCC`), next to its in-repeat
//! mate. Both then score pure enough for the pool, so an anchored IRR the rates expect came as
//! a pure pair. A read starting (or ending) with `>= max(min_anchor_bp, junction_key_bp)` exact flank bases at the
//! repeat junction routes its pair, unplaced, to that locus, where the classifier anchors it
//! by sequence as it would a locally fetched read.

use std::collections::BTreeMap;

use rustc_hash::FxHashMap;
use tralala_core::catalog::LocusSpec;
use tralala_core::genotype::{LocusRefContext, RawReadRecord, ReadBag};
use tralala_core::seq::revcomp_bytes;

use super::PendingIrrTracker;
use crate::bam::BamRecord;
use crate::error::IoError;
use crate::harvest::bam_convert::bam_record_to_raw;
use crate::harvest::source::IndexedAlignments;

/// One side's flank bases next to the repeat: `(locus, is_left, flank)`, the left flank's last
/// `junction_max_piece_bp` bases or the right flank's first.
type Side = (usize, bool, Vec<u8>);

/// Junction flank pieces of the loci, keyed by their `min_bp` bases at the read end.
#[derive(Debug, Clone, Default)]
pub(crate) struct JunctionFlanks {
    sides: Vec<Side>,
    /// Read-end `min_bp`-mer -> `(side, piece bp)`.
    by_end: FxHashMap<Vec<u8>, Vec<(usize, usize)>>,
    min_bp: usize,
    /// Each locus's canonical motifs: a read routes only to a locus of its own pure motif.
    motifs: Vec<Vec<Vec<u8>>>,
}

impl JunctionFlanks {
    /// Pieces of `min_bp..=max_piece_bp` bp (`max(min_anchor_bp, junction_key_bp)`, `junction_max_piece_bp`) of each
    /// locus flank next to its repeat; a piece the locus's
    /// motifs repeat (either strand) marks no junction.
    pub(crate) fn new(
        loci: &[LocusSpec],
        ctxs: &[LocusRefContext],
        (min_bp, max_piece_bp): (usize, usize),
    ) -> Self {
        let families = crate::harvest::family::compile_families(loci);
        let mut out = Self {
            min_bp: min_bp.max(1),
            motifs: loci.iter().map(|l| pool_labels(l, &families)).collect(),
            ..Self::default()
        };
        for (idx, (loc, ctx)) in loci.iter().zip(ctxs).enumerate() {
            let (left, right) = ctx.flanks(loc);
            let l = &left[left.len().saturating_sub(max_piece_bp)..];
            out.sides.push((idx, true, l.to_vec()));
            out.sides
                .push((idx, false, right[..right.len().min(max_piece_bp)].to_vec()));
        }
        for s in 0..out.sides.len() {
            out.index_side(s, loci);
        }
        out
    }

    fn index_side(&mut self, s: usize, loci: &[LocusSpec]) {
        let (idx, is_left, flank) = self.sides[s].clone();
        let n = flank.len();
        for k in self.min_bp..=n {
            let piece = if is_left {
                &flank[n - k..]
            } else {
                &flank[..k]
            };
            if repeat_like(piece, &loci[idx]) {
                continue;
            }
            let key = if is_left {
                &piece[..self.min_bp]
            } else {
                &piece[k - self.min_bp..]
            };
            self.by_end.entry(key.to_vec()).or_default().push((s, k));
        }
    }

    /// The locus of `motif` (the read's pure motif) whose junction `seq` (either strand) starts
    /// or ends with: its flank piece of `>= min_bp` bp, the rest of the read past the repeat
    /// start. Another motif's locus never takes it: GC-rich flank pieces (`HOXA13`, `TCF4`) end
    /// `GGCCCC` sink reads too (ws-29 sinkbg bg 2/60).
    pub(crate) fn locus_of(&self, seq: &[u8], motif: &[u8]) -> Option<usize> {
        if self.by_end.is_empty() || seq.len() <= self.min_bp {
            return None;
        }
        // The reverse strand is built only when one of its end k-mers is indexed: most pure
        // reads miss on both strands (satellite catalogs score millions).
        self.locus_of_strand(seq, motif).or_else(|| {
            let (k, n) = (self.min_bp, seq.len());
            let indexed = |end: &[u8]| self.by_end.contains_key(&revcomp_bytes(end));
            (indexed(&seq[n - k..]) || indexed(&seq[..k]))
                .then(|| revcomp_bytes(seq))
                .and_then(|rc| self.locus_of_strand(&rc, motif))
        })
    }

    fn locus_of_strand(&self, seq: &[u8], motif: &[u8]) -> Option<usize> {
        let n = seq.len();
        let ends = [
            (true, &seq[..self.min_bp]),
            (false, &seq[n - self.min_bp..]),
        ];
        ends.into_iter().find_map(|(left, key)| {
            let hits = self.by_end.get(key)?;
            hits.iter().find_map(|&(s, k)| {
                let (idx, is_left, flank) = &self.sides[s];
                let fits = *is_left == left
                    && k < n
                    && self.motifs[*idx].iter().any(|m| m.as_slice() == motif)
                    && if left {
                        seq[..k] == flank[flank.len() - k..]
                    } else {
                        seq[n - k..] == flank[..k]
                    };
                fits.then_some(*idx)
            })
        })
    }
}

/// The pool labels a read of `loc` can carry: its canonical motifs and the degenerate family
/// labels over them (`FMR1` codon-mix reads count as `CCN`).
fn pool_labels(
    loc: &LocusSpec,
    families: &[crate::harvest::family::DegenerateFamily],
) -> Vec<Vec<u8>> {
    let mut out = loc.canonical_motifs.clone();
    let mine = |f: &&crate::harvest::family::DegenerateFamily| {
        loc.canonical_motifs.iter().any(|m| f.members.contains(m))
    };
    out.extend(families.iter().filter(mine).map(|f| f.label.clone()));
    out
}

/// `piece` lies in a run of one of `loc`'s motifs on either strand.
fn repeat_like(piece: &[u8], loc: &LocusSpec) -> bool {
    loc.motifs_ref_oriented
        .iter()
        .filter(|m| !m.is_empty())
        .any(|m| {
            let run = m.repeat(piece.len().div_ceil(m.len()) + 1);
            let rc = revcomp_bytes(&run);
            [run, rc]
                .iter()
                .any(|r| r.windows(piece.len()).any(|w| w == piece))
        })
}

/// A routed pair: its locus and the mates found so far.
struct Routed {
    loc: usize,
    reads: Vec<BamRecord>,
}

/// Pairs routed to a locus by a junction read, keyed by qname (sorted: deterministic pushes).
#[derive(Default)]
pub(crate) struct Routes {
    pairs: BTreeMap<Vec<u8>, Routed>,
}

impl Routes {
    /// Takes a junction read of `loc`; its mate, pooled-pending or not, is no pure pair.
    pub(crate) fn take(
        &mut self,
        rec: &BamRecord,
        loc: usize,
        tracker: &mut PendingIrrTracker<'_>,
    ) {
        tracker.forget(&rec.qname);
        let r = self
            .pairs
            .entry(rec.qname.clone())
            .or_insert_with(|| Routed {
                loc,
                reads: Vec::new(),
            });
        r.add(rec);
    }

    /// Whether `qname`'s pair is routed (its pure mate then skips the pool).
    pub(crate) fn claims(&self, qname: &[u8]) -> bool {
        self.pairs.contains_key(qname)
    }

    /// Keeps each routed pair's mate among `recs` (an unplaced batch holds both).
    pub(crate) fn add_mates(&mut self, recs: &[BamRecord]) {
        for rec in recs {
            if let Some(r) = self.pairs.get_mut(rec.qname.as_slice()) {
                r.add(rec);
            }
        }
    }

    /// Fetches the mapped mates still missing, then pushes each complete pair, unplaced, to its
    /// locus once (`seen`: the `(locus, qname, mate bit)` keys already pushed).
    // ponytail: an unplaced mate outside its junction read's batch is not found; that pair
    // then counts nowhere (it pooled before), rare as aligners write unplaced mates together.
    pub(crate) fn finish(
        mut self,
        reader: &mut impl IndexedAlignments,
        locus_reads: &mut [ReadBag],
        seen: &mut rustc_hash::FxHashSet<(usize, Vec<u8>, u16)>,
    ) -> Result<(), IoError> {
        let mut want: BTreeMap<usize, Vec<(u64, u64)>> = BTreeMap::new();
        for r in self.pairs.values().filter(|r| r.reads.len() == 1) {
            let m = &r.reads[0];
            if let (Ok(id), Ok(pos)) = (usize::try_from(m.next_ref_id), u64::try_from(m.next_pos0))
            {
                want.entry(id).or_default().push((pos, pos + 1));
            }
        }
        for (id, mut ivs) in want {
            ivs.sort_unstable();
            ivs.dedup();
            let recs = reader.fetch_intervals_by_id(id, &ivs)?;
            self.add_mates(&recs);
        }
        for (qname, r) in self.pairs.into_iter().filter(|p| p.1.reads.len() == 2) {
            for m in &r.reads {
                if seen.insert((r.loc, qname.clone(), m.flag & 0xC0)) {
                    locus_reads[r.loc].push(unplaced(m));
                }
            }
        }
        Ok(())
    }
}

impl Routed {
    /// Adds a primary read of a mate bit not yet held.
    fn add(&mut self, rec: &BamRecord) {
        let bit = rec.flag & 0xC0;
        if rec.flag & 0x900 == 0 && self.reads.iter().all(|m| m.flag & 0xC0 != bit) {
            self.reads.push(rec.clone());
        }
    }
}

/// `rec` unplaced (its alignment is to the sink): the classifier anchors it by sequence.
fn unplaced(rec: &BamRecord) -> RawReadRecord {
    let mut raw = bam_record_to_raw(rec);
    (raw.ref_id, raw.pos0, raw.end0) = (-1, -1, -1);
    raw.flag = (raw.flag | 0x4) & !0x10;
    raw.cigar_ops.clear();
    (raw.lead_soft_clip, raw.trail_soft_clip) = (0, 0);
    raw
}

#[cfg(test)]
#[path = "junction_tests.rs"]
mod tests;
