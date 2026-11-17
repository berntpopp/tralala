//! Repeat stretches of an allele: where a read or mate can lie wholly in repeat (WS-4B).
//!
//! The in-locus fragment rates (`short_rates::integrated_local_rate`) and the paired-`IRR` mean
//! scored the whole allele as repeat. Literals, spacers and reference gaps hold no in-repeat
//! read, and a tail must cross them to reach the repeat: `DBQD2_XYLT1`'s spacer and 163 bp
//! `tail` made 466 local fragments expected where 186 were seen (112 anchored `IRR`s, 20 seen),
//! and the expected `IRR` growth with length pulled the long allele low (25 called 23).
//! A literal breaks a stretch only when a read cannot hold its off-motif bases and still pass as
//! in-repeat ([`literal_off_motif_bp`], [`absorbable_bp`]).
//! ponytail: the per-read `IRR` placement (`anchored_irr_point_rate`) still spans the whole
//! allele: placed per stretch, reads that only partly lie in repeat pulled alleles up to where a
//! stretch holds them (XYLT1 20 -> 25, 17/40 -> 17/50); fixing it needs per-window purity.

use crate::catalog::types::UnitDef;
use crate::catalog::{ClassBranch, CompiledSegment, LocusSpec, SegmentLengthPrior};
use crate::genotype::fragment::ClassifiedFragments;
use crate::genotype::params::ShortModelParams;
use crate::genotype::segment_states::state_len_bp;
use crate::genotype::short_grid::{rounded_mean_u32, uncounted_repeat_modal_units};
use crate::genotype::uncounted_states::variable_counted_segment;
use crate::genotype::unit_kmers::single_motif_purity;
use crate::num::{f64_to_u32_clamped, usize_to_f64};

/// A repeat stretch: `[bp from the left flank, length bp, bp from the right flank]`.
pub(crate) type Stretch = [usize; 3];

/// One segment at the branch's 1-D geometry: its bp, its unit bp when a state vector sizes it
/// (`0`: fixed length), and whether its sequence is repeat units.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Piece {
    bp: u32,
    unit_bp: u32,
    repeat: bool,
    /// A literal's off-motif bases ([`literal_off_motif_bp`]); `usize::MAX`: never absorbed.
    off_motif: usize,
}

/// A branch's segments in order, the one variable counted repeat (`sink`) taking whatever
/// length a grid point adds. Empty (default) when the allele is that one repeat alone, or when
/// no single segment varies (the stretches are then unknown): the allele is then one stretch.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(crate) struct RepeatLayout {
    pieces: Vec<Piece>,
    sink: usize,
}

impl RepeatLayout {
    /// The layout of branch `b_idx`, sizing uncounted repeats like `accumulate_repeat_geom`.
    pub(crate) fn new(
        cb: &ClassBranch,
        b_idx: usize,
        locus: &LocusSpec,
        (frags, p): (&ClassifiedFragments, &ShortModelParams),
    ) -> Self {
        let Some(sink) = variable_counted_segment(cb) else {
            return Self::default();
        };
        let pieces: Vec<Piece> = cb
            .segments
            .iter()
            .enumerate()
            .map(|(i, seg)| {
                let counted = cb.counted_mask.get(i).copied().unwrap_or(false);
                let mut pc = piece(seg, (i, counted), b_idx, locus, (frags, p));
                pc.off_motif = literal_off_motif_bp(cb, i).unwrap_or(usize::MAX);
                pc
            })
            .collect();
        let rest = pieces.iter().enumerate().filter(|&(i, _)| i != sink);
        if rest.map(|t| t.1.bp).all(|bp| bp == 0) {
            return Self::default();
        }
        Self { pieces, sink }
    }

    /// The repeat stretches of an allele of `len_bp` (`state`: its segment vector, if any);
    /// `None`: the whole allele is one stretch. Adjacent repeat segments are one stretch, as is
    /// a literal with at most `absorb_bp` off-motif bases (the bases a read can hold and still
    /// pass as in-repeat, [`absorbable_bp`]): XYLT1's spacer joins, its 163 bp tail breaks.
    pub(crate) fn stretches(
        &self,
        len_bp: u32,
        state: Option<&[u32]>,
        absorb_bp: usize,
    ) -> Option<Vec<Stretch>> {
        if self.pieces.is_empty() {
            return None;
        }
        let mut bps: Vec<usize> = self
            .pieces
            .iter()
            .enumerate()
            .map(|(i, pc)| match state.and_then(|s| s.get(i)) {
                _ if i == self.sink => 0,
                Some(&v) if pc.unit_bp > 0 => v.saturating_mul(pc.unit_bp) as usize,
                _ => pc.bp as usize,
            })
            .collect();
        let rest: usize = bps.iter().sum();
        let sink_bp = (len_bp as usize).saturating_sub(rest);
        if let Some(b) = bps.get_mut(self.sink) {
            *b = sink_bp;
        }
        let total = rest + sink_bp;
        let (mut out, mut open, mut at) = (Vec::new(), None::<(usize, usize)>, 0);
        for (pc, &bp) in self.pieces.iter().zip(&bps) {
            let rep = pc.repeat || pc.off_motif <= absorb_bp;
            let start = at;
            at += bp;
            if bp == 0 {
                continue;
            }
            open = match open {
                Some((s, _)) if rep => Some((s, at)),
                None if rep => Some((start, at)),
                prev => {
                    out.extend(prev.map(|(s, e)| [s, e - s, total - e]));
                    None
                }
            };
        }
        out.extend(open.map(|(s, e)| [s, e - s, total - e]));
        (out != [[0, total, 0]]).then_some(out)
    }
}

/// Off-motif bases a read holds where it covers literal segment `i` of `cb` between tandem
/// copies of a neighbouring repeat's first unit (its interruption units would pass XYLT1's
/// spacer), scored as the classifier scores an in-repeat read (`single_motif_purity`, one
/// phase): the fewest over each neighbour and either side of the literal. `None`: no literal.
pub(crate) fn literal_off_motif_bp(cb: &ClassBranch, i: usize) -> Option<usize> {
    let Some(CompiledSegment::Fixed { seq, .. }) = cb.segments.get(i) else {
        return None;
    };
    let units = [i.checked_sub(1), i.checked_add(1)]
        .into_iter()
        .flatten()
        .filter_map(|j| match cb.segments.get(j) {
            Some(CompiledSegment::Repeat { units, .. }) => units.first(),
            _ => None,
        })
        .map(|u| u.seq.as_slice())
        .filter(|u| !u.is_empty());
    let off = |u: &[u8], lit_first: bool| {
        // Pad of whole units at least as long as the literal: the pad's phase is the read's.
        let pad: Vec<u8> = u.repeat(seq.len().div_ceil(u.len()) + 2);
        let read = if lit_first {
            [seq.as_slice(), &pad].concat()
        } else {
            [&pad, seq.as_slice()].concat()
        };
        let pur = single_motif_purity(&read, u, read.len());
        f64_to_u32_clamped((1.0 - pur) * usize_to_f64(read.len())) as usize
    };
    units
        .flat_map(|u| [off(u, true), off(u, false)])
        .min()
        .or((!seq.is_empty()).then_some(seq.len()))
}

/// Off-motif bases an in-repeat read can hold: `(1 - anchored_irr_min_purity) x read_bp`.
pub(crate) fn absorbable_bp(read_bp: usize, min_purity: f64) -> usize {
    f64_to_u32_clamped((1.0 - min_purity).max(0.0) * usize_to_f64(read_bp)) as usize
}

/// Whether a tail (`tail.0`) reads `tail.1` bp past open segment `j` into the uncounted
/// literal next to it, not motif-like at purity `tail.2` (repeat segments sized by `segs`).
pub(crate) fn reads_into_literal(
    cb: &ClassBranch,
    (segs, j): (&[u32], usize),
    (from_seg0, flip): (bool, bool),
    (tail, margin, absorb): (&[u8], usize, usize),
) -> bool {
    let range = if from_seg0 { 0..j + 1 } else { j..segs.len() };
    let one = |i: usize| match (cb.segments.get(i..=i), segs.get(i..=i)) {
        (Some(seg), Some(v)) => state_len_bp(seg, v) as usize,
        _ => 0,
    };
    let seen: usize = range.map(one).sum();
    let beyond = tail.len().saturating_sub(seen);
    let next = if from_seg0 {
        j.checked_add(1)
    } else {
        j.checked_sub(1)
    };
    let Some((
        i,
        Some(CompiledSegment::Fixed {
            seq,
            counted_units: 0,
            ..
        }),
    )) = next.map(|i| (i, cb.segments.get(i)))
    else {
        return false;
    };
    // Cheap length checks first; then a read could not hold the literal as repeat; then the
    // tail's far bases are the literal's, not a junk end.
    beyond >= margin
        && seq.len() >= margin
        && literal_off_motif_bp(cb, i).is_some_and(|o| o > absorb)
        && far_bases_match(tail, beyond.min(seq.len()), (seq, from_seg0 != flip, flip))
}

/// Whether the `k` tail bases farthest from the anchor (`tail` is reference-forward, anchored
/// on the left when `left`) match, to within one in five, the `k` literal bases next to the
/// repeat (`lit` in pack orientation, the reverse complement when `flip`).
fn far_bases_match(tail: &[u8], k: usize, (lit, left, flip): (&[u8], bool, bool)) -> bool {
    let lit = if flip {
        crate::seq::revcomp_bytes(lit)
    } else {
        lit.to_vec()
    };
    let far = if left {
        tail.get(tail.len() - k..)
    } else {
        tail.get(..k)
    };
    let near = if left {
        lit.get(..k)
    } else {
        lit.get(lit.len() - k..)
    };
    let (Some(far), Some(near)) = (far, near) else {
        return false;
    };
    far.iter().zip(near).filter(|(x, y)| x != y).count() * 5 <= k
}

/// A repeat segment: counted ones at their fixed length (variable: `0`, the sink's), uncounted
/// ones at their reads' modal length, as `accumulate_repeat_geom` sizes them.
fn repeat_piece(
    (units, prior): (&[UnitDef], &SegmentLengthPrior),
    (i, counted): (usize, bool),
    b_idx: usize,
    locus: &LocusSpec,
    (frags, p): (&ClassifiedFragments, &ShortModelParams),
) -> Piece {
    let lens: Vec<u32> = units
        .iter()
        .map(|u| u32::try_from(u.seq.len()).unwrap_or(1).max(1))
        .collect();
    let unit_bp = rounded_mean_u32(&lens, locus.primary_motif_len);
    let n = match prior {
        SegmentLengthPrior::Fixed(n) if counted => *n,
        _ if counted => 0,
        _ => uncounted_repeat_modal_units(i, prior, (frags, p.uncounted_min_purity), b_idx),
    };
    let bp = n.saturating_mul(unit_bp);
    Piece {
        bp,
        unit_bp,
        repeat: true,
        off_motif: usize::MAX,
    }
}

fn piece(
    seg: &CompiledSegment,
    (i, counted): (usize, bool),
    b_idx: usize,
    locus: &LocusSpec,
    (frags, p): (&ClassifiedFragments, &ShortModelParams),
) -> Piece {
    let lit = |n: usize| Piece {
        bp: u32::try_from(n).unwrap_or(u32::MAX),
        unit_bp: 0,
        repeat: false,
        off_motif: usize::MAX,
    };
    match seg {
        CompiledSegment::Repeat {
            units,
            length_prior,
            ..
        } => repeat_piece(
            (units, length_prior),
            (i, counted),
            b_idx,
            locus,
            (frags, p),
        ),
        CompiledSegment::Fixed { seq, .. } => lit(seq.len()),
        CompiledSegment::Choice { options, .. } => lit(options
            .iter()
            .max_by(|a, b| a.1.total_cmp(&b.1))
            .map_or(0, |o| o.0.len())),
        CompiledSegment::Array {
            unit_indices,
            units,
            ..
        } => Piece {
            repeat: true,
            off_motif: usize::MAX,
            ..lit(unit_indices
                .iter()
                .filter_map(|&ui| units.get(usize::from(ui)))
                .map(|u| u.seq.len())
                .sum())
        },
        CompiledSegment::ReferenceGap {
            start0,
            end,
            resolved_seq,
            ..
        } => lit(if resolved_seq.is_empty() {
            usize::try_from(end.saturating_sub(*start0)).unwrap_or(0)
        } else {
            resolved_seq.len()
        }),
    }
}

#[cfg(test)]
mod tests {
    use super::{Piece, RepeatLayout, absorbable_bp, literal_off_motif_bp};
    use crate::genotype::fragment::ClassifiedFragments;
    use crate::genotype::params::ShortModelParams;

    fn pack(name: &str) -> Result<crate::catalog::LocusSpec, String> {
        let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/../../packs/");
        let json =
            std::fs::read_to_string(format!("{dir}{name}/pack.json")).map_err(|e| e.to_string())?;
        crate::catalog::load_pack_json(&json, "hg38").map_err(|e| e.to_string())
    }

    /// Off-motif bases a read covering each literal holds, against the 30 a 150 bp read at
    /// purity 0.80 can absorb.
    #[test]
    fn literal_off_motif_bases_decide_a_break() -> Result<(), String> {
        let off = |name: &str, seg: usize| -> Result<usize, String> {
            literal_off_motif_bp(&pack(name)?.branches[0], seg).ok_or_else(|| name.to_owned())
        };
        for (name, seg) in [
            ("HD_HTT", 1),
            ("SCA3_ATXN3", 1),
            ("OPDM_TBC1D7", 0),
            ("CJD_PRNP", 0),
            ("CJD_PRNP", 2),
            ("DBQD2_XYLT1", 1),
        ] {
            let o = off(name, seg)?;
            eprintln!("OFF {name} {seg} {o}");
            assert!(o <= absorbable_bp(150, 0.8), "{name} segment {seg}: {o}");
        }
        let tail = off("DBQD2_XYLT1", 3)?;
        assert!(tail > absorbable_bp(150, 0.8), "XYLT1 tail: {tail}");
        // HTT's alleles are then one stretch: the all-repeat model, as before WS-4B.
        let htt = pack("HD_HTT")?;
        let env = (
            &ClassifiedFragments::default(),
            &ShortModelParams::default(),
        );
        let layout = RepeatLayout::new(&htt.branches[0], 0, &htt, env);
        assert_eq!(layout.stretches(180 + 33, None, 30), None);
        Ok(())
    }

    const fn rep(bp: u32) -> Piece {
        Piece {
            bp,
            unit_bp: 3,
            repeat: true,
            off_motif: usize::MAX,
        }
    }

    /// `DBQD2_XYLT1` `(GCC)7 | 24 bp spacer | (GCC)n | 163 bp tail`: the body takes the added
    /// length; a state vector sizes the internal run.
    #[test]
    fn literals_split_and_offset_the_stretches() {
        let lit = |bp| Piece {
            bp,
            unit_bp: 0,
            repeat: false,
            off_motif: usize::MAX,
        };
        let l = RepeatLayout {
            pieces: vec![rep(21), lit(24), rep(0), lit(163)],
            sink: 2,
        };
        let one_d = l.stretches(283, None, 30);
        assert_eq!(one_d, Some(vec![[0, 21, 262], [45, 75, 163]]));
        let vec_state = l.stretches(298, Some(&[12, 0, 25, 0]), 30);
        assert_eq!(vec_state, Some(vec![[0, 36, 262], [60, 75, 163]]));
        assert_eq!(RepeatLayout::default().stretches(283, None, 30), None);
        // Adjacent repeats (`DM2_CNBP` CCTG|TCTG|TG, an empty literal between) are one.
        let dm2 = RepeatLayout {
            pieces: vec![rep(0), rep(28), lit(0), rep(36)],
            sink: 0,
        };
        assert_eq!(dm2.stretches(224, None, 30), None);
        // A motif-like literal (flagged repeat) joins its sides.
        let htt = RepeatLayout {
            pieces: vec![
                rep(0),
                Piece {
                    repeat: true,
                    off_motif: usize::MAX,
                    ..lit(12)
                },
                rep(21),
            ],
            sink: 0,
        };
        assert_eq!(htt.stretches(213, None, 30), None);
    }
}
