//! Repeat stretches of an allele: where a read or mate can lie wholly in repeat (WS-4B).
//!
//! The in-locus fragment rates (`short_rates::integrated_local_rate`) and the paired-`IRR` mean
//! scored the whole allele as repeat. Literals, spacers and reference gaps hold no in-repeat
//! read, and a tail must cross them to reach the repeat: `DBQD2_XYLT1`'s spacer and 163 bp
//! `tail` made 466 local fragments expected where 186 were seen (112 anchored `IRR`s, 20 seen),
//! and the expected `IRR` growth with length pulled the long allele low (25 called 23).
//! ponytail: a literal is repeat or not by kind and length, not by its bases' purity (an
//! interior `HD_HTT` CAACAGCCGCCA breaks a stretch, though reads across it pass as `IRR`s); and
//! the per-read `IRR` placement (`anchored_irr_point_rate`) still spans the whole allele: placed
//! per stretch, reads that only partly lie in repeat pulled alleles up to where a stretch holds
//! them (XYLT1 20 -> 25, 17/40 -> 17/50). Scoring literal purity would allow both.

use crate::catalog::types::UnitDef;
use crate::catalog::{ClassBranch, CompiledSegment, LocusSpec, SegmentLengthPrior};
use crate::genotype::fragment::ClassifiedFragments;
use crate::genotype::params::ShortModelParams;
use crate::genotype::short_grid::{rounded_mean_u32, uncounted_repeat_modal_units};
use crate::genotype::uncounted_states::variable_counted_segment;

/// A repeat stretch: `[bp from the left flank, length bp, bp from the right flank]`.
pub(crate) type Stretch = [usize; 3];

/// One segment at the branch's 1-D geometry: its bp, its unit bp when a state vector sizes it
/// (`0`: fixed length), and whether its sequence is repeat units.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Piece {
    bp: u32,
    unit_bp: u32,
    repeat: bool,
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
                piece(seg, (i, counted), b_idx, locus, (frags, p))
            })
            .collect();
        let rest = pieces.iter().enumerate().filter(|&(i, _)| i != sink);
        if rest.map(|t| t.1.bp).all(|bp| bp == 0) {
            return Self::default();
        }
        Self { pieces, sink }
    }

    /// The repeat stretches of an allele of `len_bp` (`state`: its segment vector, if any);
    /// `None`: the whole allele is one stretch. Adjacent repeat segments are one stretch: an
    /// in-repeat read tolerates a few off-motif bases (`DM2_CNBP` CCTG|TCTG|TG reads are `IRR`s).
    /// So does the flank junction: literals of at most `edge_bp` between a flank and the
    /// repeat are repeat (`OPDM_TBC1D7` 18 bp prefix, `CJD_PRNP` 27 bp r1).
    pub(crate) fn stretches(
        &self,
        len_bp: u32,
        state: Option<&[u32]>,
        edge_bp: usize,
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
        let mut repeat: Vec<bool> = self.pieces.iter().map(|pc| pc.repeat).collect();
        absorb_edge(&mut repeat, &bps, edge_bp);
        repeat.reverse();
        absorb_edge(
            &mut repeat,
            &bps.iter().rev().copied().collect::<Vec<_>>(),
            edge_bp,
        );
        repeat.reverse();
        let (mut out, mut open, mut at) = (Vec::new(), None::<(usize, usize)>, 0);
        for (&rep, &bp) in repeat.iter().zip(&bps) {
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

/// Marks the literals before the first repeat as repeat when they total at most `edge_bp`.
fn absorb_edge(repeat: &mut [bool], bps: &[usize], edge_bp: usize) {
    let Some(first) = repeat.iter().position(|&r| r) else {
        return;
    };
    if bps.iter().take(first).sum::<usize>() <= edge_bp {
        repeat.iter_mut().take(first).for_each(|r| *r = true);
    }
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
        // Counted units are repeat units (`SCA3_ATXN3` prefix, `CJD_PRNP` r4).
        CompiledSegment::Fixed {
            seq, counted_units, ..
        } => Piece {
            repeat: *counted_units > 0,
            ..lit(seq.len())
        },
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
    use super::{Piece, RepeatLayout};

    const fn rep(bp: u32) -> Piece {
        Piece {
            bp,
            unit_bp: 3,
            repeat: true,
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
        };
        let l = RepeatLayout {
            pieces: vec![rep(21), lit(24), rep(0), lit(163)],
            sink: 2,
        };
        let one_d = l.stretches(283, None, 0);
        assert_eq!(one_d, Some(vec![[0, 21, 262], [45, 75, 163]]));
        let vec_state = l.stretches(298, Some(&[12, 0, 25, 0]), 30);
        assert_eq!(vec_state, Some(vec![[0, 36, 262], [60, 75, 163]]));
        assert_eq!(RepeatLayout::default().stretches(283, None, 30), None);
        // Adjacent repeats (`DM2_CNBP` CCTG|TCTG|TG, an empty literal between) are one.
        let dm2 = RepeatLayout {
            pieces: vec![rep(0), rep(28), lit(0), rep(36)],
            sink: 0,
        };
        assert_eq!(dm2.stretches(224, None, 0), None);
        // `OPDM_TBC1D7` 18 bp prefix | (CCG)n: within the junction allowance, all repeat.
        let tbc = RepeatLayout {
            pieces: vec![lit(18), rep(0)],
            sink: 1,
        };
        assert_eq!(tbc.stretches(198, None, 30), None);
        assert_eq!(tbc.stretches(198, None, 17), Some(vec![[18, 180, 0]]));
    }
}
