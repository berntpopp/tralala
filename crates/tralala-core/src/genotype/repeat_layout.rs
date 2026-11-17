//! Repeat stretches of an allele: where a read or mate can lie wholly in repeat (WS-4B).
//!
//! The in-locus fragment rates (`short_rates::integrated_local_rate`) and the paired-`IRR` mean
//! scored the whole allele as repeat. Literals, spacers and reference gaps hold no in-repeat
//! read, and a tail must cross them to reach the repeat: `DBQD2_XYLT1`'s spacer and 163 bp
//! `tail` made 466 local fragments expected where 186 were seen (112 anchored `IRR`s, 20 seen),
//! and the expected `IRR` growth with length pulled the long allele low (25 called 23).
//! A literal breaks a stretch only when its bases are not motif-like ([`motif_like_literal`]).
//! ponytail: the per-read `IRR` placement (`anchored_irr_point_rate`) still spans the whole
//! allele: placed per stretch, reads that only partly lie in repeat pulled alleles up to where a
//! stretch holds them (XYLT1 20 -> 25, 17/40 -> 17/50); fixing it needs per-window purity.

use crate::catalog::types::UnitDef;
use crate::catalog::{ClassBranch, CompiledSegment, LocusSpec, SegmentLengthPrior};
use crate::genotype::fragment::ClassifiedFragments;
use crate::genotype::params::ShortModelParams;
use crate::genotype::short_grid::{rounded_mean_u32, uncounted_repeat_modal_units};
use crate::genotype::uncounted_states::variable_counted_segment;
use crate::num::usize_to_f64;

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
                let mut pc = piece(seg, (i, counted), b_idx, locus, (frags, p));
                pc.repeat |= motif_like_literal(cb, i, p.anchored_irr_min_purity);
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
    /// `None`: the whole allele is one stretch. Adjacent repeat segments are one stretch (an
    /// in-repeat read tolerates a few off-motif bases: `DM2_CNBP` CCTG|TCTG|TG reads are
    /// `IRR`s), as are motif-like literals ([`motif_like_literal`]).
    pub(crate) fn stretches(&self, len_bp: u32, state: Option<&[u32]>) -> Option<Vec<Stretch>> {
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
            let rep = pc.repeat;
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

/// Whether literal segment `i` of `cb` reads as its neighbouring repeats' first units (not
/// their interruption units: XYLT1's GCT would pass its spacer) at `min_purity`
/// (`anchored_irr_min_purity`): per unit-length window, the bases a unit's tandem copies explain
/// ([`best_unit_matches`]). A read across it can then still pass as in-repeat (`HD_HTT` CAACAGCCGCCA
/// 0.83); `DBQD2_XYLT1`'s spacer (0.75) and tail (0.60) cannot.
pub(crate) fn motif_like_literal(cb: &ClassBranch, i: usize, min_purity: f64) -> bool {
    let Some(CompiledSegment::Fixed { seq, .. }) = cb.segments.get(i) else {
        return false;
    };
    let units: Vec<&[u8]> = [i.checked_sub(1), i.checked_add(1)]
        .into_iter()
        .flatten()
        .filter_map(|j| match cb.segments.get(j) {
            Some(CompiledSegment::Repeat { units, .. }) => units.first(),
            _ => None,
        })
        .map(|u| u.seq.as_slice())
        .filter(|u| !u.is_empty())
        .collect();
    let Some(k) = units
        .iter()
        .map(|u| u.len())
        .min()
        .filter(|_| !seq.is_empty())
    else {
        return false;
    };
    let matches: usize = seq.chunks(k).map(|w| best_unit_matches(w, &units)).sum();
    usize_to_f64(matches) >= min_purity * usize_to_f64(seq.len())
}

/// Bases of `w` the units explain: `w`'s length less its fewest edits fitted anywhere into one
/// unit's tandem copies (any rotation; indels too: `CJD_PRNP` r1 is R2 with 3 bp inserted).
fn best_unit_matches(w: &[u8], units: &[&[u8]]) -> usize {
    let edits = |u: &[u8]| {
        let text: Vec<u8> = u
            .iter()
            .copied()
            .cycle()
            .take(w.len() + 2 * u.len())
            .collect();
        // Semi-global edit distance: `w` whole, `text` with free ends.
        let mut prev = vec![0_usize; text.len() + 1];
        for (i, &x) in w.iter().enumerate() {
            let mut cur = vec![i + 1; text.len() + 1];
            for (j, &y) in text.iter().enumerate() {
                let sub = prev[j] + usize::from(x != y);
                cur[j + 1] = sub.min(prev[j + 1] + 1).min(cur[j] + 1);
            }
            prev = cur;
        }
        prev.into_iter().min().unwrap_or(w.len())
    };
    let best = units.iter().map(|u| edits(u)).min().unwrap_or(w.len());
    w.len().saturating_sub(best)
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
    use super::{Piece, RepeatLayout, motif_like_literal};
    use crate::genotype::fragment::ClassifiedFragments;
    use crate::genotype::params::ShortModelParams;

    fn pack(name: &str) -> Result<crate::catalog::LocusSpec, String> {
        let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/../../packs/");
        let json =
            std::fs::read_to_string(format!("{dir}{name}/pack.json")).map_err(|e| e.to_string())?;
        crate::catalog::load_pack_json(&json, "hg38").map_err(|e| e.to_string())
    }

    /// A literal is repeat when its bases score as its neighbouring repeat's units at the purity
    /// an in-repeat read needs (0.80): `HD_HTT` CAACAGCCGCCA (0.83), `SCA3_ATXN3` and
    /// `OPDM_TBC1D7` prefixes (0.83), `CJD_PRNP` r4 (0.92) and r1 (0.85, R2 with 3 bp inserted);
    /// `DBQD2_XYLT1`'s spacer (0.75) and tail (0.60) are not.
    #[test]
    fn motif_like_literals_do_not_break_a_stretch() -> Result<(), String> {
        let min = ShortModelParams::default().anchored_irr_min_purity;
        let like = |name: &str, seg: usize| -> Result<bool, String> {
            Ok(motif_like_literal(&pack(name)?.branches[0], seg, min))
        };
        for (name, seg) in [
            ("HD_HTT", 1),
            ("SCA3_ATXN3", 1),
            ("OPDM_TBC1D7", 0),
            ("CJD_PRNP", 0),
            ("CJD_PRNP", 2),
        ] {
            assert!(like(name, seg)?, "{name} segment {seg}");
        }
        for (name, seg) in [("DBQD2_XYLT1", 1), ("DBQD2_XYLT1", 3)] {
            assert!(!like(name, seg)?, "{name} segment {seg}");
        }
        // HTT's alleles are then one stretch: the all-repeat model, as before WS-4B.
        let htt = pack("HD_HTT")?;
        let env = (
            &ClassifiedFragments::default(),
            &ShortModelParams::default(),
        );
        let layout = RepeatLayout::new(&htt.branches[0], 0, &htt, env);
        assert_eq!(layout.stretches(180 + 33, None), None);
        Ok(())
    }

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
        let one_d = l.stretches(283, None);
        assert_eq!(one_d, Some(vec![[0, 21, 262], [45, 75, 163]]));
        let vec_state = l.stretches(298, Some(&[12, 0, 25, 0]));
        assert_eq!(vec_state, Some(vec![[0, 36, 262], [60, 75, 163]]));
        assert_eq!(RepeatLayout::default().stretches(283, None), None);
        // Adjacent repeats (`DM2_CNBP` CCTG|TCTG|TG, an empty literal between) are one.
        let dm2 = RepeatLayout {
            pieces: vec![rep(0), rep(28), lit(0), rep(36)],
            sink: 0,
        };
        assert_eq!(dm2.stretches(224, None), None);
        // A motif-like literal (flagged repeat) joins its sides.
        let htt = RepeatLayout {
            pieces: vec![
                rep(0),
                Piece {
                    repeat: true,
                    ..lit(12)
                },
                rep(21),
            ],
            sink: 0,
        };
        assert_eq!(htt.stretches(213, None), None);
    }
}
