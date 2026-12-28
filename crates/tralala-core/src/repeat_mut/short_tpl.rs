//! Flanked mutant-unit template verification and subtype disambiguation for short reads.

use rustc_hash::FxHashSet;

use crate::catalog::UnitDef;
use crate::repeat_mut::short_index::ShortKmerRole;
use crate::seq::revcomp_bytes;

/// Flank length (in bp) retained from predecessor tails and successor heads for register checks.
const FLANK_CHECK_BP: usize = 24;

/// Minimum flank bases required beyond a boundary-proximal edit (`< 12 bp` from unit edge).
const MIN_BOUNDARY_ANCHOR_BP: usize = 12;

/// Locus-wide deduplicated unit-boundary tails and heads in forward and reverse-complement views.
#[derive(Debug, Clone, Default)]
pub(crate) struct UnitFlankBank {
    pub(crate) tails_fwd: Vec<Vec<u8>>,
    pub(crate) heads_fwd: Vec<Vec<u8>>,
    pub(crate) tails_rc: Vec<Vec<u8>>,
    pub(crate) heads_rc: Vec<Vec<u8>>,
}

impl UnitFlankBank {
    /// Builds deduplicated `24-bp` unit tails and heads (plus reverse-complement mirrors).
    #[must_use]
    pub(crate) fn from_units(units: &[UnitDef]) -> Self {
        let mut seen_t = FxHashSet::default();
        let mut seen_h = FxHashSet::default();
        let mut tails_fwd = Vec::new();
        let mut heads_fwd = Vec::new();
        for u in units {
            let t_slice = &u.seq[u.seq.len().saturating_sub(FLANK_CHECK_BP)..];
            if !t_slice.is_empty() && seen_t.insert(t_slice.to_vec()) {
                tails_fwd.push(t_slice.to_vec());
            }
            let h_slice = &u.seq[..u.seq.len().min(FLANK_CHECK_BP)];
            if !h_slice.is_empty() && seen_h.insert(h_slice.to_vec()) {
                heads_fwd.push(h_slice.to_vec());
            }
        }
        let tails_rc = heads_fwd.iter().map(|h| revcomp_bytes(h)).collect();
        let heads_rc = tails_fwd.iter().map(|t| revcomp_bytes(t)).collect();
        Self {
            tails_fwd,
            heads_fwd,
            tails_rc,
            heads_rc,
        }
    }
}

/// Single-strand view of a mutated repeat unit and its boundary register constraints.
#[derive(Debug, Clone)]
pub(crate) struct MutantOrientedView {
    pub(crate) seq: Vec<u8>,
    pub(crate) check_left: bool,
    pub(crate) check_right: bool,
    pub(crate) min_left_flank: usize,
    pub(crate) min_right_flank: usize,
}

/// Bidirectional mutant-unit template used to verify in-register reads and disambiguate subtypes.
#[derive(Debug, Clone)]
pub(crate) struct MutantUnitTemplate {
    pub(crate) fwd: MutantOrientedView,
    pub(crate) rc: MutantOrientedView,
}

impl MutantUnitTemplate {
    /// Constructs forward and reverse-complement views from a canonical mutated unit.
    #[must_use]
    pub(crate) fn new(
        mut_seq: Vec<u8>,
        diff_bounds: (usize, usize),
        has_prev: bool,
        has_next: bool,
    ) -> Self {
        let (dl, dr) = diff_bounds;
        let edit_span = dr.saturating_sub(dl);
        let right_dist = mut_seq.len().saturating_sub(dr);
        let min_l = if has_prev && edit_span < MIN_BOUNDARY_ANCHOR_BP {
            MIN_BOUNDARY_ANCHOR_BP.saturating_sub(dl)
        } else {
            0
        };
        let min_r = if has_next && edit_span < MIN_BOUNDARY_ANCHOR_BP {
            MIN_BOUNDARY_ANCHOR_BP.saturating_sub(right_dist)
        } else {
            0
        };
        let seq_rc = revcomp_bytes(&mut_seq);
        Self {
            fwd: MutantOrientedView {
                seq: mut_seq,
                check_left: has_prev,
                check_right: has_next,
                min_left_flank: min_l,
                min_right_flank: min_r,
            },
            rc: MutantOrientedView {
                seq: seq_rc,
                check_left: has_next,
                check_right: has_prev,
                min_left_flank: min_r,
                min_right_flank: min_l,
            },
        }
    }
}

fn best_left_tail_mism(read_seq: &[u8], r_anchor: usize, tails: &[Vec<u8>]) -> (usize, usize) {
    if r_anchor == 0 || tails.is_empty() {
        return (0, 0);
    }
    let mut best = (usize::MAX, 0_usize);
    for t in tails {
        let ov = r_anchor.min(t.len());
        let mism = read_seq[r_anchor - ov..r_anchor]
            .iter()
            .zip(&t[t.len() - ov..])
            .filter(|(a, b)| a != b)
            .count();
        if mism < best.0 || (mism == best.0 && ov > best.1) {
            best = (mism, ov);
            if mism == 0 {
                break;
            }
        }
    }
    if best.0 == usize::MAX { (0, 0) } else { best }
}

fn best_right_head_mism(read_seq: &[u8], r_end: usize, heads: &[Vec<u8>]) -> (usize, usize) {
    let avail = read_seq.len().saturating_sub(r_end);
    if avail == 0 || heads.is_empty() {
        return (0, 0);
    }
    let mut best = (usize::MAX, 0_usize);
    for h in heads {
        let ov = avail.min(h.len());
        let mism = read_seq[r_end..r_end + ov]
            .iter()
            .zip(&h[..ov])
            .filter(|(a, b)| a != b)
            .count();
        if mism < best.0 || (mism == best.0 && ov > best.1) {
            best = (mism, ov);
            if mism == 0 {
                break;
            }
        }
    }
    if best.0 == usize::MAX { (0, 0) } else { best }
}

fn score_view_at_anchor(
    read_seq: &[u8],
    r_anchor: isize,
    view: &MutantOrientedView,
    tails: &[Vec<u8>],
    heads: &[Vec<u8>],
) -> Option<usize> {
    let c_start = usize::try_from((-r_anchor).max(0)).unwrap_or(0);
    let r_start = usize::try_from(r_anchor.max(0)).unwrap_or(0);
    if c_start >= view.seq.len() || r_start >= read_seq.len() {
        return None;
    }
    let ov_core = (view.seq.len() - c_start).min(read_seq.len() - r_start);
    let mism_core = read_seq[r_start..r_start + ov_core]
        .iter()
        .zip(&view.seq[c_start..c_start + ov_core])
        .filter(|(a, b)| a != b)
        .count();
    if mism_core > 1 {
        return None;
    }

    let avail_l = if r_anchor > 0 {
        r_start.min(read_seq.len())
    } else {
        0
    };
    if avail_l < view.min_left_flank {
        return None;
    }
    let (mism_l, ov_l) = if view.check_left && avail_l > 0 {
        best_left_tail_mism(read_seq, r_start, tails)
    } else {
        (0, 0)
    };
    if mism_core + mism_l > 1 {
        return None;
    }

    let r_end_i = r_anchor + isize::try_from(view.seq.len()).unwrap_or(0);
    let r_end = usize::try_from(r_end_i).ok()?;
    let avail_r = read_seq.len().saturating_sub(r_end);
    if avail_r < view.min_right_flank {
        return None;
    }
    let (mism_r, ov_r) = if view.check_right && avail_r > 0 {
        best_right_head_mism(read_seq, r_end, heads)
    } else {
        (0, 0)
    };
    let total_mism = mism_core + mism_l + mism_r;
    (total_mism <= 1).then(|| (ov_core + ov_l + ov_r) - total_mism)
}

/// Scores a `MutantUnitTemplate` against `read_seq` anchored at `k`-mer `pos`, returning `(score, matched_rc)`.
#[must_use]
pub(crate) fn score_template_on_read(
    read_seq: &[u8],
    pos: usize,
    k: usize,
    tpl: &MutantUnitTemplate,
    flanks: &UnitFlankBank,
) -> Option<(usize, bool)> {
    let kmer = &read_seq[pos..pos + k];
    let pos_i = isize::try_from(pos).unwrap_or(0);
    let mut best: Option<(usize, bool)> = None;
    let views = [
        (
            &tpl.fwd,
            flanks.tails_fwd.as_slice(),
            flanks.heads_fwd.as_slice(),
            false,
        ),
        (
            &tpl.rc,
            flanks.tails_rc.as_slice(),
            flanks.heads_rc.as_slice(),
            true,
        ),
    ];
    for (view, tails, heads, is_rc_view) in views {
        for off in 0..view.seq.len() {
            let cmp = (view.seq.len() - off).min(k);
            if cmp >= 8
                && view.seq[off..off + cmp] == kmer[..cmp]
                && let Some(sc) = score_view_at_anchor(
                    read_seq,
                    pos_i - isize::try_from(off).unwrap_or(0),
                    view,
                    tails,
                    heads,
                )
                && best.is_none_or(|(b, _)| sc > b)
            {
                best = Some((sc, is_rc_view));
            }
        }
        for lead in 1..=k.saturating_sub(8) {
            let cmp = (k - lead).min(view.seq.len());
            if cmp >= 8
                && kmer[lead..lead + cmp] == view.seq[..cmp]
                && let Some(sc) = score_view_at_anchor(
                    read_seq,
                    pos_i + isize::try_from(lead).unwrap_or(0),
                    view,
                    tails,
                    heads,
                )
                && best.is_none_or(|(b, _)| sc > b)
            {
                best = Some((sc, is_rc_view));
            }
        }
    }
    best
}

/// Scores every `Mutant` role of a `k`-mer ONCE into `out` (`(hyp_idx, score, tpl_rc)`), returning
/// the winning score when `>= 2` mutant roles compete (or `None` when no filtering is needed).
pub(crate) fn score_mutant_roles(
    roles: &[ShortKmerRole],
    read_seq: &[u8],
    (pos, k): (usize, usize),
    (templates, flanks): (&[MutantUnitTemplate], &UnitFlankBank),
    out: &mut Vec<(u16, usize, bool)>,
) -> Option<usize> {
    out.clear();
    let (mut mut_cnt, mut max_score) = (0_usize, 0_usize);
    for &r in roles {
        if let ShortKmerRole::Mutant { hyp_idx, ctx_idx } = r {
            mut_cnt += 1;
            if let Some(tpl) = templates.get(usize::from(ctx_idx))
                && let Some((sc, tpl_rc)) = score_template_on_read(read_seq, pos, k, tpl, flanks)
            {
                max_score = max_score.max(sc);
                out.push((hyp_idx, sc, tpl_rc));
            }
        }
    }
    (mut_cnt >= 2 && max_score > 0).then_some(max_score)
}

#[cfg(test)]
mod tests {
    use super::{MutantUnitTemplate, UnitFlankBank, score_mutant_roles, score_template_on_read};
    use crate::catalog::UnitDef;
    use crate::repeat_mut::short_index::ShortKmerRole;

    /// The pre-#30 version that scored every mutant role before counting them.
    fn filter_reference(
        roles: &[ShortKmerRole],
        read_seq: &[u8],
        (pos, k): (usize, usize),
        (templates, flanks): (&[MutantUnitTemplate], &UnitFlankBank),
    ) -> Option<usize> {
        let mut mut_cnt = 0_usize;
        let mut max_score = 0_usize;
        for r in roles {
            if let ShortKmerRole::Mutant { ctx_idx, .. } = *r {
                mut_cnt += 1;
                if let Some(tpl) = templates.get(usize::from(ctx_idx))
                    && let Some((sc, _)) = score_template_on_read(read_seq, pos, k, tpl, flanks)
                {
                    max_score = max_score.max(sc);
                }
            }
        }
        (mut_cnt >= 2 && max_score > 0).then_some(max_score)
    }

    /// #30/#15a: single-pass mutant scoring matches the reference winning score and records every
    /// passing role in one pass.
    #[test]
    fn lone_mutant_early_return_matches_full_scoring() {
        let unit = b"CCACAGCATTCTTCTCAGTAGAGCCCACAGCATTCTTCTCAGTAGAGCCCACAGCATTCTT".to_vec();
        let mutant = |ins: &[u8]| [&unit[..30], ins, &unit[30..]].concat();
        let templates = [
            MutantUnitTemplate::new(mutant(b"C"), (30, 31), true, true),
            MutantUnitTemplate::new(mutant(b"G"), (30, 31), true, true),
        ];
        let units = [UnitDef {
            symbol: "X".to_owned(),
            seq: unit.clone(),
            motif_idx: 0,
        }];
        let flanks = UnitFlankBank::from_units(&units);
        let read = [unit.as_slice(), &mutant(b"C"), &unit].concat();
        let m = |ctx_idx| ShortKmerRole::Mutant {
            hyp_idx: 0,
            ctx_idx,
        };
        let role_sets = [
            vec![],
            vec![m(0)],
            vec![ShortKmerRole::Boundary(0), m(1)],
            vec![m(0), m(1)],
        ];
        let (k, mut some) = (25, 0);
        let mut out = Vec::new();
        for pos in 0..=read.len() - k {
            for roles in &role_sets {
                let got =
                    score_mutant_roles(roles, &read, (pos, k), (&templates, &flanks), &mut out);
                let want = filter_reference(roles, &read, (pos, k), (&templates, &flanks));
                assert_eq!(got, want, "pos {pos}, roles {roles:?}");
                some += usize::from(got.is_some());
            }
        }
        assert!(some > 0, "no k-mer scored a mutant template");
    }
}
