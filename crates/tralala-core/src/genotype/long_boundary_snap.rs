//! Gap-free flank-boundary snap for long-read spanning anchors (#105).
//!
//! When a heterozygous `MNV` sits at the first 1–2 flank bases (e.g. `chr3:190267681 AT>TA`
//! beside `(TAAA)9`), Myers edit distance strictly prefers a 1-bp indel shifting the junction
//! into the repeat (`cost 1 < 2`), putting the entire downstream flank out of phase. This pure
//! sequence Hamming snap tests `delta in -3..=3` over the adjacent 24 bp flank and snaps only
//! when the current junction is out of frame (`h0 >= 6`), a unique shift restores reference unit
//! phase with `<= 3` total mismatches (`<= 1` outside the 3 boundary bases), and true flank indels
//! (`len % period == ref_rem` with exact inner 3 bp) are never altered.

use crate::catalog::LocusSpec;
use crate::genotype::fragment_anchor::ReadAnchorHit;
use crate::genotype::types::LocusRefContext;
use crate::seq::normalize_base;

const FLANK_WIN_BP: usize = 24;
const INNER_BP: usize = 3;
const MAX_SHIFT: isize = 3;

fn hamming(a: &[u8], b: &[u8]) -> usize {
    a.iter()
        .zip(b)
        .filter(|&(&x, &y)| x != y && normalize_base(x) != normalize_base(y))
        .count()
}

fn flank_window(seq: &[u8], anchor: usize, shift: isize, is_left: bool) -> Option<&[u8]> {
    let pos = anchor.checked_add_signed(shift)?;
    let start = if is_left {
        pos.checked_sub(FLANK_WIN_BP)?
    } else {
        pos
    };
    seq.get(start..start + FLANK_WIN_BP)
}

/// Returns `(best_h, best_shift, second_best_h)` over non-zero `delta in -MAX_SHIFT..=MAX_SHIFT`.
fn best_alt_shift(
    seq: &[u8],
    flank_probe: &[u8],
    anchor: usize,
    is_left: bool,
) -> (usize, isize, usize) {
    let mut best = (usize::MAX, 0_isize);
    let mut second_h = usize::MAX;
    for d in -MAX_SHIFT..=MAX_SHIFT {
        if d == 0 {
            continue;
        }
        let Some(sd) = flank_window(seq, anchor, d, is_left) else {
            continue;
        };
        let h = hamming(sd, flank_probe);
        if h < best.0 {
            second_h = best.0;
            best = (h, d);
        } else if h < second_h {
            second_h = h;
        }
    }
    (best.0, best.1, second_h)
}

/// Evaluates candidate shifts `delta in -3..=3` on one flank side and returns the snapped index
/// when a unique gap-free shift fixes an out-of-frame junction and restores reference unit phase.
fn snap_one_side(
    seq: &[u8],
    flank_probe: &[u8],
    (le, rs): (usize, usize),
    (period, ref_rem): (usize, usize),
    is_left: bool,
) -> Option<usize> {
    if flank_probe.len() < FLANK_WIN_BP {
        return None;
    }
    let anchor = if is_left { le } else { rs };
    let s0 = flank_window(seq, anchor, 0, is_left)?;
    let h0 = hamming(s0, flank_probe);
    if h0 < 6 {
        return None;
    }
    let (inner_r, outer_r) = if is_left {
        (
            FLANK_WIN_BP - INNER_BP..FLANK_WIN_BP,
            0..FLANK_WIN_BP - INNER_BP,
        )
    } else {
        (0..INNER_BP, INNER_BP..FLANK_WIN_BP)
    };
    if rs.saturating_sub(le) % period == ref_rem
        && hamming(&s0[inner_r.clone()], &flank_probe[inner_r]) == 0
    {
        return None;
    }
    let (best_h, best_d, second_h) = best_alt_shift(seq, flank_probe, anchor, is_left);
    let sd = flank_window(seq, anchor, best_d, is_left)?;
    let outer_h = hamming(&sd[outer_r.clone()], &flank_probe[outer_r]);
    let new_pos = anchor.checked_add_signed(best_d)?;
    let (new_le, new_rs) = if is_left {
        (new_pos, rs)
    } else {
        (le, new_pos)
    };
    let ok = best_h <= 3
        && h0 >= best_h + 4
        && second_h >= best_h + 3
        && outer_h <= 1
        && new_le <= new_rs
        && (new_rs - new_le) % period == ref_rem;
    ok.then_some(new_pos)
}

/// Snaps spanning `STR` (`period in 1..=12`) left/right junctions via gap-free flank Hamming.
pub(super) fn snap_boundaries(
    hit: &mut ReadAnchorHit,
    locus: &LocusSpec,
    ref_ctx: &LocusRefContext,
) {
    let period = usize::try_from(locus.primary_motif_len).unwrap_or(0);
    if period == 0 || period > 12 {
        return;
    }
    let (Some(mut le), Some(mut rs)) = (hit.left_end, hit.right_start) else {
        return;
    };
    if le > rs {
        return;
    }
    let ref_tract = usize::try_from(locus.end.saturating_sub(locus.start0)).unwrap_or(0);
    let phase = (period, ref_tract % period);
    let (lf, rf) = ref_ctx.flanks(locus);
    if rf.len() >= FLANK_WIN_BP
        && let Some(new_rs) =
            snap_one_side(&hit.seq_plus, &rf[..FLANK_WIN_BP], (le, rs), phase, false)
    {
        rs = new_rs;
        hit.right_start = Some(rs);
    }
    if lf.len() >= FLANK_WIN_BP
        && let Some(new_le) = snap_one_side(
            &hit.seq_plus,
            &lf[lf.len() - FLANK_WIN_BP..],
            (le, rs),
            phase,
            true,
        )
    {
        le = new_le;
        hit.left_end = Some(le);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::catalog::parse_trgt_catalog;

    fn make_hit(seq: &[u8], le: usize, rs: usize) -> ReadAnchorHit {
        ReadAnchorHit {
            seq_plus: seq.to_vec(),
            qual_plus: vec![30; seq.len()],
            left_end: Some(le),
            right_start: Some(rs),
            left_anchor_bp: 64,
            right_anchor_bp: 64,
            reverse: false,
            ambiguous_end: false,
        }
    }

    /// Regression (#105 `chr3_190267644_u9`): right-flank 2-bp MNV `AT>TA` beside `(TAAA)9` causes
    /// Myers to shift `right_start` `-1 bp` into the repeat (`len = 35`). Gap-free Hamming snap
    /// restores `rs + 1` (`len = 36`, exact 9 units) even with 1 ONT error in the outer flank.
    #[test]
    fn snaps_right_flank_mnv_back_to_unit_phase() -> Result<(), Box<dyn std::error::Error>> {
        let lf = b"CGTACTAGAGCGAACCTCCGTCTCAAAAG";
        let rep = b"TAAA".repeat(9);
        let rf = b"ATAAATAAATTATAGGTGGACCGTACGTA";
        let ref_win = [lf.as_slice(), rep.as_slice(), rf.as_slice()].concat();
        let start = u64::try_from(lf.len())?;
        let end = start + u64::try_from(rep.len())?;
        let line = format!("chr3\t{start}\t{end}\tID=T;MOTIFS=TAAA;STRUC=(TAAA)n\n");
        let locus = parse_trgt_catalog(&line)?.remove(0);
        let ref_ctx = LocusRefContext::from_window(&locus, 0, &ref_win)?;
        // Alt haplotype: right flank starts with TA instead of AT, plus 1 ONT base error at +14.
        let mut alt_rf = rf.to_vec();
        alt_rf[0] = b'T';
        alt_rf[1] = b'A';
        alt_rf[14] = b'C';
        let read_seq = [lf.as_slice(), rep.as_slice(), alt_rf.as_slice()].concat();
        // Myers put rs 1 bp left of true boundary (35 bp tract).
        let mut hit = make_hit(&read_seq, lf.len(), lf.len() + rep.len() - 1);
        snap_boundaries(&mut hit, &locus, &ref_ctx);
        assert_eq!(hit.left_end, Some(lf.len()));
        assert_eq!(hit.right_start, Some(lf.len() + rep.len()));
        Ok(())
    }

    /// True 1-bp deletion in flank (at base 3) or true 1-unit repeat expansion must NOT snap.
    #[test]
    fn preserves_true_flank_indel_and_true_repeat_expansion()
    -> Result<(), Box<dyn std::error::Error>> {
        let lf = b"GCTAGCATAGCGAACCTCCGTCTCAAAAG";
        let rep = b"TG".repeat(20);
        let rf = b"ATAAAAAGAGATTTGTTTCCAGTACGTAC";
        let ref_win = [lf.as_slice(), rep.as_slice(), rf.as_slice()].concat();
        let start = u64::try_from(lf.len())?;
        let end = start + u64::try_from(rep.len())?;
        let line = format!("chr7\t{start}\t{end}\tID=T;MOTIFS=TG;STRUC=(TG)n\n");
        let locus = parse_trgt_catalog(&line)?.remove(0);
        let ref_ctx = LocusRefContext::from_window(&locus, 0, &ref_win)?;

        // Case 1: True 21-unit expansion (chr7_133739222_u20 T>TTG).
        let exp_rep = b"TG".repeat(21);
        let exp_seq = [lf.as_slice(), exp_rep.as_slice(), rf.as_slice()].concat();
        let mut hit = make_hit(&exp_seq, lf.len(), lf.len() + exp_rep.len());
        snap_boundaries(&mut hit, &locus, &ref_ctx);
        assert_eq!(hit.right_start, Some(lf.len() + exp_rep.len()));

        // Case 2: True 1-bp deletion at flank base 3 (tract stays 40 bp, inner 3 bp exact).
        let del_rf = [&rf[..3], &rf[4..]].concat();
        let del_seq = [lf.as_slice(), rep.as_slice(), del_rf.as_slice()].concat();
        let mut hit2 = make_hit(&del_seq, lf.len(), lf.len() + rep.len());
        snap_boundaries(&mut hit2, &locus, &ref_ctx);
        assert_eq!(hit2.right_start, Some(lf.len() + rep.len()));
        Ok(())
    }

    /// Left-flank 2-bp MNV causing a +1 bp shift into the repeat snaps cleanly back to `-1`.
    #[test]
    fn snaps_left_flank_mnv_back_to_unit_phase() -> Result<(), Box<dyn std::error::Error>> {
        let lf = b"ACGTACGTCCAGTCAGTCGTAGCTGACGT";
        let rep = b"CAG".repeat(10);
        let rf = b"TGCATGCATTGCATGCATGGCTAGCTAGC";
        let ref_win = [lf.as_slice(), rep.as_slice(), rf.as_slice()].concat();
        let start = u64::try_from(lf.len())?;
        let end = start + u64::try_from(rep.len())?;
        let line = format!("chr1\t{start}\t{end}\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n");
        let locus = parse_trgt_catalog(&line)?.remove(0);
        let ref_ctx = LocusRefContext::from_window(&locus, 0, &ref_win)?;
        let mut alt_lf = lf.to_vec();
        let n = alt_lf.len();
        alt_lf[n - 2] = b'T';
        alt_lf[n - 1] = b'G';
        let read_seq = [alt_lf.as_slice(), rep.as_slice(), rf.as_slice()].concat();
        // Myers shifted le 1 bp right into the repeat.
        let mut hit = make_hit(&read_seq, lf.len() + 1, lf.len() + rep.len());
        snap_boundaries(&mut hit, &locus, &ref_ctx);
        assert_eq!(hit.left_end, Some(lf.len()));
        assert_eq!(hit.right_start, Some(lf.len() + rep.len()));
        Ok(())
    }
}
