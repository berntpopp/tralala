//! Per-motif counts (`MC`) of a sequence-less short-read allele read off its flank partials.
//!
//! A segment-vector state cannot hold an interior unit of another motif (`FMR1 (CGG)n(AGG)n`
//! with an `AGG` every 10 `CGG`s), but the 5'- and 3'-anchored tails show each unit's motif.

use std::collections::{BTreeMap, BTreeSet};

use crate::catalog::LocusSpec;
use crate::catalog::types::{ClassBranch, CompiledSegment, UnitDef};
use crate::genotype::fragment::{ClassifiedFragments, FlankingPartialFrag};
use crate::genotype::params::ShortModelParams;
use crate::genotype::segment_states::uncounted_repeat_modes;
use crate::genotype::types::CalledAllele;

/// Rewrites the `MC` of each sequence-less allele of a multi-motif locus from the longest
/// allele's flank partials ([`unit_majorities`]): their tally when they cover it end to end,
/// else unknown (empty) when the units they do show cannot be held by a segment split (an
/// interior `AGG`, [`fits_segment_order`]); otherwise the split stands.
pub(crate) fn apply_partial_tallies(
    alleles: &mut [CalledAllele],
    keyed: &[bool],
    locus: &LocusSpec,
    frags: &ClassifiedFragments,
    p: &ShortModelParams,
) {
    let totals: Vec<u32> = alleles.iter().map(|a| a.repcn).collect();
    let sizes: Vec<(u32, u32)> = alleles.iter().map(|a| (a.repcn, a.allele_bp)).collect();
    let slots = locus.motifs_ref_oriented.len();
    for (i, a) in alleles
        .iter_mut()
        .enumerate()
        .filter(|a| a.1.alt_seq.is_none())
    {
        let Some((b_idx, cb)) = locus
            .branches
            .iter()
            .enumerate()
            .find(|b| b.1.id == a.branch_id)
        else {
            continue;
        };
        // A shorter allele's tails mix with the longer one's at the same unit positions, and an
        // equal total of another length is another allele's too when lengths key the states
        // (`DM2` segment vectors; not `RUNX2` uncounted-run states).
        let by_len = keyed.get(i).copied().unwrap_or(false);
        let other =
            |&(t, bp): &(u32, u32)| t > a.repcn || (by_len && t == a.repcn && bp != a.allele_bp);
        if slots < 2 || sizes.iter().any(other) {
            continue;
        }
        let floor = totals.iter().copied().filter(|&t| t < a.repcn).max();
        // Pack tails decode on their own best class; any class sharing a motif reads the same
        // units (`FMR1` `two_AGG` tails for a `default` allele), unlike `RFC1` `AAAAG`/`AAGGG`.
        let mine = branch_motifs(cb);
        let parts = frags.flanking_partials.iter().filter(|f| {
            let fb = locus.branches.iter().find(|b| b.id == f.branch_id);
            fb.is_some_and(|b| branch_motifs(b).iter().any(|m| mine.contains(m)))
        });
        let maj = unit_majorities(parts, (a.repcn, floor.unwrap_or(0)));
        if let Some(mut mc) = tally(&maj, slots) {
            // Tails carry counted units only; an uncounted run takes its own tails' mode.
            match uncounted_repeat_modes(locus, (b_idx, frags, floor.unwrap_or(0)), p) {
                Some(modes) => modes.into_iter().for_each(|(m, c)| mc[m] = c),
                None => mc.clear(),
            }
            a.motif_counts = mc;
        } else if !fits_segment_order(
            &maj.iter().flatten().copied().collect::<Vec<_>>(),
            &segment_motif_order(cb),
        ) {
            a.motif_counts = Vec::new();
        }
    }
}

pub(crate) fn counted_repeat_units(cb: &ClassBranch) -> impl Iterator<Item = &[UnitDef]> {
    cb.segments
        .iter()
        .zip(&cb.counted_mask)
        .filter_map(|(s, &c)| match s {
            CompiledSegment::Repeat { units, .. } if c => Some(units.as_slice()),
            _ => None,
        })
}

/// A tail's unit motifs of counted repeat segments only. `chain` holds every decoded unit in
/// segment order (`segment_counts` of each repeat or array segment); an uncounted run (the
/// `HD_HTT` CCG after the counted CAG tract) would otherwise take counted unit positions.
/// Empty if the chain does not match the counts.
pub(crate) fn counted_unit_chain(
    cb: &ClassBranch,
    segment_counts: &[u32],
    chain: &[u16],
) -> Vec<u16> {
    let (mut out, mut at) = (Vec::new(), 0_usize);
    for (i, seg) in cb.segments.iter().enumerate() {
        if !matches!(
            seg,
            CompiledSegment::Repeat { .. } | CompiledSegment::Array { .. }
        ) {
            continue;
        }
        let n = segment_counts.get(i).map_or(0, |&n| n as usize);
        let Some(run) = chain.get(at..at + n) else {
            return Vec::new();
        };
        if cb.counted_mask.get(i).copied().unwrap_or(false) {
            out.extend_from_slice(run);
        }
        at += n;
    }
    if at == chain.len() { out } else { Vec::new() }
}

/// Motifs of a branch's counted repeat units.
fn branch_motifs(cb: &ClassBranch) -> BTreeSet<u16> {
    counted_repeat_units(cb)
        .flatten()
        .map(|u| u.motif_idx)
        .collect()
}

/// Motif of each counted repeat segment (its first unit), in grammar order.
fn segment_motif_order(cb: &ClassBranch) -> Vec<u16> {
    counted_repeat_units(cb)
        .filter_map(|u| u.first().map(|u| u.motif_idx))
        .collect()
}

/// Whether a tail's unit motifs are runs of the segment motifs in grammar order, i.e. a
/// segment split can hold them: `CGG CGG AGG CGG` under `(CGG)n(AGG)n` cannot.
pub(crate) fn fits_segment_order(chain: &[u16], order: &[u16]) -> bool {
    let mut seg = order.iter();
    let mut cur = None;
    for &m in chain {
        if cur == Some(m) {
            continue;
        }
        match seg.find(|&&o| o == m) {
            Some(&o) => cur = Some(o),
            None => return false,
        }
    }
    true
}

/// Majority motif of each unit `i` of a `total`-unit allele over the tails that reach it: a
/// 5'-anchored tail's unit `i`, a 3'-anchored tail's unit `total - 1 - i` from its far end.
/// Only tails of more than `floor` units (longer than any shorter allele) vote, and a tail's
/// open-end unit may be clipped, so it is dropped. `None`: no vote, or a tie. A lone read
/// error stays a minority at its unit.
pub(crate) fn unit_majorities<'a>(
    parts: impl Iterator<Item = &'a FlankingPartialFrag>,
    (total, floor): (u32, u32),
) -> Vec<Option<u16>> {
    let n = usize::try_from(total).unwrap_or(0);
    let floor = usize::try_from(floor).unwrap_or(usize::MAX);
    let mut votes = vec![BTreeMap::<u16, u32>::new(); n];
    for f in parts {
        let seen = f.units.len().saturating_sub(1);
        if seen <= floor {
            continue;
        }
        let (units, first) = if f.from_seg0 {
            (&f.units[..seen], Some(0))
        } else {
            (&f.units[1..], n.checked_sub(seen))
        };
        // A 3' tail longer than the allele starts before unit 0: its first units fall off.
        let skip = if f.from_seg0 {
            0
        } else {
            seen.saturating_sub(n)
        };
        let first = first.unwrap_or(0);
        for (j, &m) in units.iter().enumerate().skip(skip) {
            if let Some(v) = votes.get_mut(first + j - skip) {
                *v.entry(m).or_insert(0) += 1;
            }
        }
    }
    votes
        .iter()
        .map(|v| {
            let mut ranked: Vec<(u16, u32)> = v.iter().map(|(&m, &c)| (m, c)).collect();
            ranked.sort_by_key(|t| std::cmp::Reverse(t.1));
            match ranked[..] {
                [(m, c), (_, d), ..] if c > d => Some(m),
                [(m, _)] => Some(m),
                _ => None,
            }
        })
        .collect()
}

/// Per-motif counts of fully covered unit majorities; `None` if a unit has none.
fn tally(maj: &[Option<u16>], slots: usize) -> Option<Vec<u32>> {
    let mut mc = vec![0_u32; slots];
    for m in maj {
        *mc.get_mut(usize::from((*m)?))? += 1;
    }
    Some(mc)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tail(units: &[u16], from_seg0: bool) -> FlankingPartialFrag {
        FlankingPartialFrag {
            ev: None,
            min_units: 0,
            overhang_bp: 0,
            mapq: 60,
            branch_id: "b".to_owned(),
            segments: Vec::new(),
            from_seg0,
            far_llrs: Vec::new(),
            closes_count: false,
            crosses_literal: false,
            branch_lns: Vec::new(),
            class_fit: Vec::new(),
            units: units.to_vec(),
            unique_anchor: true,
            open_end: None,
        }
    }

    #[test]
    fn tails_from_both_flanks_cover_the_allele() {
        // 8 units, motif 1 at unit 2: 5' tail sees units 0..4 (+1 clipped), 3' tail units 4..8.
        let run = |parts: &[FlankingPartialFrag], floor| {
            tally(&unit_majorities(parts.iter(), (8, floor)), 2)
        };
        let parts = [
            tail(&[0, 0, 1, 0, 0, 0], true),
            tail(&[0, 0, 0, 0, 0], false),
        ];
        assert_eq!(run(&parts, 0), Some(vec![7, 1]));
        // A gap at unit 5: the 3' tail now reaches only units 6..8.
        let parts = [tail(&[0, 0, 1, 0, 0, 0], true), tail(&[0, 0, 0], false)];
        assert_eq!(run(&parts, 0), None);
        let maj = unit_majorities(parts.iter(), (8, 0));
        assert_eq!((maj[2], maj[5]), (Some(1), None));
        // Tails no longer than the shorter allele (`floor`) do not vote.
        assert_eq!(run(&parts, 5), None);
        // A 3' tail longer than the allele votes only on the allele's units.
        let parts = [tail(&[1, 1, 1, 0, 0, 0, 0, 0, 0, 1, 0], false)];
        assert_eq!(run(&parts, 0), Some(vec![7, 1]));
    }

    #[test]
    fn only_counted_segment_units_stay_in_a_tail_chain() -> Result<(), String> {
        let bed = "chr4\t200\t230\tID=H;MOTIFS=CAG,CCG;STRUC=(CAG)nCAACAG(CCG)n\n";
        let mut l = crate::catalog::parse_trgt_catalog(bed).map_err(|e| e.to_string())?;
        let mut cb = l.remove(0).branches.remove(0);
        let n = cb.segments.len();
        cb.counted_mask = (0..n).map(|i| i == 0).collect();
        let counts: Vec<u32> = (0..n)
            .map(|i| [3, 2, 2].get(i).copied().unwrap_or(0))
            .collect();
        assert_eq!(
            counted_unit_chain(&cb, &counts, &[0, 0, 0, 1, 1]),
            vec![0, 0, 0]
        );
        assert_eq!(
            counted_unit_chain(&cb, &counts, &[0, 0, 1, 1]),
            Vec::<u16>::new()
        );
        Ok(())
    }

    #[test]
    fn a_chain_fits_the_segment_order_only_as_runs_in_that_order() {
        assert!(fits_segment_order(&[0, 0, 1, 1], &[0, 1]));
        assert!(fits_segment_order(&[1, 1], &[0, 1]));
        assert!(!fits_segment_order(&[0, 1, 0], &[0, 1]));
        assert!(!fits_segment_order(&[0, 1, 0], &[0]));
    }

    /// `FMR1` tails (28 CGG, 2 AGG at 30 units) and a `default` allele per `(repcn, bp)`.
    fn fmr1_tally(sizes: &[(u32, u32)], keyed: &[bool]) -> Result<Vec<Vec<u32>>, String> {
        let path = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../packs/FXS_FMR1/pack.json"
        );
        let json = std::fs::read_to_string(path).map_err(|e| e.to_string())?;
        let locus = crate::catalog::load_pack_json(&json, "hg38").map_err(|e| e.to_string())?;
        let slot = |m: &[u8]| locus.motifs_ref_oriented.iter().position(|x| x == m);
        let (c, g) = (slot(b"CGG").ok_or("CGG")?, slot(b"AGG").ok_or("AGG")?);
        let (c16, g16) = (
            u16::try_from(c).map_err(|e| e.to_string())?,
            u16::try_from(g).map_err(|e| e.to_string())?,
        );
        // 30 units: 9 CGG, AGG, 9 CGG, AGG, 10 CGG.
        let chain: Vec<u16> = [
            vec![c16; 9],
            vec![g16],
            vec![c16; 9],
            vec![g16],
            vec![c16; 10],
        ]
        .concat();
        let mut tails = vec![
            tail(&[&chain[..20], &[c16]].concat(), true),
            tail(&[&[c16], &chain[10..]].concat(), false),
        ];
        for t in &mut tails {
            t.branch_id = "hprc_10A9".to_owned();
        }
        let frags = ClassifiedFragments {
            flanking_partials: tails,
            ..ClassifiedFragments::default()
        };
        let mut alleles: Vec<CalledAllele> = sizes
            .iter()
            .map(|&(repcn, allele_bp)| CalledAllele {
                repcn,
                ci_lo: repcn,
                ci_hi: repcn,
                allele_bp,
                motif_counts: vec![0; locus.motifs_ref_oriented.len()],
                branch_id: "default".to_owned(),
                alt_seq: None,
                class_resolved: false,
                purity: None,
                somatic_sd: None,
                cpg_meth: None,
                spread: None,
                km_sized: false,
            })
            .collect();
        apply_partial_tallies(
            &mut alleles,
            keyed,
            &locus,
            &frags,
            &ShortModelParams::default(),
        );
        Ok(alleles
            .iter()
            .map(|a| vec![a.motif_counts[c], a.motif_counts[g]])
            .collect())
    }

    /// A pack allele called on one class takes its `MC` from tails decoded on another class
    /// that shares its counted motif (`FMR1` `hprc_10A9` tails for a `default` allele).
    #[test]
    fn tails_of_another_class_lend_their_units() -> Result<(), String> {
        assert_eq!(fmr1_tally(&[(30, 90)], &[false])?, vec![vec![28, 2]]);
        Ok(())
    }

    /// Equal totals of other lengths are other alleles only when their state is keyed by
    /// length (`DM2` segment vectors), not uncounted-run states (`RUNX2` polyQ).
    #[test]
    fn only_keyed_equal_totals_of_other_lengths_withhold_tails() -> Result<(), String> {
        let sizes = [(30, 90), (30, 93)];
        assert_eq!(fmr1_tally(&sizes, &[false; 2])?, vec![vec![28, 2]; 2]);
        assert_eq!(fmr1_tally(&sizes, &[true; 2])?, vec![vec![0, 0]; 2]);
        Ok(())
    }
}
