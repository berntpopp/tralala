//! Unique flank anchors (ws-7y2): a flank piece counts for its locus only with
//! `min_unique_anchor_bp` bases outside repeat-like windows. A pure read mismapped onto a
//! `GC`-repeat-like flank (FOXL2's `GCN` reads on `HOXA13`, `HOXA13`'s on `FRAXE`) has none.

use std::collections::BTreeMap;

use crate::catalog::LocusSpec;
use crate::degenerate::complement_mask;
use crate::genotype::fragment_anchor::ReadAnchorHit;
use crate::genotype::types::RawReadRecord;
use crate::seq::iupac_mask;

/// Unit lengths whose one-base degenerate classes are tested (longer units: the unit only).
const MAX_WIDENED_UNIT: usize = 6;

/// The repeat classes of a locus and the window test that marks a flank base repeat-like.
#[derive(Debug, Clone)]
pub(crate) struct UniqueFlank {
    /// Deduplicated per-phase patterns grouped by `(period, flat_masks)` so the sliding window
    /// scans contiguous memory without `%` divisions.
    groups: Vec<(usize, Vec<u8>)>,
    /// Window length and its smallest repeat-like hit count.
    window: usize,
    min_hits: usize,
    /// Non-repeat bases a piece needs (`0`: every piece passes).
    need: usize,
}

/// Each unit of `locus` and, for a short unit, each of its one-base `N` widenings (`CCG` ->
/// `NCG`, `CNG`, `CCN`): the degenerate family a codon mix of the unit belongs to.
fn locus_classes(locus: &LocusSpec) -> Vec<Vec<u8>> {
    let mut out: Vec<Vec<u8>> = Vec::new();
    for m in &locus.canonical_motifs {
        let masks: Vec<u8> = m.iter().map(|&b| iupac_mask(b)).collect();
        if (3..=MAX_WIDENED_UNIT).contains(&masks.len()) {
            out.extend((0..masks.len()).map(|j| {
                let mut w = masks.clone();
                w[j] = 15;
                w
            }));
        } else {
            out.push(masks);
        }
    }
    out.sort();
    out.dedup();
    out
}

impl UniqueFlank {
    pub(crate) fn new(locus: &LocusSpec, need: usize, min_purity: f64) -> Self {
        let mut by_len: BTreeMap<usize, Vec<Vec<u8>>> = BTreeMap::new();
        for c in locus_classes(locus) {
            if c.is_empty() {
                continue;
            }
            let rc: Vec<u8> = c.iter().rev().map(|&m| complement_mask(m)).collect();
            for pat in [c, rc] {
                let p = pat.len();
                let entry = by_len.entry(p).or_default();
                entry.extend((0..p).map(|r| [&pat[r..], &pat[..r]].concat()));
            }
        }
        let groups = by_len
            .into_iter()
            .map(|(p, mut pats)| {
                pats.sort();
                pats.dedup();
                let mut flat = Vec::with_capacity(pats.len() * p);
                for pat in pats {
                    flat.extend_from_slice(&pat);
                }
                (p, flat)
            })
            .collect();
        let window = need.max(1);
        let hits = (min_purity * crate::num::usize_to_f64(window)).ceil();
        Self {
            groups,
            window,
            min_hits: usize::try_from(crate::num::f64_to_u32_clamped(hits)).unwrap_or(window),
            need,
        }
    }

    /// Whether an anchor placed by its mapping alone (no junction on the `left`/right side) is a
    /// mismapped pure read: its aligned bases are repeat-like and the aligner clipped at least as
    /// many as it aligned (FOXL2's `GCN` reads on `HOXA13`, `40M` of `151`). A fully aligned read
    /// in a neighbouring tract (`HOXA13-II` next to `HOXA13-I`) still anchors, unweighted.
    pub(crate) fn clipped_repeat_anchor(
        &self,
        read: &RawReadRecord,
        hit: &ReadAnchorHit,
        left: bool,
    ) -> bool {
        let junction = if left { hit.left_end } else { hit.right_start };
        let piece = flank_piece(read, hit, left);
        let clipped = read.seq.len().saturating_sub(piece.len());
        junction.is_none() && clipped >= piece.len() && self.tested_repeat_like(piece)
    }

    /// Whether `piece` is long enough to be tested yet repeat-like: an anchor that may have
    /// slid into a tract. A shorter piece is no evidence either way.
    pub(crate) fn tested_repeat_like(&self, piece: &[u8]) -> bool {
        self.need > 0 && piece.len() >= self.need && !self.is_unique(piece)
    }

    /// Whether `piece` has `need` bases no repeat-like window (`min_hits` of `window` bases in
    /// one phase of one class) covers. Stops once found.
    pub(crate) fn is_unique(&self, piece: &[u8]) -> bool {
        let (w, n) = (self.window, piece.len());
        if self.need == 0 {
            return true;
        }
        if n < self.need {
            return false;
        }
        let masks: Vec<u8> = piece
            .iter()
            .map(|&b| {
                let m = iupac_mask(b);
                if m.is_power_of_two() { m } else { 0 }
            })
            .collect();
        let mut counts: Vec<Vec<usize>> = self
            .groups
            .iter()
            .map(|(p, flat)| init_group_counts(*p, flat, &masks[..w]))
            .collect();
        let mut rems: Vec<(usize, usize)> = self.groups.iter().map(|(p, _)| (w % p, 0)).collect();
        let (mut cover_end, mut unique) = (0, 0);
        for s in 0..=n - w {
            let hit = if s == 0 {
                counts.iter().any(|g| g.iter().any(|&c| c >= self.min_hits))
            } else {
                step_group_counts(
                    &self.groups,
                    (&mut counts, &mut rems),
                    (masks[s + w - 1], masks[s - 1]),
                    self.min_hits,
                )
            };
            if hit {
                cover_end = s + w;
            }
            unique += usize::from(cover_end <= s);
            if unique >= self.need {
                return true;
            }
        }
        unique + (n - w + 1..n).filter(|&j| j >= cover_end).count() >= self.need
    }
}

/// Initial window hit counts for one `(period, flat_patterns)` group over `first_w`.
fn init_group_counts(p: usize, flat: &[u8], first_w: &[u8]) -> Vec<usize> {
    let mut out = vec![0_usize; flat.chunks_exact(p).len()];
    let mut rem = 0;
    for &m in first_w {
        if m != 0 {
            for (c, pat) in out.iter_mut().zip(flat.chunks_exact(p)) {
                *c += usize::from((m & pat[rem]) != 0);
            }
        }
        rem += 1;
        if rem == p {
            rem = 0;
        }
    }
    out
}

/// Advances all period groups by one base without `%` and reports whether any hits `min_hits`.
fn step_group_counts(
    groups: &[(usize, Vec<u8>)],
    (counts, rems): (&mut [Vec<usize>], &mut [(usize, usize)]),
    (m_add, m_sub): (u8, u8),
    min_hits: usize,
) -> bool {
    let mut any_hit = false;
    for (((p, flat), grp), (r_add, r_sub)) in
        groups.iter().zip(counts.iter_mut()).zip(rems.iter_mut())
    {
        let (ra, rs) = (*r_add, *r_sub);
        for (c, pat) in grp.iter_mut().zip(flat.chunks_exact(*p)) {
            *c = *c + usize::from((m_add & pat[ra]) != 0) - usize::from((m_sub & pat[rs]) != 0);
            any_hit |= *c >= min_hits;
        }
        *r_add = if ra + 1 == *p { 0 } else { ra + 1 };
        *r_sub = if rs + 1 == *p { 0 } else { rs + 1 };
    }
    any_hit
}

/// The flank bases of an anchor read: before its left junction (`left`) or after its right
/// one; a read placed only by its mapping (no junction) offers its aligned bases, as bases the
/// aligner clipped are no evidence of this place (FOXL2 junction reads clipped onto `HOXA13`).
pub(crate) fn flank_piece<'r>(
    read: &'r RawReadRecord,
    hit: &'r ReadAnchorHit,
    left: bool,
) -> &'r [u8] {
    let s = &hit.seq_plus;
    let cut = if left { hit.left_end } else { hit.right_start };
    match cut {
        Some(c) if left => s.get(..c).unwrap_or(s),
        Some(c) => s.get(c..).unwrap_or(s),
        None => {
            let lead = usize::try_from(read.lead_soft_clip).unwrap_or(0);
            let trail = usize::try_from(read.trail_soft_clip).unwrap_or(0);
            let end = read.seq.len().saturating_sub(trail);
            read.seq.get(lead..end).unwrap_or_default()
        }
    }
}

#[cfg(test)]
mod tests {
    use super::UniqueFlank;
    use crate::catalog::parse_trgt_catalog;
    use crate::rng::RngStream;

    fn fraxe() -> Result<UniqueFlank, Box<dyn std::error::Error>> {
        let bed = "chrX\t1000\t1045\tID=F;MOTIFS=CCG;STRUC=(CCG)n\n";
        let locus = parse_trgt_catalog(bed)?.remove(0);
        Ok(UniqueFlank::new(&locus, 20, 0.85))
    }

    fn random(n: usize, rng: &mut RngStream) -> Vec<u8> {
        (0..n)
            .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
            .collect()
    }

    /// `HOXA13`'s `GCN` codon mix on the `CCG` locus `FRAXE` is repeat-like on either strand; a
    /// random flank is not; a piece needs 20 non-repeat bases, not 20 bases next to a repeat.
    #[test]
    fn gcn_mix_on_a_ccg_locus_is_not_unique() -> Result<(), Box<dyn std::error::Error>> {
        let u = fraxe()?;
        let mix = b"GCAGCCGCTGCCGCCGCGGCAGCTGCCGCCGCAGCTGCCGCCGCGGCA".repeat(3);
        assert!(!u.is_unique(&mix));
        assert!(!u.is_unique(&crate::seq::revcomp_bytes(&mix)));
        let mut rng = RngStream::new(3, "UNIQUE_ANCHOR");
        let flank = random(100, &mut rng);
        assert!(u.is_unique(&flank));
        assert!(!u.is_unique(&flank[..19]));
        assert!(u.is_unique(&[&flank[..30], &mix[..].repeat(2)].concat()));
        assert!(!u.is_unique(&[&flank[..8], &mix[..]].concat()));
        assert!(
            UniqueFlank::new(
                &parse_trgt_catalog("chrX\t1000\t1045\tID=F;MOTIFS=CCG;STRUC=(CCG)n\n")?[0],
                0,
                0.85
            )
            .is_unique(&mix)
        );
        Ok(())
    }

    /// A read placed by its mapping alone offers only its aligned bases: a FOXL2 junction read
    /// whose unique flank bwa clipped onto HOXA13 is repeat there, not a unique anchor (ws-8a).
    #[test]
    fn a_clipped_flank_is_no_anchor() -> Result<(), Box<dyn std::error::Error>> {
        let u = fraxe()?;
        let mut rng = RngStream::new(5, "UNIQUE_ANCHOR");
        let mix = b"GCAGCCGCTGCCGCCGCGGCAGCTGCCGCCGCAGCTGCCGCCGCGGCA".repeat(2);
        let mut read = crate::genotype::types::RawReadRecord {
            seq: [
                random(40, &mut rng),
                mix[..60].to_vec(),
                random(50, &mut rng),
            ]
            .concat(),
            lead_soft_clip: 40,
            trail_soft_clip: 50,
            ..Default::default()
        };
        let hit = |r: &crate::genotype::types::RawReadRecord| super::ReadAnchorHit {
            seq_plus: r.seq.clone(),
            qual_plus: Vec::new(),
            left_end: None,
            right_start: None,
            left_anchor_bp: 0,
            right_anchor_bp: 0,
            reverse: false,
            ambiguous_end: false,
        };
        assert!(u.is_unique(&read.seq));
        assert!(u.tested_repeat_like(super::flank_piece(&read, &hit(&read), true)));
        assert!(u.clipped_repeat_anchor(&read, &hit(&read), true));
        // A real anchor fully aligned in a neighbouring GCN tract (HOXA13-II next to -I) stays.
        read.seq = mix.clone();
        (read.lead_soft_clip, read.trail_soft_clip) = (0, 0);
        assert!(!u.clipped_repeat_anchor(&read, &hit(&read), true));
        Ok(())
    }
}
