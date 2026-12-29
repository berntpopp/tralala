//! Degenerate unit classes: same-length units differing at one position (`(GCN)n` polyalanine).

use std::collections::{BTreeMap, BTreeSet};

use crate::seq::iupac_mask;

/// IUPAC letter of each 4-bit allele mask (`A=1 C=2 G=4 T=8`).
const IUPAC_BY_MASK: &[u8; 16] = b"-ACMGRSVTWYHKDBN";

/// Complement of a 4-bit IUPAC allele mask.
#[must_use]
pub const fn complement_mask(m: u8) -> u8 {
    ((m & 1) << 3) | ((m & 2) << 1) | ((m & 4) >> 1) | ((m & 8) >> 3)
}

/// Per-position allele masks of `units` when they share one length and differ at exactly one
/// position.
fn degenerate_masks(units: &[Vec<u8>]) -> Option<Vec<u8>> {
    let p = units.first()?.len();
    if p < 2 || units.iter().any(|u| u.len() != p) {
        return None;
    }
    let masks: Vec<u8> = (0..p)
        .map(|j| units.iter().fold(0, |m, u| m | iupac_mask(u[j])))
        .collect();
    let n_degenerate = masks.iter().filter(|m| m.count_ones() > 1).count();
    (n_degenerate == 1 && !masks.contains(&0)).then_some(masks)
}

/// Every rotation of `masks` on both strands.
fn class_rotations(masks: &[u8]) -> impl Iterator<Item = Vec<u8>> {
    let rc: Vec<u8> = masks.iter().rev().map(|&m| complement_mask(m)).collect();
    let fwd = masks.to_vec();
    (0..masks.len()).flat_map(move |r| [&fwd, &rc].map(|m| [&m[r..], &m[..r]].concat()))
}

/// Smallest IUPAC spelling of `masks` over its rotations on both strands.
fn smallest_class(masks: &[u8]) -> Vec<u8> {
    class_rotations(masks)
        .map(|m| {
            m.iter()
                .map(|&x| IUPAC_BY_MASK[usize::from(x & 15)])
                .collect()
        })
        .min()
        .unwrap_or_default()
}

/// The IUPAC class of a locus' units when they share one length and differ at exactly one
/// position (`AGC CGC GGC TGC` -> `NGC`), as its smallest rotation over both strands (`CNG`).
#[must_use]
pub fn degenerate_motif(units: &[Vec<u8>]) -> Option<Vec<u8>> {
    degenerate_masks(units).map(|m| smallest_class(&m))
}

/// The pool label of a degenerate unit family: [`degenerate_motif`] with its varying position
/// widened to `N`, so FOXL2's `NGC`, TBX1's `GCN` and XYLT1's `GCY` share `CNG`.
#[must_use]
pub fn degenerate_family(units: &[Vec<u8>]) -> Option<Vec<u8>> {
    let masks = degenerate_masks(units)?;
    let wide: Vec<u8> = masks
        .iter()
        .map(|&m| if m.count_ones() > 1 { 15 } else { m })
        .collect();
    Some(smallest_class(&wide))
}

/// Whether `unit` is one of the units of the IUPAC `class` (any rotation, either strand).
#[must_use]
pub fn unit_fits_class(class: &[u8], unit: &[u8]) -> bool {
    let masks: Vec<u8> = class.iter().map(|&b| iupac_mask(b)).collect();
    unit.len() == class.len()
        && class_rotations(&masks).any(|rot| {
            rot.iter()
                .zip(unit)
                .all(|(&m, &b)| iupac_mask(b).is_power_of_two() && iupac_mask(b) & m != 0)
        })
}

/// Most bases of `seq` an IUPAC `class` explains in one phase on one strand (an exact base whose
/// mask meets the class mask at that phase).
#[must_use]
pub fn class_hits(seq: &[u8], class: &[u8]) -> usize {
    let masks: Vec<u8> = class.iter().map(|&b| iupac_mask(b)).collect();
    let p = masks.len();
    class_rotations(&masks)
        .take(2)
        .flat_map(|pat| {
            (0..p).map(move |phase| {
                seq.iter()
                    .enumerate()
                    .filter(|&(i, &b)| {
                        let m = iupac_mask(b);
                        m.is_power_of_two() && m & pat[(i + phase) % p] != 0
                    })
                    .count()
            })
        })
        .max()
        .unwrap_or(0)
}

/// Longest run of whole consecutive units of an IUPAC `class` in `seq` (any phase, either
/// strand); a base outside the class (or an `N`) ends it.
#[must_use]
pub fn class_run(seq: &[u8], class: &[u8]) -> usize {
    let masks: Vec<u8> = class.iter().map(|&b| iupac_mask(b)).collect();
    let p = masks.len();
    if p == 0 || seq.len() < p {
        return 0;
    }
    let fits = |pat: &[u8], unit: &[u8]| {
        unit.iter().zip(pat).all(|(&b, &m)| {
            let x = iupac_mask(b);
            x.is_power_of_two() && x & m != 0
        })
    };
    let mut best = 0;
    let mut ring = vec![0_usize; p];
    // Every rotation: a tract's whole units depend on where the unit starts.
    for pat in class_rotations(&masks) {
        ring.fill(0);
        let mut slot = 0_usize;
        for unit in seq.windows(p) {
            if fits(&pat, unit) {
                ring[slot] += 1;
                best = best.max(ring[slot]);
            } else {
                ring[slot] = 0;
            }
            slot += 1;
            if slot == p {
                slot = 0;
            }
        }
    }
    best
}

/// Family label -> the canonical member motifs (`AGC`, `CCG`) of its units.
pub type Families = BTreeMap<Vec<u8>, BTreeSet<Vec<u8>>>;

/// Every family of `loci` ([`crate::catalog::LocusSpec::degenerate_families`]), merged by label:
/// one table for the pool labels and the locus weights alike.
pub fn catalogue_families<'a>(
    loci: impl IntoIterator<Item = &'a crate::catalog::LocusSpec>,
) -> Families {
    let mut out = Families::new();
    for (label, members) in loci
        .into_iter()
        .flat_map(crate::catalog::LocusSpec::degenerate_families)
    {
        out.entry(label).or_default().extend(members);
    }
    out
}

/// The family of `families` (label, members) whose class explains `seq` best when `seq` is a
/// codon mix of it: a family holding `motif` (the read's best single motif) whose class explains
/// at least `min_extra` more bases than any one member. Returns the label and its class hits.
/// One rule for every pure read, pooled or anchored, so a locus weighs under the label its own
/// reads carry (a pure `CAG` locus never under `CNG` unless its reads are `CNG` mixes).
pub fn mix_family<'a>(
    seq: &[u8],
    motif: &[u8],
    families: impl IntoIterator<Item = (&'a [u8], &'a BTreeSet<Vec<u8>>)>,
    min_extra: usize,
) -> Option<(&'a [u8], usize)> {
    let mut out = None;
    let mut top = 0;
    for (label, members) in families.into_iter().filter(|f| f.1.contains(motif)) {
        let hits = class_hits(seq, label);
        let single = members
            .iter()
            .map(|m| class_hits(seq, m))
            .max()
            .unwrap_or(0);
        if hits > top && hits >= single + min_extra {
            top = hits;
            out = Some((label, hits));
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use std::collections::{BTreeMap, BTreeSet};

    use super::{
        class_hits, class_run, degenerate_family, degenerate_motif, mix_family, unit_fits_class,
    };

    fn u(m: &[&str]) -> Vec<Vec<u8>> {
        m.iter().map(|x| x.as_bytes().to_vec()).collect()
    }

    /// Same-length units differing at one position name their IUPAC class (both strands, any
    /// rotation): FOXL2's `NGC` and TBX1's `GCN` are one class; other unit sets have none.
    #[test]
    fn degenerate_motif_of_units() {
        let ngc = degenerate_motif(&u(&["AGC", "CGC", "GGC", "TGC"]));
        assert_eq!(ngc.as_deref(), Some(&b"CNG"[..]));
        assert_eq!(degenerate_motif(&u(&["GCA", "GCC", "GCG", "GCT"])), ngc);
        assert_eq!(
            degenerate_motif(&u(&["GCC", "GCT"])).as_deref(),
            Some(&b"CRG"[..])
        );
        assert_eq!(degenerate_motif(&u(&["CAG"])), None);
        assert_eq!(degenerate_motif(&u(&["ACC", "ACT", "GCC"])), None);
        assert_eq!(degenerate_motif(&u(&["GAA", "GAAGGA"])), None);
    }

    /// Every polyalanine unit subset shares one family label; a single unit has none.
    #[test]
    fn polyalanine_unit_subsets_share_one_family() {
        let cng = Some(b"CNG".to_vec());
        for units in [
            &["AGC", "CGC", "GGC", "TGC"][..],
            &["GCA", "GCC", "GCG", "GCT"],
            &["GCC", "GCT"],
            &["GCA", "GCG"],
            &["CGC", "GGC", "TGC"],
        ] {
            assert_eq!(degenerate_family(&u(units)), cng, "{units:?}");
        }
        assert_eq!(degenerate_family(&u(&["CAG"])), None);
        assert!(unit_fits_class(b"CNG", b"GCT") && unit_fits_class(b"CNG", b"TGC"));
        assert!(!unit_fits_class(b"CNG", b"GAA") && !unit_fits_class(b"CNG", b"GCNG"));
    }

    /// A codon mix is fully explained by its class; a single codon leaves the others out.
    #[test]
    fn class_hits_counts_bases_in_phase() {
        let mix = b"GCAGCCGCGGCTGCAGCC";
        assert_eq!(class_hits(mix, b"CNG"), 18);
        assert_eq!(class_hits(&crate::seq::revcomp_bytes(mix), b"CNG"), 18);
        assert_eq!(class_hits(mix, b"AGC"), 14);
    }

    /// A codon mix takes its family label; a pure read, or one whose family lacks its motif,
    /// takes none.
    #[test]
    fn mix_family_needs_the_motif_and_extra_bases() {
        let fams = BTreeMap::from([(
            b"CNG".to_vec(),
            BTreeSet::from([b"AGC".to_vec(), b"CCG".to_vec()]),
        )]);
        let it = || fams.iter().map(|(l, m)| (l.as_slice(), m));
        let mix = b"GCAGCCGCGGCTGCAGCC".repeat(5);
        assert_eq!(mix_family(&mix, b"AGC", it(), 3), Some((&b"CNG"[..], 90)));
        assert_eq!(mix_family(&mix, b"AAG", it(), 3), None);
        assert_eq!(mix_family(&b"CAG".repeat(30), b"AGC", it(), 3), None);
    }

    /// A run counts whole in-phase units of the class on either strand; an error ends it.
    #[test]
    fn class_run_counts_whole_units() {
        let mix = b"GCAGCCGCGGCTGCAGCC".repeat(4);
        let read = [b"TTAT".as_slice(), &mix, b"ATTA"].concat();
        assert_eq!(class_run(&read, b"CNG"), 24);
        assert_eq!(class_run(&crate::seq::revcomp_bytes(&read), b"CNG"), 24);
        let mut broken = read.clone();
        broken[4 + 30] = b'A';
        assert_eq!(class_run(&broken, b"CNG"), 13);
        assert_eq!(class_run(&read, b"AGC"), 1);
        assert_eq!(class_run(b"GC", b"CNG"), 0);
    }
}
