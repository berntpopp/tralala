//! Which pure in-repeat pairs a locus keeps as its own: the one rule behind both the locus's
//! hand-back of its local pairs to the sample pool (`fragment_pair_irr.rs`) and the harvest
//! leaving such a pair out of the pool. A pair the locus uses as an anchored in-repeat read stays
//! out as well, so a pair is in-repeat evidence exactly once.

use std::cell::OnceCell;

use super::fragment::AnchoredIrrRule;
use super::params::ShortModelParams;
use super::read_bag::{HeldRead, ReadBag};
use super::types::LocusRefContext;
use super::unit_kmers::{
    UnitKmers, best_irr_motif_purity_with_kmers, locus_has_multi_or_long_units,
};
use crate::catalog::LocusSpec;

/// The motif under which `locus` reads both mates as its own pure repeat, if it does.
pub(super) fn own_pair_motif(
    (seq1, seq2): (&[u8], &[u8]),
    (locus, unit_kmers): (&LocusSpec, Option<&UnitKmers>),
    p: &ShortModelParams,
) -> Option<Vec<u8>> {
    let min_pur = if unit_kmers.is_some() {
        p.pair_irr_min_purity_kmers
    } else {
        p.pair_irr_min_purity
    };
    let own = |seq: &[u8]| {
        best_irr_motif_purity_with_kmers(seq, locus, unit_kmers, p.purity_phase_window_bp)
            .filter(|&(_, pur)| pur >= min_pur)
            .map(|(motif, _)| motif)
    };
    let (m1, m2) = (own(seq1)?, own(seq2)?);
    let listed = |m: &Vec<u8>| locus.canonical_motifs.contains(m);
    (m1 == m2 || (listed(&m1) && listed(&m2))).then_some(m1)
}

/// Decides for one locus which pairs held there stay out of the sample pool: its own pure
/// in-repeat pairs, which the genotyper hands back to the pool itself, and pairs it uses as an
/// anchored in-repeat read.
#[derive(Debug)]
pub struct LocusPairRule<'a> {
    locus: &'a LocusSpec,
    unit_kmers: OnceCell<Option<UnitKmers>>,
    params: &'a ShortModelParams,
    anchored: Option<AnchoredIrrRule<'a>>,
}

impl<'a> LocusPairRule<'a> {
    /// The rule of `locus`, holding `bag`, under `params`, as the classifier applies it. Without
    /// a reference context no read is anchored.
    #[must_use]
    pub fn new(
        (locus, ref_ctx): (&'a LocusSpec, Option<&'a LocusRefContext>),
        bag: &'a ReadBag,
        params: &'a ShortModelParams,
    ) -> Self {
        Self {
            locus,
            unit_kmers: OnceCell::new(),
            params,
            anchored: ref_ctx.map(|c| AnchoredIrrRule::new((locus, c), bag, params)),
        }
    }

    /// Whether both mates read as pure repeat of the locus's own motifs, or one does and the
    /// other anchors it at the locus.
    #[must_use]
    pub fn keeps(&self, r1: &HeldRead, r2: &HeldRead) -> bool {
        let locus = self.locus;
        let kmers = || locus_has_multi_or_long_units(locus).then(|| UnitKmers::from_locus(locus));
        let at = (locus, self.unit_kmers.get_or_init(kmers).as_ref());
        let (seq1, seq2) = (r1.seq(), r2.seq());
        own_pair_motif((&seq1, &seq2), at, self.params).is_some()
            || (self.anchored.as_ref()).is_some_and(|a| a.keeps((r1, &seq1), (r2, &seq2)))
    }
}

#[cfg(test)]
mod tests {
    use super::LocusPairRule;
    use crate::catalog::parse_trgt_catalog;
    use crate::genotype::{HeldRead, RawReadRecord, ReadBag, ShortModelParams};
    use crate::seq::revcomp_bytes;

    #[test]
    fn a_locus_keeps_only_pairs_of_its_own_motifs() -> Result<(), String> {
        let loci = parse_trgt_catalog(
            "chr1\t1000\t1030\tID=A;MOTIFS=CAG;STRUC=(CAG)n\n\
             chr1\t5000\t5030\tID=B;MOTIFS=GCA,GCC;STRUC=(GCA)n(GCC)n\n",
        )
        .map_err(|e| e.to_string())?;
        let p = ShortModelParams::default();
        let bag = ReadBag::default();
        let rules = [0, 1].map(|i| LocusPairRule::new((&loci[i], None), &bag, &p));
        let read = |seq: &[u8]| {
            HeldRead::new(RawReadRecord {
                seq: seq.to_vec(),
                ..RawReadRecord::default()
            })
        };
        let keeps = |motif: &[u8]| {
            let r1 = motif.repeat(150_usize.div_ceil(motif.len()));
            let r2 = revcomp_bytes(&r1);
            [&rules[0], &rules[1]].map(|r| r.keeps(&read(&r1), &read(&r2)))
        };
        assert_eq!(keeps(b"CAG"), [true, true]);
        assert_eq!(keeps(b"CGG"), [false, true]);
        for foreign in [&b"GAA"[..], b"AC", b"GGCCCC", b"AAAG"] {
            assert_eq!(keeps(foreign), [false, false], "{foreign:?}");
        }
        // A switch motif every locus tests for (`NOVEL_SWITCH_CANDIDATES`) comes back too.
        assert_eq!(keeps(b"AAGGG"), [true, true]);
        // One mate of another motif: no pair of the locus.
        assert!(!rules[0].keeps(&read(&b"CAG".repeat(50)), &read(&b"GAA".repeat(50))));
        Ok(())
    }
}
