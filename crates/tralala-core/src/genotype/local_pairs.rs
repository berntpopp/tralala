//! Which pure in-repeat pairs a locus keeps as its own: the one rule behind both the locus's
//! hand-back of its local pairs to the sample pool (`fragment_pair_irr.rs`) and the harvest
//! leaving such a pair out of the pool, so a pair is counted exactly once.

use super::params::ShortModelParams;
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

/// Decides for one locus whether a pair held there is its own pure in-repeat pair: such a pair
/// comes back to the sample pool from the locus, any other never does.
#[derive(Debug)]
pub struct LocusPairRule<'a> {
    locus: &'a LocusSpec,
    unit_kmers: Option<UnitKmers>,
    params: &'a ShortModelParams,
}

impl<'a> LocusPairRule<'a> {
    /// The rule of `locus` under `params`, as the classifier applies it.
    #[must_use]
    pub fn new(locus: &'a LocusSpec, params: &'a ShortModelParams) -> Self {
        Self {
            locus,
            unit_kmers: locus_has_multi_or_long_units(locus).then(|| UnitKmers::from_locus(locus)),
            params,
        }
    }

    /// Whether both mates read as pure repeat of the locus's own motifs.
    #[must_use]
    pub fn keeps(&self, seq1: &[u8], seq2: &[u8]) -> bool {
        let at = (self.locus, self.unit_kmers.as_ref());
        own_pair_motif((seq1, seq2), at, self.params).is_some()
    }
}

#[cfg(test)]
mod tests {
    use super::LocusPairRule;
    use crate::catalog::parse_trgt_catalog;
    use crate::genotype::ShortModelParams;
    use crate::seq::revcomp_bytes;

    #[test]
    fn a_locus_keeps_only_pairs_of_its_own_motifs() -> Result<(), String> {
        let loci = parse_trgt_catalog(
            "chr1\t1000\t1030\tID=A;MOTIFS=CAG;STRUC=(CAG)n\n\
             chr1\t5000\t5030\tID=B;MOTIFS=GCA,GCC;STRUC=(GCA)n(GCC)n\n",
        )
        .map_err(|e| e.to_string())?;
        let p = ShortModelParams::default();
        let rules: Vec<_> = loci.iter().map(|l| LocusPairRule::new(l, &p)).collect();
        let keeps = |motif: &[u8]| {
            let r1 = motif.repeat(150_usize.div_ceil(motif.len()));
            let r2 = revcomp_bytes(&r1);
            [rules[0].keeps(&r1, &r2), rules[1].keeps(&r1, &r2)]
        };
        assert_eq!(keeps(b"CAG"), [true, true]);
        assert_eq!(keeps(b"CGG"), [false, true]);
        for foreign in [&b"GAA"[..], b"AC", b"GGCCCC", b"AAAG"] {
            assert_eq!(keeps(foreign), [false, false], "{foreign:?}");
        }
        // A switch motif every locus tests for (`NOVEL_SWITCH_CANDIDATES`) comes back too.
        assert_eq!(keeps(b"AAGGG"), [true, true]);
        // One mate of another motif: no pair of the locus.
        assert!(!rules[0].keeps(&b"CAG".repeat(50), &b"GAA".repeat(50)));
        Ok(())
    }
}
