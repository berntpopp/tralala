//! Whether a locus uses a held pair as an anchored in-repeat read: the classifier's own test,
//! asked before the locus is genotyped (`local_pairs.rs`).

use std::cell::{LazyCell, OnceCell};

use super::super::{ClassifyEnv, try_anchored_irr_direction};
use crate::catalog::LocusSpec;
use crate::genotype::background::{is_placed_elsewhere, majority_contig};
use crate::genotype::calibrate::{HARD_MAX_INSERT, SampleProfile};
use crate::genotype::read_bag::{HeldRead, ReadBag};
use crate::genotype::types::{AssayMode, LocusRefContext, RawReadRecord};
use crate::genotype::{GenotypeConfig, ShortModelParams};

/// The anchored in-repeat reads of one locus. The insert reach is the widest a library can
/// have, as the sample's own is not known yet: at worst a pair far from the locus stays out of
/// the pool.
pub(crate) struct AnchoredIrrRule<'a> {
    at: (&'a LocusSpec, &'a LocusRefContext),
    bag: &'a ReadBag,
    params: &'a ShortModelParams,
    env: OnceCell<ClassifyEnv<'a>>,
}

impl std::fmt::Debug for AnchoredIrrRule<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("AnchoredIrrRule")
            .field("locus", &self.at.0.id)
            .finish_non_exhaustive()
    }
}

impl<'a> AnchoredIrrRule<'a> {
    pub(crate) const fn new(
        at: (&'a LocusSpec, &'a LocusRefContext),
        bag: &'a ReadBag,
        params: &'a ShortModelParams,
    ) -> Self {
        Self {
            at,
            bag,
            params,
            env: OnceCell::new(),
        }
    }

    /// Whether one mate reads as the locus's repeat and the other anchors it there.
    pub(crate) fn keeps(
        &self,
        (r1, seq1): (&HeldRead, &[u8]),
        (r2, seq2): (&HeldRead, &[u8]),
    ) -> bool {
        let env = self.env.get_or_init(|| self.build_env());
        let pure = |seq: &[u8]| {
            let best = env.irr_purity(seq);
            best.is_some_and(|(_, pur)| pur >= env.p.anchored_irr_min_purity)
        };
        let raw = LazyCell::new(|| (r1.decode(), r2.decode()));
        (pure(seq2) && Self::anchors(&raw.0, &raw.1, env))
            || (pure(seq1) && Self::anchors(&raw.1, &raw.0, env))
    }

    fn anchors(anchor: &RawReadRecord, irr: &RawReadRecord, env: &ClassifyEnv<'_>) -> bool {
        let used = |r| {
            let at = (env.locus, env.ref_ctx);
            env.sat.keeps(r, env.locus)
                && !is_placed_elsewhere(r, at, (env.contig, env.unit_kmers()), &env.p)
        };
        let hit = |r| env.anchor(r);
        used(anchor)
            && used(irr)
            && try_anchored_irr_direction((anchor, &hit(anchor)), (irr, &hit(irr)), env).is_some()
    }

    fn build_env(&self) -> ClassifyEnv<'a> {
        let (locus, ref_ctx) = self.at;
        let cfg = GenotypeConfig {
            short_model: *self.params,
            assay: AssayMode::Wgs,
            ..GenotypeConfig::default()
        };
        let mut profile = SampleProfile::calibrate(&[], locus, ref_ctx, 2, &cfg);
        profile.max_insert = HARD_MAX_INSERT;
        let placed = self.bag.iter().filter(|r| r.flag() & 0x4 == 0);
        let contig = majority_contig(placed.map(|r| (r.ref_id(), r.ref_span())), locus);
        ClassifyEnv::new(self.at, &profile, contig)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::automaton::DecompScratch;
    use crate::catalog::parse_trgt_catalog;
    use crate::degenerate::Families;
    use crate::genotype::{LocusHarvestInput, LocusPairRule, initial_locus_motif_weights};
    use crate::rng::RngStream;

    /// The rule must say of each pair what the classifier makes of it: `anchor_flank` flank
    /// bases on one mate, the other mate pure `irr_unit`.
    fn rule_and_classifier(
        (anchor_flank, mapq): (usize, u8),
        irr_unit: &[u8],
    ) -> Result<(bool, usize), String> {
        let mut rng = RngStream::new(3, "ANCHORED_PAIR");
        let mut flank = || -> Vec<u8> {
            let base = |_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)];
            (0..600).map(base).collect()
        };
        let (lf, rf) = (flank(), flank());
        let locus = parse_trgt_catalog("chr1\t600\t660\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n")
            .map_err(|e| e.to_string())?
            .remove(0);
        let hap = [&lf[..], &b"CAG".repeat(20), &rf].concat();
        let ctx = LocusRefContext::from_window(&locus, 0, &hap).map_err(|e| e.to_string())?;
        let read = |seq: Vec<u8>, (ref_id, pos0), flag, mapq| RawReadRecord {
            qname: b"q".to_vec(),
            qual: vec![35; seq.len()],
            end0: pos0 + 150,
            cigar_ops: vec![150 << 4],
            seq,
            ref_id,
            pos0,
            flag,
            mapq,
            ..RawReadRecord::default()
        };
        let anchor = [&lf[600 - anchor_flank..], &b"CAG".repeat(50)].concat()[..150].to_vec();
        let at = 600 - i64::try_from(anchor_flank).unwrap_or(0);
        let irr = irr_unit.repeat(50)[..150].to_vec();
        let reads = vec![
            read(anchor, (0, at), 0x41, mapq),
            read(irr, (1, 9_000), 0x81, 0),
        ];
        let (cfg, params) = (GenotypeConfig::default(), ShortModelParams::default());
        let bag = ReadBag::from(reads.clone());
        let [a, b] = [0, 1].map(|i| HeldRead::new(reads[i].clone()));
        let rule = LocusPairRule::new((&locus, Some(&ctx)), &bag, &params);
        assert_eq!(rule.keeps(&a, &b), rule.keeps(&b, &a));
        let inp = LocusHarvestInput {
            locus: &locus,
            ref_ctx: &ctx,
            reads: &reads,
        };
        let (_, locals, _, prep) =
            initial_locus_motif_weights(&inp, &cfg, &mut DecompScratch::new(), &Families::new());
        let anchored = prep.map_or(0, |p| p.frags.anchored_irrs.len());
        Ok((
            rule.keeps(&a, &b),
            anchored + locals.values().flatten().count(),
        ))
    }

    #[test]
    fn a_locus_keeps_the_pairs_it_reads_as_anchored_in_repeat() -> Result<(), String> {
        for flank in [40, 100] {
            assert_eq!(
                rule_and_classifier((flank, 60), b"CAG")?,
                (true, 1),
                "{flank}"
            );
            // The other mate is another repeat, or the anchor is too weakly mapped.
            assert_eq!(
                rule_and_classifier((flank, 60), b"GAA")?,
                (false, 0),
                "{flank}"
            );
            assert_eq!(
                rule_and_classifier((flank, 0), b"CAG")?,
                (false, 0),
                "{flank}"
            );
        }
        Ok(())
    }
}
