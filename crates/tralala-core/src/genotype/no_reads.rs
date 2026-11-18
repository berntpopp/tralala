//! `NoReads` no-call (ws-7y): a short-read locus with fewer reads of its own (enclosing,
//! spanning, flanking partial, flank-anchored `IRR`) than `min_own_reads` is not genotyped.
//! Pooled pure pairs allocated to it carry no locus, so they alone build no genotype.

use serde::{Deserialize, Serialize};

use crate::genotype::fragment::ClassifiedFragments;
use crate::genotype::types::CalledAllele;

/// The `"no_reads"` sub-section of `"sink_gate"`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct NoReadsParams {
    /// No-call a locus short of own reads (`true`); `false` genotypes it from pooled pairs.
    pub no_call: bool,
    /// Own reads a locus needs to be genotyped (`2`: one stray read, often a weak flank
    /// anchor of a pure read from an expansion elsewhere, sizes no locus).
    pub min_own_reads: usize,
}

impl NoReadsParams {
    /// The defaults, `const` for test fixtures.
    pub const DEFAULT: Self = Self {
        no_call: true,
        min_own_reads: 2,
    };
}

impl Default for NoReadsParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

/// The alleles and (`GQ`, ridge) to report: none (a no-call) when the locus is short of own reads.
pub(crate) fn gate(
    p: NoReadsParams,
    frags: &ClassifiedFragments,
    called: (Vec<CalledAllele>, (u32, bool)),
) -> (Vec<CalledAllele>, (u32, bool)) {
    if p.no_call && frags.local_count() < p.min_own_reads {
        (Vec::new(), (0, false))
    } else {
        called
    }
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

    use crate::catalog::parse_trgt_catalog;
    use crate::genotype::short::{AllocatedIrrEvidence, genotype_short_locus};
    use crate::genotype::types::{LocusCall, LocusJob};
    use crate::genotype::{GenotypeConfig, LocusRefContext, RawReadRecord, SampleProfile};
    use crate::rng::RngStream;

    type TestResult = Result<(), Box<dyn std::error::Error>>;

    const FLANK: usize = 2_000;

    fn read(seq: &[u8], pos0: usize, flag: u16, (qname, mate): (&str, usize)) -> RawReadRecord {
        let p = |x: usize| i64::try_from(x).unwrap_or(0);
        RawReadRecord {
            qname: qname.as_bytes().to_vec(),
            seq: seq.to_vec(),
            qual: vec![37; seq.len()],
            pos0: p(pos0),
            end0: p(pos0 + seq.len()),
            mapq: 60,
            flag,
            next_pos0: p(mate),
            cigar_ops: vec![u32::try_from(seq.len()).unwrap_or(150) << 4],
            ..RawReadRecord::default()
        }
    }

    /// A locus's own read pair: one read runs from the left flank `n` bp into the repeat
    /// (a flanking partial), or `None`: a left-flank mate anchors a pure in-repeat read.
    fn own_pair(left: &[u8], into: Option<usize>, i: usize) -> [RawReadRecord; 2] {
        let q = format!("own{i}");
        let (m0, flank_len) = (FLANK - 300 - 9 * i, 150);
        let r1 = match into {
            Some(n) => [&left[FLANK + n - 150..], b"CGG".repeat(60).as_slice()].concat(),
            None => b"CGG".repeat(50),
        };
        let p1 = into.map_or(FLANK, |n| FLANK + n - 150);
        [
            read(&r1[..150], p1, 0x93, (&q, m0)),
            read(&left[m0..m0 + flank_len], m0, 0x63, (&q, p1)),
        ]
    }

    /// A 10-unit `CGG` locus given 20 pooled pure pairs and the `own` pairs of [`own_pair`].
    fn call_with(own: &[Option<usize>]) -> Result<LocusCall, Box<dyn std::error::Error>> {
        let end = FLANK + 30;
        let bed = format!("chr1\t{FLANK}\t{end}\tID=T;MOTIFS=CGG;STRUC=(CGG)n\n");
        let locus = parse_trgt_catalog(&bed)?.remove(0);
        let mut rng = RngStream::new(7, "NO_READS_UNIT");
        let mut flank = || -> Vec<u8> {
            (0..FLANK)
                .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
                .collect()
        };
        let (left, right) = (flank(), flank());
        let window = [left.as_slice(), &b"CGG".repeat(10), &right].concat();
        let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
        let reads: Vec<RawReadRecord> = own
            .iter()
            .enumerate()
            .flat_map(|(i, &into)| own_pair(&left, into, i))
            .collect();
        let cfg = GenotypeConfig::default();
        let profile = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &cfg);
        let job = LocusJob {
            locus: &locus,
            ref_ctx: &ref_ctx,
            reads: &reads,
            ploidy: 2,
            sex: cfg.sex,
            max_long_reads: 0,
        };
        let alloc = AllocatedIrrEvidence {
            extra_counts: BTreeMap::from([(locus.canonical_motifs[0].clone(), 20)]),
            capture_efficiency: 1.0,
        };
        Ok(genotype_short_locus(&job, &profile, &alloc, None))
    }

    fn tsv(call: LocusCall) -> Result<String, Box<dyn std::error::Error>> {
        let mut out = Vec::new();
        crate::vcf::write_tsv_report(&mut out, "s", &[("chr1".to_owned(), 10_000)], &[call])?;
        Ok(String::from_utf8(out)?)
    }

    fn assert_no_reads(call: LocusCall) -> TestResult {
        assert!(call.alleles.is_empty(), "{:?}", call.alleles);
        assert_eq!(call.gq, 0);
        let row = tsv(call)?;
        assert!(
            row.lines().nth(1).is_some_and(|l| l.ends_with("\tNoReads")),
            "{row}"
        );
        Ok(())
    }

    #[test]
    fn a_locus_with_only_pooled_pairs_is_a_no_reads_no_call() -> TestResult {
        let call = call_with(&[])?;
        assert_eq!(call.read_counts.paired_irr, 20, "{:?}", call.read_counts);
        assert_no_reads(call)
    }

    #[test]
    fn one_own_anchored_read_and_the_pool_is_a_no_reads_no_call() -> TestResult {
        let call = call_with(&[None])?;
        assert_eq!(call.read_counts.anchored_irr, 1, "{:?}", call.read_counts);
        assert_no_reads(call)
    }

    #[test]
    fn two_own_reads_get_a_genotype() -> TestResult {
        let call = call_with(&[None, Some(50)])?;
        let rc = call.read_counts;
        assert_eq!((rc.anchored_irr, rc.flanking_partial), (1, 1), "{rc:?}");
        assert_eq!(call.alleles.len(), 2, "{:?}", call.alleles);
        assert!(!tsv(call)?.contains("NoReads"));
        Ok(())
    }

    #[test]
    fn no_call_off_genotypes_from_pooled_pairs() {
        let p = super::NoReadsParams {
            no_call: false,
            ..super::NoReadsParams::DEFAULT
        };
        let frags = crate::genotype::fragment::ClassifiedFragments::default();
        assert_eq!(super::gate(p, &frags, (Vec::new(), (7, true))).1, (7, true));
    }
}
