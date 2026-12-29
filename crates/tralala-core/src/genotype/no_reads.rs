//! `NoReads` no-call (ws-7y): a short-read locus with fewer reads of its own (enclosing,
//! spanning, flanking partial, flank-anchored `IRR`) than `min_own_reads` is not genotyped.
//! Pooled pure pairs allocated to it carry no locus, so they alone build no genotype.

use serde::{Deserialize, Serialize};

use crate::genotype::calibrate::SampleProfile;
use crate::genotype::fragment::ClassifiedFragments;
use crate::genotype::types::{AssayMode, CalledAllele, LocusCall, LocusJob};
use crate::num::{u64_to_f64, usize_to_f64};

/// The `"no_reads"` sub-section of `"sink_gate"`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct NoReadsParams {
    /// No-call a locus short of own reads (`true`); `false` genotypes it from pooled pairs.
    pub no_call: bool,
    /// Own reads a locus needs to be genotyped (`2`: one stray read, often a weak flank
    /// anchor of a pure read from an expansion elsewhere, sizes no locus).
    pub min_own_reads: usize,
    /// Bases of non-repeat sequence (no `min_purity` window of a locus unit or its one-base
    /// degenerate class, `pure_irr.min_purity`) a flank anchor needs for its anchored `IRR` or
    /// flanking partial to count as the locus's own read and its `IRR` to weigh in the pool
    /// (`20`; `0` counts every anchor): a pure read mismapped onto a `GC`-repeat-like flank is
    /// not the locus's.
    pub min_unique_anchor_bp: usize,
    /// An enclosing read shorter than the reference tract whose repeat-like flank piece slid into
    /// the tract (`slid_anchor_min_mismatch`) only bounds from below (`true`): a far flank placed
    /// inside the tract next to a repeat-like flank made 0-unit reads (ws-7p, `AGAT` 52,56 → 0,56).
    pub contraction_needs_unique_anchor: bool,
    /// Of a read flank piece's `min_unique_anchor_bp` junction bases, how many must differ from
    /// the reference flank for that piece to have slid into the tract (`6`).
    pub slid_anchor_min_mismatch: usize,
    /// Fraction of the reference tract below which a read's tract is tested for that (`0.5`): a
    /// slid anchor drops most of the tract; a one-unit contraction is a real allele's.
    pub slid_anchor_max_tract_frac: f64,
    /// Expected enclosing reads (`4.0`; `0` disables) above which an enclosable allele with none
    /// is dropped for the other allele: every enclosing read contradicts it (ws-7p).
    pub unenclosed_allele_min_expected: f64,
    /// Flank bases each side an enclosing read needs, for that expectation (`10`).
    pub enclosing_anchor_bp: usize,
    /// Shortest repeat unit (bp) that rule applies to (`3`): long di-nucleotide tracts often
    /// lose their enclosing reads, so a real 2-mer allele can have none (CHM `AT` 24,56).
    pub unenclosed_allele_min_period: u32,
    /// Enclosing reads of the other allele that rule needs (`8`): with fewer, missing a
    /// haplotype is chance (`0.5^n`; `0.004` at 8), and the read-start scaling is noise.
    pub unenclosed_allele_min_support: usize,
    /// `GQ` cap of a call that rule made homozygous (`14`, under the short-read `PASS` floor): its
    /// posterior was the dropped het's, so it is never `PASS`.
    pub unenclosed_drop_max_gq: u32,
    /// Flanking partials ending more than a unit past the kept allele that keep a longer
    /// unenclosed allele (`3`; `0` disables): `GC`-rich capture loses a long allele's enclosing
    /// reads, the partials still prove it (ws-12a, exome C9orf72 8/14: partials at 11-13).
    pub unenclosed_keep_min_partials: u32,
    /// Own reads a locus needs in capture data (`--assay capture`) to be genotyped (`5`): exome
    /// baits miss GC-rich repeats, and 0-4 reads gave `inconclusive` in 80-96 % of 206 normal
    /// exomes at ARX/HOXA13/FRAXE/PHOX2B (ws-13); such a locus is not assessable, a no-call.
    pub min_own_reads_capture: u32,
}

impl NoReadsParams {
    /// The defaults, `const` for test fixtures.
    pub const DEFAULT: Self = Self {
        no_call: true,
        min_own_reads: 2,
        min_unique_anchor_bp: 20,
        contraction_needs_unique_anchor: true,
        slid_anchor_min_mismatch: 6,
        slid_anchor_max_tract_frac: 0.5,
        unenclosed_allele_min_expected: 4.0,
        enclosing_anchor_bp: 10,
        unenclosed_allele_min_period: 3,
        unenclosed_allele_min_support: 8,
        unenclosed_drop_max_gq: 14,
        unenclosed_keep_min_partials: 3,
        min_own_reads_capture: 5,
    };
}

impl Default for NoReadsParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

/// [`NoReadsParams::unenclosed_allele_min_expected`]: with two alleles of a unit of at least
/// `unenclosed_allele_min_period` bp, one that `enc` (the
/// enclosing reads' unit counts) never shows within one unit, though its haplotype's share of
/// the reads enclosing the other one (scaled by how many read starts enclose each, `read_len`)
/// expects that many, becomes a copy of the other. Pooled pairs or a slid partial built it
/// (`SPD1` 15/15 called 15/16 `GQ` 99 against 22 enclosing reads at 15).
pub(crate) fn drop_unenclosed(
    p: NoReadsParams,
    (enc, partials, read_len): (&[u32], &[u32], f64),
    (alleles, open_bp): (&mut [CalledAllele], Option<u32>),
) -> Unenclosed {
    // Reads within a unit of `a` and nearer it than the other allele `o` (stutter goes to the nearer).
    let seen = |a: &CalledAllele, o: &CalledAllele| {
        let near = |u: u32| u.abs_diff(a.repcn) <= 1 && u.abs_diff(a.repcn) < u.abs_diff(o.repcn);
        enc.iter().filter(|&&u| near(u)).count()
    };
    let starts = |a: &CalledAllele| {
        let need = f64::from(a.allele_bp) + 2.0 * usize_to_f64(p.enclosing_anchor_bp);
        (read_len - need).max(0.0)
    };
    if p.unenclosed_allele_min_expected <= 0.0 || alleles.len() != 2 {
        return Unenclosed::Kept;
    }
    for (bad, good) in [(0, 1), (1, 0)] {
        let (b, g) = (&alleles[bad], &alleles[good]);
        if g.allele_bp
            < p.unenclosed_allele_min_period
                .saturating_mul(g.repcn.max(1))
        {
            continue;
        }
        // A lower bound (past `open_bp`) or a mosaic allele is no point length reads contradict.
        let bound = open_bp.is_some_and(|o| b.allele_bp > o) || b.somatic_sd.is_some();
        let past_g: Vec<u32> = (partials.iter().copied())
            .filter(|&u| u > g.repcn.saturating_add(1))
            .collect();
        let backed = b.repcn > g.repcn
            && p.unenclosed_keep_min_partials > 0
            && u32::try_from(past_g.len()).unwrap_or(u32::MAX) >= p.unenclosed_keep_min_partials;
        // Alleles a unit apart: stutter moves reads between them, so "none at `b`" counts only
        // when no read strays from `g` at all (`SCA3` 20/21: reads at 19 and 20, none at 21).
        let stutter = b.repcn.abs_diff(g.repcn) <= 1 && enc.iter().any(|&u| u != g.repcn);
        let (seen_b, seen_g) = (seen(b, g), seen(g, b));
        let expected = usize_to_f64(seen_g) * starts(b) / starts(g).max(1.0);
        let contradicted = !bound
            && !stutter
            && b.repcn != g.repcn
            && seen_b == 0
            && seen_g >= p.unenclosed_allele_min_support
            && expected >= p.unenclosed_allele_min_expected;
        if contradicted && backed {
            // Partials prove it longer than `g`, no read sizes it: a lower bound, length open.
            let longest = past_g.iter().copied().max().unwrap_or(b.repcn);
            let open_from = g.allele_bp;
            let a = &mut alleles[bad];
            (a.ci_lo, a.ci_hi) = (a.repcn.min(longest), CalledAllele::OPEN_CI_HI);
            return Unenclosed::Open(open_from);
        }
        if contradicted {
            alleles[bad] = alleles[good].clone();
            return Unenclosed::Dropped;
        }
    }
    Unenclosed::Kept
}

/// What [`drop_unenclosed`] did with the allele no enclosing read shows.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Unenclosed {
    /// Nothing contradicts it (or the rule does not apply).
    Kept,
    /// Replaced by a copy of the other allele.
    Dropped,
    /// Kept as a lower bound: alleles longer than this many bp have no upper end.
    Open(u32),
}

/// [`drop_unenclosed`] on a short-read call before anything is derived from its alleles: none
/// when `lower` says a capture lower bound. A drop or an open lower bound caps `gq` at
/// `unenclosed_drop_max_gq`. Returns it and `open_bp`, or the open lower bound's when it adds one.
pub(crate) fn drop_unenclosed_call(
    prof: &SampleProfile,
    frags: &ClassifiedFragments,
    (open_bp, capture_lb): (Option<u32>, bool),
    (alleles, gq): (&mut [CalledAllele], u32),
) -> (u32, Option<u32>) {
    let mut p = prof.short_model.sink_gate.no_reads;
    // Partials keep an unenclosed allele only in capture data, where the long allele's other
    // reads are lost; in WGS they were phantoms (HG002/CHM TATC 5/5 -> 5/18, ws-12a rw2k).
    if prof.assay != AssayMode::Capture {
        p.unenclosed_keep_min_partials = 0;
    }
    let enc: Vec<u32> = frags
        .enclosing
        .iter()
        .map(|e| e.best_decomp.repcn)
        .collect();
    let partials: Vec<u32> = frags
        .flanking_partials
        .iter()
        .map(|f| f.min_units)
        .collect();
    let lens = (enc.as_slice(), partials.as_slice(), prof.mean_read_len);
    if capture_lb {
        return (gq, open_bp);
    }
    match drop_unenclosed(p, lens, (alleles, open_bp)) {
        Unenclosed::Kept => (gq, open_bp),
        Unenclosed::Dropped => (gq.min(p.unenclosed_drop_max_gq), open_bp),
        Unenclosed::Open(bp) => (
            gq.min(p.unenclosed_drop_max_gq),
            Some(open_bp.map_or(bp, |o| o.min(bp))),
        ),
    }
}

/// Sets `LowSupport`; such a call never claims `affected`, `at_risk` or `carrier`: its second
/// allele has no enclosing or `IRR` read (ws-13 sim exome HTT 19/79 with 0 IRRs was affected).
pub(crate) fn flag_low_support(
    call: &mut LocusCall,
    (gq_exact, pirr): (u32, u64),
    frags: &ClassifiedFragments,
) {
    // A paralog-unresolved call (#89) keeps only its long allele: that is the second allele.
    let tied = (call.str_flags.iter()).any(|f| f == super::paralog_tie::PARALOG_UNRESOLVED_FLAG);
    let second = match call.alleles.as_slice() {
        [a, b] if a.repcn != b.repcn => Some(b.repcn),
        [b] if tied => Some(b.repcn),
        _ => None,
    };
    let low = gq_exact <= 5 && pirr == 0 && second.is_some_and(|c| !frags.supports_units(c));
    apply_low_support(call, low);
}

/// Sets `low_support` and caps a clinical claim at `inconclusive` when it is set.
pub(crate) fn apply_low_support(call: &mut LocusCall, low_support: bool) {
    call.low_support = low_support;
    let claims = |z: &str| matches!(z, "affected" | "at_risk" | "carrier");
    if low_support && call.str_zyg.as_deref().is_some_and(claims) {
        call.str_zyg = Some("inconclusive".to_owned());
    }
}

/// `STR_FLAGS` of a `gate` no-call whose locus has reads, too few for a genotype (ws-48).
pub const THIN_EVIDENCE_FLAG: &str = "THIN_EVIDENCE";

/// Flags a [`gate`] no-call with reads of the locus's own (pooled pairs are not) [`THIN_EVIDENCE_FLAG`].
pub(crate) fn flag_thin_evidence(call: &mut LocusCall) {
    let rc = call.read_counts;
    let own = rc.enclosing + rc.spanning_pairs + rc.flanking_partial + rc.anchored_irr;
    if call.ploidy > 0 && call.alleles.is_empty() && own + rc.censored_long > 0 {
        call.str_flags.push(THIN_EVIDENCE_FLAG.to_owned());
    }
}

/// The alleles and (`GQ`, ridge) to report: none (a no-call) when the locus is short of own reads.
pub(crate) fn gate(
    prof: &SampleProfile,
    (frags, pirr, job): (&ClassifiedFragments, u64, &LocusJob<'_>),
    (alleles, qual): (Vec<CalledAllele>, (u32, bool)),
) -> (Vec<CalledAllele>, (u32, bool)) {
    let p = prof.short_model.sink_gate.no_reads;
    // Paired in-repeat reads are an expansion's main short-read evidence: never drop them.
    // Capture: pairs up to `capture_background` are leaked GC-rich tract reads (ws-14); a long
    // tract read or anchored `IRR` is a dropout carrier's evidence (`expansion_evidence`).
    let po = prof.short_model.sink_gate.pool_only;
    let none =
        || !super::expansion_evidence::lifts_gate(job, &frags.anchored_irrs, &prof.short_model);
    let thin_pool = u64_to_f64(pirr) <= po.capture_background;
    let need = if prof.assay == AssayMode::Capture && thin_pool && none() {
        p.min_own_reads
            .max(usize::try_from(p.min_own_reads_capture).unwrap_or(usize::MAX))
    } else {
        p.min_own_reads
    };
    if p.no_call && frags.own_count() < need {
        (Vec::new(), (0, false))
    } else {
        (alleles, qual)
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

    /// A sequence-less pure allele of `repcn` units and `allele_bp` bp.
    fn al_bp(repcn: u32, allele_bp: u32) -> crate::genotype::types::CalledAllele {
        crate::genotype::types::CalledAllele {
            repcn,
            ci_lo: repcn,
            ci_hi: repcn,
            allele_bp,
            motif_counts: vec![repcn],
            branch_id: "default".to_owned(),
            alt_seq: None,
            class_resolved: true,
            purity: Some(1.0),
            somatic_sd: None,
            cpg_meth: None,
            spread: None,
            km_sized: false,
        }
    }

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

    /// A `GCN` codon mix (the polyalanine family of the locus's `CGG`), `n` bp long.
    fn gcn_mix(n: usize, rng: &mut RngStream) -> Vec<u8> {
        let codon = |r: &mut RngStream| {
            [
                b'G',
                b'C',
                b"ACGT"[usize::try_from(r.below(4)).unwrap_or(0)],
            ]
        };
        (0..n.div_ceil(3))
            .flat_map(|_| codon(rng))
            .take(n)
            .collect()
    }

    /// How the reads of [`call_in`] look: the last `gcn_tail` bp of the left flank are a `GCN`
    /// mix; `gcn_anchor`: the anchor mates of in-repeat reads are `GCN` mixes, not flank.
    #[derive(Default, Clone, Copy)]
    struct Shape {
        gcn_tail: usize,
        gcn_anchor: bool,
        capture: bool,
        no_pool: bool,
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
        call_in(own, Shape::default())
    }

    /// [`call_with`] with the reads shaped by `shape`.
    fn call_in(
        own: &[Option<usize>],
        shape: Shape,
    ) -> Result<LocusCall, Box<dyn std::error::Error>> {
        let end = FLANK + 30;
        let bed = format!("chr1\t{FLANK}\t{end}\tID=T;MOTIFS=CGG;STRUC=(CGG)n\n");
        let locus = parse_trgt_catalog(&bed)?.remove(0);
        let mut rng = RngStream::new(7, "NO_READS_UNIT");
        let mut flank = || -> Vec<u8> {
            (0..FLANK)
                .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
                .collect()
        };
        let (mut left, right) = (flank(), flank());
        let tail = gcn_mix(shape.gcn_tail, &mut rng);
        left[FLANK - shape.gcn_tail..].copy_from_slice(&tail);
        let window = [left.as_slice(), &b"CGG".repeat(10), &right].concat();
        let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
        let mut reads: Vec<RawReadRecord> = own
            .iter()
            .enumerate()
            .flat_map(|(i, &into)| own_pair(&left, into, i))
            .collect();
        if shape.gcn_anchor {
            for r in reads.iter_mut().filter(|r| r.flag & 0x40 != 0) {
                r.seq = gcn_mix(r.seq.len(), &mut rng);
            }
        }
        let cfg = GenotypeConfig::default();
        let mut profile = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &cfg);
        if shape.capture {
            profile.assay = crate::genotype::types::AssayMode::Capture;
        }
        let job = LocusJob {
            locus: &locus,
            ref_ctx: &ref_ctx,
            reads: &reads,
            ploidy: 2,
            sex: cfg.sex,
            max_long_reads: 0,
            depth: crate::genotype::class_motif::MotifDepth::default(),
            class_motif: crate::genotype::class_motif::ClassMotifParams::DEFAULT,
        };
        let alloc = AllocatedIrrEvidence {
            extra_counts: BTreeMap::from([(
                locus.canonical_motifs[0].clone(),
                if shape.no_pool { 0 } else { 20 },
            )]),
            capture_efficiency: 1.0,
        };
        Ok(genotype_short_locus(&job, &profile, &alloc, None))
    }

    fn tsv(call: LocusCall) -> Result<String, Box<dyn std::error::Error>> {
        let mut out = Vec::new();
        crate::vcf::write_tsv_report(&mut out, "s", &[("chr1".to_owned(), 10_000)], &[call])?;
        Ok(String::from_utf8(out)?)
    }

    /// A no-call: `NotAssessable` with `THIN_EVIDENCE` when the locus has reads (ws-48).
    fn assert_no_reads(call: LocusCall) -> TestResult {
        assert!(call.alleles.is_empty(), "{:?}", call.alleles);
        assert_eq!(call.gq, 0);
        let rc = call.read_counts;
        let thin = rc.enclosing + rc.spanning_pairs + rc.flanking_partial + rc.anchored_irr > 0;
        let (filter, info, reason) = crate::vcf_mut::no_call_tests::render(&call)?;
        let want = [
            ("NoReads", "no_reads", "\tNoReads"),
            (
                "NotAssessable",
                "thin_evidence",
                "\tTHIN_EVIDENCE,NotAssessable",
            ),
        ][usize::from(thin)];
        assert_eq!((filter.as_str(), reason.as_str()), (want.0, Some(want.1)));
        assert_eq!(info.contains("STR_FLAGS=THIN_EVIDENCE"), thin, "{info}");
        let row = tsv(call)?;
        assert!(
            row.lines().nth(1).is_some_and(|l| l.ends_with(want.2)),
            "{row}"
        );
        Ok(())
    }

    /// Case A (ws-48): pooled pairs are not the locus's reads, `FILTER=NoReads`.
    #[test]
    fn a_locus_with_only_pooled_pairs_is_a_no_reads_no_call() -> TestResult {
        let call = call_with(&[])?;
        assert_eq!(call.read_counts.paired_irr, 20, "{:?}", call.read_counts);
        assert!(call.str_flags.is_empty(), "{:?}", call.str_flags);
        assert_no_reads(call)
    }

    /// Case B (ws-48): one read of the locus's own is thin evidence, `FILTER=NotAssessable`.
    #[test]
    fn one_own_anchored_read_and_the_pool_is_a_thin_evidence_no_call() -> TestResult {
        let call = call_with(&[None])?;
        assert_eq!(call.read_counts.anchored_irr, 1, "{:?}", call.read_counts);
        assert_eq!(call.str_flags, [super::THIN_EVIDENCE_FLAG]);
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

    /// ws-13: a `LowSupport` call never reads `affected`: its long allele has no read of its own.
    #[test]
    fn low_support_caps_a_clinical_claim() -> TestResult {
        for (low, want) in [(true, "inconclusive"), (false, "affected")] {
            let mut call = call_with(&[None, Some(50)])?;
            call.str_zyg = Some("affected".to_owned());
            super::apply_low_support(&mut call, low);
            assert_eq!(call.str_zyg.as_deref(), Some(want));
        }
        Ok(())
    }

    /// #89: the expansion left beside a paralog-unresolved short allele keeps `LowSupport`.
    #[test]
    fn paralog_unresolved_expansion_keeps_low_support() -> TestResult {
        let frags = crate::genotype::fragment::ClassifiedFragments::default();
        for (tied, want) in [(true, true), (false, false)] {
            let mut call = call_with(&[None, Some(50)])?;
            call.alleles = vec![al_bp(40, 120)];
            let flag = crate::genotype::paralog_tie::PARALOG_UNRESOLVED_FLAG.to_owned();
            call.str_flags = if tied { vec![flag] } else { Vec::new() };
            super::flag_low_support(&mut call, (0, 0), &frags);
            assert_eq!(call.low_support, want, "tied {tied}");
        }
        Ok(())
    }

    /// ws-13: capture data needs `min_own_reads_capture` (5) own reads; two are a no-call there.
    #[test]
    fn capture_needs_more_own_reads() -> TestResult {
        let capture = Shape {
            capture: true,
            no_pool: true,
            ..Shape::default()
        };
        assert_no_reads(call_in(&[None, Some(50)], capture)?)?;
        // Paired in-repeat reads are kept: an expansion's main evidence (review ws-13 #2).
        let pooled = Shape {
            capture: true,
            ..Shape::default()
        };
        assert_eq!(call_in(&[None, Some(50)], pooled)?.alleles.len(), 2);
        let five = [None, Some(50), Some(40), Some(60), Some(30)];
        let call = call_in(&five, capture)?;
        assert_eq!(call.alleles.len(), 2, "{:?}", call.read_counts);
        Ok(())
    }

    /// FOXL2's pure reads mismapped onto `HOXA13`'s `GCN` flank: an anchor mate without
    /// `min_unique_anchor_bp` of non-repeat sequence is not the locus's own read (fully aligned,
    /// it still counts as an anchored IRR; a mostly clipped one anchors nothing, ws-8a).
    #[test]
    fn irrs_anchored_by_repeat_mates_are_not_own_reads() -> TestResult {
        let shape = Shape {
            gcn_anchor: true,
            ..Shape::default()
        };
        let call = call_in(&[None, None], shape)?;
        assert_eq!(call.read_counts.anchored_irr, 2, "{:?}", call.read_counts);
        assert_no_reads(call)?;
        assert_eq!(call_with(&[None, None])?.alleles.len(), 2);
        Ok(())
    }

    /// `HOXA13`'s pure `GCN` reads on `FRAXE`: partials whose flank piece lies in a repeat-like
    /// (`GCN`) flank are not own reads; with a unique flank piece they are.
    #[test]
    fn partials_anchored_in_a_repeat_like_flank_are_not_own_reads() -> TestResult {
        let shape = Shape {
            gcn_tail: 120,
            ..Shape::default()
        };
        let call = call_in(&[Some(40), Some(50)], shape)?;
        assert_eq!(
            call.read_counts.flanking_partial, 2,
            "{:?}",
            call.read_counts
        );
        assert_no_reads(call)?;
        let shape = Shape {
            gcn_tail: 60,
            ..Shape::default()
        };
        let call = call_in(&[Some(40), Some(50)], shape)?;
        assert_eq!(call.alleles.len(), 2, "{:?}", call.read_counts);
        Ok(())
    }

    /// `min_unique_anchor_bp` 0 counts every anchored read (the pre-ws-7y2 rule).
    #[test]
    fn min_unique_anchor_bp_is_a_knob() -> TestResult {
        let j = r#"{"sink_gate":{"no_reads":{"min_unique_anchor_bp":0}}}"#;
        let p = crate::genotype::params::ShortModelParams::from_json(j)?;
        assert_eq!(p.sink_gate.no_reads.min_unique_anchor_bp, 0);
        assert_eq!(super::NoReadsParams::DEFAULT.min_unique_anchor_bp, 20);
        Ok(())
    }

    /// `SPD1_HOXD13` (sim ml4): 22 enclosing reads at 15 units, called 15/16; `TATC` 20,20 called
    /// 20,72 with 15 at 5 units. A 132 bp allele no 151 bp read encloses stays.
    #[test]
    fn an_allele_every_enclosing_read_contradicts_is_dropped() {
        let al = al_bp;
        let p = super::NoReadsParams::DEFAULT;
        let mut a = vec![al(15, 45), al(16, 48)];
        super::drop_unenclosed(p, (&[15; 22], &[], 151.0), (&mut a, None));
        assert_eq!((a[0].repcn, a[1].repcn), (15, 15));
        let mut a = vec![al(5, 20), al(18, 72)];
        super::drop_unenclosed(p, (&[5; 15], &[], 151.0), (&mut a, None));
        assert_eq!(a[1].repcn, 5);
        let mut a = vec![al(5, 20), al(33, 132)];
        super::drop_unenclosed(p, (&[5; 6], &[], 151.0), (&mut a, None));
        assert_eq!(a[1].repcn, 33);
        let mut a = vec![al(15, 45), al(16, 48)];
        super::drop_unenclosed(p, (&[15, 15, 16], &[], 151.0), (&mut a, None));
        assert_eq!(a[1].repcn, 16);
        // CHM chr3:164240882 AT 24,56 (12/28 units): no read encloses the 28 (dinucleotide
        // tracts that long drop out), yet it is real; a period under 3 is left alone.
        let mut a = vec![al(12, 24), al(28, 56)];
        super::drop_unenclosed(p, (&[12; 14], &[], 151.0), (&mut a, None));
        assert_eq!(a[1].repcn, 28);
    }

    /// Real exome C9orf72 (ws-12a): 8/14, 11 enclosing reads at 8, none at 14, but five clean
    /// partials end 11-13 units into the repeat. GC-rich capture loses the long allele's
    /// enclosing reads; the partials prove it, so it stays. Two partials, or partials within a
    /// unit of the kept allele (stutter), do not.
    #[test]
    fn partials_past_the_kept_allele_keep_an_unenclosed_allele() {
        let al = |repcn: u32| al_bp(repcn, 6 * repcn);
        let p = super::NoReadsParams::DEFAULT;
        let partials = [11, 12, 12, 12, 13, 3, 5, 8];
        let mut a = vec![al(8), al(14)];
        let out = super::drop_unenclosed(p, (&[8; 11], &partials, 151.0), (&mut a, None));
        assert_eq!(
            out,
            super::Unenclosed::Open(48),
            "open past the 8-unit allele"
        );
        assert_eq!((a[1].repcn, a[1].ci_lo, a[1].ci_hi), (14, 13, u32::MAX));
        for few in [&[12, 13, 3][..], &[9, 9, 9, 9][..]] {
            let mut a = vec![al(8), al(14)];
            assert_eq!(
                super::Unenclosed::Dropped,
                super::drop_unenclosed(p, (&[8; 11], few, 151.0), (&mut a, None))
            );
            assert_eq!(a[1].repcn, 8, "{few:?}");
        }
        let off = super::NoReadsParams {
            unenclosed_keep_min_partials: 0,
            ..p
        };
        let mut a = vec![al(8), al(14)];
        assert_eq!(
            super::Unenclosed::Dropped,
            super::drop_unenclosed(off, (&[8; 11], &partials, 151.0), (&mut a, None))
        );
    }

    /// Review of e48d33b: `C9orf72` `G4C2` 2/8 under `GC` dropout, 10 enclosing reads at 2: the 8 is
    /// a lower bound (`open_bp`, the capture bound), not an allele every read contradicts. A
    /// mosaic allele is not either, and fewer than `unenclosed_allele_min_support` reads of the
    /// other allele miss one allele by chance (2^-n). A swap caps the `GQ`.
    #[test]
    fn lower_bound_mosaic_and_thin_alleles_stay_and_a_swap_caps_gq() {
        let al = al_bp;
        let p = super::NoReadsParams::DEFAULT;
        let mut a = vec![al(2, 12), al(8, 48)];
        assert_ne!(
            super::Unenclosed::Dropped,
            super::drop_unenclosed(p, (&[2; 10], &[], 151.0), (&mut a, Some(30)))
        );
        assert_eq!(a[1].repcn, 8);
        let mut a = vec![al(15, 45), al(16, 48)];
        a[1].somatic_sd = Some(1.0);
        assert_ne!(
            super::Unenclosed::Dropped,
            super::drop_unenclosed(p, (&[15; 22], &[], 151.0), (&mut a, None))
        );
        let mut a = vec![al(15, 45), al(16, 48)];
        assert_ne!(
            super::Unenclosed::Dropped,
            super::drop_unenclosed(p, (&[15; 7], &[], 151.0), (&mut a, None))
        );
        let mut a = vec![al(15, 45), al(16, 48)];
        assert_eq!(
            super::Unenclosed::Dropped,
            super::drop_unenclosed(p, (&[15; 22], &[], 151.0), (&mut a, None))
        );
        let pass = crate::genotype::params::ShortModelParams::default().pass_gq;
        assert!(
            p.unenclosed_drop_max_gq < pass.low_gq_below_short,
            "a swap is never PASS"
        );
    }

    /// sim multi2 ml12 `SCA3_ATXN3` `CTG` truth 20/21: 14 enclosing reads, five at 19 and nine at
    /// 20, none at 21 (stutter shifts both haplotypes). With alleles a unit apart, "no read at 21"
    /// says nothing while reads stutter; `SPD1` (22 reads, all exactly 15) shows none.
    #[test]
    fn adjacent_alleles_with_stutter_stay() {
        let al = |repcn: u32| al_bp(repcn, repcn * 3);
        let p = super::NoReadsParams::DEFAULT;
        let enc = [[19; 5].as_slice(), &[20; 9]].concat();
        let mut a = vec![al(20), al(21)];
        assert_ne!(
            super::Unenclosed::Dropped,
            super::drop_unenclosed(p, (&enc, &[], 151.0), (&mut a, None))
        );
        assert_eq!(a[1].repcn, 21);
    }

    /// Regression (#9d): a 0-unit phantom in slot 1 must not abort the loop before checking
    /// `(bad = 1, good = 0)`.
    #[test]
    fn unenclosed_zero_unit_phantom_in_slot_one_is_dropped() {
        let p = super::NoReadsParams::DEFAULT;
        let mut a = vec![al_bp(10, 30), al_bp(0, 0)];
        assert_eq!(
            super::drop_unenclosed(p, (&[10; 16], &[], 151.0), (&mut a, None)),
            super::Unenclosed::Dropped
        );
        assert_eq!((a[0].repcn, a[1].repcn), (10, 10));
    }
}
