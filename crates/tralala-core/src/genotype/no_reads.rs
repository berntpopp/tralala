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
#[path = "no_reads_tests.rs"]
mod tests;
