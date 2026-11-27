//! Pool-only supra-fragment alleles (WS-5M2): only pure pairs size an allele longer than a
//! fragment, and pooled pairs carry no locus. A long allele places anchored `IRR`s at its own
//! locus (one mate in each flank's reach, the other in the repeat); with far fewer of them the
//! length rests on pooled pairs alone, which a stray anchored `IRR` or two can claim whole
//! (sample-wide satellite pairs). Such a call is flagged and its `GQ` capped; the genotype stays.

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};

use crate::catalog::LocusSpec;
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::AssayMode;
use crate::num::u64_to_f64;
use crate::seq::canonical_motif;

use crate::genotype::calibrate::SampleProfile;
use crate::genotype::expansion_evidence::evidence;
use crate::genotype::fragment::ClassifiedFragments;
use crate::genotype::motif_tally::counted_repeat_units;
use crate::genotype::short::AllocatedIrrEvidence;
use crate::genotype::short_rates::expected_anchored_irrs;
use crate::genotype::types::{LocusCall, LocusJob};

/// `STR_FLAGS` entry (and `PoolOnly` `FILTER`) of a flagged call.
pub const POOL_ONLY_FLAG: &str = "POOL_ONLY";
/// `STR_FLAGS` of a capture no-call whose locus has reads but no pooled pairs to assess an
/// expansion with (`FILTER=NotAssessable`, ws-48).
pub const CAPTURE_POOL_EMPTY_FLAG: &str = "CAPTURE_POOL_EMPTY";

/// The `"pool_only"` sub-section of `"sink_gate"`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct PoolOnlyParams {
    /// Flag pool-only calls (`true`). Also gates the pool split's source cap
    /// (`pool_cap`): `false` turns off both.
    pub enabled: bool,
    /// A call with an allele past the insert mean that took pooled pairs is flagged when its
    /// anchored `IRR`s are under this share (`0.1`) of those the likelihood expects that
    /// allele to place (`short_rates::expected_anchored_irrs`, thinned at a thinned locus):
    /// 2 strays at 33x sit near 0.07 of it, a true expansion at 15-30 % in-repeat capture well above.
    pub min_anchored_frac: f64,
    /// `GQ` cap of a flagged call (`10`, the long-read `LowGQ` floor; below the short-read one).
    pub max_gq: u32,
    /// Capture assay: a locus's pooled share above this background (`2` pairs) is kept whole
    /// whatever its anchored `IRR`s (a capture expansion drops out of its own bait, ws-14), and
    /// only such a share lets a locus without own reads be called (`no_reads::gate`). A fixed
    /// count tuned on ~100x capture exomes (ws-14 cohort and exome3 sims): leaked tract pairs
    /// scale with depth, so retune it for much deeper or shallower panels.
    pub capture_background: f64,
    /// Capture assay: pool weight of each catalogue motif of a locus that no anchored `IRR`
    /// claims (`0.001`), so a lone locus can take its motif's pairs; any anchored claim
    /// elsewhere outweighs it.
    pub capture_motif_weight: f64,
    /// Capture assay: shortest catalogue motif (`6` bp) the two rules above apply to; pure
    /// short-motif pairs (`CGG`, `GCA`, `CCTG`) come from genomic tracts in every sample.
    pub capture_min_motif_len: usize,
    /// Capture assay: enclosing reads (`10`) below which an `inconclusive` call without pairs
    /// above `capture_background` is a no-call: a het's second allele hides from 9 reads with
    /// probability `2^-8` (ws-14: polyAla/FMR1 controls with 0-5 reads were inconclusive).
    pub capture_min_enclosing: u32,
    /// Capture assay: distinct molecules with a pure tract past the normal band, or anchored
    /// `IRR`s (`expansion_evidence::evidence`), that keep such a thin call, flagged
    /// `EXPANSION_EVIDENCE` (`1`; ws-14: polyAla carriers show 1-9; 1 keeps every exome3c
    /// carrier with evidence at <= 3 % flagged real controls per locus, except NIPA1's
    /// `(GCG)10` alleles at 3.9 %, which 2 keeps as well).
    pub capture_min_expansion_molecules: u32,
    /// Capture assay: expansion-evidence molecules (`2`) that lift the capture own-read bar
    /// (`no_reads::gate`) at a locus without a population pmf; one does with a pmf. `CANVAS_RFC1`
    /// controls carry single reads of common `AAAAG` 13-20 alleles (ws-14: 3.4 % flagged).
    pub capture_gate_molecules_without_pmf: u32,
    /// Capture assay: units past the normal-band maximum (`2`) a read's pure tract needs to be
    /// expansion evidence: a normal allele's stutter reaches one unit past it.
    pub capture_expansion_margin: u32,
    /// Capture assay: an anchored `IRR` is expansion evidence when its in-repeat bases reach a
    /// length normal alleles reach with probability under this (`0.01`, the pack's population
    /// pmf; ws-14: C9 16 units = 96 bp, so 2x100 `IRR`s count; SCA3 31 units).
    pub capture_irr_tail_max: f64,
}

impl PoolOnlyParams {
    /// The defaults, `const` for test fixtures.
    pub const DEFAULT: Self = Self {
        enabled: true,
        min_anchored_frac: 0.1,
        max_gq: 10,
        capture_background: 2.0,
        capture_motif_weight: 0.001,
        capture_min_motif_len: 6,
        capture_min_enclosing: 10,
        capture_min_expansion_molecules: 1,
        capture_gate_molecules_without_pmf: 2,
        capture_expansion_margin: 2,
        capture_irr_tail_max: 0.01,
    };
}

impl Default for PoolOnlyParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

/// Flags (and caps the `GQ` of) a call whose supra-fragment allele rests on pooled pairs.
/// `cn_profile` is the profile the likelihood used (thinned at a thinned locus), so the
/// expected anchored count sees the same depth as the counted (thinned) fragments.
pub(crate) fn flag_call(
    call: &mut LocusCall,
    (locus, alloc): (&LocusSpec, &AllocatedIrrEvidence),
    cn_profile: &SampleProfile,
) {
    let po = cn_profile.short_model.sink_gate.pool_only;
    let pooled = alloc.extra_counts.values().any(|&c| c > 0);
    let longest = call.alleles.iter().map(|a| a.allele_bp).max().unwrap_or(0);
    let supra =
        f64::from(longest) > cn_profile.insert_mean || capture_pairs(locus, alloc, cn_profile);
    let expected = expected_anchored_irrs(longest, cn_profile);
    let anchored = f64::from(call.read_counts.anchored_irr);
    if po.enabled && pooled && supra && anchored < po.min_anchored_frac * expected {
        call.gq = call.gq.min(po.max_gq);
        call.str_flags.push(POOL_ONLY_FLAG.to_owned());
    }
}

/// Capture: a locus claims a floor weight on each of its motifs' pools (a capture expansion
/// drops out of its own bait and places no anchored `IRR`s, ws-14); other assays add nothing.
pub(crate) fn capture_motif_floor(
    weights: &mut BTreeMap<Vec<u8>, f64>,
    locus: &LocusSpec,
    profile: &SampleProfile,
) {
    if capture_background(locus, profile.assay, &profile.short_model).is_none() {
        return;
    }
    let w = profile.short_model.sink_gate.pool_only.capture_motif_weight;
    for m in expansion_motifs(locus) {
        weights.entry(m).or_insert(w);
    }
}

/// Canonical motifs an expansion of `locus` is made of: the units of its classes' counted
/// repeat segments (not `TBC1D7`'s uncounted `(CCGCTG)n` prefix), else its catalogue motifs.
fn expansion_motifs(locus: &LocusSpec) -> BTreeSet<Vec<u8>> {
    let counted: BTreeSet<Vec<u8>> = (locus.branches.iter())
        .flat_map(counted_repeat_units)
        .flatten()
        .map(|u| canonical_motif(&u.seq))
        .collect();
    if counted.is_empty() {
        locus
            .motifs_ref_oriented
            .iter()
            .map(|m| canonical_motif(m))
            .collect()
    } else {
        counted
    }
}

/// Capture: a long-motif locus took pooled pairs above `capture_background`, the pool-only
/// signal even below the insert mean (expansion fragments there are short, ws-14 C9).
fn capture_pairs(locus: &LocusSpec, alloc: &AllocatedIrrEvidence, profile: &SampleProfile) -> bool {
    let pairs: u32 = alloc.extra_counts.values().sum();
    capture_background(locus, profile.assay, &profile.short_model)
        .is_some_and(|b| f64::from(pairs) > b)
}

/// The capture background of `locus` (`capture_background`), or `None` off capture or when
/// its longest motif is under `capture_min_motif_len`.
pub(crate) fn capture_background(
    locus: &LocusSpec,
    assay: AssayMode,
    model: &ShortModelParams,
) -> Option<f64> {
    let po = model.sink_gate.pool_only;
    let longest = expansion_motifs(locus).iter().map(Vec::len).max();
    (assay == AssayMode::Capture && longest.is_some_and(|l| l >= po.capture_min_motif_len))
        .then_some(po.capture_background)
}

/// Capture: an `inconclusive` call without an expansion signal (pooled pairs at most
/// `capture_background`, under `capture_min_expansion_molecules` molecules of
/// expansion evidence) whose alleles rest on under `capture_min_enclosing` enclosing reads, or
/// that is `LowSupport`, is not assessable: a no-call.
pub(crate) fn capture_not_assessable(
    call: &mut LocusCall,
    profile: &SampleProfile,
    (pirr, job, frags): (u64, &LocusJob<'_>, &ClassifiedFragments),
) {
    let model = &profile.short_model;
    // Short-motif pure pairs are the noisiest kind (CNBP, GLS controls): the raw background.
    let bg = model.sink_gate.pool_only.capture_background;
    not_assessable(call, profile, (pirr, bg), || {
        evidence(job, &frags.anchored_irrs, model)
    });
}

fn not_assessable(
    call: &mut LocusCall,
    profile: &SampleProfile,
    (pirr, background): (u64, f64),
    evidence: impl FnOnce() -> usize,
) {
    let po = profile.short_model.sink_gate.pool_only;
    let thin = call.read_counts.enclosing < po.capture_min_enclosing || call.low_support;
    let expansion = u64_to_f64(pirr) > background;
    let inconclusive = call.str_zyg.as_deref() == Some("inconclusive");
    if profile.assay != AssayMode::Capture || expansion || !thin || !inconclusive {
        return;
    }
    let min_molecules = usize::try_from(po.capture_min_expansion_molecules).unwrap_or(usize::MAX);
    if evidence() >= min_molecules {
        let flag = super::expansion_evidence::EXPANSION_EVIDENCE_FLAG;
        call.str_flags.push(flag.to_owned());
        return;
    }
    call.alleles.clear();
    call.gq = 0;
    call.biallelic_ridge = false;
    call.str_band.clear();
    call.str_zyg = None;
    call.str_flags = vec![CAPTURE_POOL_EMPTY_FLAG.to_owned()];
    call.low_support = false;
    call.sum_repcn_ci = None;
    call.both_alleles_ge = None;
    call.capture_lower_bound = false;
}

/// The most pooled pairs a locus can be the source of: the pure pairs (`eta`-captured) of the
/// longest allele its `anchored` `IRR`s are still `min_anchored_frac` of
/// ([`expected_anchored_irrs`]), or `None` when they are for any length. A locus with three
/// anchored `IRR`s cannot take a genome's worth of its motif's pairs (CHM `ATCC`, ws-8a).
pub(crate) fn pool_cap(profile: &SampleProfile, anchored: f64, eta: f64) -> Option<f64> {
    let po = profile.short_model.sink_gate.pool_only;
    let fits = |len: u32| anchored >= po.min_anchored_frac * expected_anchored_irrs(len, profile);
    // Fragments past `max_insert` do not exist, so anchored IRRs saturate below this length.
    let top = u32::try_from(profile.max_insert.saturating_mul(4)).unwrap_or(u32::MAX);
    if !po.enabled || fits(top) {
        return None;
    }
    let (mut lo, mut hi) = (0_u32, top);
    while hi - lo > 1 {
        let mid = lo + ((hi - lo) >> 1);
        if fits(mid) { lo = mid } else { hi = mid }
    }
    let p = profile;
    Some(p.gc_ratio * p.rho * p.dup_scale * eta * p.pure_pair_positions(lo))
}

#[cfg(test)]
mod tests {
    use super::{capture_motif_floor, expected_anchored_irrs, pool_cap};
    use crate::genotype::GenotypeConfig;
    use crate::genotype::calibrate::SampleProfile;
    use crate::genotype::types::LocusRefContext;
    use std::collections::BTreeMap;

    /// Capture adds a floor weight on the locus motif's canonical label (kept under a claimed
    /// weight); WGS and short motifs add nothing.
    #[test]
    fn capture_floor_weights_the_locus_motif() {
        let bed = "chr1\t1000\t1040\tID=X;MOTIFS=GGGGCC;STRUC=(GGGGCC)n\n";
        let Some(locus) = crate::catalog::parse_trgt_catalog(bed)
            .ok()
            .map(|mut v| v.remove(0))
        else {
            unreachable!("locus")
        };
        let Some(mut p) = profile() else {
            unreachable!("profile")
        };
        let mut w = BTreeMap::new();
        capture_motif_floor(&mut w, &locus, &p);
        assert!(w.is_empty());
        p.assay = crate::genotype::types::AssayMode::Capture;
        capture_motif_floor(&mut w, &locus, &p);
        assert_eq!(w, BTreeMap::from([(b"CCCCGG".to_vec(), 0.001)]));
        w.insert(b"CCCCGG".to_vec(), 3.0);
        capture_motif_floor(&mut w, &locus, &p);
        assert_eq!(w, BTreeMap::from([(b"CCCCGG".to_vec(), 3.0)]));
        // A short motif's pure pairs come from genomic tracts: no floor, no lift.
        let cgg = "chr1\t1000\t1030\tID=F;MOTIFS=CGG;STRUC=(CGG)n\n";
        let Some(f) = crate::catalog::parse_trgt_catalog(cgg)
            .ok()
            .map(|mut v| v.remove(0))
        else {
            unreachable!("locus")
        };
        let mut w = BTreeMap::new();
        capture_motif_floor(&mut w, &f, &p);
        assert!(w.is_empty());
        assert_eq!(super::capture_background(&f, p.assay, &p.short_model), None);
    }

    /// The floor and background follow the motifs an expansion is made of: `TBC1D7`'s 6-bp
    /// units sit in its uncounted prefix (and its opt-in `pure_ccg` is `CCG`), so the CCG locus
    /// claims no capture pool share (ws-20: 50 of 210 real exomes `POOL_ONLY` "affected"); `C9`
    /// still does.
    #[test]
    fn capture_floor_counts_only_expansion_motifs() -> Result<(), String> {
        let Some(mut p) = profile() else {
            unreachable!("profile")
        };
        p.assay = crate::genotype::types::AssayMode::Capture;
        let load = |id: &str| {
            let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
                .join(format!("../../packs/{id}/pack.json"));
            let json = std::fs::read_to_string(path).map_err(|e| e.to_string())?;
            crate::catalog::load_pack_json(&json, "hg38").map_err(|e| e.to_string())
        };
        let floor = |locus: &crate::catalog::LocusSpec| {
            let mut w = BTreeMap::new();
            capture_motif_floor(&mut w, locus, &p);
            w.into_keys().collect::<Vec<_>>()
        };
        let tbc = load("OPDM_TBC1D7")?;
        assert_eq!(floor(&tbc), Vec::<Vec<u8>>::new());
        assert_eq!(
            super::capture_background(&tbc, p.assay, &p.short_model),
            None
        );
        assert_eq!(floor(&load("FTDALS1_C9orf72")?), vec![b"CCCCGG".to_vec()]);
        Ok(())
    }

    /// `no_reads.no_call` off: a locus short of own reads keeps its genotype.
    #[test]
    fn no_call_off_genotypes_from_pooled_pairs() -> Result<(), String> {
        let p = crate::genotype::no_reads::NoReadsParams {
            no_call: false,
            ..crate::genotype::no_reads::NoReadsParams::DEFAULT
        };
        let frags = crate::genotype::fragment::ClassifiedFragments::default();
        let locus =
            crate::catalog::parse_trgt_catalog("chr1\t100\t130\tID=T;MOTIFS=CGG;STRUC=(CGG)n\n")
                .map_err(|e| e.to_string())?
                .remove(0);
        let win = [b"A".repeat(100), b"CGG".repeat(10), b"T".repeat(100)].concat();
        let ref_ctx = LocusRefContext::from_window(&locus, 0, &win).map_err(|e| e.to_string())?;
        let cfg = GenotypeConfig::default();
        let mut prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &cfg);
        prof.short_model.sink_gate.no_reads = p;
        let job = crate::genotype::types::LocusJob {
            locus: &locus,
            ref_ctx: &ref_ctx,
            reads: &[],
            ploidy: 2,
            sex: cfg.sex,
            max_long_reads: 0,
            depth: crate::genotype::class_motif::MotifDepth::default(),
            class_motif: crate::genotype::class_motif::ClassMotifParams::DEFAULT,
        };
        assert_eq!(
            crate::genotype::no_reads::gate(&prof, (&frags, 0, &job), (Vec::new(), (7, true))).1,
            (7, true)
        );
        Ok(())
    }

    /// Capture: pooled pairs up to the background (leaked GC-rich tract reads; short-motif pairs
    /// are the noisiest) do not keep a locus without own reads called; more than that do
    /// (ws-14). WGS ignores pairs here.
    #[test]
    fn capture_bypass_needs_pairs_above_background() -> Result<(), String> {
        use crate::genotype::types::AssayMode;
        let frags = crate::genotype::fragment::ClassifiedFragments::default();
        let q = |motif: &str, assay, pirr| -> Result<(u32, bool), String> {
            let bed = format!("chr1\t100\t160\tID=T;MOTIFS={motif};STRUC=({motif})n\n");
            let locus = crate::catalog::parse_trgt_catalog(&bed)
                .map_err(|e| e.to_string())?
                .remove(0);
            let tract: Vec<u8> = motif.bytes().cycle().take(60).collect();
            let win = [b"A".repeat(100), tract, b"T".repeat(100)].concat();
            let ref_ctx =
                LocusRefContext::from_window(&locus, 0, &win).map_err(|e| e.to_string())?;
            let mut prof =
                SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &GenotypeConfig::default());
            prof.assay = assay;
            prof.short_model.sink_gate.no_reads.min_own_reads = 0;
            let job = crate::genotype::types::LocusJob {
                locus: &locus,
                ref_ctx: &ref_ctx,
                reads: &[],
                ploidy: 2,
                sex: GenotypeConfig::default().sex,
                max_long_reads: 0,
                depth: crate::genotype::class_motif::MotifDepth::default(),
                class_motif: crate::genotype::class_motif::ClassMotifParams::DEFAULT,
            };
            let gate = crate::genotype::no_reads::gate;
            Ok(gate(&prof, (&frags, pirr, &job), (Vec::new(), (7, true))).1)
        };
        assert_eq!(q("GGGGCC", AssayMode::Capture, 2)?, (0, false));
        assert_eq!(q("GGGGCC", AssayMode::Capture, 3)?, (7, true));
        assert_eq!(q("CGG", AssayMode::Capture, 2)?, (0, false));
        assert_eq!(q("CGG", AssayMode::Capture, 3)?, (7, true));
        assert_eq!(q("CGG", AssayMode::Wgs, 1)?, (7, true));
        assert_eq!(q("CGG", AssayMode::Wgs, 0)?, (7, true));
        Ok(())
    }

    /// Capture: a thin inconclusive call without pairs above the background is a no-call; with
    /// them, or with enough enclosing reads, or off capture, it stays.
    #[test]
    fn thin_capture_inconclusive_is_not_assessable() {
        use crate::genotype::types::AssayMode;
        let (Some(mut p), Some(mut base)) = (profile(), bare_call()) else {
            unreachable!("fixture")
        };
        base.str_zyg = Some("inconclusive".to_owned());
        base.read_counts.enclosing = 3;
        let run = |p: &SampleProfile, enc: u32, pirr: u64| {
            let mut c = base.clone();
            c.read_counts.enclosing = enc;
            super::not_assessable(&mut c, p, (pirr, 2.0), || 0);
            c.str_zyg
        };
        assert_eq!(run(&p, 3, 0).as_deref(), Some("inconclusive"));
        p.assay = AssayMode::Capture;
        assert_eq!(run(&p, 3, 0), None);
        assert_eq!(run(&p, 3, 2), None);
        assert_eq!(run(&p, 3, 3).as_deref(), Some("inconclusive"));
        assert_eq!(run(&p, 10, 0).as_deref(), Some("inconclusive"));
        // A molecule past the normal band keeps it, flagged.
        let mut c = base.clone();
        super::not_assessable(&mut c, &p, (0, 2.0), || 1);
        assert_eq!(c.str_zyg.as_deref(), Some("inconclusive"));
        assert_eq!(c.str_flags, ["EXPANSION_EVIDENCE"]);
    }

    /// Case C (ws-48): a capture locus with reads but no pooled pairs is `NotAssessable` with
    /// `CAPTURE_POOL_EMPTY`, not `NoReads`.
    #[test]
    fn capture_not_assessable_is_labelled_capture_pool_empty()
    -> Result<(), Box<dyn std::error::Error>> {
        let (Some(mut p), Some(mut c)) = (profile(), bare_call()) else {
            unreachable!("fixture")
        };
        p.assay = crate::genotype::types::AssayMode::Capture;
        c.str_zyg = Some("inconclusive".to_owned());
        c.str_flags = vec!["CLASS_UNRESOLVED".to_owned()];
        c.read_counts.enclosing = 3;
        c.ploidy = 2;
        super::not_assessable(&mut c, &p, (0, 2.0), || 0);
        assert_eq!(c.alleles, []);
        assert_eq!(c.str_flags, [super::CAPTURE_POOL_EMPTY_FLAG]);
        let (filter, info, reason) = crate::vcf_mut::no_call_tests::render(&c)?;
        assert_eq!(filter, "NotAssessable");
        assert!(info.contains("STR_FLAGS=CAPTURE_POOL_EMPTY"), "{info}");
        assert_eq!(reason, "capture_pool_empty");
        Ok(())
    }

    /// `POOL_ONLY`: capture pairs above the background at a 6 bp motif flag a sub-insert allele.
    #[test]
    fn capture_pairs_above_background_flag_pool_only() {
        let (Some(mut p), Some(mut c)) = (profile(), bare_call()) else {
            unreachable!("fixture")
        };
        p.assay = crate::genotype::types::AssayMode::Capture;
        c.motifs_ref = vec![b"GGGGCC".to_vec()];
        let bed = "chr1\t1000\t1040\tID=X;MOTIFS=GGGGCC;STRUC=(GGGGCC)n\n";
        let Some(locus) = crate::catalog::parse_trgt_catalog(bed)
            .ok()
            .map(|mut v| v.remove(0))
        else {
            unreachable!("locus")
        };
        c.alleles = vec![crate::genotype::types::CalledAllele {
            repcn: 26,
            ci_lo: 12,
            ci_hi: 26,
            allele_bp: 156,
            motif_counts: vec![26],
            branch_id: "default".to_owned(),
            alt_seq: None,
            class_resolved: true,
            purity: Some(1.0),
            somatic_sd: None,
            cpg_meth: None,
            spread: None,
            km_sized: false,
        }];
        let flagged = |pairs: u32| {
            let mut alloc = crate::genotype::short::AllocatedIrrEvidence::default();
            alloc.extra_counts.insert(b"CCCCGG".to_vec(), pairs);
            let mut c = c.clone();
            super::flag_call(&mut c, (&locus, &alloc), &p);
            c.str_flags.iter().any(|f| f == super::POOL_ONLY_FLAG)
        };
        assert!(flagged(4));
        assert!(!flagged(2));
    }

    fn bare_call() -> Option<crate::genotype::types::LocusCall> {
        use crate::genotype::types::LocusJob;
        let bed = "chr1\t1000\t1040\tID=X;MOTIFS=ATCC;STRUC=(ATCC)n\n";
        let locus = crate::catalog::parse_trgt_catalog(bed).ok()?.remove(0);
        let window = vec![b'A'; 5_000];
        let ref_ctx = LocusRefContext::from_window(&locus, 0, &window).ok()?;
        let job = LocusJob {
            locus: &locus,
            ref_ctx: &ref_ctx,
            reads: &[],
            ploidy: 2,
            sex: GenotypeConfig::default().sex,
            max_long_reads: 0,
            depth: crate::genotype::class_motif::MotifDepth::default(),
            class_motif: crate::genotype::class_motif::ClassMotifParams::DEFAULT,
        };
        Some(job.empty_call())
    }

    fn profile() -> Option<SampleProfile> {
        let bed = "chr1\t1000\t1040\tID=X;MOTIFS=ATCC;STRUC=(ATCC)n\n";
        let locus = crate::catalog::parse_trgt_catalog(bed).ok()?.remove(0);
        let window: Vec<u8> = (0..5_000_usize)
            .map(|i| b"ACGT"[(i * 7 + (i >> 2)) % 4])
            .collect();
        let ref_ctx = LocusRefContext::from_window(&locus, 0, &window).ok()?;
        Some(SampleProfile::calibrate(
            &[],
            &locus,
            &ref_ctx,
            2,
            &GenotypeConfig::default(),
        ))
    }

    /// A locus whose anchored IRRs fit any length takes any share; with a handful it can be the
    /// source of the pairs of a short allele only, and with none of nothing (ws-8a).
    #[test]
    fn anchored_irrs_cap_the_pairs_a_locus_can_source() {
        let Some(p) = profile() else {
            unreachable!("profile")
        };
        let sat = expected_anchored_irrs(100_000, &p);
        assert!(sat > 0.0, "{sat}");
        assert_eq!(pool_cap(&p, sat, 1.0), None);
        let few = pool_cap(&p, 0.05 * sat, 1.0).unwrap_or(f64::MAX);
        let more = pool_cap(&p, 0.09 * sat, 1.0).unwrap_or(f64::MAX);
        assert!(few < more && more < f64::MAX, "{few} {more}");
        assert!(pool_cap(&p, 0.0, 1.0).is_some_and(|c| c < 1.0));
    }
}
