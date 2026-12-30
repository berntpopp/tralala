//! OS-free read records, assay configuration enums, and coupled genotype output structures.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::automaton::FrameshiftCall;
use crate::catalog::{Karyotype, LocusSpec};
use crate::error::CoreError;
use crate::genotype::batch::RefWindow;
use crate::genotype::params::ShortModelParams;
use crate::repeat_mut::RepeatMutReport;
use crate::seq::normalize_base;

/// Sequencing chemistry / platform mode (`--tech`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
pub enum TechMode {
    /// Auto-detect from read lengths, paired flags, `rq`, and base qualities.
    #[default]
    Auto,
    /// Short-read paired or single-end (`Illumina`, Element, Ultima).
    ShortRead,
    /// `PacBio` `HiFi` (`CCS`) long reads.
    HiFi,
    /// Oxford Nanopore (`ONT`) long reads.
    Ont,
    /// `PacBio` `CLR` noisy continuous long reads.
    Clr,
}

impl TechMode {
    /// Returns `true` when resolved to a long-read chemistry (`HiFi`, `Ont`, or `Clr`).
    #[inline]
    #[must_use]
    pub const fn is_long_read(self) -> bool {
        matches!(self, Self::HiFi | Self::Ont | Self::Clr)
    }
}

/// Library preparation / target-enrichment assay mode (`--assay`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
pub enum AssayMode {
    /// Auto-detect fixed-end `Amplicon` / `Cas9` vs shotgun `Wgs`.
    #[default]
    Auto,
    /// Whole-genome shotgun sequencing (`0x400` duplicates discarded).
    Wgs,
    /// Targeted `PCR` amplicon sequencing (`0x400` retained, length bias `alpha = 1.5e-4`).
    Amplicon,
    /// Hybridization capture / exome (`0x400` discarded, `PCR` stutter active).
    Capture,
    /// Amplification-free `Cas9` (`PureTarget` / `nCATS`) enrichment (`0x400` retained, `alpha = 0`).
    Cas9,
}

/// Library `PCR` amplification regime (`--pcr`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
pub enum PcrMode {
    /// Auto-detect from `AssayMode` and duplicate fraction.
    #[default]
    Auto,
    /// `PCR`-free library (`theta_unit = 5e-4`, homopolymer floor `2e-4`).
    PcrFree,
    /// `PCR`-amplified library (`theta_unit = 4e-3`, homopolymer floor `1e-3`).
    Pcr,
}

/// Caller configuration applied across catalog loci.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct GenotypeConfig {
    /// Requested or `Auto` sequencing platform.
    pub tech: TechMode,
    /// Requested or `Auto` library assay.
    pub assay: AssayMode,
    /// Requested or `Auto` `PCR` stutter regime.
    pub pcr: PcrMode,
    /// Sample sex-chromosome karyotype.
    pub sex: Karyotype,
    /// Per-locus long-read template cap (`0` disables it; `None` = assay default: `10,000` for
    /// `Amplicon`/`Cas9`, else `500`). Deeper loci keep an evenly strided subset of sorted `qname`s
    /// and scale flank depth by `kept / total`.
    #[serde(default)]
    pub max_long_reads: Option<usize>,
    /// Short-read model parameters (defaults: [`ShortModelParams::default`]).
    #[serde(default)]
    pub short_model: ShortModelParams,
}

impl GenotypeConfig {
    /// Effective long-read cap for the calibrated `assay` (design §4.6.5).
    #[must_use]
    pub fn long_read_cap(&self, assay: AssayMode) -> usize {
        let targeted = matches!(assay, AssayMode::Amplicon | AssayMode::Cas9);
        self.max_long_reads
            .unwrap_or(if targeted { 10_000 } else { 500 })
    }
}

impl Default for GenotypeConfig {
    fn default() -> Self {
        Self {
            tech: TechMode::Auto,
            assay: AssayMode::Auto,
            pcr: PcrMode::Auto,
            sex: Karyotype::Xx,
            max_long_reads: None,
            short_model: ShortModelParams::default(),
        }
    }
}

#[path = "read_record.rs"]
mod read_record;
pub use read_record::{MAX_PHRED, RawReadRecord};

/// Reference window and unpatched `VCF` `REF` bases surrounding a `LocusSpec` (`Opus I7`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LocusRefContext {
    /// 0-based inclusive start coordinate of `ref_window` on `locus.chrom`.
    pub win_start0: u64,
    /// 0-based exclusive end coordinate of `ref_window` (`win_start0 + ref_window.len()`).
    pub win_end0: u64,
    /// Uppercase reference DNA across `[win_start0, win_end0)` (shared contig slab slice).
    pub ref_window: RefWindow,
    /// Unpatched `VCF` `REF` sequence (`ref[locus.start0 - 1 .. locus.end]` when `start0 > 0`).
    pub ref_bases: Vec<u8>,
    /// `true` when `ref_bases[0]` is the 1-based `VCF` padding base at `locus.start0 - 1`.
    pub has_pad_base: bool,
}

impl LocusRefContext {
    /// Builds a validated `LocusRefContext` from an uppercase/raw chromosome window `[win_start0, ..)`.
    pub fn from_window(
        locus: &LocusSpec,
        win_start0: u64,
        raw_window: &[u8],
    ) -> Result<Self, CoreError> {
        let norm: Vec<u8> = raw_window.iter().copied().map(normalize_base).collect();
        Self::from_shared_window(locus, win_start0, RefWindow::from_vec(norm))
    }

    /// Builds a validated `LocusRefContext` from an already-normalized shared [`RefWindow`].
    pub fn from_shared_window(
        locus: &LocusSpec,
        win_start0: u64,
        ref_window: RefWindow,
    ) -> Result<Self, CoreError> {
        let win_end0 = win_start0 + (ref_window.len() as u64);
        let (has_pad_base, vcf_start0) = (locus.start0 > 0, locus.start0.saturating_sub(1));
        if vcf_start0 < win_start0 || locus.end > win_end0 {
            return Err(CoreError::InvalidCatalog(format!(
                "locus '{}' [{vcf_start0}, {}) outside reference window [{win_start0}, {win_end0})",
                locus.id, locus.end
            )));
        }
        let s = usize::try_from(vcf_start0 - win_start0).unwrap_or(0);
        let e = usize::try_from(locus.end - win_start0).unwrap_or(0);
        let ref_bases = ref_window[s..e].to_vec();
        Ok(Self {
            win_start0,
            win_end0,
            ref_window,
            ref_bases,
            has_pad_base,
        })
    }
}

/// Global pool of unanchored pure-repeat `IRR` pairs harvested from `EOF` and `MAPQ=0` sinks (`Opus C5`).
#[derive(Debug, Clone, PartialEq)]
pub struct GlobalIrrPool {
    /// Deduplicated `PairedIrr` fragment count per canonical motif (`canonical_motif` bytes).
    pub counts_by_motif: BTreeMap<Vec<u8>, u32>,
    /// Empirical `IRR` mate recovery efficiency `eta_u` in `(0.0, 1.0]`.
    pub capture_efficiency: f64,
}

impl Default for GlobalIrrPool {
    fn default() -> Self {
        Self {
            counts_by_motif: BTreeMap::new(),
            capture_efficiency: 1.0,
        }
    }
}

/// Single genotyped allele with coupled point estimate, `95%` `HPD` credible interval, and structure.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CalledAllele {
    /// Clinical repeat unit count (`REPCN`).
    pub repcn: u32,
    /// Lower bound of `95%` `HPD` credible interval (`REPCI`, `<= repcn`).
    pub ci_lo: u32,
    /// Upper bound of `95%` `HPD` credible interval (`REPCI`, `>= repcn`).
    pub ci_hi: u32,
    /// Total repeat-interval length in base pairs (`AL`, excluding `VCF` 1-bp padding base).
    pub allele_bp: u32,
    /// Per-motif unit counts (`MC`, aligned to `LocusCall::motifs_ref`).
    pub motif_counts: Vec<u32>,
    /// Winning `ClassBranch` identifier (`"default"`, allele-class ID, or `"novel:<MOTIF>"`).
    pub branch_id: String,
    /// Sequence-resolved `+`-strand repeat body (`None` when symbolic `<STRn>`).
    pub alt_seq: Option<Vec<u8>>,
    /// Allele class known: sequence-resolved, or its branch holds `class_resolved_min_mass` of the
    /// short-read posterior (#26). `false` makes `STR_BAND` the worst band over every class.
    #[serde(default)]
    pub class_resolved: bool,
    /// Sequence purity `AP` in `[0.0, 1.0]`, if sequence-resolved.
    pub purity: Option<f64>,
    /// Excess somatic mosaicism standard deviation in repeat units (`SOM_SD`).
    pub somatic_sd: Option<f64>,
    /// Mean haplotype `CpG` methylation fraction in `[0.0, 1.0]` (`METH`).
    pub cpg_meth: Option<f64>,
    /// Per-read unit-count spread of the reads behind a long-read allele (`ALLR`/`ALIQR`/`SD`).
    #[serde(default)]
    pub spread: Option<UnitSpread>,
    /// Sized by the Kaplan-Meier median of its spanning and censored reads (#80): an estimate
    /// without a sequence, not a `LOWER_BOUND_SIZE`. Internal, not serialized.
    #[serde(skip)]
    pub km_sized: bool,
}

impl CalledAllele {
    /// `ci_hi` of a deciding `HPD` with no upper end (`REPCI` `lo-.`; ws-39).
    pub const OPEN_CI_HI: u32 = u32::MAX;

    /// Whether the deciding `HPD` has no upper end ([`Self::OPEN_CI_HI`]; `REPCI` `lo-.`).
    #[must_use]
    pub fn ci_open(&self) -> bool {
        self.ci_hi == Self::OPEN_CI_HI
    }
}

/// Unit-count spread over the reads assigned to one allele (design §4.6.3, cf. `TRGT` `ALLR`/`SD`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct UnitSpread {
    /// Smallest per-read unit count.
    pub min: u32,
    /// Lower quartile (nearest rank).
    pub q1: u32,
    /// Upper quartile (nearest rank).
    pub q3: u32,
    /// Largest per-read unit count.
    pub max: u32,
    /// Number of supporting reads.
    pub support: u32,
}

impl UnitSpread {
    /// Spread of ascending `units_sorted`; `None` when empty.
    #[must_use]
    pub fn from_sorted(units_sorted: &[u32]) -> Option<Self> {
        let last = units_sorted.len().checked_sub(1)?;
        Some(Self {
            min: units_sorted[0],
            q1: units_sorted[last >> 2],
            q3: units_sorted[(3 * last) >> 2],
            max: units_sorted[last],
            support: u32::try_from(units_sorted.len()).unwrap_or(u32::MAX),
        })
    }
}

#[path = "allele_order.rs"]
mod allele_order;
pub use allele_order::sort_coupled_alleles;

/// Per-class fragment/read evidence summary recorded on [`LocusCall`].
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct EvidenceCounts {
    /// Reads/fragments enclosing both flanks of the repeat.
    pub enclosing: u32,
    /// Mate pairs spanning from 5' flank to 3' flank without enclosing.
    pub spanning_pairs: u32,
    /// Single-flank partial repeat overhang reads.
    pub flanking_partial: u32,
    /// Flank-anchored in-repeat read pairs.
    pub anchored_irr: u32,
    /// Unanchored interior pure-repeat read pairs assigned to this locus.
    pub paired_irr: u32,
    /// Right-censored soft-clipped long reads (`>= 150 bp` repeat tail).
    pub censored_long: u32,
    /// Long reads (`enclosing + censored_long`) at `MAPQ >= hemizygous.paralog_min_mapq` (#91).
    pub placed_long: u32,
}

impl EvidenceCounts {
    /// No fragment or read of any class reached the genotyper (#45). Pooled and sink `IRR`s
    /// count only once allocated here, which needs a flank-anchored `IRR` at the locus.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        *self == Self::default()
    }
}

/// Complete genotype call and diagnostic evidence for one `LocusSpec`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[expect(
    clippy::struct_excessive_bools,
    reason = "independent per-call VCF flags, not a state machine"
)]
pub struct LocusCall {
    /// Catalog locus identifier (`TRID` and `VCF` `ID`).
    pub locus_id: String,
    /// Reference contig name (`CHROM`).
    pub chrom: String,
    /// 1-based `VCF` `POS` (`locus.start0` when `has_pad_base`, else `1`).
    pub pos_1based: u64,
    /// 1-based inclusive `VCF` `INFO/END` (`locus.end`).
    pub end_1based: u64,
    /// Unpatched `VCF` `REF` sequence (`ref[start0 - 1 .. end]`).
    pub ref_bases: Vec<u8>,
    /// `true` when `ref_bases[0]` is the 1-bp left anchor padding base.
    pub has_pad_base: bool,
    /// Reference-oriented motif strings (`INFO/MOTIFS`).
    pub motifs_ref: Vec<Vec<u8>>,
    /// Repeat structure summary (`INFO/STRUC`).
    pub struc: String,
    /// Effective locus copy number `P` (`0..=3`).
    pub ploidy: usize,
    /// Coupled sorted alleles (`len == ploidy`).
    pub alleles: Vec<CalledAllele>,
    /// `Phred`-scaled genotype quality (`0..=99`).
    pub gq: u32,
    /// `true` when `ploidy >= 2` and supra-fragment alleles lie on an unidentifiable sum ridge.
    pub biallelic_ridge: bool,
    /// Coupled `(sum_repcn, ci_lo, ci_hi)` on supra-fragment biallelic sum ridges (`INFO/SUMCN`, `INFO/SUMCI`).
    pub sum_repcn_ci: Option<(u32, u32, u32)>,
    /// Lower bound satisfied by both supra-fragment alleles (`INFO/BOTH_GE`).
    pub both_alleles_ge: Option<u32>,
    /// `true` on `AssayMode::Capture` when an allele exceeds fragment span (`INFO/CAPTURE_LB`).
    pub capture_lower_bound: bool,
    /// Alleles longer than this many bp (the read length) are lower bounds (`FILTER=LowerBound`;
    /// their `REPCI` stays the deciding `HPD`, ws-39): the sample cannot show it keeps in-repeat reads at the motif's
    /// `GC` (`WS-3T`, the `"gc_dropout"` knobs).
    #[serde(default)]
    pub lower_bound_bp: Option<u32>,
    /// Backward-compatible top intra-unit frameshift alias (`FORMAT/FS` and `INFO/FS_VAR`).
    pub frameshift: Option<FrameshiftCall>,
    /// Full 4-state intra-repeat mutation report (`<VNTRMUT>` sibling record).
    pub repeat_mut: RepeatMutReport,
    /// Per-class supporting fragment counts.
    pub read_counts: EvidenceCounts,
    /// Pack gene symbol; `Some` exactly for pack-compiled loci (see `LocusSpec::pack_gene`).
    #[serde(default)]
    pub pack_gene: Option<String>,
    /// Clinical band per allele (`INFO/STR_BAND`), in `alleles` order; empty for catalog loci
    /// (design §4.9). Reorder or drop alleles only through `allele_order.rs`.
    #[serde(default)]
    pub str_band: Vec<Option<String>>,
    /// Clinical zygosity status (`INFO/STR_ZYG`).
    #[serde(default)]
    pub str_zyg: Option<String>,
    /// Read technology the genotyper resolved for this locus (picks the `LowGQ` floor);
    /// `ShortRead` unless the long-read genotyper made the call.
    #[serde(default)]
    pub read_tech: TechMode,
    /// `INFO/STR_FLAGS` values (`CLASS_UNRESOLVED`, `SINGLE_READ_ALLELE`).
    #[serde(default)]
    pub str_flags: Vec<String>,
    /// Second allele at `GQ <= 5` with no enclosing or `IRR` support (`FILTER=LowSupport`).
    #[serde(default)]
    pub low_support: bool,
    /// Counted units (`REPCN` convention) of each expanded minority component not in `GT`
    /// (`INFO/MOSAIC_REPCN`); empty when the reads show none.
    #[serde(default)]
    pub mosaic_repcn: Vec<u32>,
    /// Estimated share of the locus' molecules per `mosaic_repcn` component (`INFO/MOSAIC_FRAC`).
    #[serde(default)]
    pub mosaic_frac: Vec<f64>,
    /// `GT` is a majority homozygote that replaced a het MAP whose longer allele fits better as
    /// a minority share (`FILTER=MosaicSwitch`; loci without clinical bands only).
    #[serde(default)]
    pub mosaic_switch: bool,
    /// Per-read evidence ([`crate::genotype::read_evidence`]); `None` unless enabled.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub read_evidence: Option<Vec<crate::genotype::read_evidence::ReadEvidence>>,
    /// Pooled pure pairs the call took, with read evidence enabled ([`crate::genotype::read_evidence`]).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pool_evidence: Option<crate::genotype::read_evidence::PoolEvidence>,
    /// `(HEMI_RATIO, HEMI_P)` of a long-read hom the hemizygous depth test evaluated (#89).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hemi_test: Option<(f64, f64)>,
}

/// Internal per-locus calling context bundling slice references (`<= 5` fn argument hygiene).
#[derive(Debug, Clone, Copy)]
pub(crate) struct LocusJob<'a> {
    pub(crate) locus: &'a LocusSpec,
    pub(crate) ref_ctx: &'a LocusRefContext,
    pub(crate) reads: &'a [RawReadRecord],
    pub(crate) ploidy: usize,
    pub(crate) sex: Karyotype,
    pub(crate) max_long_reads: usize,
    /// Motif-gated class evidence ([`crate::genotype::class_motif`]).
    pub(crate) class_motif: crate::genotype::class_motif::ClassMotifParams,
    /// Depth, read length and inserts for the class-motif dosage ([`crate::genotype::class_motif`]).
    pub(crate) depth: crate::genotype::class_motif::MotifDepth,
}

impl LocusJob<'_> {
    #[must_use]
    pub(crate) fn empty_call(&self) -> LocusCall {
        let mut call = self.finish_call(
            Vec::new(),
            (99, false),
            RepeatMutReport::default(),
            EvidenceCounts::default(),
        );
        call.ploidy = 0;
        call
    }

    #[must_use]
    pub(crate) fn finish_call(
        &self,
        alleles: Vec<CalledAllele>,
        qual_flags: (u32, bool),
        repeat_mut: RepeatMutReport,
        read_counts: EvidenceCounts,
    ) -> LocusCall {
        // #45: without reads the alleles come from the prior or the reference: no call.
        let (mut alleles, qual_flags) = if self.ploidy > 0 && read_counts.is_empty() {
            (Vec::new(), (0, false))
        } else {
            (alleles, qual_flags)
        };
        let pos_1based = if self.ref_ctx.has_pad_base {
            self.locus.start0.max(1)
        } else {
            1
        };
        let motif = crate::genotype::class_motif::apply(self, &mut alleles);
        let fields = self.locus.clinical.as_ref().map_or_else(
            || (Vec::new(), None, false),
            |c| crate::clinical::locus_fields(c, &alleles, self.ploidy),
        );
        let (mut str_band, str_zyg, unresolved) = fields;
        let clinical = self.locus.clinical.as_ref();
        motif.mark_unplaced(clinical, &alleles, &mut str_band);
        let (str_zyg, unresolved, mosaic) = motif.settle(clinical, (str_zyg, unresolved));
        let mut str_flags: Vec<String> = Vec::new();
        str_flags.extend(unresolved.then(|| "CLASS_UNRESOLVED".to_owned()));
        str_flags.extend(mosaic);
        let frameshift = repeat_mut.top_legacy_frameshift();
        LocusCall {
            locus_id: self.locus.id.clone(),
            read_tech: TechMode::ShortRead,
            chrom: self.locus.chrom.clone(),
            pos_1based,
            end_1based: self.locus.end.max(pos_1based),
            ref_bases: self.ref_ctx.ref_bases.clone(),
            has_pad_base: self.ref_ctx.has_pad_base,
            motifs_ref: self.locus.motifs_ref_oriented.clone(),
            struc: self.locus.struc_summary.clone(),
            ploidy: self.ploidy,
            alleles,
            gq: qual_flags.0,
            biallelic_ridge: qual_flags.1,
            sum_repcn_ci: None,
            both_alleles_ge: None,
            capture_lower_bound: false,
            lower_bound_bp: None,
            frameshift,
            repeat_mut,
            read_counts,
            pack_gene: self.locus.pack_gene.clone(),
            str_band,
            str_zyg: str_zyg.map(str::to_owned),
            str_flags,
            low_support: false,
            mosaic_repcn: Vec::new(),
            mosaic_frac: Vec::new(),
            mosaic_switch: false,
            read_evidence: None,
            pool_evidence: None,
            hemi_test: None,
        }
    }
}

#[cfg(test)]
#[path = "read_through_tests.rs"]
mod read_through_tests;

#[cfg(test)]
#[path = "project_span_tests.rs"]
mod project_span_tests;
