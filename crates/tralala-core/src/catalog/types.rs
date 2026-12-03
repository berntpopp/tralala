//! Unified locus catalog data structures compiled from packs, TRGT, `ExpansionHunter`, and BED.

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};

use crate::error::CoreError;
use crate::num::{f64_to_u32_clamped, u32_to_f64};
use crate::seq::{canonical_motif, normalize_base};

/// Epsilon transition probability floor (`0.01`) preventing `-inf` on unseen transitions.
pub const TRANSITION_EPSILON: f64 = 0.01;

/// Minimum prior weight floor (`1e-4`) so zero-weight clinical classes remain callable via BF.
pub const BRANCH_WEIGHT_FLOOR: f64 = 1e-4;

/// Default flank extraction length in base pairs when unspecified by the catalog.
pub const DEFAULT_FLANK_BP: u64 = 1_000;

/// Unified locus catalog slice/vector type.
pub type LocusCatalog = Vec<LocusSpec>;

/// Sex-chromosome / mitochondrial ploidy class of a locus.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum ChromClass {
    /// Autosomal chromosome (`P = 2` for all karyotypes).
    Autosome,
    /// X chromosome (`P` equals X copy count).
    X,
    /// Y chromosome (`P` equals Y copy count).
    Y,
    /// Mitochondrial genome (`P = 1` effective germline copy class).
    Mt,
}

/// Sample sex-chromosome karyotype supporting euploid and sex-chromosomal aneuploidies.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum Karyotype {
    /// `46,XX` (`X=2, Y=0`).
    Xx,
    /// `46,XY` (`X=1, Y=1`).
    Xy,
    /// `45,X` Turner (`X=1, Y=0`).
    X0,
    /// `47,XXY` Klinefelter (`X=2, Y=1`).
    Xxy,
    /// `47,XYY` (`X=1, Y=2`).
    Xyy,
    /// `47,XXX` (`X=3, Y=0`).
    Xxx,
}

impl Karyotype {
    /// Upper-case label (`"XX"`, `"XY"`, `"X0"`, `"XXY"`, `"XYY"`, `"XXX"`).
    #[must_use]
    pub const fn label(self) -> &'static str {
        match self {
            Self::Xx => "XX",
            Self::Xy => "XY",
            Self::X0 => "X0",
            Self::Xxy => "XXY",
            Self::Xyy => "XYY",
            Self::Xxx => "XXX",
        }
    }
}

impl ChromClass {
    /// Infers `ChromClass` from a chromosome/contig name (e.g. `"chrX"`, `"Y"`, `"chrM"`, `"NC_000023.11"`).
    #[must_use]
    pub fn from_chrom_name(chrom: &str) -> Self {
        match super::contig::canonical_human_contig_id(chrom) {
            Some(23) => Self::X,
            Some(24) => Self::Y,
            Some(25) => Self::Mt,
            _ => Self::Autosome,
        }
    }

    /// Expected locus copy number `P` (`0..=3`) for a given sample `sex` karyotype.
    #[must_use]
    pub const fn ploidy_for_sex(self, sex: Karyotype) -> usize {
        match self {
            Self::Autosome => 2,
            Self::Mt => 1,
            Self::X => match sex {
                Karyotype::Xy | Karyotype::X0 | Karyotype::Xyy => 1,
                Karyotype::Xx | Karyotype::Xxy => 2,
                Karyotype::Xxx => 3,
            },
            Self::Y => match sex {
                Karyotype::Xx | Karyotype::X0 | Karyotype::Xxx => 0,
                Karyotype::Xy | Karyotype::Xxy => 1,
                Karyotype::Xyy => 2,
            },
        }
    }
}

/// In-memory reference assembly patch for truncated/missing reference intervals (`DBQD2_XYLT1`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BuildPatch {
    /// 0-based inclusive start coordinate on the unpatched reference contig.
    pub start0: u64,
    /// 0-based exclusive end coordinate on the unpatched reference contig.
    pub end: u64,
    /// Uppercase replacement DNA sequence grafted internally while keeping VCF coords unpatched.
    pub sequence: Vec<u8>,
    /// Optional curation rationale.
    pub reason: Option<String>,
}

/// 0-based half-open genomic interval (used for paralogs and `OfftargetRegions`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GenomicInterval {
    /// Contig name.
    pub chrom: String,
    /// 0-based inclusive start coordinate.
    pub start0: u64,
    /// 0-based exclusive end coordinate.
    pub end: u64,
    /// Optional annotation note.
    pub note: Option<String>,
}

/// Compiled repeat or array unit in pack orientation.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct UnitDef {
    /// Unit symbol identifier (e.g. `"CAG"`, `"X"`, `"4p"`).
    pub symbol: String,
    /// Uppercase DNA sequence in pack orientation (`1..=256` bp).
    pub seq: Vec<u8>,
    /// Index into `LocusSpec::motifs_ref_oriented` for `MC` tallying.
    pub motif_idx: u16,
}

/// Segment repeat-count prior model from a locus pack (or `Unbounded` for flat catalogs).
#[derive(Debug, Clone, PartialEq)]
pub enum SegmentLengthPrior {
    /// Exact expected normal copy count (`length.kind == "fixed"`).
    Fixed(u32),
    /// Discrete uniform range `[min, max]` inclusive.
    Uniform {
        /// Minimum normal unit count.
        min: u32,
        /// Maximum normal unit count.
        max: u32,
    },
    /// Truncated Gaussian prior over `[min, max]`.
    TruncatedNormal {
        /// Prior mean in units.
        mean: f64,
        /// Prior standard deviation (`> 0`).
        sd: f64,
        /// Lower truncation bound.
        min: u32,
        /// Upper truncation bound.
        max: u32,
    },
    /// Empirical probability mass table `(unit_count, probability)`.
    Empirical {
        /// Sorted `(count, prob)` entries.
        pmf: Vec<(u32, f64)>,
        /// Population mass the pmf cut away, when the pack records it.
        masses: Option<crate::catalog::BandMasses>,
    },
    /// Uninformative / flat repeat length prior (TRGT, `ExpansionHunter`, BED).
    Unbounded,
}

impl SegmentLengthPrior {
    /// Default unit count when no read evidence pins the segment (midpoint, mean or mode).
    #[must_use]
    pub fn default_units(&self) -> u32 {
        match self {
            Self::Fixed(n) => *n,
            Self::Uniform { min, max } => u32::midpoint(*min, *max),
            Self::TruncatedNormal { mean, min, max, .. } => {
                f64_to_u32_clamped(*mean).clamp(*min, *max)
            }
            Self::Empirical { pmf, .. } => pmf
                .iter()
                .max_by(|a, b| a.1.total_cmp(&b.1))
                .map_or(5, |&(c, _)| c),
            Self::Unbounded => 5,
        }
    }

    /// `(min, max)` units the prior allows (`Unbounded`: `0..=u32::MAX`).
    #[must_use]
    pub fn bounds(&self) -> (u32, u32) {
        match self {
            Self::Fixed(n) => (*n, *n),
            Self::Uniform { min, max } | Self::TruncatedNormal { min, max, .. } => (*min, *max),
            Self::Empirical { pmf, .. } => {
                let units = || pmf.iter().map(|e| e.0);
                units().min().zip(units().max()).unwrap_or((0, u32::MAX))
            }
            Self::Unbounded => (0, u32::MAX),
        }
    }

    /// Soft tie-breaking log-penalty for segment boundary disambiguation without clamping expansions.
    #[must_use]
    pub fn soft_boundary_ln_bias(&self, observed_units: u32) -> f64 {
        match *self {
            Self::Fixed(target) => -0.05 * u32_to_f64(observed_units.abs_diff(target)),
            Self::Uniform { min, max } if min == max => {
                -0.05 * u32_to_f64(observed_units.abs_diff(min))
            }
            _ => 0.0,
        }
    }
}

/// Compiled grammar segment in pack orientation supporting all 5 `tralala-locus-pack/1` kinds.
#[derive(Debug, Clone, PartialEq)]
pub enum CompiledSegment {
    /// Markov-chained variable-length repeat segment with `epsilon`-floored transitions.
    Repeat {
        /// Segment identifier.
        id: String,
        /// Active unit dictionary `Sigma` for this segment.
        units: Vec<UnitDef>,
        /// `epsilon`-floored start log-probabilities (`len == units.len()`).
        start_ln: Vec<f64>,
        /// Sparse outgoing non-zero transitions `(target_unit_idx, ln_prob)` per source unit.
        trans_ln_sparse: Vec<Vec<(u16, f64)>>,
        /// Floor log-probability `ln(epsilon / |Sigma|)` for unlisted transitions.
        trans_floor_ln: f64,
        /// Permitted terminal unit indices (`0..units.len()`).
        end_states: Vec<u16>,
        /// Length prior metadata.
        length_prior: SegmentLengthPrior,
    },
    /// Fixed literal DNA sequence (`counted_units > 0` when counted in `SCA17_TBP` / `CJD_PRNP`).
    Fixed {
        /// Segment identifier.
        id: String,
        /// Uppercase DNA sequence in pack orientation (may be empty `""`).
        seq: Vec<u8>,
        /// Number of clinical repeat units contributed when counted (`0` if uncounted or empty).
        counted_units: u32,
    },
    /// Weighted discrete sequence choice (`(pack_seq, ln_weight)`).
    Choice {
        /// Segment identifier.
        id: String,
        /// Non-empty `(seq, ln_prob)` alternatives.
        options: Vec<(Vec<u8>, f64)>,
    },
    /// Fixed linear array of unit symbols (`counted = true`, supports `duplicate` splicing).
    Array {
        /// Segment identifier.
        id: String,
        /// Ordered sequence of indices into `units`.
        unit_indices: Vec<u16>,
        /// Deduplicated unit dictionary for this array segment.
        units: Vec<UnitDef>,
    },
    /// Verbatim reference-genome gap (`[start0, end)` on `+` strand; NEVER reverse-complemented).
    ReferenceGap {
        /// Segment identifier.
        id: String,
        /// 0-based inclusive start coordinate on reference `+` strand.
        start0: u64,
        /// 0-based exclusive end coordinate on reference `+` strand.
        end: u64,
        /// Resolved uppercase `+`-strand reference DNA (populated when FASTA is supplied).
        resolved_seq: Vec<u8>,
    },
}

impl CompiledSegment {
    /// Returns the segment identifier.
    #[must_use]
    pub fn id(&self) -> &str {
        match self {
            Self::Repeat { id, .. }
            | Self::Fixed { id, .. }
            | Self::Choice { id, .. }
            | Self::Array { id, .. }
            | Self::ReferenceGap { id, .. } => id,
        }
    }
}

/// Id of a locus's first branch, the class a pack describes in its top-level segments.
pub const DEFAULT_BRANCH_ID: &str = "default";

/// Structural allele-class hypothesis branch on a locus.
#[derive(Debug, Clone, PartialEq)]
pub struct ClassBranch {
    /// Branch identifier (`"default"` for branch 0, or `AlleleClass.id` / `"spacer_lost"`).
    pub id: String,
    /// Optional clinical label (`"benign"`, `"pathogenic"`, `"uncertain"`, `"risk"`).
    pub label: Option<String>,
    /// Normalized log-prior `ln P(branch)` with `1e-4` floor before normalization.
    pub ln_prior: f64,
    /// Ordered pack-space grammar segments.
    pub segments: Vec<CompiledSegment>,
    /// Mask of segments (`len == segments.len()`) whose unit counts sum into clinical `REPCN`.
    pub counted_mask: Vec<bool>,
    /// Additional `AlleleClass` IDs merged into this branch during topology deduplication.
    pub merged_ids: Vec<String>,
    /// A `"weight": 0` class: no prior mass, entertained only when reads show it (ws-17).
    pub opt_in: bool,
}

impl ClassBranch {
    /// Sum of the hard minima (uniform / truncated-normal `min`) of counted variable repeats.
    #[must_use]
    pub fn counted_repeat_min_units(&self) -> u32 {
        self.segments
            .iter()
            .zip(&self.counted_mask)
            .filter(|&(_, &counted)| counted)
            .map(|(seg, _)| match seg {
                CompiledSegment::Repeat {
                    length_prior:
                        SegmentLengthPrior::Uniform { min, .. }
                        | SegmentLengthPrior::TruncatedNormal { min, .. },
                    ..
                } => *min,
                _ => 0,
            })
            .fold(0, u32::saturating_add)
    }

    /// Most clinical units the branch's length priors allow (counted repeats at their maxima,
    /// counted fixed and array units).
    #[must_use]
    pub fn count_ceiling(&self) -> u32 {
        (self.segments.iter().zip(&self.counted_mask))
            .filter(|s| *s.1)
            .map(|(s, _)| match s {
                CompiledSegment::Repeat { length_prior, .. } => length_prior.bounds().1,
                CompiledSegment::Fixed { counted_units, .. } => *counted_units,
                CompiledSegment::Array { unit_indices, .. } => {
                    u32::try_from(unit_indices.len()).unwrap_or(u32::MAX)
                }
                _ => 0,
            })
            .fold(0, u32::saturating_add)
    }

    /// Fewest clinical units the branch holds: its counted fixed units (a fixed-length repeat
    /// only beside a variable one) plus [`Self::counted_repeat_min_units`].
    #[must_use]
    pub fn count_floor(&self) -> u32 {
        let counted = || {
            self.segments
                .iter()
                .zip(&self.counted_mask)
                .filter(|s| *s.1)
        };
        let variable = counted().any(|(s, _)| {
            matches!(s, CompiledSegment::Repeat { length_prior, .. }
                if !matches!(length_prior, SegmentLengthPrior::Fixed(_)))
        });
        let fixed = counted()
            .map(|(s, _)| match s {
                CompiledSegment::Repeat {
                    length_prior: SegmentLengthPrior::Fixed(n),
                    ..
                } if variable => *n,
                CompiledSegment::Fixed { counted_units, .. } => *counted_units,
                CompiledSegment::Array { unit_indices, .. } => {
                    u32::try_from(unit_indices.len()).unwrap_or(u32::MAX)
                }
                _ => 0,
            })
            .fold(0, u32::saturating_add);
        fixed.saturating_add(self.counted_repeat_min_units())
    }
}

/// Single sequential 1-based edit inside an `IntraUnitVariant`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct UnitEdit {
    /// 1-based start offset in the current unit sequence (`idx0 = start_1based - 1`).
    pub start_1based: u32,
    /// Number of bases deleted starting at `start_1based`.
    pub del_len: u32,
    /// Uppercase `ACGT` bases inserted at `start_1based`.
    pub ins: Vec<u8>,
}

/// Origin category of a pack variant.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum VariantKind {
    /// Curated clinical/literature variant.
    Real,
    /// Synthetic control/benchmark variant.
    Synthetic,
}

/// Clinical pathogenicity classification for variants and `variant_rules`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ClinicalClass {
    /// Pathogenic.
    Pathogenic,
    /// Likely pathogenic.
    LikelyPathogenic,
    /// Uncertain significance.
    Uncertain,
    /// Likely benign.
    LikelyBenign,
    /// Benign.
    Benign,
}

impl ClinicalClass {
    /// Returns `true` if `Pathogenic` or `LikelyPathogenic`.
    #[must_use]
    pub const fn is_pathogenic(self) -> bool {
        matches!(self, Self::Pathogenic | Self::LikelyPathogenic)
    }
}

/// Registered intra-unit micro-indel or substitution variant (e.g. `ADTKD_MUC1` `dupC`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct IntraUnitVariant {
    /// Variant name (e.g. `"dupC"`).
    pub id: String,
    /// Target segment ID.
    pub segment: String,
    /// Permitted wild-type unit symbols.
    pub allowed_units: Vec<String>,
    /// Optional 1-based unit positions where the variant may occur.
    pub allowed_indices: Option<Vec<u32>>,
    /// Ordered intra-unit edits.
    pub edits: Vec<UnitEdit>,
    /// Net length delta in bp (`sum(|ins| - del_len)`).
    pub net_len: i32,
    /// Real vs synthetic tag.
    pub kind: VariantKind,
    /// Explicit clinical class, if annotated directly on the variant.
    pub clinical_class: Option<ClinicalClass>,
    /// Strict unit-targeting flag from pack schema.
    pub strict: bool,
    /// `true` when `net_len.rem_euclid(3) != 0` and not a synthetic benign control.
    pub is_frameshift: bool,
}

impl IntraUnitVariant {
    /// Applies `self.edits` sequentially in order to `unit_seq` (in pack orientation).
    pub fn apply_to_unit(&self, unit_seq: &[u8]) -> Result<Vec<u8>, CoreError> {
        let mut cur = unit_seq.to_vec();
        for edit in &self.edits {
            if edit.start_1based == 0 {
                return Err(CoreError::InvalidCatalog(format!(
                    "variant '{}' has 0-based edit start",
                    self.id
                )));
            }
            let idx = (edit.start_1based - 1) as usize;
            let end = idx.saturating_add(edit.del_len as usize);
            if end > cur.len() {
                return Err(CoreError::InvalidCatalog(format!(
                    "variant '{}' edit [{}..{}) exceeds unit length {}",
                    self.id,
                    idx,
                    end,
                    cur.len()
                )));
            }
            cur.splice(idx..end, edit.ins.iter().copied());
        }
        Ok(cur)
    }
}

/// Rule classifying net-length-shifted variants on a segment (e.g. `net_len.rem_euclid(3) == 1`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct VariantRule {
    /// Rule identifier.
    pub id: String,
    /// Target segment ID.
    pub segment: String,
    /// Optional `net_len.rem_euclid(3)` match requirement (`0`, `1`, or `2`).
    pub net_len_mod3: Option<u8>,
    /// Optional 1-based unit index restriction.
    pub allowed_indices: Option<Vec<u32>>,
    /// Assigned clinical class when matched.
    pub clinical_class: ClinicalClass,
}

impl VariantRule {
    /// Checks whether a variant on `(segment_id, unit_index_1based)` with `net_len` matches.
    #[must_use]
    pub fn matches(&self, segment_id: &str, unit_index_1based: u32, net_len: i32) -> bool {
        if self.segment != segment_id {
            return false;
        }
        if let Some(rem) = self.net_len_mod3 {
            let actual = u8::try_from(net_len.rem_euclid(3)).unwrap_or(0);
            if actual != rem {
                return false;
            }
        }
        if let Some(indices) = &self.allowed_indices
            && !indices.contains(&unit_index_1based)
        {
            return false;
        }
        true
    }
}

/// Lazily compiled `ShortRepeatMutIndex` cache preserving `Clone` and `PartialEq`.
#[derive(Default)]
pub(crate) struct CachedRepeatMutIndex(
    pub(crate) std::sync::OnceLock<Option<crate::repeat_mut::ShortRepeatMutIndex>>,
);

impl std::fmt::Debug for CachedRepeatMutIndex {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_tuple("CachedRepeatMutIndex")
            .field(&self.0.get().is_some())
            .finish()
    }
}

impl Clone for CachedRepeatMutIndex {
    fn clone(&self) -> Self {
        Self::default()
    }
}

impl PartialEq for CachedRepeatMutIndex {
    fn eq(&self, _other: &Self) -> bool {
        true
    }
}

/// Extracts and normalizes a `+`-strand `[start0, end)` reference gap slice.
pub(crate) fn slice_reference_gap(
    id: &str,
    start0: u64,
    end: u64,
    chrom_seq: &[u8],
) -> Result<Vec<u8>, CoreError> {
    let s = usize::try_from(start0)
        .map_err(|_| CoreError::InvalidCatalog(format!("gap '{id}' start0 overflow")))?;
    let e = usize::try_from(end)
        .map_err(|_| CoreError::InvalidCatalog(format!("gap '{id}' end overflow")))?;
    let slice = chrom_seq.get(s..e).ok_or_else(|| {
        CoreError::InvalidCatalog(format!(
            "reference gap '{id}' [{s}, {e}) out of bounds (len {})",
            chrom_seq.len()
        ))
    })?;
    Ok(slice.iter().copied().map(normalize_base).collect())
}

/// Canonical compiled specification for a tandem repeat or VNTR locus.
#[derive(Debug, Clone, PartialEq)]
pub struct LocusSpec {
    /// Locus identifier (e.g. `"HD_HTT"`, `"ADTKD_MUC1"`).
    pub id: String,
    /// Contig name on the target genome build.
    pub chrom: String,
    /// 0-based inclusive start coordinate in **unpatched** reference coordinates.
    pub start0: u64,
    /// 0-based exclusive end coordinate in **unpatched** reference coordinates.
    pub end: u64,
    /// Ploidy chromosome class (`Autosome`, `X`, `Y`, `Mt`).
    pub chrom_class: ChromClass,
    /// Reference flank length in bp to extract on each side.
    pub flank_bp: u64,
    /// `true` when pack space is reverse-complemented relative to the `+` reference strand.
    pub orientation_flip: bool,
    /// Build patches for truncated reference assemblies (`DBQD2_XYLT1`).
    pub patches: Vec<BuildPatch>,
    /// Paralogous / off-target intervals for IRR harvesting.
    pub paralogs: Vec<GenomicInterval>,
    /// Paralog / pseudogene decoy sequences whose canonical `k`-mers are masked out (`CELP`).
    pub decoy_sequences: Vec<Vec<u8>>,
    /// Deduplicated unit sequences oriented to the **reference `+` strand** (`Opus M7`).
    pub motifs_ref_oriented: Vec<Vec<u8>>,
    /// Length in bp of the primary repeat unit.
    pub primary_motif_len: u32,
    /// Deduplicated `canonical_motif` representatives across all repeat units.
    pub canonical_motifs: Vec<Vec<u8>>,
    /// TRGT-compatible structure summary string (e.g. `"(CAG)nCAACAGCCGCCA(CCG)n"`).
    pub struc_summary: String,
    /// Compiled structural branches (`branches[0]` is `"default"`).
    pub branches: Vec<ClassBranch>,
    /// Registered intra-unit variants.
    pub variants: Vec<IntraUnitVariant>,
    /// Frame/position pathogenicity rules.
    pub variant_rules: Vec<VariantRule>,
    /// Lazily compiled repeat-mutation index cache.
    pub(crate) repeat_mut_cache: CachedRepeatMutIndex,
    /// Pack gene symbol; `Some` exactly for pack-compiled loci (clinical fields, #7 override).
    pub pack_gene: Option<String>,
    /// Pack bands, class labels and zygosity rule; `None` for catalog lines (design §4.9).
    pub clinical: Option<crate::clinical::ClinicalSpec>,
}

impl LocusSpec {
    /// Unpatched reference span `end - start0` in base pairs (`Opus I7`).
    #[must_use]
    pub const fn ref_len_bp(&self) -> u64 {
        self.end.saturating_sub(self.start0)
    }

    /// Expected locus copy number `P` (`0..=3`) for sample `sex`.
    #[must_use]
    pub const fn ploidy_for_sex(&self, sex: Karyotype) -> usize {
        self.chrom_class.ploidy_for_sex(sex)
    }

    /// Returns the lazily compiled `ShortRepeatMutIndex` (`catalog` + bounded `novel` tier) for this locus.
    #[must_use]
    pub fn repeat_mut_index(&self) -> Option<&crate::repeat_mut::ShortRepeatMutIndex> {
        self.repeat_mut_cache
            .0
            .get_or_init(|| crate::repeat_mut::ShortRepeatMutIndex::compile(self))
            .as_ref()
    }

    /// Returns `true` when this locus defines intra-repeat `variant_rules` or frameshift `variants`.
    #[must_use]
    pub fn has_repeat_mut_rules(&self) -> bool {
        self.variant_rules
            .iter()
            .any(|r| r.clinical_class.is_pathogenic())
            || self.variants.iter().any(|v| v.is_frameshift)
    }

    /// Evaluates whether an edit with `net_len` on `(segment_id, unit_index_1based)` matches a pathogenic `VariantRule`.
    #[must_use]
    pub fn matches_pathogenic_rule(
        &self,
        segment_id: &str,
        unit_index_1based: u32,
        net_len: i32,
    ) -> bool {
        self.variant_rules
            .iter()
            .filter(|r| r.matches(segment_id, unit_index_1based, net_len))
            .any(|r| r.clinical_class.is_pathogenic())
    }

    /// Evaluates whether `var` at `unit_index_1based` is pathogenic or likely pathogenic.
    #[must_use]
    pub fn is_pathogenic_variant(&self, var: &IntraUnitVariant, unit_index_1based: u32) -> bool {
        if let Some(cls) = var.clinical_class {
            return cls.is_pathogenic();
        }
        self.variant_rules
            .iter()
            .filter(|r| r.matches(&var.segment, unit_index_1based, var.net_len))
            .any(|r| r.clinical_class.is_pathogenic())
    }

    /// Pool label ([`crate::degenerate::degenerate_family`]) of each repeat segment whose units
    /// form a degenerate family, with the canonical motifs of those units. `HTT`'s `CAG` and
    /// `CCG` are two segments, so it has none.
    #[must_use]
    pub fn degenerate_families(&self) -> BTreeMap<Vec<u8>, BTreeSet<Vec<u8>>> {
        let mut out: BTreeMap<Vec<u8>, BTreeSet<Vec<u8>>> = BTreeMap::new();
        for seg in self.branches.iter().flat_map(|b| &b.segments) {
            if let CompiledSegment::Repeat { units, .. } = seg {
                let seqs: Vec<Vec<u8>> = units.iter().map(|u| u.seq.clone()).collect();
                if let Some(label) = crate::degenerate::degenerate_family(&seqs) {
                    let members = seqs.iter().map(|u| canonical_motif(u));
                    out.entry(label).or_default().extend(members);
                }
            }
        }
        out
    }

    /// Resolves `ReferenceGap` segments from a 0-based `+`-strand chromosome FASTA slice.
    ///
    /// Never reverse-complements the extracted slice even when `self.orientation_flip == true`.
    pub fn resolve_reference_gaps(&mut self, chrom_seq: &[u8]) -> Result<(), CoreError> {
        for branch in &mut self.branches {
            for seg in &mut branch.segments {
                if let CompiledSegment::ReferenceGap {
                    id,
                    start0,
                    end,
                    resolved_seq,
                } = seg
                {
                    *resolved_seq = slice_reference_gap(id, *start0, *end, chrom_seq)?;
                }
            }
        }
        self.repeat_mut_cache = CachedRepeatMutIndex::default();
        Ok(())
    }
}
