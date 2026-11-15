//! Finite-state repeat slice decomposition, VNTR frameshift calling, and haplotype consensus.

mod base_dp;
mod base_dp_graph;
pub mod consensus;
pub mod decomposer;
pub mod frameshift;
mod frameshift_index;
mod motif_switch;
pub mod unit_viterbi;
mod unit_viterbi_ext;
mod variant_scan;

pub use consensus::{ConsensusAllele, ConsensusRead, build_motif_guided_consensus};
pub(crate) use decomposer::decompose_slice_with_spans;
pub use decomposer::{
    DecompScratch, decompose_slice, decompose_slice_for_branch, decompose_slice_pruned,
    decompose_slice_with_branches,
};
pub use frameshift::{FrameshiftCall, FrameshiftConfig, FrameshiftFragment, FrameshiftIndex};
pub(crate) use variant_scan::UnitSpanRecord;

use crate::seq::{base_to_2bit, normalize_base, revcomp_bytes};

/// Intra-unit variant detected on a decomposed repeat unit.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DetectedVariant {
    /// Registered `IntraUnitVariant::id` (e.g. `"dupC"`).
    pub variant_id: String,
    /// Target segment ID.
    pub segment_id: String,
    /// 1-based unit position within the segment.
    pub unit_index_1based: u32,
    /// Wild-type unit symbol prior to applying the variant edits.
    pub wild_type_symbol: String,
    /// Net length delta in bp (`+1` for `dupC`).
    pub net_len: i32,
    /// Whether this variant is classified as pathogenic / likely pathogenic.
    pub is_pathogenic: bool,
}

/// Complete decomposition output for a repeat slice against a `LocusSpec`.
#[derive(Debug, Clone, PartialEq)]
pub struct DecompositionResult {
    /// Winning branch index in `LocusSpec::branches` (`usize::MAX` for dynamic motif switch).
    pub branch_idx: usize,
    /// Winning branch ID (`"default"`, allele-class ID, or `"novel:<MOTIF>"`).
    pub branch_id: String,
    /// Clinical repeat copy count (`sum` over `ClassBranch::counted_mask`, including counted `Fixed`).
    pub repcn: u32,
    /// Total repeat-slice length in base pairs (`repeat_slice.len()`).
    pub allele_bp: u32,
    /// Per-segment unit counts (`len == branch.segments.len()`).
    pub segment_counts: Vec<u32>,
    /// Per-motif unit counts (`len == locus.motifs_ref_oriented.len()`).
    pub motif_counts: Vec<u32>,
    /// Ordered sequence of global motif indices (`0..motifs_ref_oriented.len()`) across units.
    pub unit_chain: Vec<u16>,
    /// Sequence purity in `[0.0, 1.0]` (`1.0 - edit_cost / max(1, slice_len)`).
    pub purity: f64,
    /// Sequence log-likelihood `ln P(slice | branch)` along the optimal path.
    pub ln_likelihood: f64,
    /// Intra-unit variants matched on individual decomposed units.
    pub detected_variants: Vec<DetectedVariant>,
}

/// Orients a `+`-strand reference repeat slice into pack space, reusing `buf` when `flip == true`.
pub fn orient_slice_to_pack<'a>(
    slice_ref_plus: &'a [u8],
    flip: bool,
    buf: &'a mut Vec<u8>,
) -> &'a [u8] {
    if !flip {
        let all_upper_acgt = slice_ref_plus
            .iter()
            .all(|&b| matches!(b, b'A' | b'C' | b'G' | b'T'));
        if all_upper_acgt {
            return slice_ref_plus;
        }
        buf.clear();
        buf.reserve(slice_ref_plus.len());
        for &b in slice_ref_plus {
            buf.push(if base_to_2bit(b).is_some() {
                normalize_base(b)
            } else {
                b'A'
            });
        }
        return buf.as_slice();
    }
    buf.clear();
    buf.reserve(slice_ref_plus.len());
    for &b in slice_ref_plus.iter().rev() {
        let norm = if base_to_2bit(b).is_some() {
            normalize_base(b)
        } else {
            b'T'
        };
        let comp = match norm {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        };
        buf.push(comp);
    }
    buf.as_slice()
}

/// Reassembles pack-space `(segment_seq, is_reference_gap)` slices back to the `+` reference strand.
///
/// When `flip == true`, segment order reverses and every non-`ReferenceGap` segment is
/// reverse-complemented, while `ReferenceGap` slices remain on the `+` reference strand.
#[must_use]
pub fn assemble_pack_segments_to_ref_plus(
    segments_pack: &[(Vec<u8>, bool)],
    flip: bool,
) -> Vec<u8> {
    let total_len: usize = segments_pack.iter().map(|(s, _)| s.len()).sum();
    let mut out = Vec::with_capacity(total_len);
    if flip {
        for (seq, is_ref_gap) in segments_pack.iter().rev() {
            if *is_ref_gap {
                out.extend_from_slice(seq);
            } else {
                out.extend_from_slice(&revcomp_bytes(seq));
            }
        }
    } else {
        for (seq, _) in segments_pack {
            out.extend_from_slice(seq);
        }
    }
    out
}

/// Bundled pack-space repeat slice, optional base qualities, and optional pruning floor.
#[derive(Debug, Clone, Copy)]
pub(crate) struct PackSliceView<'a> {
    pub(crate) seq: &'a [u8],
    pub(crate) quals: Option<&'a [u8]>,
    pub(crate) min_ln_likelihood: f64,
}

/// Precomputed `(ln_match, ln_mismatch)` emission log-probabilities for Phred `q` in `0..=93`.
#[inline]
pub(crate) fn qual_emission_ln(q: u8) -> (f64, f64) {
    /// Static 94-entry lookup table initialized once on first call.
    static LUT: std::sync::OnceLock<[(f64, f64); 94]> = std::sync::OnceLock::new();
    let table = LUT.get_or_init(|| {
        let mut arr = [(0.0_f64, 0.0_f64); 94];
        let mut qi = 0_usize;
        while qi < 94 {
            #[expect(clippy::cast_precision_loss, reason = "qi is bounded in 0..94")]
            let q_f64 = qi as f64;
            let eps = 10.0_f64.powf(-q_f64 / 10.0).clamp(1e-4, 0.25);
            arr[qi] = ((1.0 - eps).ln(), (eps / 3.0).ln());
            qi += 1;
        }
        arr
    });
    table[usize::from(q.min(93))]
}
