//! Canonical 2-bit 12-mer index across VNTR/STR `UnitDef` repertoires and unit dimers.

use crate::catalog::{ClassBranch, CompiledSegment, LocusSpec};
use crate::num::{u32_to_f64, usize_to_f64};
use crate::seq::{
    base_to_2bit, canonical_motif, for_each_canonical_kmer, normalize_base, revcomp_bytes,
};

const UNIT_KMER_K: usize = 12;
const MAX_SHORT_TUPLE_EXPANSIONS: usize = 2_048;
const NOVEL_SWITCH_CANDIDATES: &[&[u8]] =
    &[b"AAGGG", b"ACAGG", b"AAAGG", b"AAAAG", b"TTTCA", b"CCCTCT"];

/// Sorted deduplicated set of canonical 2-bit 12-mers (`24` bits in `u32`) for a locus or branch.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(crate) struct UnitKmers {
    kmers: Vec<u32>,
}

fn collect_seq_12mers(seq: &[u8], out: &mut Vec<u32>) {
    for_each_canonical_kmer(seq, UNIT_KMER_K, |_, kmer64, _| {
        if let Ok(k32) = u32::try_from(kmer64) {
            out.push(k32);
        }
    });
}

fn expand_short_unit_tuples(units: &[Vec<u8>], target_bp: usize, out_kmers: &mut Vec<u32>) {
    let mut frontier: Vec<Vec<u8>> = units.to_vec();
    let mut expansions = frontier.len();

    while let Some(cur) = frontier.pop() {
        if cur.len() >= UNIT_KMER_K {
            collect_seq_12mers(&cur, out_kmers);
        }
        if cur.len() >= target_bp {
            continue;
        }
        for u in units {
            if expansions >= MAX_SHORT_TUPLE_EXPANSIONS {
                return;
            }
            let mut next = Vec::with_capacity(cur.len() + u.len());
            next.extend_from_slice(&cur);
            next.extend_from_slice(u);
            frontier.push(next);
            expansions += 1;
        }
    }
}

fn deduplicate_normalized_units(raw_units: &[&[u8]]) -> Vec<Vec<u8>> {
    let mut unique: Vec<Vec<u8>> = Vec::new();
    for &u in raw_units {
        if u.is_empty() {
            continue;
        }
        let norm: Vec<u8> = u.iter().copied().map(normalize_base).collect();
        if !unique.contains(&norm) {
            unique.push(norm);
        }
    }
    unique
}

impl UnitKmers {
    /// Builds a sorted canonical 12-mer index from raw `UnitDef` sequences and all 2-unit dimers.
    #[must_use]
    pub(crate) fn from_unit_sequences(raw_units: &[&[u8]]) -> Self {
        let unique = deduplicate_normalized_units(raw_units);
        if unique.is_empty() {
            return Self::default();
        }

        let mut kmers = Vec::new();
        for u in &unique {
            let reps = (2 * UNIT_KMER_K).div_ceil(u.len()).max(2);
            collect_seq_12mers(&u.repeat(reps), &mut kmers);
        }

        for (i, ui) in unique.iter().enumerate() {
            let ri = UNIT_KMER_K.div_ceil(ui.len()).max(1);
            let left = ui.repeat(ri);
            for (j, uj) in unique.iter().enumerate() {
                if i == j {
                    continue;
                }
                let rj = UNIT_KMER_K.div_ceil(uj.len()).max(1);
                let mut dimer = Vec::with_capacity(left.len() + uj.len() * rj);
                dimer.extend_from_slice(&left);
                dimer.extend_from_slice(&uj.repeat(rj));
                collect_seq_12mers(&dimer, &mut kmers);
            }
        }

        let min_len = unique.iter().map(Vec::len).min().unwrap_or(UNIT_KMER_K);
        let max_len = unique.iter().map(Vec::len).max().unwrap_or(UNIT_KMER_K);
        if min_len < UNIT_KMER_K && (2..=8).contains(&unique.len()) && max_len <= UNIT_KMER_K {
            expand_short_unit_tuples(&unique, UNIT_KMER_K + max_len - 1, &mut kmers);
        }

        kmers.sort_unstable();
        kmers.dedup();
        Self { kmers }
    }

    /// Builds a `UnitKmers` table across all `ClassBranch` segments of `locus`.
    #[must_use]
    pub(crate) fn from_locus(locus: &LocusSpec) -> Self {
        let mut refs: Vec<&[u8]> = Vec::new();
        for branch in &locus.branches {
            for seg in &branch.segments {
                match seg {
                    CompiledSegment::Repeat { units, .. }
                    | CompiledSegment::Array { units, .. } => {
                        for u in units {
                            refs.push(u.seq.as_slice());
                        }
                    }
                    _ => {}
                }
            }
        }
        if refs.is_empty() {
            for m in &locus.motifs_ref_oriented {
                refs.push(m.as_slice());
            }
        }
        Self::from_unit_sequences(&refs)
    }

    /// Builds a `UnitKmers` table for a single `ClassBranch` (with `fallback_motifs` when empty).
    #[must_use]
    pub(crate) fn from_branch(branch: &ClassBranch, fallback_motifs: &[Vec<u8>]) -> Self {
        let mut refs: Vec<&[u8]> = Vec::new();
        for seg in &branch.segments {
            match seg {
                CompiledSegment::Repeat { units, .. } | CompiledSegment::Array { units, .. } => {
                    for u in units {
                        refs.push(u.seq.as_slice());
                    }
                }
                _ => {}
            }
        }
        if refs.is_empty() {
            for m in fallback_motifs {
                refs.push(m.as_slice());
            }
        }
        Self::from_unit_sequences(&refs)
    }

    /// Returns `true` if the index contains no 12-mers.
    #[inline]
    #[must_use]
    pub(crate) fn is_empty(&self) -> bool {
        self.kmers.is_empty()
    }

    /// Computes the fraction `[0.0, 1.0]` of unambiguous `ACGT` bases in `seq` covered by matching 12-mers.
    #[must_use]
    pub(crate) fn base_coverage(&self, seq: &[u8]) -> f64 {
        if self.kmers.is_empty() || seq.len() < UNIT_KMER_K {
            return 0.0;
        }
        let valid_bases = seq.iter().filter(|&&b| base_to_2bit(b).is_some()).count();
        if valid_bases < UNIT_KMER_K {
            return 0.0;
        }
        let mut covered_until = 0_usize;
        let mut covered_bases = 0_usize;
        for_each_canonical_kmer(seq, UNIT_KMER_K, |pos, kmer64, _| {
            if let Ok(k32) = u32::try_from(kmer64)
                && self.kmers.binary_search(&k32).is_ok()
            {
                let start = pos.max(covered_until);
                let end = pos + UNIT_KMER_K;
                if end > start {
                    covered_bases += end - start;
                    covered_until = end;
                }
            }
        });
        usize_to_f64(covered_bases) / usize_to_f64(valid_bases)
    }

    /// Returns `true` when tiling `canon_motif` achieves `>= 0.70` 12-mer base coverage on this repertoire.
    #[must_use]
    pub(crate) fn matches_tiled_motif(&self, canon_motif: &[u8]) -> bool {
        if canon_motif.is_empty() || self.kmers.is_empty() {
            return false;
        }
        let reps = 48_usize.div_ceil(canon_motif.len()).max(3);
        self.base_coverage(&canon_motif.repeat(reps)) >= 0.70
    }
}

/// Returns `true` when `locus` has long (`> 12 bp`) or multi-unit/degenerate repeat definitions.
#[must_use]
pub(crate) fn locus_has_multi_or_long_units(locus: &LocusSpec) -> bool {
    if locus.primary_motif_len > 12 {
        return true;
    }
    let mut first_unit: Option<&[u8]> = None;
    for branch in &locus.branches {
        for seg in &branch.segments {
            if let CompiledSegment::Repeat { units, .. } | CompiledSegment::Array { units, .. } =
                seg
            {
                for u in units {
                    if u.seq.len() > 12 {
                        return true;
                    }
                    match first_unit {
                        None => first_unit = Some(u.seq.as_slice()),
                        Some(prev) if prev != u.seq.as_slice() => return true,
                        Some(_) => {}
                    }
                }
            }
        }
    }
    false
}

/// Returns `true` if `motif` (or its reverse complement), in some cyclic rotation, tiles `unit` exactly.
#[must_use]
pub(crate) fn is_exact_periodic_subrepeat(motif: &[u8], unit: &[u8]) -> bool {
    let p = motif.len();
    if p == 0 || unit.len() < p || !unit.len().is_multiple_of(p) {
        return false;
    }
    let rc = revcomp_bytes(motif);
    for cand in [motif, rc.as_slice()] {
        for phase in 0..p {
            let ok = unit
                .iter()
                .enumerate()
                .all(|(i, &b)| normalize_base(b) == normalize_base(cand[(i + phase) % p]));
            if ok {
                return true;
            }
        }
    }
    false
}

fn single_motif_purity(seq: &[u8], motif: &[u8]) -> f64 {
    let p = motif.len();
    if p == 0 || seq.len() < p * 2 {
        return 0.0;
    }
    let valid_cnt = seq
        .iter()
        .filter(|&&b| matches!(normalize_base(b), b'A' | b'C' | b'G' | b'T'))
        .count();
    if valid_cnt < 24 {
        return 0.0;
    }
    let rc = revcomp_bytes(motif);
    let mut best_matches = 0_u32;
    for cand in [motif, rc.as_slice()] {
        for phase in 0..p {
            let mut m = 0_u32;
            for (i, &b) in seq.iter().enumerate() {
                if normalize_base(b) == cand[(i + phase) % p] {
                    m += 1;
                }
            }
            best_matches = best_matches.max(m);
        }
    }
    #[expect(clippy::cast_possible_truncation, reason = "valid_cnt <= seq.len()")]
    let denom = u32_to_f64(valid_cnt as u32);
    u32_to_f64(best_matches) / denom
}

/// Evaluates `IRR` purity using an optional precomputed `UnitKmers` table for multi/degenerate VNTRs.
#[must_use]
pub(crate) fn best_irr_motif_purity_with_kmers(
    seq: &[u8],
    locus: &LocusSpec,
    unit_kmers: Option<&UnitKmers>,
) -> Option<(Vec<u8>, f64)> {
    if seq.len() < 30 {
        return None;
    }
    let mut best: Option<(Vec<u8>, f64)> = None;
    for cm in &locus.canonical_motifs {
        let pur = single_motif_purity(seq, cm);
        if pur >= 0.75 && best.as_ref().is_none_or(|(_, bp)| pur > *bp) {
            best = Some((cm.clone(), pur));
        }
    }
    for &sw in NOVEL_SWITCH_CANDIDATES {
        let pur = single_motif_purity(seq, sw);
        if pur >= 0.85 && best.as_ref().is_none_or(|(_, bp)| pur > *bp + 0.05) {
            best = Some((canonical_motif(sw), pur));
        }
    }
    if best.as_ref().is_none_or(|(_, bp)| *bp < 0.88)
        && let Some(cm0) = locus.canonical_motifs.first()
        && let Some(uk) = unit_kmers
        && !uk.is_empty()
    {
        let cov = uk.base_coverage(seq);
        if cov >= 0.78 && best.as_ref().is_none_or(|(_, bp)| cov > *bp) {
            best = Some((cm0.clone(), cov));
        }
    }
    best
}

/// Evaluates whether `seq` is a pure tandem repeat of a locus canonical motif, switch motif, or multi-unit VNTR.
#[must_use]
pub(crate) fn best_irr_motif_purity(seq: &[u8], locus: &LocusSpec) -> Option<(Vec<u8>, f64)> {
    if locus_has_multi_or_long_units(locus) {
        let uk = UnitKmers::from_locus(locus);
        best_irr_motif_purity_with_kmers(seq, locus, Some(&uk))
    } else {
        best_irr_motif_purity_with_kmers(seq, locus, None)
    }
}
