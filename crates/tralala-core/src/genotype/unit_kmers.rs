//! Canonical 2-bit 12-mer index across VNTR/STR `UnitDef` repertoires and unit dimers.

use crate::catalog::{ClassBranch, CompiledSegment, LocusSpec};
use crate::num::{u32_to_f64, usize_to_f64};
use crate::seq::{
    base_to_2bit, canonical_motif, complement_base, for_each_canonical_kmer, normalize_base,
    revcomp_bytes,
};

const UNIT_KMER_K: usize = 12;
/// Motif periods up to this count residues on the stack in `single_phase_purity` (covers 60 bp MUC1).
const STACK_PERIOD: usize = 64;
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

    // ponytail: depth-first under a 2,048-chain cap. Past it (5 codon units, ~3,900 chains to
    // 15 bp: RUNX2) only the last units' subtrees are whole; they still hold every 4-unit run
    // as a suffix, so in-frame coverage is complete, but some off-frame 5-unit 12-mers are
    // missing. Go breadth-first with a larger cap if a 5+-unit locus undercounts.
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

/// Canonical 2-bit 12-mers of every concatenation of 2..=8 short `units` (all `<= 12` bp, one
/// `< 12`), so a degenerate `(GCN)n` tract's mixed codon runs are covered; empty otherwise.
#[must_use]
pub fn short_unit_tuple_kmers(units: &[Vec<u8>]) -> Vec<u32> {
    let min_len = units.iter().map(Vec::len).min().unwrap_or(UNIT_KMER_K);
    let max_len = units.iter().map(Vec::len).max().unwrap_or(UNIT_KMER_K);
    let mut kmers = Vec::new();
    if min_len < UNIT_KMER_K && (2..=8).contains(&units.len()) && max_len <= UNIT_KMER_K {
        expand_short_unit_tuples(units, UNIT_KMER_K + max_len - 1, &mut kmers);
    }
    kmers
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

        kmers.extend(short_unit_tuple_kmers(&unique));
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

/// Best-phase motif purity of `seq`. Sequences longer than `2 * window` bp are scored per
/// `window`-bp chunk, each with its own best phase, so one indel in a long read (HiFi, a
/// 3.5 kb CCG overflow gap) does not shift every later base out of phase; read-length inputs
/// are unchanged.
fn single_motif_purity(seq: &[u8], motif: &[u8], window: usize) -> f64 {
    if window == 0 || seq.len() <= 2 * window {
        return single_phase_purity(seq, motif);
    }
    let valid = |w: &[u8]| {
        w.iter()
            .filter(|&&b| matches!(normalize_base(b), b'A' | b'C' | b'G' | b'T'))
            .count()
    };
    let (mut hit, mut tot) = (0.0_f64, 0_usize);
    let n_win = seq.len().div_euclid(window);
    for k in 0..n_win {
        let end = if k + 1 == n_win {
            seq.len()
        } else {
            (k + 1) * window
        };
        let w = &seq[k * window..end];
        let v = valid(w);
        hit += single_phase_purity(w, motif) * usize_to_f64(v);
        tot += v;
    }
    if tot == 0 {
        0.0
    } else {
        hit / usize_to_f64(tot)
    }
}

/// The class of every byte after `normalize_base`: `A/C/G/T` -> `0..=3`, anything else -> `4`.
const BASE_CLASS: [u8; 256] = {
    let mut t = [4_u8; 256];
    let mut b = 0_u8;
    loop {
        if let Some(code) = base_to_2bit(b) {
            t[b as usize] = code;
        }
        if b == u8::MAX {
            break;
        }
        b += 1;
    }
    t
};

/// Motif byte class: `A/C/G/T/N` -> `0..=4`, any other byte -> `5` (always 0 in count rows).
const MOTIF_CLASS: [u8; 256] = {
    let mut t = [5_u8; 256];
    t[b'A' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'T' as usize] = 3;
    t[b'N' as usize] = 4;
    t
};

/// Reusable per-period residue counts `[A, C, G, T, N, dummy=0]` and exact purity upper bound.
struct PeriodCounts {
    p: usize,
    valid: u32,
    ub: f64,
    stack: [[u32; 6]; STACK_PERIOD],
    heap: Vec<[u32; 6]>,
}

impl PeriodCounts {
    fn new() -> Self {
        Self {
            p: 0,
            valid: 0,
            ub: 0.0,
            stack: [[0; 6]; STACK_PERIOD],
            heap: Vec::new(),
        }
    }

    fn load(&mut self, seq: &[u8], p: usize) -> bool {
        if p == 0 || seq.len() < p * 2 {
            return false;
        }
        if self.p == p {
            return self.valid >= 24;
        }
        let cnt: &mut [[u32; 6]] = if p <= STACK_PERIOD {
            self.stack[..p].fill([0; 6]);
            &mut self.stack[..p]
        } else {
            self.heap.clear();
            self.heap.resize(p, [0; 6]);
            &mut self.heap
        };
        for chunk in seq.chunks(p) {
            for (slot, &b) in cnt.iter_mut().zip(chunk) {
                slot[usize::from(BASE_CLASS[usize::from(b)])] += 1;
            }
        }
        let n_count: u32 = cnt.iter().map(|c| c[4]).sum();
        let valid = u32::try_from(seq.len()).unwrap_or(u32::MAX) - n_count;
        let max_any: u32 = cnt
            .iter()
            .map(|c| c[0].max(c[1]).max(c[2]).max(c[3]).max(c[4]))
            .sum();
        self.p = p;
        self.valid = valid;
        self.ub = if valid >= 24 {
            u32_to_f64(max_any) / u32_to_f64(valid)
        } else {
            0.0
        };
        valid >= 24
    }

    fn counts(&self) -> &[[u32; 6]] {
        if self.p <= STACK_PERIOD {
            &self.stack[..self.p]
        } else {
            &self.heap[..self.p]
        }
    }

    fn score_motif(&self, motif: &[u8]) -> f64 {
        let p = motif.len();
        let cnt = self.counts();
        let (mut cls_stack, mut cls_heap) = ([5_u8; STACK_PERIOD * 2], Vec::new());
        let cls: &mut [u8] = if p <= STACK_PERIOD {
            &mut cls_stack[..p * 2]
        } else {
            cls_heap.resize(p * 2, 5);
            &mut cls_heap
        };
        let mut best = 0_u32;
        for is_rev in [false, true] {
            for (j, slot) in cls[..p].iter_mut().enumerate() {
                let b = if is_rev {
                    complement_base(motif[p - 1 - j])
                } else {
                    motif[j]
                };
                *slot = MOTIF_CLASS[usize::from(b)];
            }
            cls.copy_within(0..p, p);
            for phase in 0..p {
                let mut m = 0_u32;
                for (row, &c) in cnt.iter().zip(&cls[phase..phase + p]) {
                    m += row[usize::from(c)];
                }
                best = best.max(m);
            }
        }
        u32_to_f64(best) / u32_to_f64(self.valid)
    }
}

fn single_phase_purity(seq: &[u8], motif: &[u8]) -> f64 {
    let mut pc = PeriodCounts::new();
    if !pc.load(seq, motif.len()) {
        return 0.0;
    }
    pc.score_motif(motif)
}

/// Evaluates `IRR` purity using an optional precomputed `UnitKmers` table for multi/degenerate VNTRs.
#[must_use]
pub(crate) fn best_irr_motif_purity_with_kmers(
    seq: &[u8],
    locus: &LocusSpec,
    unit_kmers: Option<&UnitKmers>,
    window: usize,
) -> Option<(Vec<u8>, f64)> {
    if seq.len() < 30 {
        return None;
    }
    let single_win = window == 0 || seq.len() <= 2 * window;
    let mut pc = PeriodCounts::new();
    let mut best: Option<(Vec<u8>, f64)> = None;
    for cm in &locus.canonical_motifs {
        let pur = if single_win {
            if !pc.load(seq, cm.len())
                || pc.ub < 0.75
                || best.as_ref().is_some_and(|(_, bp)| pc.ub <= *bp)
            {
                continue;
            }
            pc.score_motif(cm)
        } else {
            single_motif_purity(seq, cm, window)
        };
        if pur >= 0.75 && best.as_ref().is_none_or(|(_, bp)| pur > *bp) {
            best = Some((cm.clone(), pur));
        }
    }
    for &sw in NOVEL_SWITCH_CANDIDATES {
        let pur = if single_win {
            if !pc.load(seq, sw.len())
                || pc.ub < 0.85
                || best.as_ref().is_some_and(|(_, bp)| pc.ub <= *bp + 0.05)
            {
                continue;
            }
            pc.score_motif(sw)
        } else {
            single_motif_purity(seq, sw, window)
        };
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
pub(crate) fn best_irr_motif_purity(
    seq: &[u8],
    locus: &LocusSpec,
    window: usize,
) -> Option<(Vec<u8>, f64)> {
    if locus_has_multi_or_long_units(locus) {
        let uk = UnitKmers::from_locus(locus);
        best_irr_motif_purity_with_kmers(seq, locus, Some(&uk), window)
    } else {
        best_irr_motif_purity_with_kmers(seq, locus, None, window)
    }
}

#[cfg(test)]
mod tests {
    use super::{single_motif_purity, single_phase_purity};
    use crate::num::u32_to_f64;
    use crate::rng::RngStream;
    use crate::seq::{normalize_base, revcomp_bytes};

    /// The original O(p·L) scan, kept as the parity reference for the counting-table version.
    fn reference(seq: &[u8], motif: &[u8]) -> f64 {
        let p = motif.len();
        if p == 0 || seq.len() < p * 2 {
            return 0.0;
        }
        let valid = seq
            .iter()
            .filter(|&&b| matches!(normalize_base(b), b'A' | b'C' | b'G' | b'T'))
            .count();
        if valid < 24 {
            return 0.0;
        }
        let rc = revcomp_bytes(motif);
        let mut best = 0_u32;
        for cand in [motif, rc.as_slice()] {
            for phase in 0..p {
                let m = seq
                    .iter()
                    .enumerate()
                    .filter(|&(i, &b)| normalize_base(b) == cand[(i + phase) % p])
                    .count();
                best = best.max(u32::try_from(m).unwrap_or(0));
            }
        }
        u32_to_f64(best) / u32_to_f64(u32::try_from(valid).unwrap_or(1))
    }

    /// Bit-exact against the reference on random reads (with N and lowercase) and motifs 1–60 bp,
    /// plus near-pure repeats where the phase choice matters.
    #[test]
    fn counting_table_purity_matches_the_reference_scan() {
        let mut rng = RngStream::new(7, "PURITY_PARITY");
        let alphabet = b"ACGTNacgt";
        for case in 0..400_u32 {
            let p = 1 + usize::try_from(rng.below(60)).unwrap_or(0);
            let motif: Vec<u8> = (0..p)
                .map(|_| alphabet[usize::try_from(rng.below(9)).unwrap_or(0)])
                .collect();
            let len = 20 + usize::try_from(rng.below(160)).unwrap_or(0);
            let seq: Vec<u8> = if case % 2 == 0 {
                (0..len)
                    .map(|_| alphabet[usize::try_from(rng.below(9)).unwrap_or(0)])
                    .collect()
            } else {
                (0..len)
                    .map(|i| {
                        if rng.below(20) == 0 {
                            b'T'
                        } else {
                            motif[(i + 3) % p]
                        }
                    })
                    .collect()
            };
            let (got, want) = (single_phase_purity(&seq, &motif), reference(&seq, &motif));
            assert!(
                got.to_bits() == want.to_bits(),
                "case {case}: p {p} got {got} want {want}"
            );
        }
    }

    /// A 1 bp indel 1.2 kb into a 3 kb CCG run (HiFi) shifts the global phase; per-window
    /// phases keep it pure (lr2n FRA2A). Inputs up to 2 windows score exactly as before.
    #[test]
    fn long_runs_score_per_window_phase() {
        let seq = [b"CCG".repeat(400), b"C".to_vec(), b"CCG".repeat(600)].concat();
        assert!(single_phase_purity(&seq, b"CCG") < 0.75);
        assert!(single_motif_purity(&seq, b"CCG", 150) > 0.99);
        let short = b"CCG".repeat(100);
        let (a, b) = (
            single_motif_purity(&short, b"CCG", 150),
            single_phase_purity(&short, b"CCG"),
        );
        assert_eq!(a.to_bits(), b.to_bits());
    }

    /// RUNX2's five 3 bp units make ~3,900 chains to 15 bp, past the 2,048 cap: every
    /// four-unit run must still be scored, the first unit's included.
    #[test]
    fn five_codon_units_keep_every_four_unit_run() {
        let units: Vec<Vec<u8>> = ["CAA", "CAG", "GCA", "GCG", "GCT"]
            .iter()
            .map(|u| u.as_bytes().to_vec())
            .collect();
        let mut kmers = super::short_unit_tuple_kmers(&units);
        kmers.sort_unstable();
        let mut missing = 0_usize;
        for n in 0..625_usize {
            let run: Vec<u8> = (0..4)
                .flat_map(|d| units[n.div_euclid(5_usize.pow(d)) % 5].clone())
                .collect();
            crate::seq::for_each_canonical_kmer(&run, 12, |_, k, _| {
                let found = u32::try_from(k).is_ok_and(|k| kmers.binary_search(&k).is_ok());
                missing += usize::from(!found);
            });
        }
        assert_eq!(missing, 0);
    }

    #[test]
    fn cached_best_irr_purity_matches_uncached_scan_on_muc1_and_switch_motifs() -> Result<(), String>
    {
        use crate::catalog::load_pack_json;
        let muc1 = load_pack_json(
            include_str!("../../../../packs/ADTKD_MUC1/pack.json"),
            "hg38",
        )
        .map_err(|e| e.to_string())?;
        let uk = super::UnitKmers::from_locus(&muc1);
        let mut rng = RngStream::new(99, "MUC1_IRR_PARITY");
        let unit = &muc1.canonical_motifs[0];
        let mut samples = vec![
            unit.repeat(3),
            b"AAGGG".repeat(30),
            b"CCCTCT".repeat(25),
            [&unit[..40], b"ACGTACGTACGT", &unit[..60], &unit[..40]].concat(),
        ];
        for _ in 0..80 {
            let s: Vec<u8> = (0..150)
                .map(|i| {
                    if rng.below(10) == 0 {
                        b"ACGTN"[usize::try_from(rng.below(5)).unwrap_or(0)]
                    } else if rng.below(3) == 0 {
                        unit[i % unit.len()]
                    } else {
                        b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)]
                    }
                })
                .collect();
            samples.push(s);
        }
        for seq in &samples {
            let got = super::best_irr_motif_purity_with_kmers(seq, &muc1, Some(&uk), 150);
            let mut want: Option<(Vec<u8>, f64)> = None;
            for cm in &muc1.canonical_motifs {
                let pur = single_phase_purity(seq, cm);
                if pur >= 0.75 && want.as_ref().is_none_or(|(_, bp)| pur > *bp) {
                    want = Some((cm.clone(), pur));
                }
            }
            for &sw in super::NOVEL_SWITCH_CANDIDATES {
                let pur = single_phase_purity(seq, sw);
                if pur >= 0.85 && want.as_ref().is_none_or(|(_, bp)| pur > *bp + 0.05) {
                    want = Some((crate::seq::canonical_motif(sw), pur));
                }
            }
            if want.as_ref().is_none_or(|(_, bp)| *bp < 0.88)
                && let Some(cm0) = muc1.canonical_motifs.first()
            {
                let cov = uk.base_coverage(seq);
                if cov >= 0.78 && want.as_ref().is_none_or(|(_, bp)| cov > *bp) {
                    want = Some((cm0.clone(), cov));
                }
            }
            assert_eq!(
                got.as_ref().map(|(m, p)| (m.as_slice(), p.to_bits())),
                want.as_ref().map(|(m, p)| (m.as_slice(), p.to_bits()))
            );
        }
        Ok(())
    }
}
