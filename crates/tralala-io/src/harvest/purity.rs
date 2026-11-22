//! Read repeat-purity scoring against the catalog motif table (`IRR` detection).

use tralala_core::num::usize_to_f64;
use tralala_core::seq::base_to_2bit;

use crate::bam::BamRecord;
use crate::harvest::family::{DegenerateFamily, family_relabel};
use crate::harvest::sink::{ANCHOR_IRR_MIN_PURITY, CatalogMotifTable, VNTR_KMER_LEN};

/// Evaluates best repeat purity of `seq` across cyclic `STR` motifs and `VNTR` unit 12-mers
/// (unit-pair dimers and, for short units, every unit tuple).
///
/// # Exactness
/// The result is exact only when it is `>= 0.80`. Motifs that provably cannot reach `0.80` are
/// skipped, so a purity below `0.80` may be under-reported or come back as `None`: callers must
/// treat any value below `0.80` as "not a repeat read", never as a measurement. Every caller (`pair_pure_irr`, the sink and
/// stream `IRR` trackers, mate-rescue `IRR` tagging, `FASTQ` baiting) only tests the result
/// against `0.80` or `0.85`; no sub-cut value is stored or printed.
#[must_use]
pub fn best_catalog_motif_purity<'a>(
    seq: &[u8],
    motif_table: &'a CatalogMotifTable,
) -> Option<(&'a [u8], f64)> {
    if seq.len() < 24 {
        return None;
    }
    let mut best = best_cyclic_purity(seq, motif_table);
    let union = &motif_table.vntr_union;
    // Union coverage bounds every entry's coverage, so one walk rejects all entries exactly.
    if best.is_none_or(|(_, b)| b < motif_table.pure_irr.min_purity)
        && !motif_table.vntr_entries.is_empty()
        && vntr_12mer_coverage(seq, |k| has_kmer(union, k)) >= ANCHOR_IRR_MIN_PURITY
    {
        for entry in &motif_table.vntr_entries {
            let in_entry = |k| has_kmer(union, k) && entry.kmers12.binary_search(&k).is_ok();
            let cov = vntr_12mer_coverage(seq, in_entry);
            if cov >= ANCHOR_IRR_MIN_PURITY && best.is_none_or(|(_, b)| cov > b) {
                best = Some((entry.canon_motif.as_slice(), cov));
            }
        }
    }
    best.map(|b| {
        if b.1 >= ANCHOR_IRR_MIN_PURITY {
            family_relabel(seq, b, motif_table)
        } else {
            b
        }
    })
}

/// Best cyclic `STR` motif of `seq`; exact for results `>= 0.80` (see [`feasible_periods`]).
fn best_cyclic_purity<'a>(
    seq: &[u8],
    motif_table: &'a CatalogMotifTable,
) -> Option<(&'a [u8], f64)> {
    let denom = usize_to_f64(seq.len());
    let feasible = feasible_periods(seq);
    let mut counts: Option<ResidueCounts> = None;
    let mut best: Option<(&'a [u8], f64)> = None;
    for (canon, fwd, rev) in &motif_table.cyclic_motifs {
        if !feasible.get(fwd.len()).copied().unwrap_or(true) {
            continue;
        }
        let counts = counts.get_or_insert_with(|| ResidueCounts::new(seq));
        if counts
            .hit_bound(fwd.len())
            .is_some_and(|ub| usize_to_f64(ub) / denom < ANCHOR_IRR_MIN_PURITY)
        {
            continue;
        }
        let hits = counts
            .cyclic_hits(seq, fwd)
            .max(counts.cyclic_hits(seq, rev));
        let pur = usize_to_f64(hits) / denom;
        if best.is_none_or(|(_, b)| pur > b) {
            best = Some((canon.as_slice(), pur));
        }
    }
    best
}

/// `ok[p]` (`1 <= p <= 12`): whether some period-`p` motif may reach [`ANCHOR_IRR_MIN_PURITY`].
///
/// Proof. Let a period-`p` motif `M` (either strand, any phase `f`) hit `seq` (length `n`) at
/// the `h` positions `H`. For every `i < n - p` with `i` and `i + p` both in `H`,
/// `seq[i] = M[(i + f) mod p] = seq[i + p]` (exact bytes, as [`ResidueCounts::cyclic_hits`]
/// compares), so `i` counts in `lag(p) = #{i < n - p : seq[i] == seq[i + p]}`. At most `n - h`
/// of the `n - p` pairs have `i` outside `H` and at most `n - h` have `i + p` outside `H`, so
/// `lag(p) >= 2h - n - p`, i.e. `h <= (lag(p) + n + p) / 2` (floored: `h` is an integer).
/// Float division by `n` is monotone, so when that bound's purity is `< 0.80` so is every
/// period-`p` motif's, and skipping them changes no result `>= 0.80`.
fn feasible_periods(seq: &[u8]) -> [bool; VNTR_KMER_LEN + 1] {
    let n = seq.len();
    let denom = usize_to_f64(n);
    let mut ok = [true; VNTR_KMER_LEN + 1];
    for (p, slot) in ok.iter_mut().enumerate().skip(1) {
        let tail = seq.get(p..).unwrap_or_default();
        // `u8` lanes over 255-byte blocks: auto-vectorizes, unlike `filter().count()`.
        let lag: usize = seq
            .chunks(255)
            .zip(tail.chunks(255))
            .map(|(a, b)| {
                let block: u8 = a.iter().zip(b).map(|(x, y)| u8::from(x == y)).sum();
                usize::from(block)
            })
            .sum();
        *slot = usize_to_f64((lag + n + p) >> 1) / denom >= ANCHOR_IRR_MIN_PURITY;
    }
    ok
}

/// Membership in a `kmer12_bitset` (an empty set holds nothing).
fn has_kmer(bits: &[u64], k: u32) -> bool {
    usize::try_from(k >> 6)
        .ok()
        .and_then(|i| bits.get(i))
        .is_some_and(|w| (w >> (k & 63)) & 1 == 1)
}

impl CatalogMotifTable {
    /// The motif a pure pair counts under: the mates' shared motif, the family label when the
    /// mates scored the family label or its members (a codon-mix mate and a `CCG`-rich mate of
    /// one `(GCN)n` tract), a member two mates' family labels share, or else the `VNTR` entry
    /// canon when the mates scored two motifs of one multi-unit locus.
    #[must_use]
    pub fn pair_motif<'a>(&'a self, m1: &'a [u8], m2: &'a [u8]) -> Option<&'a [u8]> {
        if m1 == m2 {
            return Some(m1);
        }
        let of = |f: &DegenerateFamily, m: &[u8]| f.label == m || f.members.contains(m);
        if let Some(f) = self.families.iter().find(|f| of(f, m1) && of(f, m2)) {
            return Some(&f.label);
        }
        // Mates relabelled into two families (`CNG`, `ANC`) meet on a shared member (`AGC`).
        let fam = |m: &[u8]| self.families.iter().find(|f| f.label == m);
        if let (Some(f1), Some(f2)) = (fam(m1), fam(m2))
            && let Some(shared) = f1.members.intersection(&f2.members).next()
        {
            return Some(shared);
        }
        let key = if m1 < m2 { (m1, m2) } else { (m2, m1) };
        self.vntr_pair_canon
            .get(&(key.0.to_vec(), key.1.to_vec()))
            .map(Vec::as_slice)
    }
}

/// Best motif and purity of an `IRR`-eligible read: primary, paired, not `QC`-fail, not
/// duplex-negative, and when pure not placed where the reference explains it
/// ([`reference_placed`](super::ref_placed::reference_placed)). No `0x400` skip: markdup
/// cannot tell PCR copies of in-repeat pairs (degenerate placements).
pub(crate) fn irr_read_purity<'a>(
    rec: &BamRecord,
    motif_table: &'a CatalogMotifTable,
) -> Option<(&'a [u8], f64)> {
    if (rec.flag & (0x100 | 0x200 | 0x800)) != 0
        || (rec.flag & 0x1) == 0
        || rec.duplex_code() == Some(-1)
    {
        return None;
    }
    let min = motif_table.pure_irr.min_purity;
    best_catalog_motif_purity(&rec.seq, motif_table).filter(|&(m, p)| {
        let periodic =
            || best_cyclic_purity(&rec.seq, motif_table).is_some_and(|(c, q)| c == m && q >= min);
        p < min || !super::ref_placed::reference_placed(rec, m, motif_table, periodic)
    })
}

/// Byte class: `0..4` = exact `ACGT`, `4..8` = the other bytes [`base_to_2bit`] folds onto them.
fn byte_class(b: u8) -> Option<usize> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => base_to_2bit(b).map(|k| 4 + usize::from(k)),
    }
}

/// First row of period `p` in [`ResidueCounts::rows`] (`p >= 1`): `1 + 2 + .. + (p - 1)`.
const fn row_start(p: usize) -> usize {
    (p * (p - 1)) >> 1
}

const RESIDUE_ROWS: usize = row_start(VNTR_KMER_LEN + 1);

/// Per period `p <= 12` and residue class `i mod p`, byte-class counts of one read, so a
/// period-`p` motif's hits at any phase cost `p` table lookups instead of a walk of the read.
struct ResidueCounts {
    /// Row `row_start(p) + r` holds residue class `r` of period `p`.
    rows: [[u32; 8]; RESIDUE_ROWS],
}

impl ResidueCounts {
    fn new(seq: &[u8]) -> Self {
        let mut rows = [[0_u32; 8]; RESIDUE_ROWS];
        // Classed once, not once per period; `None` bytes are dropped up front.
        let classes: Vec<Option<usize>> = seq.iter().map(|&b| byte_class(b)).collect();
        for p in 1..=VNTR_KMER_LEN {
            let block = &mut rows[row_start(p)..row_start(p + 1)];
            for chunk in classes.chunks(p) {
                for (row, &k) in block.iter_mut().zip(chunk) {
                    if let Some(k) = k {
                        row[k] += 1;
                    }
                }
            }
        }
        Self { rows }
    }

    fn block(&self, p: usize) -> &[[u32; 8]] {
        &self.rows[row_start(p)..row_start(p + 1)]
    }

    /// Summed max `ACGT` count per residue class `i mod p`: an upper bound on the hits of any
    /// period-`p` motif in [`Self::cyclic_hits`] (`None` = no bound for that length).
    fn hit_bound(&self, p: usize) -> Option<usize> {
        if p == 0 || p > VNTR_KMER_LEN {
            return None;
        }
        let per_row = |c: &[u32; 8]| (0..4).map(|k| c[k] + c[k + 4]).max().unwrap_or(0);
        usize::try_from(self.block(p).iter().map(per_row).sum::<u32>()).ok()
    }

    /// Best-phase count of `seq[i] == motif[(i + phase) % m]` (exact byte equality).
    fn cyclic_hits(&self, seq: &[u8], motif: &[u8]) -> usize {
        let m = motif.len();
        let mut classes = [0_usize; VNTR_KMER_LEN];
        let table_ok = (1..=VNTR_KMER_LEN).contains(&m)
            && motif.iter().zip(&mut classes).all(|(&b, slot)| {
                // Only exact `ACGT` bytes: their class counts exactly the equal read bytes.
                byte_class(b)
                    .filter(|&k| k < 4)
                    .map(|k| *slot = k)
                    .is_some()
            });
        if !table_ok {
            return cyclic_hits_scan(seq, motif);
        }
        let block = self.block(m);
        let phase_hits = |phase: usize| -> u32 {
            let cls = classes[phase..m].iter().chain(&classes[..phase]);
            block.iter().zip(cls).map(|(row, &k)| row[k]).sum()
        };
        (0..m)
            .map(phase_hits)
            .max()
            .and_then(|h| usize::try_from(h).ok())
            .unwrap_or(0)
    }
}

/// Best-phase hit count by walking the read, for motifs the residue table cannot score.
fn cyclic_hits_scan(seq: &[u8], motif: &[u8]) -> usize {
    (0..motif.len())
        .map(|phase| {
            let unit = motif.iter().cycle().skip(phase);
            seq.iter().zip(unit).filter(|(a, b)| a == b).count()
        })
        .max()
        .unwrap_or(0)
}

/// Fraction of `seq` covered by canonical 12-mers in `contains` (enumerated exactly as
/// `for_each_canonical_kmer` does). Once even full coverage of the rest cannot reach
/// [`ANCHOR_IRR_MIN_PURITY`], returns that bound early: it is `< 0.80`, and callers only test
/// `>= 0.80`.
fn vntr_12mer_coverage(seq: &[u8], contains: impl Fn(u32) -> bool) -> f64 {
    const MASK: u32 = (1 << (2 * VNTR_KMER_LEN)) - 1;
    let n = seq.len();
    let denom = usize_to_f64(n.max(1));
    let (mut fwd, mut rev, mut run) = (0_u32, 0_u32, 0_usize);
    let (mut covered_until, mut covered_bases) = (0_usize, 0_usize);
    for (idx, &b) in seq.iter().enumerate() {
        // No register reset on a gap: `run` restarts, and 12 fresh bases overwrite both.
        let Some(code) = base_to_2bit(b).map(u32::from) else {
            run = 0;
            continue;
        };
        fwd = ((fwd << 2) | code) & MASK;
        rev = (rev >> 2) | ((code ^ 0b11) << (2 * (VNTR_KMER_LEN - 1)));
        run += 1;
        if run >= VNTR_KMER_LEN && contains(fwd.min(rev)) {
            covered_bases += idx + 1 - (idx + 1 - VNTR_KMER_LEN).max(covered_until);
            covered_until = idx + 1;
        }
        if idx & 15 == 15 {
            // Later 12-mers start at `>= idx + 2 - 12`: at most `n` minus that many new bases.
            let floor = covered_until.max((idx + 2).saturating_sub(VNTR_KMER_LEN));
            let bound = usize_to_f64(covered_bases + n - floor) / denom;
            if bound < ANCHOR_IRR_MIN_PURITY {
                return bound;
            }
        }
    }
    usize_to_f64(covered_bases) / denom
}

#[cfg(test)]
mod tests {
    use tralala_core::rng::RngStream;
    use tralala_core::seq::{canonical_motif, for_each_canonical_kmer, revcomp_bytes};

    use super::*;
    use crate::harvest::sink::kmer12_bitset;

    /// Pre-`ResidueCounts` reference kernels (`14a97f6`), kept verbatim for equivalence tests.
    fn period_hit_bounds(seq: &[u8]) -> [usize; VNTR_KMER_LEN + 1] {
        let mut out = [usize::MAX; VNTR_KMER_LEN + 1];
        let mut cnt = [[0_usize; 4]; VNTR_KMER_LEN];
        for (p, slot) in out.iter_mut().enumerate().skip(1) {
            cnt[..p].iter_mut().for_each(|c| *c = [0; 4]);
            for (i, &b) in seq.iter().enumerate() {
                if let Some(k) = base_to_2bit(b) {
                    cnt[i % p][usize::from(k)] += 1;
                }
            }
            *slot = cnt[..p].iter().filter_map(|c| c.iter().max()).sum();
        }
        out
    }

    fn cyclic_purity(seq: &[u8], motif: &[u8], denom: f64) -> f64 {
        let m = motif.len();
        if m == 0 {
            return 0.0;
        }
        let mut best_hits = 0_usize;
        for phase in 0..m {
            let mut hits = 0_usize;
            for (i, &b) in seq.iter().enumerate() {
                if b == motif[(i + phase) % m] {
                    hits += 1;
                }
            }
            best_hits = best_hits.max(hits);
        }
        usize_to_f64(best_hits) / denom
    }

    fn reference_best(seq: &[u8], table: &CatalogMotifTable) -> Option<(Vec<u8>, f64)> {
        if seq.len() < 24 {
            return None;
        }
        let denom = usize_to_f64(seq.len());
        let mut best: Option<(Vec<u8>, f64)> = None;
        let bounds = period_hit_bounds(seq);
        for (canon, fwd, rev) in &table.cyclic_motifs {
            if bounds
                .get(fwd.len())
                .is_some_and(|&ub| usize_to_f64(ub) / denom < ANCHOR_IRR_MIN_PURITY)
            {
                continue;
            }
            let pur = cyclic_purity(seq, fwd, denom).max(cyclic_purity(seq, rev, denom));
            if best.as_ref().is_none_or(|(_, b)| pur > *b) {
                best = Some((canon.clone(), pur));
            }
        }
        best
    }

    #[test]
    fn residue_table_matches_reference_kernel_bit_for_bit() {
        // Includes non-ACGT motif bytes (`N`, lowercase) and a 13 bp motif: the scan fallback.
        let motifs: [&[u8]; 10] = [
            b"A",
            b"AC",
            b"CAG",
            b"GCN",
            b"AAAG",
            b"ATTCT",
            b"GGGGCC",
            b"AAGGGc",
            b"GGCCTGGCGTCC",
            b"AAAAAAAAAAAAG",
        ];
        let cyclic_motifs = motifs
            .iter()
            .map(|m| (m.to_vec(), m.to_vec(), revcomp_bytes(m)))
            .collect();
        let table = CatalogMotifTable {
            cyclic_motifs,
            ..CatalogMotifTable::default()
        };
        let alphabet = b"ACGTACGTACGTNacgtuU";
        let mut rng = RngStream::new(19, "PURITY_RESIDUE_TABLE");
        let mut passing = 0_usize;
        for trial in 0..3_000_usize {
            let motif = motifs[trial % motifs.len()];
            let len = [24, 37, 100, 150, 151, 250][trial % 6];
            let noise = [0_u64, 3, 10, 20, 40, 100][trial % 7 % 6];
            let seq: Vec<u8> = (0..len)
                .map(|i| {
                    if rng.below(100) < noise {
                        alphabet[usize::try_from(rng.below(19)).unwrap_or(0)]
                    } else {
                        motif[i % motif.len()]
                    }
                })
                .collect();
            let fast = best_catalog_motif_purity(&seq, &table).map(|(c, p)| (c.to_vec(), p));
            let slow = reference_best(&seq, &table);
            passing += usize::from(slow.as_ref().is_some_and(|s| s.1 >= ANCHOR_IRR_MIN_PURITY));
            assert_exact_at_or_above_anchor(fast, slow);
        }
        assert!(passing > 300 && passing < 2_700, "{passing}");
    }

    /// Bit-identical when the reference reaches `0.80`; otherwise the fast result stays below.
    fn assert_exact_at_or_above_anchor(fast: Option<(Vec<u8>, f64)>, slow: Option<(Vec<u8>, f64)>) {
        if slow.as_ref().is_some_and(|s| s.1 >= ANCHOR_IRR_MIN_PURITY) {
            assert_eq!(
                fast.map(|(c, p)| (c, p.to_bits())),
                slow.map(|(c, p)| (c, p.to_bits()))
            );
        } else {
            assert!(
                fast.as_ref()
                    .is_none_or(|(_, p)| *p < ANCHOR_IRR_MIN_PURITY),
                "{fast:?} {slow:?}"
            );
        }
    }

    fn unfiltered_best(seq: &[u8], table: &CatalogMotifTable) -> Option<(Vec<u8>, f64)> {
        let denom = usize_to_f64(seq.len());
        let mut best: Option<(Vec<u8>, f64)> = None;
        for (canon, fwd, rev) in &table.cyclic_motifs {
            let pur = cyclic_purity(seq, fwd, denom).max(cyclic_purity(seq, rev, denom));
            if best.as_ref().is_none_or(|(_, b)| pur > *b) {
                best = Some((canon.clone(), pur));
            }
        }
        best
    }

    #[test]
    fn period_bound_prefilter_is_exact_at_or_above_anchor_purity() {
        let motifs: [&[u8]; 6] = [b"A", b"AC", b"CAG", b"AAAG", b"ATTCT", b"GGGGCC"];
        let cyclic_motifs = motifs
            .iter()
            .map(|m| (canonical_motif(m), m.to_vec(), revcomp_bytes(m)))
            .collect();
        let table = CatalogMotifTable {
            cyclic_motifs,
            ..CatalogMotifTable::default()
        };
        let mut rng = RngStream::new(7, "PURITY_PREFILTER");
        for trial in 0..600_usize {
            let motif = motifs[trial % motifs.len()];
            // Mix of pure, noisy and random reads so purities straddle the 0.80 cutoff.
            let noise = [0_u64, 5, 12, 20, 35, 100][trial % 6];
            let seq: Vec<u8> = (0..150)
                .map(|i| {
                    if rng.below(100) < noise {
                        b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)]
                    } else {
                        motif[i % motif.len()]
                    }
                })
                .collect();
            let fast = best_catalog_motif_purity(&seq, &table).map(|(c, p)| (c.to_vec(), p));
            let slow = unfiltered_best(&seq, &table);
            match &slow {
                Some((_, p)) if *p >= ANCHOR_IRR_MIN_PURITY => assert_eq!(fast, slow),
                _ => assert!(fast.is_none_or(|(_, p)| p < ANCHOR_IRR_MIN_PURITY)),
            }
        }
    }

    fn random_bases(rng: &mut RngStream, n: usize) -> Vec<u8> {
        (0..n)
            .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
            .collect()
    }

    fn vntr_entry(unit: &[u8]) -> crate::harvest::sink::VntrKmerEntry {
        let mut kmers12 = Vec::new();
        for_each_canonical_kmer(&unit.repeat(3), VNTR_KMER_LEN, |_, k, _| {
            kmers12.extend(u32::try_from(k).ok());
        });
        kmers12.sort_unstable();
        kmers12.dedup();
        crate::harvest::sink::VntrKmerEntry {
            canon_motif: unit.to_vec(),
            kmers12,
        }
    }

    /// `b574e93` `vntr_12mer_coverage`, kept verbatim for equivalence tests.
    fn old_coverage(seq: &[u8], kmers12: &[u32]) -> f64 {
        if seq.len() < VNTR_KMER_LEN || kmers12.is_empty() {
            return 0.0;
        }
        let mut covered_until = 0_usize;
        let mut covered_bases = 0_usize;
        for_each_canonical_kmer(seq, VNTR_KMER_LEN, |start, kmer, _| {
            if let Ok(k32) = u32::try_from(kmer)
                && kmers12.binary_search(&k32).is_ok()
            {
                let end = start + VNTR_KMER_LEN;
                covered_bases += end - start.max(covered_until);
                covered_until = end;
            }
        });
        usize_to_f64(covered_bases) / usize_to_f64(seq.len())
    }

    /// `b574e93` `best_catalog_motif_purity` (sorted-`Vec` union), kept verbatim.
    fn old_best(seq: &[u8], table: &CatalogMotifTable, union: &[u32]) -> Option<(Vec<u8>, f64)> {
        if seq.len() < 24 {
            return None;
        }
        let denom = usize_to_f64(seq.len());
        let mut best: Option<(&[u8], f64)> = None;
        let counts = ResidueCounts::new(seq);
        for (canon, fwd, rev) in &table.cyclic_motifs {
            if counts
                .hit_bound(fwd.len())
                .is_some_and(|ub| usize_to_f64(ub) / denom < ANCHOR_IRR_MIN_PURITY)
            {
                continue;
            }
            let hits = counts
                .cyclic_hits(seq, fwd)
                .max(counts.cyclic_hits(seq, rev));
            let pur = usize_to_f64(hits) / denom;
            if best.is_none_or(|(_, b)| pur > b) {
                best = Some((canon.as_slice(), pur));
            }
        }
        if best.is_none_or(|(_, b)| b < table.pure_irr.min_purity)
            && (table.vntr_entries.len() < 2 || old_coverage(seq, union) >= ANCHOR_IRR_MIN_PURITY)
        {
            for entry in &table.vntr_entries {
                let cov = old_coverage(seq, &entry.kmers12);
                if cov >= ANCHOR_IRR_MIN_PURITY && best.is_none_or(|(_, b)| cov > b) {
                    best = Some((entry.canon_motif.as_slice(), cov));
                }
            }
        }
        best.map(|(c, p)| (c.to_vec(), p))
    }

    fn table_with(cyclic: &[Vec<u8>], units: &[Vec<u8>]) -> (CatalogMotifTable, Vec<u32>) {
        let vntr_entries: Vec<_> = units.iter().map(|u| vntr_entry(u)).collect();
        let mut union: Vec<u32> = vntr_entries
            .iter()
            .flat_map(|e| e.kmers12.clone())
            .collect();
        union.sort_unstable();
        union.dedup();
        let table = CatalogMotifTable {
            cyclic_motifs: cyclic
                .iter()
                .map(|m| (canonical_motif(m), m.clone(), revcomp_bytes(m)))
                .collect(),
            vntr_union: kmer12_bitset(union.iter().copied()),
            vntr_entries,
            ..CatalogMotifTable::default()
        };
        (table, union)
    }

    #[test]
    fn vntr_union_gate_is_exact_across_multiple_entries() {
        let mut rng = RngStream::new(11, "PURITY_VNTR_UNION");
        let units: Vec<Vec<u8>> = (0..5).map(|i| random_bases(&mut rng, 30 + 7 * i)).collect();
        let (table, union) = table_with(&[], &units);
        let mut gated_hits = 0_usize;
        for trial in 0..600_usize {
            let (a, b) = (&units[trial % 5], &units[trial % 7 % 5]);
            // Pure, chimeric (union passes, entries may not), noisy and random reads.
            let split = [150, 120, 90, 75][trial % 4];
            let mut seq: Vec<u8> = a.iter().cycle().take(split).copied().collect();
            seq.extend(b.iter().cycle().take(150 - split));
            for _ in 0..[0, 2, 6, 150][trial % 9 % 4] {
                let i = usize::try_from(rng.below(150)).unwrap_or(0);
                seq[i] = b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)];
            }
            let fast = best_catalog_motif_purity(&seq, &table).map(|(c, p)| (c.to_vec(), p));
            let slow = old_best(&seq, &table, &union);
            gated_hits += usize::from(slow.is_some());
            assert_eq!(fast, slow);
        }
        assert!(gated_hits > 50 && gated_hits < 550, "{gated_hits}");
    }

    /// A read of `unit` repeats (random phase) with `n - ceil(q * n)` random positions replaced by
    /// a byte from `ACGTNacgt`, so its purity lands near `q`.
    fn near_purity_read(rng: &mut RngStream, unit: &[u8], n: usize, q_pct: usize) -> Vec<u8> {
        let phase = usize::try_from(rng.below(u64::try_from(unit.len()).unwrap_or(1))).unwrap_or(0);
        let mut seq: Vec<u8> = unit.iter().cycle().skip(phase).take(n).copied().collect();
        for _ in 0..n - (q_pct * n).div_ceil(100) {
            let i = usize::try_from(rng.below(u64::try_from(n).unwrap_or(1))).unwrap_or(0);
            seq[i] = b"ACGTNacgt"[usize::try_from(rng.below(9)).unwrap_or(0)];
        }
        seq
    }

    #[test]
    fn lag_prefilter_and_bitset_match_old_kernel_near_threshold() {
        let mut rng = RngStream::new(23, "PURITY_LAG_PREFILTER");
        let cyclic: Vec<Vec<u8>> = (1..=12).map(|m| random_bases(&mut rng, m)).collect();
        let units = [random_bases(&mut rng, 30), random_bases(&mut rng, 41)];
        let (table, union) = table_with(&cyclic, &units);
        let (mut above, mut below) = (0_usize, 0_usize);
        for trial in 0..12_000_usize {
            let n = [24, 37, 100, 150, 151, 250][trial % 6];
            let q_pct = 78 + trial % 8;
            let seq = match trial % 7 {
                5 => near_purity_read(&mut rng, &units[trial % 2], n, q_pct),
                6 => near_purity_read(&mut rng, &revcomp_bytes(&units[trial % 2]), n, q_pct),
                _ => near_purity_read(&mut rng, &cyclic[trial % 12], n, q_pct),
            };
            let fast = best_catalog_motif_purity(&seq, &table).map(|(c, p)| (c.to_vec(), p));
            let slow = old_best(&seq, &table, &union);
            let hit = slow.as_ref().is_some_and(|s| s.1 >= ANCHOR_IRR_MIN_PURITY);
            (above, below) = (above + usize::from(hit), below + usize::from(!hit));
            assert_exact_at_or_above_anchor(fast, slow);
        }
        assert!(above > 2_000 && below > 2_000, "{above} {below}");
    }

    /// A clean in-repeat pair (1 and 2 edits) of a degenerate `(GCN)n` polyalanine tract (TBX1,
    /// R99, WS-7W). Mate 1's codon mix reaches no cyclic motif's 0.85 and is not a unit dimer:
    /// only every unit tuple covers it (`AGC`). Mate 2 is cyclic `CCG` at 0.86, a sibling motif
    /// of the same locus, so the pair still pools (under the family label `CNG`).
    fn mixed_codon_pair(loci: &[tralala_core::catalog::LocusSpec]) -> Option<Vec<u8>> {
        let table = crate::harvest::sink::compile_catalog_motif_table(loci);
        let r1 = concat!(
            "CTGCCGCCGCGGCCGCCGCTGCCGCCGCCGCAGCTGCCGCCGCGGCCGCCGCGGCCGCGGCCGCGGCCGCGGCCGCCGCCGCC",
            "GCCGCAGCTGCCGCTGCCGCCGCCGCCGCTGCCGCTGCCGCTGCCGCCGCGCCGCCGCAGCTGCCGCC"
        );
        let r2 = concat!(
            "CCGCTGCCGCGGCCGCAGCTGCCGCCGCGGCCGCAGCTGCCGCCGCGGCCGCCGCGGCCGCGGCCGCCGCAGCTGCCGCAGCT",
            "TCCGCGGCCGCCGCTGCCGCGGCCGCCGCCGCCGCAGCTGCCGCCGCCGCCGCCGCTGCCGCCGCCGC"
        );
        let m1 = best_catalog_motif_purity(r1.as_bytes(), &table);
        assert!(
            m1.is_some_and(|(_, p)| p >= table.pure_irr.min_purity),
            "{m1:?}"
        );
        crate::harvest::sink::pair_pure_irr(r1.as_bytes(), r2.as_bytes(), &table)
            .map(<[u8]>::to_vec)
    }

    #[test]
    fn mixed_codon_polyalanine_pair_is_pooled() {
        let cat = "chr22\t19766762\t19766807\tID=T;MOTIFS=GCN;STRUC=(GCN)n\n";
        let loci = tralala_core::catalog::parse_trgt_catalog(cat).unwrap_or_default();
        assert_eq!(mixed_codon_pair(&loci), Some(b"CNG".to_vec()));
    }

    /// With the packs loaded the `AGC`/`CCG` links point both ways (`XYLT1`, `HTT`) and
    /// `NOTCH2NLC` adds `CCG`/`AGG`: the mate pair must still find its locus.
    #[test]
    fn mixed_codon_pair_pools_beside_other_gc_packs() {
        let packs = [
            include_str!("../../../../packs/HD_HTT/pack.json"),
            include_str!("../../../../packs/DBQD2_XYLT1/pack.json"),
            include_str!("../../../../packs/NIID_NOTCH2NLC/pack.json"),
            include_str!("../../../../packs/TOF_TBX1/pack.json"),
        ];
        let loci: Vec<_> = packs
            .iter()
            .filter_map(|j| tralala_core::catalog::load_pack_json(j, "hg38").ok())
            .collect();
        assert_eq!(loci.len(), 4);
        // Under the family label TBX1 weighs under, or the pool share never reaches TBX1.
        let tbx1 = loci
            .iter()
            .find(|l| l.id == "TOF_TBX1")
            .and_then(|l| l.degenerate_families().into_keys().next());
        assert_eq!(tbx1.as_deref(), Some(b"CNG".as_slice()));
        assert_eq!(mixed_codon_pair(&loci), tbx1);
    }
}
