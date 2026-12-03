//! Read repeat-purity scoring against the catalog motif table (`IRR` detection).

use tralala_core::num::usize_to_f64;
use tralala_core::seq::base_to_2bit;

use crate::bam::BamRecord;
use crate::harvest::family::{DegenerateFamily, family_relabel};
use crate::harvest::sink::{ANCHOR_IRR_MIN_PURITY, CatalogMotifTable, VNTR_KMER_LEN};

/// 32 KiB L1-resident word-blocked 2-bit Bloom filter (`4,096 * 8` bytes).
const L1_WORDS: usize = 4_096;
const L1_MASK: usize = L1_WORDS - 1;
/// Exact `4^12 / 64` words of `CatalogMotifTable::vntr_union`.
const UNION_WORDS: usize = 1 << (2 * VNTR_KMER_LEN - 6);

/// Fast 2-bit DNA LUT (`A/a->0, C/c->1, G/g->2, T/t/U/u->3`, invalid `4`).
const BASE_2BIT: [u8; 256] = {
    let mut t = [4_u8; 256];
    let mut b = 0_u8;
    loop {
        if let Some(c) = base_to_2bit(b) {
            t[b as usize] = c;
        }
        if b == u8::MAX {
            break;
        }
        b += 1;
    }
    t
};

/// Byte class LUT: `0..4` = exact `ACGT`, `4..8` = other `base_to_2bit` bytes, `8` = invalid.
const BYTE_CLASS: [u8; 256] = {
    let mut t = [8_u8; 256];
    let mut b = 0_u8;
    loop {
        t[b as usize] = match b {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => match base_to_2bit(b) {
                Some(k) => 4 + k,
                None => 8,
            },
        };
        if b == u8::MAX {
            break;
        }
        b += 1;
    }
    t
};

/// Precompiled cyclic motif entry (duplicated classes avoid modulo/chaining in the hot loop).
#[derive(Debug, Clone)]
pub(crate) struct CompiledCyclic {
    pub(crate) idx: usize,
    pub(crate) fwd2: [u8; VNTR_KMER_LEN * 2],
    pub(crate) rev2: [u8; VNTR_KMER_LEN * 2],
    pub(crate) table_ok: bool,
}

fn pack_motif_classes(motif: &[u8]) -> Option<[u8; VNTR_KMER_LEN * 2]> {
    let m = motif.len();
    if m == 0 || m > VNTR_KMER_LEN {
        return None;
    }
    let mut out = [8_u8; VNTR_KMER_LEN * 2];
    for (j, &b) in motif.iter().enumerate() {
        let k = BYTE_CLASS[usize::from(b)];
        if k >= 4 {
            return None;
        }
        out[j] = k;
        out[j + m] = k;
    }
    Some(out)
}

/// Precompiles `cyclic_motifs` into period buckets (`1..=12`, plus `0` for `len == 0 || len > 12`).
pub(crate) fn compile_cyclic_by_period(
    cyclic_motifs: &[(Vec<u8>, Vec<u8>, Vec<u8>)],
) -> [Vec<CompiledCyclic>; VNTR_KMER_LEN + 1] {
    let mut buckets: [Vec<CompiledCyclic>; VNTR_KMER_LEN + 1] = std::array::from_fn(|_| Vec::new());
    for (idx, (_, fwd, rev)) in cyclic_motifs.iter().enumerate() {
        let p = fwd.len();
        let slot = if (1..=VNTR_KMER_LEN).contains(&p) {
            p
        } else {
            0
        };
        let (fwd2, rev2, table_ok) = match (pack_motif_classes(fwd), pack_motif_classes(rev)) {
            (Some(f), Some(r)) => (f, r, true),
            _ => ([8; VNTR_KMER_LEN * 2], [8; VNTR_KMER_LEN * 2], false),
        };
        buckets[slot].push(CompiledCyclic {
            idx,
            fwd2,
            rev2,
            table_ok,
        });
    }
    buckets
}

/// Evaluates best repeat purity of `seq` across cyclic `STR` motifs and `VNTR` unit 12-mers
/// (unit-pair dimers and, for short units, every unit tuple).
///
/// # Exactness
/// The result is exact only when it is `>= 0.80`. Motifs that provably cannot reach `0.80` are
/// skipped, so a purity below `0.80` may be under-reported or come back as `None`: callers must
/// treat any value below `0.80` as "not a repeat read", never as a measurement. Every caller
/// (`pair_pure_irr`, the sink and stream `IRR` trackers, mate-rescue `IRR` tagging, `FASTQ`
/// baiting) only tests the result against `0.80` or `0.85`; no sub-cut value is stored or printed.
#[must_use]
pub fn best_catalog_motif_purity<'a>(
    seq: &[u8],
    motif_table: &'a CatalogMotifTable,
) -> Option<(&'a [u8], f64)> {
    if seq.len() < 24 {
        return None;
    }
    let mut best = best_cyclic_purity(seq, motif_table);
    let (union, l1) = (&motif_table.vntr_union, &motif_table.vntr_l1);
    // Union coverage bounds every entry's coverage, so one walk rejects all entries exactly.
    if best.is_none_or(|(_, b)| b < motif_table.pure_irr.min_purity)
        && !motif_table.vntr_entries.is_empty()
        && vntr_union_reaches_anchor(seq, union, l1)
    {
        for entry in &motif_table.vntr_entries {
            let cov = vntr_12mer_coverage(seq, |k| {
                has_kmer(union, k) && entry.kmers12.binary_search(&k).is_ok()
            });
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

/// Counts `BYTE_CLASS` residues for period `p` into `block` (`block.len() == p`) and returns the
/// exact per-period upper bound on hits of any period-`p` motif.
#[inline]
fn count_period_block(seq: &[u8], block: &mut [[u32; 9]]) -> u32 {
    let p = block.len();
    block.fill([0; 9]);
    for chunk in seq.chunks(p) {
        for (row, &b) in block.iter_mut().zip(chunk) {
            row[usize::from(BYTE_CLASS[usize::from(b)])] += 1;
        }
    }
    block
        .iter()
        .map(|c| {
            (c[0] + c[4])
                .max(c[1] + c[5])
                .max(c[2] + c[6])
                .max(c[3] + c[7])
        })
        .sum()
}

#[inline]
fn block_cyclic_hits(block: &[[u32; 9]], cls2: &[u8; VNTR_KMER_LEN * 2]) -> u32 {
    let m = block.len();
    let mut best = 0_u32;
    for phase in 0..m {
        let mut h = 0_u32;
        for (row, &k) in block.iter().zip(&cls2[phase..phase + m]) {
            h += row[usize::from(k)];
        }
        best = best.max(h);
    }
    best
}

/// Best cyclic `STR` motif of `seq`; exact for results `>= 0.80` (see [`feasible_periods`]).
fn best_cyclic_purity<'a>(
    seq: &[u8],
    motif_table: &'a CatalogMotifTable,
) -> Option<(&'a [u8], f64)> {
    if motif_table.cyclic_motifs.is_empty() {
        return None;
    }
    let n = seq.len();
    let h_min = (4 * n).div_ceil(5);
    let mask = if motif_table.cyclic_period_mask == 0 {
        u16::MAX
    } else {
        motif_table.cyclic_period_mask
    };
    let (feasible, any_feasible) = feasible_periods(seq, mask, h_min);
    if !any_feasible && motif_table.cyclic_by_period[0].is_empty() {
        return None;
    }
    let mut rows = [[0_u32; 9]; VNTR_KMER_LEN];
    let (mut best_hits, mut best_idx) = (0_u32, usize::MAX);
    let h_min_u32 = u32::try_from(h_min).unwrap_or(u32::MAX);
    score_compiled_cyclic(
        seq,
        motif_table,
        (&feasible, h_min_u32),
        &mut rows,
        (&mut best_hits, &mut best_idx),
    );
    (best_idx < motif_table.cyclic_motifs.len()).then(|| {
        (
            motif_table.cyclic_motifs[best_idx].0.as_slice(),
            usize_to_f64(usize::try_from(best_hits).unwrap_or(0)) / usize_to_f64(n),
        )
    })
}

fn score_compiled_cyclic(
    seq: &[u8],
    table: &CatalogMotifTable,
    (feasible, h_min): (&[bool; VNTR_KMER_LEN + 1], u32),
    rows: &mut [[u32; 9]; VNTR_KMER_LEN],
    (best_hits, best_idx): (&mut u32, &mut usize),
) {
    for p in 1..=VNTR_KMER_LEN {
        let bucket = &table.cyclic_by_period[p];
        if !feasible[p] || bucket.is_empty() {
            continue;
        }
        let block = &mut rows[..p];
        let ub = count_period_block(seq, block);
        if ub < h_min || ub < *best_hits || (ub == *best_hits && bucket[0].idx > *best_idx) {
            continue;
        }
        for e in bucket {
            if ub == *best_hits && e.idx > *best_idx {
                break;
            }
            let hits = if e.table_ok {
                block_cyclic_hits(block, &e.fwd2).max(block_cyclic_hits(block, &e.rev2))
            } else {
                let (_, fwd, rev) = &table.cyclic_motifs[e.idx];
                let h = cyclic_hits_scan(seq, fwd).max(cyclic_hits_scan(seq, rev));
                u32::try_from(h).unwrap_or(u32::MAX)
            };
            if hits > *best_hits || (hits == *best_hits && e.idx < *best_idx) {
                (*best_hits, *best_idx) = (hits, e.idx);
            }
        }
    }
    for e in &table.cyclic_by_period[0] {
        let (_, fwd, rev) = &table.cyclic_motifs[e.idx];
        let hits = u32::try_from(cyclic_hits_scan(seq, fwd).max(cyclic_hits_scan(seq, rev)))
            .unwrap_or(u32::MAX);
        if hits > *best_hits || (hits == *best_hits && e.idx < *best_idx) {
            (*best_hits, *best_idx) = (hits, e.idx);
        }
    }
}

/// `(ok, any)` where `ok[p]` (`1 <= p <= 12`) is whether some period-`p` motif may reach
/// [`ANCHOR_IRR_MIN_PURITY`] (`h >= h_min = ceil(4n/5)`).
///
/// Proof. Let a period-`p` motif `M` (either strand, any phase `f`) hit `seq` (length `n`) at
/// the `h` positions `H`. For every `i < n - p` with `i` and `i + p` both in `H`,
/// `seq[i] = M[(i + f) mod p] = seq[i + p]`, so `i` counts in `lag(p) = #{i < n - p : seq[i] == seq[i + p]}`.
/// At most `n - h` of the `n - p` pairs have `i` outside `H` and at most `n - h` have `i + p`
/// outside `H`, so `lag(p) >= 2h - n - p`, i.e. `lag(p) + n + p >= 2 * h_min`.
fn feasible_periods(
    seq: &[u8],
    period_mask: u16,
    h_min: usize,
) -> ([bool; VNTR_KMER_LEN + 1], bool) {
    let n = seq.len();
    let need2 = h_min << 1;
    let mut ok = [false; VNTR_KMER_LEN + 1];
    let mut any = false;
    for (p, slot) in ok.iter_mut().enumerate().skip(1) {
        if period_mask & (1_u16 << p) == 0 {
            continue;
        }
        let tail = seq.get(p..).unwrap_or_default();
        // `u8` lanes over 255-byte blocks: auto-vectorizes, unlike `filter().count()`.
        let lag: usize = if n <= 255 {
            let block: u8 = seq.iter().zip(tail).map(|(x, y)| u8::from(x == y)).sum();
            usize::from(block)
        } else {
            seq.chunks(255)
                .zip(tail.chunks(255))
                .map(|(a, b)| {
                    let block: u8 = a.iter().zip(b).map(|(x, y)| u8::from(x == y)).sum();
                    usize::from(block)
                })
                .sum()
        };
        if lag + n + p >= need2 {
            *slot = true;
            any = true;
        }
    }
    (ok, any)
}

/// Bitmask of cyclic motif lengths `1..=12` present in `cyclic_motifs`.
pub(crate) fn cyclic_period_mask(cyclic_motifs: &[(Vec<u8>, Vec<u8>, Vec<u8>)]) -> u16 {
    cyclic_motifs
        .iter()
        .filter(|(_, fwd, _)| (1..=VNTR_KMER_LEN).contains(&fwd.len()))
        .fold(0_u16, |m, (_, fwd, _)| m | (1_u16 << fwd.len()))
}

#[inline]
const fn l1_word_mask(k: u32) -> (usize, u64) {
    let w = ((k ^ (k >> 12)) as usize) & L1_MASK;
    let m = (1_u64 << (k & 63)) | (1_u64 << ((k >> 6) & 63));
    (w, m)
}

/// 32 KiB L1-resident word-blocked 2-bit Bloom filter over canonical 12-mers (`empty` if none).
pub(crate) fn kmer12_l1_filter(kmers: impl IntoIterator<Item = u32>) -> Vec<u64> {
    let mut bits = Vec::new();
    for k in kmers {
        if bits.is_empty() {
            bits = vec![0_u64; L1_WORDS];
        }
        let (w, m) = l1_word_mask(k);
        bits[w] |= m;
    }
    bits
}

/// Membership in a `kmer12_bitset` (an empty set holds nothing).
#[inline]
fn has_kmer(bits: &[u64], k: u32) -> bool {
    usize::try_from(k >> 6)
        .ok()
        .and_then(|i| bits.get(i))
        .is_some_and(|w| (w >> (k & 63)) & 1 == 1)
}

/// Fast union-coverage gate using fixed-size slice views so the hot loop has zero bounds checks.
fn vntr_union_reaches_anchor(seq: &[u8], union: &[u64], l1: &[u64]) -> bool {
    let Ok(u_arr): Result<&[u64; UNION_WORDS], _> = union.try_into() else {
        return vntr_12mer_coverage(seq, |k| has_kmer(union, k)) >= ANCHOR_IRR_MIN_PURITY;
    };
    if let Ok(l1_arr) = <&[u64; L1_WORDS]>::try_from(l1) {
        vntr_12mer_coverage(seq, |k| {
            let (w, m) = l1_word_mask(k);
            (l1_arr[w] & m) == m && (u_arr[(k >> 6) as usize] >> (k & 63)) & 1 == 1
        }) >= ANCHOR_IRR_MIN_PURITY
    } else {
        vntr_12mer_coverage(seq, |k| (u_arr[(k >> 6) as usize] >> (k & 63)) & 1 == 1)
            >= ANCHOR_IRR_MIN_PURITY
    }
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
    best_catalog_motif_purity(&rec.seq, motif_table)
        .filter(|&(m, p)| p < min || !super::ref_placed::reference_placed(rec, m, motif_table))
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
/// [`ANCHOR_IRR_MIN_PURITY`], returns `< 0.80` early (`0.0`): callers only test `>= 0.80`.
#[inline]
fn vntr_12mer_coverage(seq: &[u8], contains: impl Fn(u32) -> bool) -> f64 {
    const MASK: u32 = (1 << (2 * VNTR_KMER_LEN)) - 1;
    let n = seq.len();
    let (mut fwd, mut rev, mut run) = (0_u32, 0_u32, 0_usize);
    let (mut covered_until, mut covered_bases) = (0_usize, 0_usize);
    for (idx, &b) in seq.iter().enumerate() {
        let code = BASE_2BIT[usize::from(b)];
        if code >= 4 {
            run = 0;
            continue;
        }
        let c = u32::from(code);
        fwd = ((fwd << 2) | c) & MASK;
        rev = (rev >> 2) | ((c ^ 0b11) << (2 * (VNTR_KMER_LEN - 1)));
        run += 1;
        if run >= VNTR_KMER_LEN && contains(fwd.min(rev)) {
            covered_bases += idx + 1 - (idx + 1 - VNTR_KMER_LEN).max(covered_until);
            covered_until = idx + 1;
        }
        let floor = covered_until.max((idx + 2).saturating_sub(VNTR_KMER_LEN));
        // `covered_bases + n - floor < 0.80 * n` iff `5 * (floor - covered_bases) > n`.
        if floor.saturating_sub(covered_bases).saturating_mul(5) > n {
            return 0.0;
        }
    }
    usize_to_f64(covered_bases) / usize_to_f64(n.max(1))
}

#[cfg(test)]
#[path = "purity_tests.rs"]
mod tests;
