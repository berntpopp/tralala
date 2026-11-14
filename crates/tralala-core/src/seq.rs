//! Dual-bitplane DNA encoding, IUPAC ambiguity algebra, canonical motifs, and rolling k-mers.

use crate::error::CoreError;
use crate::num::u32_to_f64;

/// Default minimum Phred quality threshold (`Q20`) for `hq_mask`.
pub const DEFAULT_MIN_QUAL: u8 = 20;

const TWO_BIT_TO_ASCII: [u8; 4] = *b"ACGT";

/// Maps an unambiguous ASCII base (`A/C/G/T/U`, case-insensitive) to `0..=3`.
#[inline]
#[must_use]
pub const fn base_to_2bit(b: u8) -> Option<u8> {
    match b {
        b'a' | b'A' => Some(0),
        b'c' | b'C' => Some(1),
        b'g' | b'G' => Some(2),
        b't' | b'T' | b'u' | b'U' => Some(3),
        _ => None,
    }
}

/// Normalizes an ASCII nucleotide byte to uppercase `'A'`, `'C'`, `'G'`, `'T'` (`'U'` -> `'T'`), or `'N'`.
#[inline]
#[must_use]
pub const fn normalize_base(b: u8) -> u8 {
    match base_to_2bit(b) {
        Some(code) => TWO_BIT_TO_ASCII[code as usize],
        None => b'N',
    }
}

/// Returns the uppercase Watson-Crick complement of `b` (`A<->T`, `C<->G`, other -> `N`).
#[inline]
#[must_use]
pub const fn complement_base(b: u8) -> u8 {
    match base_to_2bit(b) {
        Some(code) => TWO_BIT_TO_ASCII[(code ^ 0b11) as usize],
        None => b'N',
    }
}

/// Returns the reverse-complement of `seq` as uppercase normalized DNA bytes.
#[must_use]
pub fn revcomp_bytes(seq: &[u8]) -> Vec<u8> {
    seq.iter().rev().map(|&b| complement_base(b)).collect()
}

/// Returns the 4-bit IUPAC allele mask (`A=0b0001, C=0b0010, G=0b0100, T=0b1000`), or `0` if invalid.
#[inline]
#[must_use]
pub const fn iupac_mask(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        b'A' => 0b0001,
        b'C' => 0b0010,
        b'G' => 0b0100,
        b'T' | b'U' => 0b1000,
        b'R' => 0b0101,
        b'Y' => 0b1010,
        b'S' => 0b0110,
        b'W' => 0b1001,
        b'K' => 0b1100,
        b'M' => 0b0011,
        b'B' => 0b1110,
        b'D' => 0b1101,
        b'H' => 0b1011,
        b'V' => 0b0111,
        b'N' => 0b1111,
        _ => 0,
    }
}

/// Expands an IUPAC motif pattern into concrete uppercase `ACGT` motifs in lexicographical order.
pub fn expand_iupac_motifs(
    pattern: &[u8],
    max_combinations: usize,
) -> Result<Vec<Vec<u8>>, CoreError> {
    if pattern.is_empty() {
        return Err(CoreError::InvalidSequence("empty IUPAC motif".to_owned()));
    }
    let mut total = 1_usize;
    let mut masks = Vec::with_capacity(pattern.len());
    for &b in pattern {
        let mask = iupac_mask(b);
        if mask == 0 {
            return Err(CoreError::InvalidSequence(format!(
                "invalid IUPAC symbol {:?}",
                char::from(b)
            )));
        }
        masks.push(mask);
        total = total.saturating_mul(mask.count_ones() as usize);
        if total > max_combinations || max_combinations == 0 {
            return Err(CoreError::IupacExpansionOverflow {
                pattern: String::from_utf8_lossy(pattern).into_owned(),
                max_combinations,
            });
        }
    }

    let mut results = vec![Vec::with_capacity(pattern.len())];
    for mask in masks {
        let mut next = Vec::with_capacity(results.len() * (mask.count_ones() as usize));
        for prefix in &results {
            for (code, &ascii) in TWO_BIT_TO_ASCII.iter().enumerate() {
                if (mask & (1_u8 << code)) != 0 {
                    let mut branch = prefix.clone();
                    branch.push(ascii);
                    next.push(branch);
                }
            }
        }
        results = next;
    }
    Ok(results)
}

struct PlaneSlices<'a> {
    lo: &'a mut [u64],
    hi: &'a mut [u64],
    valid: &'a mut [u64],
    hq: &'a mut [u64],
}

fn encode_planes(seq: &[u8], quals: Option<&[u8]>, min_qual: u8, out: &mut PlaneSlices<'_>) {
    for (idx, &b) in seq.iter().enumerate() {
        if let Some(code) = base_to_2bit(b) {
            let word = idx >> 6;
            let bit = 1_u64 << (idx & 63);
            if (code & 0b01) != 0 {
                out.lo[word] |= bit;
            }
            if (code & 0b10) != 0 {
                out.hi[word] |= bit;
            }
            out.valid[word] |= bit;
            if quals.is_none_or(|q| q[idx] >= min_qual) {
                out.hq[word] |= bit;
            }
        }
    }
}

fn reverse_bitplane_into(src: &[u64], dst: &mut [u64], len: usize) {
    let words = (len + 63) >> 6;
    if words == 0 {
        return;
    }
    for k in 0..words {
        dst[k] = src[words - 1 - k].reverse_bits();
    }
    let rem = len & 63;
    if rem != 0 {
        let shift = 64 - rem;
        for k in 0..words {
            let next = if k + 1 < words { dst[k + 1] } else { 0 };
            dst[k] = (dst[k] >> shift) | (next << rem);
        }
    }
}

#[inline]
fn shifted_word(plane: &[u64], word_idx: usize, word_shift: usize, bit_shift: usize) -> u64 {
    let lo_w = plane.get(word_idx + word_shift).copied().unwrap_or(0);
    if bit_shift == 0 {
        return lo_w;
    }
    let hi_w = plane.get(word_idx + word_shift + 1).copied().unwrap_or(0);
    (lo_w >> bit_shift) | (hi_w << (64 - bit_shift))
}

fn period_purity_planes(lo: &[u64], hi: &[u64], mask: &[u64], len: usize, period: usize) -> f64 {
    if period == 0 || period >= len {
        return 0.0;
    }
    let active_words = (len + 63) >> 6;
    let word_shift = period >> 6;
    let bit_shift = period & 63;
    let mut matches = 0_u32;
    let mut pairs = 0_u32;
    for w in 0..active_words {
        let m_shift = shifted_word(mask, w, word_shift, bit_shift);
        let pair_mask = mask[w] & m_shift;
        if pair_mask != 0 {
            let lo_shift = shifted_word(lo, w, word_shift, bit_shift);
            let hi_shift = shifted_word(hi, w, word_shift, bit_shift);
            let eq = !((lo[w] ^ lo_shift) | (hi[w] ^ hi_shift)) & pair_mask;
            matches += eq.count_ones();
            pairs += pair_mask.count_ones();
        }
    }
    if pairs == 0 {
        0.0
    } else {
        u32_to_f64(matches) / u32_to_f64(pairs)
    }
}

#[inline]
fn bit_is_set(plane: &[u64], len: usize, idx: usize) -> bool {
    idx < len && (plane[idx >> 6] & (1_u64 << (idx & 63))) != 0
}

#[inline]
fn decode_base_at(lo: &[u64], hi: &[u64], valid: &[u64], len: usize, idx: usize) -> Option<u8> {
    if idx >= len {
        return None;
    }
    let word = idx >> 6;
    let shift = idx & 63;
    if ((valid[word] >> shift) & 1) == 0 {
        return Some(b'N');
    }
    let code = (((hi[word] >> shift) & 1) << 1) | ((lo[word] >> shift) & 1);
    #[expect(
        clippy::cast_possible_truncation,
        reason = "code is masked to 2 bits (0..=3)"
    )]
    Some(TWO_BIT_TO_ASCII[code as usize])
}

/// Heap-backed dual-bitplane DNA sequence of arbitrary length.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BitSeq {
    lo: Vec<u64>,
    hi: Vec<u64>,
    valid_mask: Vec<u64>,
    hq_mask: Vec<u64>,
    len: usize,
}

impl BitSeq {
    fn encode_internal(seq: &[u8], quals: Option<&[u8]>, min_qual: u8) -> Self {
        let words = (seq.len() + 63) >> 6;
        let mut lo = vec![0_u64; words];
        let mut hi = vec![0_u64; words];
        let mut valid_mask = vec![0_u64; words];
        let mut hq_mask = vec![0_u64; words];
        encode_planes(
            seq,
            quals,
            min_qual,
            &mut PlaneSlices {
                lo: &mut lo,
                hi: &mut hi,
                valid: &mut valid_mask,
                hq: &mut hq_mask,
            },
        );
        Self {
            lo,
            hi,
            valid_mask,
            hq_mask,
            len: seq.len(),
        }
    }

    /// Encodes `seq` assuming all unambiguous `ACGTU` bases are high-quality.
    #[must_use]
    pub fn from_bases(seq: &[u8]) -> Self {
        Self::encode_internal(seq, None, DEFAULT_MIN_QUAL)
    }

    /// Encodes `seq` and numeric Phred `quals` (`hq_mask = valid & (qual >= min_qual)`).
    pub fn from_bases_and_quals(seq: &[u8], quals: &[u8], min_qual: u8) -> Result<Self, CoreError> {
        if seq.len() != quals.len() {
            return Err(CoreError::InvalidSequence(format!(
                "seq length ({}) != quals length ({})",
                seq.len(),
                quals.len()
            )));
        }
        Ok(Self::encode_internal(seq, Some(quals), min_qual))
    }

    /// Number of encoded bases.
    #[must_use]
    pub const fn len(&self) -> usize {
        self.len
    }

    /// Returns `true` if `len == 0`.
    #[must_use]
    pub const fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// Decodes base at `idx` (`'A'`, `'C'`, `'G'`, `'T'`, or `'N'`).
    #[must_use]
    pub fn get_base(&self, idx: usize) -> Option<u8> {
        decode_base_at(&self.lo, &self.hi, &self.valid_mask, self.len, idx)
    }

    /// Returns `true` if `idx < len` and base is unambiguous `ACGT`.
    #[must_use]
    pub fn is_valid(&self, idx: usize) -> bool {
        bit_is_set(&self.valid_mask, self.len, idx)
    }

    /// Returns `true` if `idx < len`, unambiguous `ACGT`, and `qual >= min_qual`.
    #[must_use]
    pub fn is_hq(&self, idx: usize) -> bool {
        bit_is_set(&self.hq_mask, self.len, idx)
    }

    /// Reconstructs normalized uppercase DNA bytes (`A`, `C`, `G`, `T`, `N`).
    #[must_use]
    pub fn to_bytes(&self) -> Vec<u8> {
        (0..self.len).filter_map(|i| self.get_base(i)).collect()
    }

    /// Computes exact reverse complement in `O(words)` bit operations.
    #[must_use]
    pub fn revcomp(&self) -> Self {
        let words = self.lo.len();
        let mut lo = vec![0_u64; words];
        let mut hi = vec![0_u64; words];
        let mut valid_mask = vec![0_u64; words];
        let mut hq_mask = vec![0_u64; words];
        reverse_bitplane_into(&self.valid_mask, &mut valid_mask, self.len);
        reverse_bitplane_into(&self.hq_mask, &mut hq_mask, self.len);
        reverse_bitplane_into(&self.lo, &mut lo, self.len);
        reverse_bitplane_into(&self.hi, &mut hi, self.len);
        for w in 0..words {
            lo[w] = !lo[w] & valid_mask[w];
            hi[w] = !hi[w] & valid_mask[w];
        }
        Self {
            lo,
            hi,
            valid_mask,
            hq_mask,
            len: self.len,
        }
    }

    /// Fraction of valid `(i, i + period)` base pairs that match in `O(words)` ALU ops.
    #[must_use]
    pub fn period_purity(&self, period: usize) -> f64 {
        period_purity_planes(&self.lo, &self.hi, &self.valid_mask, self.len, period)
    }

    /// Fraction of high-quality `(i, i + period)` base pairs that match in `O(words)` ALU ops.
    #[must_use]
    pub fn hq_period_purity(&self, period: usize) -> f64 {
        period_purity_planes(&self.lo, &self.hi, &self.hq_mask, self.len, period)
    }

    /// Low bitplane words.
    #[must_use]
    pub fn lo_words(&self) -> &[u64] {
        &self.lo
    }

    /// High bitplane words.
    #[must_use]
    pub fn hi_words(&self) -> &[u64] {
        &self.hi
    }

    /// Unambiguous `ACGT` validity mask words.
    #[must_use]
    pub fn valid_words(&self) -> &[u64] {
        &self.valid_mask
    }

    /// High-quality unambiguous `ACGT` mask words.
    #[must_use]
    pub fn hq_words(&self) -> &[u64] {
        &self.hq_mask
    }
}

/// Zero-allocation stack-resident dual-bitplane DNA sequence for reads `<= 256 bp`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PackedRead256 {
    lo: [u64; 4],
    hi: [u64; 4],
    valid_mask: [u64; 4],
    hq_mask: [u64; 4],
    len: u16,
}

impl PackedRead256 {
    /// Maximum supported read length in bases.
    pub const MAX_LEN: usize = 256;

    fn encode_internal(seq: &[u8], quals: Option<&[u8]>, min_qual: u8) -> Result<Self, CoreError> {
        if seq.len() > Self::MAX_LEN {
            return Err(CoreError::InvalidSequence(format!(
                "PackedRead256 supports up to {} bp, got {}",
                Self::MAX_LEN,
                seq.len()
            )));
        }
        #[expect(
            clippy::cast_possible_truncation,
            reason = "seq.len() <= 256 fits losslessly in u16"
        )]
        let len = seq.len() as u16;
        let mut lo = [0_u64; 4];
        let mut hi = [0_u64; 4];
        let mut valid_mask = [0_u64; 4];
        let mut hq_mask = [0_u64; 4];
        encode_planes(
            seq,
            quals,
            min_qual,
            &mut PlaneSlices {
                lo: &mut lo,
                hi: &mut hi,
                valid: &mut valid_mask,
                hq: &mut hq_mask,
            },
        );
        Ok(Self {
            lo,
            hi,
            valid_mask,
            hq_mask,
            len,
        })
    }

    /// Encodes `seq` (`<= 256 bp`) assuming all unambiguous `ACGTU` bases are high-quality.
    pub fn from_bases(seq: &[u8]) -> Result<Self, CoreError> {
        Self::encode_internal(seq, None, DEFAULT_MIN_QUAL)
    }

    /// Encodes `seq` (`<= 256 bp`) with numeric Phred `quals`.
    pub fn from_bases_and_quals(seq: &[u8], quals: &[u8], min_qual: u8) -> Result<Self, CoreError> {
        if seq.len() != quals.len() {
            return Err(CoreError::InvalidSequence(format!(
                "seq length ({}) != quals length ({})",
                seq.len(),
                quals.len()
            )));
        }
        Self::encode_internal(seq, Some(quals), min_qual)
    }

    /// Number of encoded bases.
    #[must_use]
    pub const fn len(&self) -> usize {
        self.len as usize
    }

    /// Returns `true` if `len == 0`.
    #[must_use]
    pub const fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// Decodes base at `idx`.
    #[must_use]
    pub fn get_base(&self, idx: usize) -> Option<u8> {
        decode_base_at(&self.lo, &self.hi, &self.valid_mask, self.len(), idx)
    }

    /// Returns `true` if `idx < len` and unambiguous `ACGT`.
    #[must_use]
    pub fn is_valid(&self, idx: usize) -> bool {
        bit_is_set(&self.valid_mask, self.len(), idx)
    }

    /// Returns `true` if `idx < len`, unambiguous `ACGT`, and `qual >= min_qual`.
    #[must_use]
    pub fn is_hq(&self, idx: usize) -> bool {
        bit_is_set(&self.hq_mask, self.len(), idx)
    }

    /// Reconstructs normalized uppercase DNA bytes.
    #[must_use]
    pub fn to_bytes(&self) -> Vec<u8> {
        (0..self.len()).filter_map(|i| self.get_base(i)).collect()
    }

    /// Computes exact reverse complement in `O(1)` stack word ops.
    #[must_use]
    pub fn revcomp(&self) -> Self {
        let len = self.len();
        let words = (len + 63) >> 6;
        let mut lo = [0_u64; 4];
        let mut hi = [0_u64; 4];
        let mut valid_mask = [0_u64; 4];
        let mut hq_mask = [0_u64; 4];
        reverse_bitplane_into(&self.valid_mask, &mut valid_mask, len);
        reverse_bitplane_into(&self.hq_mask, &mut hq_mask, len);
        reverse_bitplane_into(&self.lo, &mut lo, len);
        reverse_bitplane_into(&self.hi, &mut hi, len);
        for w in 0..words {
            lo[w] = !lo[w] & valid_mask[w];
            hi[w] = !hi[w] & valid_mask[w];
        }
        Self {
            lo,
            hi,
            valid_mask,
            hq_mask,
            len: self.len,
        }
    }

    /// Fraction of valid `(i, i + period)` base pairs that match.
    #[must_use]
    pub fn period_purity(&self, period: usize) -> f64 {
        period_purity_planes(&self.lo, &self.hi, &self.valid_mask, self.len(), period)
    }

    /// Fraction of high-quality `(i, i + period)` base pairs that match.
    #[must_use]
    pub fn hq_period_purity(&self, period: usize) -> f64 {
        period_purity_planes(&self.lo, &self.hi, &self.hq_mask, self.len(), period)
    }

    /// Low bitplane words (`[u64; 4]`).
    #[must_use]
    pub const fn lo_words(&self) -> &[u64; 4] {
        &self.lo
    }

    /// High bitplane words (`[u64; 4]`).
    #[must_use]
    pub const fn hi_words(&self) -> &[u64; 4] {
        &self.hi
    }

    /// Validity mask words (`[u64; 4]`).
    #[must_use]
    pub const fn valid_words(&self) -> &[u64; 4] {
        &self.valid_mask
    }

    /// High-quality mask words (`[u64; 4]`).
    #[must_use]
    pub const fn hq_words(&self) -> &[u64; 4] {
        &self.hq_mask
    }
}

/// Reduces tandem multiples to their shortest primitive repeat root (e.g. `"CGGCGG"` -> `"CGG"`).
#[must_use]
pub fn primitive_motif(motif: &[u8]) -> &[u8] {
    let n = motif.len();
    if n <= 1 {
        return motif;
    }
    for p in 1..n {
        if n.is_multiple_of(p) {
            let prefix = &motif[..p];
            let all_equal = motif[p..].chunks_exact(p).all(|chunk| {
                chunk
                    .iter()
                    .zip(prefix)
                    .all(|(&a, &b)| normalize_base(a) == normalize_base(b))
            });
            if all_equal {
                return prefix;
            }
        }
    }
    motif
}

fn smallest_rotation(s: &[u8]) -> Vec<u8> {
    let n = s.len();
    let mut best: Option<Vec<u8>> = None;
    for r in 0..n {
        let mut rot = Vec::with_capacity(n);
        rot.extend_from_slice(&s[r..]);
        rot.extend_from_slice(&s[..r]);
        if best.as_ref().is_none_or(|cur| rot < *cur) {
            best = Some(rot);
        }
    }
    best.unwrap_or_default()
}

/// Computes the canonical repeat motif: primitive-reduced, uppercase, lexicographically
/// smallest rotation across forward and reverse-complement strands.
#[must_use]
pub fn canonical_motif(motif: &[u8]) -> Vec<u8> {
    if motif.is_empty() {
        return Vec::new();
    }
    let norm: Vec<u8> = motif.iter().copied().map(normalize_base).collect();
    let prim = primitive_motif(&norm);
    let rc = revcomp_bytes(prim);
    let min_fwd = smallest_rotation(prim);
    let min_rc = smallest_rotation(&rc);
    if min_rc < min_fwd { min_rc } else { min_fwd }
}

/// Calls `f(start_pos, canonical_2bit_kmer, is_reverse)` for every unambiguous `k`-mer (`1 <= k <= 32`).
pub fn for_each_canonical_kmer(seq: &[u8], k: usize, mut f: impl FnMut(usize, u64, bool)) {
    if k == 0 || k > 32 || seq.len() < k {
        return;
    }
    let mask = if k == 32 {
        u64::MAX
    } else {
        (1_u64 << (2 * k)) - 1
    };
    let rev_shift = 2 * (k - 1);
    let mut fwd = 0_u64;
    let mut rev = 0_u64;
    let mut valid_run = 0_usize;

    for (idx, &b) in seq.iter().enumerate() {
        if let Some(code) = base_to_2bit(b) {
            let c64 = u64::from(code);
            let comp = c64 ^ 0b11;
            fwd = ((fwd << 2) | c64) & mask;
            rev = (rev >> 2) | (comp << rev_shift);
            valid_run += 1;
            if valid_run >= k {
                let start = idx + 1 - k;
                if rev < fwd {
                    f(start, rev, true);
                } else {
                    f(start, fwd, false);
                }
            }
        } else {
            valid_run = 0;
            fwd = 0;
            rev = 0;
        }
    }
}
