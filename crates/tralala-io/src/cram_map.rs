//! `CRAM` compression header, slice header and data-series encodings (`CRAM` 3.0/3.1
//! specification §8.4-8.5 and §13), read for the slice decoder (`cram_lite`). Written from the
//! specification. Reading an encoding it lacks fails: with [`Enc::Unknown`] the caller then
//! decodes the slice with `noodles`, with [`Enc::Unreadable`] the file cannot be read.

use std::borrow::Cow;
use std::io::Result;

use rustc_hash::{FxHashMap, FxHashSet};

use crate::cram_blocks::{itf8, ltf8};
use crate::rans_nx16::{Src, bad, unsupported};

/// One data-series or tag encoding; `I` names an external block (content id, then its index).
#[derive(Clone, Debug)]
pub(crate) enum Enc<I> {
    Null,
    External(I),
    Huffman(Huffman),
    ByteArrayLen(Box<(Self, Self)>),
    ByteArrayStop(u8, I),
    Beta {
        offset: i32,
        bits: u32,
    },
    Unknown,
    /// Codec number `GOLOMB` (2), `SUBEXP` (7) or `GOLOMB_RICE` (8), which `noodles` panics on, or
    /// one the specification does not have.
    Unreadable(i32),
}

/// Canonical Huffman code: 0-bit constant fast path, 8-bit MSB peek LUT, and canonical fallback.
#[derive(Clone, Debug)]
pub(crate) struct Huffman {
    const_sym: Option<i32>,
    lut8: Option<Box<[(i32, u8); 256]>>,
    /// `(length, symbol, code)`.
    codes: Vec<(u32, i32, u32)>,
}

impl Huffman {
    fn new(symbols: &[i32], lens: &[i32]) -> Result<Self> {
        if symbols.len() != lens.len() || symbols.is_empty() {
            return Err(bad("Huffman alphabet"));
        }
        let mut codes: Vec<(u32, i32, u32)> = symbols
            .iter()
            .zip(lens)
            .map(|(&s, &l)| u32::try_from(l).map(|l| (l, s, 0)))
            .collect::<std::result::Result<_, _>>()
            .map_err(|_| bad("Huffman length"))?;
        codes.sort_unstable();
        if codes[0].0 == 0 && codes.len() > 1 {
            return Err(bad("Huffman length"));
        }
        let (mut code, mut prev) = (0_u64, codes[0].0);
        for c in &mut codes {
            if c.0 > 31 {
                return Err(bad("Huffman length"));
            }
            code <<= c.0 - prev;
            if code >= (1_u64 << c.0) {
                return Err(bad("Huffman code overflow"));
            }
            (c.2, prev) = (u32::try_from(code).map_err(|_| bad("Huffman code"))?, c.0);
            code += 1;
        }
        let const_sym = (codes.len() == 1 && codes[0].0 == 0).then_some(codes[0].1);
        let lut8 = if const_sym.is_some() || !codes.iter().any(|c| (1..=8).contains(&c.0)) {
            None
        } else {
            let mut tbl = Box::new([(0_i32, 0_u8); 256]);
            for &(len, sym, cw) in &codes {
                if (1..=8).contains(&len) {
                    let shift = 8 - len;
                    let base = usize::try_from(cw << shift).unwrap_or(256);
                    let span = 1_usize << shift;
                    if let Some(sl) = tbl.get_mut(base..base + span) {
                        sl.fill((sym, u8::try_from(len).unwrap_or(0)));
                    }
                }
            }
            Some(tbl)
        };
        Ok(Self {
            const_sym,
            lut8,
            codes,
        })
    }
}

/// The error of reading a value of the kind `what` with `enc`.
fn cannot_read<I>(enc: &Enc<I>, what: &str) -> std::io::Error {
    match enc {
        Enc::Unknown => unsupported("GAMMA encoding"),
        Enc::Unreadable(codec) => std::io::Error::other(format!(
            "CRAM encoding {codec} is not supported; rewrite the file with samtools view -C"
        )),
        _ => bad(what),
    }
}

impl<I> Enc<I> {
    /// The same encoding with every block id mapped by `f`.
    pub(crate) fn map_ids<J>(&self, f: &impl Fn(&I) -> J) -> Enc<J> {
        match self {
            Self::Null => Enc::Null,
            Self::External(i) => Enc::External(f(i)),
            Self::Huffman(h) => Enc::Huffman(h.clone()),
            Self::ByteArrayLen(b) => Enc::ByteArrayLen(Box::new((b.0.map_ids(f), b.1.map_ids(f)))),
            Self::ByteArrayStop(s, i) => Enc::ByteArrayStop(*s, f(i)),
            Self::Beta { offset, bits } => Enc::Beta {
                offset: *offset,
                bits: *bits,
            },
            Self::Unknown => Enc::Unknown,
            Self::Unreadable(codec) => Enc::Unreadable(*codec),
        }
    }

    /// Adds the external blocks it reads to `out`; `true` when it reads (or, unknown, may
    /// read) the core bit stream, so it is never left unread.
    pub(crate) fn blocks<'e>(&'e self, out: &mut Vec<&'e I>) -> bool {
        match self {
            Self::Null => false,
            Self::Unknown | Self::Unreadable(_) => true,
            Self::External(i) | Self::ByteArrayStop(_, i) => {
                out.push(i);
                false
            }
            Self::Huffman(h) => h.codes.iter().any(|c| c.0 > 0),
            Self::ByteArrayLen(b) => b.0.blocks(out) | b.1.blocks(out),
            Self::Beta { bits, .. } => *bits > 0,
        }
    }
}

fn itf8_array(src: &mut Src<'_>) -> Result<Vec<i32>> {
    let n = usize::try_from(itf8(src)?).map_err(|_| bad("array length"))?;
    (0..n).map(|_| itf8(src)).collect()
}

/// An encoding: codec id, parameter length, parameters.
fn read_enc(src: &mut Src<'_>) -> Result<Enc<i32>> {
    let codec = itf8(src)?;
    let len = usize::try_from(itf8(src)?).map_err(|_| bad("encoding length"))?;
    let mut p = Src(src.take(len)?);
    Ok(match codec {
        0 => Enc::Null,
        1 => Enc::External(itf8(&mut p)?),
        3 => {
            let symbols = itf8_array(&mut p)?;
            Enc::Huffman(Huffman::new(&symbols, &itf8_array(&mut p)?)?)
        }
        4 => Enc::ByteArrayLen(Box::new((read_enc(&mut p)?, read_enc(&mut p)?))),
        5 => Enc::ByteArrayStop(p.u8()?, itf8(&mut p)?),
        6 => Enc::Beta {
            offset: itf8(&mut p)?,
            bits: u32::try_from(itf8(&mut p)?).map_err(|_| bad("beta bits"))?,
        },
        9 => Enc::Unknown,
        other => Enc::Unreadable(other),
    })
}

/// A tag line entry: tag name and `BAM` value type.
pub(crate) type TagKey = [u8; 3];

/// The parsed compression header.
#[derive(Debug)]
pub(crate) struct CompressionMap {
    pub(crate) names_stored: bool,
    pub(crate) ap_delta: bool,
    pub(crate) ref_required: bool,
    /// Read base for each reference base (`ACGTN`) and substitution code.
    pub(crate) subst: [[u8; 4]; 5],
    pub(crate) tag_lines: Vec<Vec<TagKey>>,
    pub(crate) series: FxHashMap<[u8; 2], Enc<i32>>,
    pub(crate) tags: FxHashMap<i32, Enc<i32>>,
}

/// The read base of each substitution code for each reference base (§10.6.4).
fn substitution_matrix(sm: &[u8]) -> [[u8; 4]; 5] {
    const BASES: [u8; 5] = *b"ACGTN";
    let mut out = [[b'N'; 4]; 5];
    for (ri, (&byte, row)) in sm.iter().zip(&mut out).enumerate() {
        let alts = BASES.iter().enumerate().filter(|&(i, _)| i != ri);
        for (k, (_, &alt)) in alts.enumerate() {
            let code = (byte >> (6 - 2 * k)) & 3;
            row[usize::from(code)] = alt;
        }
    }
    out
}

/// Tag lines of the `TD` dictionary: `NUL`-terminated runs of 3-byte tag keys.
fn tag_lines(td: &[u8]) -> Vec<Vec<TagKey>> {
    let mut lines: Vec<Vec<TagKey>> = td
        .split(|&b| b == 0)
        .map(|l| l.as_chunks::<3>().0.to_vec())
        .collect();
    if td.last() == Some(&0) {
        lines.pop();
    }
    lines
}

fn read_preservation(src: &mut Src<'_>, map: &mut CompressionMap) -> Result<()> {
    let len = usize::try_from(itf8(src)?).map_err(|_| bad("map length"))?;
    let mut p = Src(src.take(len)?);
    let mut sm = None;
    for _ in 0..itf8(&mut p)? {
        let key = p.take(2)?;
        match key {
            b"RN" => map.names_stored = p.u8()? != 0,
            b"AP" => map.ap_delta = p.u8()? != 0,
            b"RR" => map.ref_required = p.u8()? != 0,
            b"SM" => sm = Some(substitution_matrix(p.take(5)?)),
            b"TD" => {
                let n = usize::try_from(itf8(&mut p)?).map_err(|_| bad("TD length"))?;
                map.tag_lines = tag_lines(p.take(n)?);
            }
            _ => return Err(bad("preservation map key")),
        }
    }
    map.subst = sm.ok_or_else(|| bad("no substitution matrix"))?;
    Ok(())
}

impl CompressionMap {
    /// Parses the (decompressed) compression header block.
    pub(crate) fn parse(data: &[u8]) -> Result<Self> {
        let mut map = Self {
            names_stored: true,
            ap_delta: true,
            ref_required: true,
            subst: [[b'N'; 4]; 5],
            tag_lines: Vec::new(),
            series: FxHashMap::default(),
            tags: FxHashMap::default(),
        };
        let mut src = Src(data);
        read_preservation(&mut src, &mut map)?;
        let len = usize::try_from(itf8(&mut src)?).map_err(|_| bad("map length"))?;
        let mut p = Src(src.take(len)?);
        for _ in 0..itf8(&mut p)? {
            let key = p.take(2)?;
            map.series.insert([key[0], key[1]], read_enc(&mut p)?);
        }
        let len = usize::try_from(itf8(&mut src)?).map_err(|_| bad("map length"))?;
        let mut p = Src(src.take(len)?);
        for _ in 0..itf8(&mut p)? {
            let key = itf8(&mut p)?;
            map.tags.insert(key, read_enc(&mut p)?);
        }
        Ok(map)
    }

    /// External block ids every series but `skip` and every tag `keep_tag` accepts read.
    pub(crate) fn used_blocks(
        &self,
        skip: &[[u8; 2]],
        keep_tag: impl Fn(i32) -> bool,
    ) -> FxHashSet<i32> {
        let series = self.series.iter().filter(|(k, _)| !skip.contains(k));
        let tags = self.tags.iter().filter(|(k, _)| keep_tag(**k));
        let mut ids = Vec::new();
        for e in series.map(|(_, e)| e).chain(tags.map(|(_, e)| e)) {
            e.blocks(&mut ids);
        }
        ids.into_iter().copied().collect()
    }
}

/// `true` when reading `e` can be left out: it reads no core bits and only external blocks
/// outside `used`.
pub(crate) fn skippable(e: &Enc<i32>, used: &FxHashSet<i32>) -> bool {
    let mut ids = Vec::new();
    !e.blocks(&mut ids) && ids.iter().all(|i| !used.contains(i))
}

/// The slice header fields the light decoder uses (§8.5).
#[derive(Debug)]
pub(crate) struct SliceHeader {
    /// `-1`: unmapped records only; `-2`: several references.
    pub(crate) ref_id: i32,
    pub(crate) start: i32,
    pub(crate) span: i32,
    pub(crate) records: usize,
    pub(crate) counter: u64,
    /// Content id of the embedded reference block (`-1`: none).
    pub(crate) embedded_ref: i32,
    pub(crate) md5: [u8; 16],
}

/// Most records accepted in a slice, whose count drives allocations before any record is read
/// (`samtools` writes 10,000, and 100,000 with its `archive` profile).
const MAX_SLICE_RECORDS: usize = 1 << 22;

impl SliceHeader {
    pub(crate) fn parse(data: &[u8]) -> Result<Self> {
        let mut src = Src(data);
        let (ref_id, start, span) = (itf8(&mut src)?, itf8(&mut src)?, itf8(&mut src)?);
        let records = usize::try_from(itf8(&mut src)?)
            .ok()
            .filter(|&n| n <= MAX_SLICE_RECORDS)
            .ok_or_else(|| bad("record count"))?;
        let counter = ltf8(&mut src)?;
        itf8(&mut src)?;
        itf8_array(&mut src)?;
        let embedded_ref = itf8(&mut src)?;
        let md5 = src.take(16)?.try_into().map_err(|_| bad("slice MD5"))?;
        Ok(Self {
            ref_id,
            start,
            span,
            records,
            counter,
            embedded_ref,
            md5,
        })
    }
}

/// Bit reader over the core block, most significant bit first.
struct Bits<'b> {
    src: &'b [u8],
    at: usize,
}

impl Bits<'_> {
    fn bit(&mut self) -> Result<u32> {
        let byte = self
            .src
            .get(self.at >> 3)
            .ok_or_else(|| bad("core block end"))?;
        let b = (byte >> (7 - (self.at & 7))) & 1;
        self.at += 1;
        Ok(u32::from(b))
    }

    fn bits(&mut self, n: u32) -> Result<u32> {
        (0..n).try_fold(0, |v, _| Ok((v << 1) | self.bit()?))
    }
}

/// The decompressed blocks of one slice and a read cursor into each.
pub(crate) struct Streams<'b> {
    core: Bits<'b>,
    ext: Vec<&'b [u8]>,
}

impl<'b> Streams<'b> {
    /// `ext[i]`: the bytes of the block resolved encodings call `i`.
    pub(crate) fn new(core: &'b [u8], ext: Vec<&'b [u8]>) -> Self {
        Self {
            core: Bits { src: core, at: 0 },
            ext,
        }
    }

    /// `Ok` when every core byte was read (the last one's spare bits are padding): a slice
    /// whose core stream we may have misread is left to `noodles`, not given as shifted records.
    pub(crate) fn core_consumed(&self) -> Result<()> {
        if self.core.at.div_ceil(8) == self.core.src.len() {
            Ok(())
        } else {
            Err(unsupported("core block not consumed exactly"))
        }
    }

    #[inline]
    fn take(&mut self, i: usize, n: usize) -> Result<&'b [u8]> {
        let s = self.ext.get_mut(i).ok_or_else(|| bad("external block"))?;
        let (head, tail) = s
            .split_at_checked(n)
            .ok_or_else(|| bad("external block end"))?;
        *s = tail;
        Ok(head)
    }

    #[inline]
    fn huffman(&mut self, h: &Huffman) -> Result<i32> {
        if let Some(sym) = h.const_sym {
            return Ok(sym);
        }
        if let Some(lut) = &h.lut8
            && self.core.at + 8 <= self.core.src.len() << 3
        {
            let byte_idx = self.core.at >> 3;
            let bit_off = self.core.at & 7;
            let peek8 = if bit_off == 0 {
                self.core.src[byte_idx]
            } else {
                (self.core.src[byte_idx] << bit_off)
                    | (self.core.src[byte_idx + 1] >> (8 - bit_off))
            };
            let (sym, len) = lut[usize::from(peek8)];
            if len != 0 {
                self.core.at += usize::from(len);
                return Ok(sym);
            }
        }
        self.huffman_slow(h)
    }

    fn huffman_slow(&mut self, h: &Huffman) -> Result<i32> {
        let (mut code, mut len, mut at) = (0_u32, 0_u32, 0_usize);
        loop {
            while let Some(&(l, sym, c)) = h.codes.get(at)
                && l == len
            {
                if c == code {
                    return Ok(sym);
                }
                at += 1;
            }
            if at >= h.codes.len() {
                return Err(bad("Huffman code"));
            }
            code = (code << 1) | self.core.bit()?;
            len += 1;
        }
    }

    /// An integer value.
    #[inline]
    pub(crate) fn int(&mut self, e: &Enc<usize>) -> Result<i32> {
        match e {
            Enc::External(i) => {
                let s = self.ext.get(*i).ok_or_else(|| bad("external block"))?;
                let mut src = Src(s);
                let v = itf8(&mut src)?;
                self.ext[*i] = src.0;
                Ok(v)
            }
            Enc::Huffman(h) => self.huffman(h),
            Enc::Beta { offset, bits } => {
                let v = self.core.bits(*bits)?;
                Ok(v.cast_signed().wrapping_sub(*offset))
            }
            _ => Err(cannot_read(e, "integer encoding")),
        }
    }

    /// A byte value.
    #[inline]
    pub(crate) fn byte(&mut self, e: &Enc<usize>) -> Result<u8> {
        match e {
            Enc::External(i) => Ok(self.take(*i, 1)?[0]),
            _ => u8::try_from(self.int(e)?).map_err(|_| bad("byte value")),
        }
    }

    /// `n` byte values.
    pub(crate) fn bytes_n(&mut self, e: &Enc<usize>, n: usize) -> Result<Cow<'b, [u8]>> {
        match e {
            Enc::External(i) => self.take(*i, n).map(Cow::from),
            _ => (0..n)
                .map(|_| self.byte(e))
                .collect::<Result<Vec<u8>>>()
                .map(Cow::from),
        }
    }

    /// A byte-array value.
    pub(crate) fn array(&mut self, enc: &Enc<usize>) -> Result<Cow<'b, [u8]>> {
        match enc {
            Enc::ByteArrayLen(parts) => {
                let len = self.int(&parts.0)?;
                let len = usize::try_from(len).map_err(|_| bad("array length"))?;
                self.bytes_n(&parts.1, len)
            }
            Enc::ByteArrayStop(stop, block) => {
                let rest = self.ext.get(*block).ok_or_else(|| bad("external block"))?;
                let len = rest.iter().position(|b| b == stop);
                let len = len.ok_or_else(|| bad("no stop byte"))?;
                let value = self.take(*block, len + 1)?;
                Ok(Cow::from(&value[..len]))
            }
            _ => Err(cannot_read(enc, "byte array encoding")),
        }
    }
}

#[cfg(test)]
#[path = "cram_map_tests.rs"]
mod tests;
