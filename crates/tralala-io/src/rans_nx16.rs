//! rANS Nx16 decoder (`CRAMcodecs` §4): order 0/1 with 4 or 32 states, plus the `STRIPE`,
//! `RLE`, `PACK` and `CAT` transforms. Written from the specification; symbols are found with
//! one cumulative-frequency-to-symbol table per context (O(1) per decoded byte).

use std::io::{Error, ErrorKind, Result};

const ORDER: u8 = 1;
const N32: u8 = 4;
const STRIPE: u8 = 8;
const NO_SIZE: u8 = 16;
const CAT: u8 = 32;
const RLE: u8 = 64;
const PACK: u8 = 128;
const LOWER: u32 = 1 << 15;
/// Largest output accepted for one stream (guards a corrupt length against a huge allocation).
const MAX_LEN: usize = 1 << 30;
/// Largest uncompressed order-1 frequency table accepted (`256 * 256 * 5 + 1024 < 512 KiB`).
const MAX_O1_TABLE_LEN: usize = 1 << 19;

/// Corrupt (or crafted) `CRAM` data: no decoder is to be tried on it.
pub(crate) fn bad(what: &str) -> Error {
    Error::new(ErrorKind::InvalidData, format!("corrupt CRAM data: {what}"))
}

/// A valid codec or encoding that only `noodles` reads: the caller falls back to it.
pub(crate) fn unsupported(what: &str) -> Error {
    Error::new(ErrorKind::Unsupported, format!("CRAM {what}"))
}

/// Byte cursor over a compressed stream.
pub(crate) struct Src<'a>(pub(crate) &'a [u8]);

impl<'a> Src<'a> {
    pub(crate) fn take(&mut self, n: usize) -> Result<&'a [u8]> {
        let (head, tail) = self.0.split_at_checked(n).ok_or_else(|| bad("truncated"))?;
        self.0 = tail;
        Ok(head)
    }
    pub(crate) fn u8(&mut self) -> Result<u8> {
        Ok(self.take(1)?[0])
    }
    fn u16(&mut self) -> Result<u32> {
        let b = self.take(2)?;
        Ok(u32::from(u16::from_le_bytes([b[0], b[1]])))
    }
    pub(crate) fn u32(&mut self) -> Result<u32> {
        let b = self.take(4)?;
        Ok(u32::from_le_bytes([b[0], b[1], b[2], b[3]]))
    }
    /// `uint7`: big-endian 7-bit groups, high bit set on all but the last.
    pub(crate) fn uint7(&mut self) -> Result<u32> {
        let mut v = 0_u32;
        for _ in 0..5 {
            let c = self.u8()?;
            v = (v << 7) | u32::from(c & 0x7f);
            if c & 0x80 == 0 {
                return Ok(v);
            }
        }
        Err(bad("uint7 too long"))
    }
    fn len7_bounded(&mut self, max_len: usize) -> Result<usize> {
        let n = usize::try_from(self.uint7()?).map_err(|_| bad("length"))?;
        if n > max_len.min(MAX_LEN) {
            return Err(bad("length too large"));
        }
        Ok(n)
    }
}

/// Decodes one rANS Nx16 stream with every internal allocation capped against `max_len`
/// (at most `MAX_LEN`); `fallback_len` is used only when the stream sets `NO_SIZE`.
pub(crate) fn decode_bounded(src: &[u8], fallback_len: usize, max_len: usize) -> Result<Vec<u8>> {
    let t0 = crate::io_stats::dbg_enabled().then(std::time::Instant::now);
    let out = decode_from(&mut Src(src), fallback_len, max_len.min(MAX_LEN), true)?;
    let ns = t0.map_or(0, |t| {
        u64::try_from(t.elapsed().as_nanos()).unwrap_or(u64::MAX)
    });
    crate::io_stats::add_cram_rans_nx16(src.len(), out.len(), ns);
    Ok(out)
}

/// Test-only compatibility wrapper (`len > 0` caps allocations at `len`; `len == 0` allows
/// self-sized streams up to `MAX_LEN` for existing `cram_blocks_tests` fixtures).
#[cfg(test)]
pub(crate) fn decode(src: &[u8], len: usize) -> Result<Vec<u8>> {
    let max_len = if len == 0 { MAX_LEN } else { len };
    decode_bounded(src, len, max_len)
}

fn decode_from(src: &mut Src<'_>, len: usize, max_len: usize, stripe_ok: bool) -> Result<Vec<u8>> {
    let flags = src.u8()?;
    let len = if flags & NO_SIZE == 0 {
        src.len7_bounded(max_len)?
    } else if len > max_len {
        return Err(bad("length too large"));
    } else {
        len
    };
    if flags & STRIPE != 0 {
        if !stripe_ok {
            return Err(bad("nested stripes"));
        }
        return decode_stripe(src, len);
    }
    let pack = if flags & PACK != 0 {
        Some(pack_meta(src, len)?)
    } else {
        None
    };
    let packed_len = pack.as_ref().map_or(len, |p| p.1);
    let rle = if flags & RLE != 0 {
        Some(rle_meta(
            src,
            packed_len,
            if flags & N32 != 0 { 32 } else { 4 },
        )?)
    } else {
        None
    };
    let lit_len = rle.as_ref().map_or(packed_len, |r| r.1);
    let mut out = if flags & CAT != 0 {
        src.take(lit_len)?.to_vec()
    } else if flags & ORDER != 0 {
        decode_o1(src, lit_len, if flags & N32 != 0 { 32 } else { 4 })?
    } else {
        decode_o0(src, lit_len, if flags & N32 != 0 { 32 } else { 4 })?
    };
    if let Some((meta, _)) = rle {
        out = unrle(&out, &meta, packed_len)?;
    }
    if let Some((syms, _)) = pack {
        out = unpack(&out, &syms, len)?;
    }
    Ok(out)
}

fn decode_stripe(src: &mut Src<'_>, len: usize) -> Result<Vec<u8>> {
    let x = usize::from(src.u8()?);
    if x == 0 {
        return Err(bad("zero stripes"));
    }
    let comp_lens = (0..x)
        .map(|_| src.len7_bounded(src.0.len()))
        .collect::<Result<Vec<_>>>()?;
    let total_comp = comp_lens
        .iter()
        .try_fold(0_usize, |acc, &c| acc.checked_add(c))
        .ok_or_else(|| bad("stripe length overflow"))?;
    if total_comp > src.0.len() {
        return Err(bad("truncated"));
    }
    let mut out = vec![0_u8; len];
    for (j, comp_len) in comp_lens.into_iter().enumerate() {
        let ulen = len.div_euclid(x) + usize::from(j < len.rem_euclid(x));
        let part = decode_from(&mut Src(src.take(comp_len)?), ulen, ulen, false)?;
        let lane = out.iter_mut().skip(j).step_by(x);
        if part.len() != ulen {
            return Err(bad("stripe length"));
        }
        lane.zip(part).for_each(|(o, b)| *o = b);
    }
    Ok(out)
}

fn expected_packed_len(sym_count: usize, len: usize) -> Result<usize> {
    let per = match sym_count {
        1 => return Ok(0),
        2 => 8,
        3..=4 => 4,
        5..=16 => 2,
        _ => return Err(bad("pack symbol count")),
    };
    Ok(len.div_ceil(per))
}

/// `PACK` metadata: the symbol map and the strictly validated packed length.
fn pack_meta(src: &mut Src<'_>, len: usize) -> Result<(Vec<u8>, usize)> {
    let n = usize::from(src.u8()?);
    let expected = expected_packed_len(n, len)?;
    let syms = src.take(n)?.to_vec();
    let packed_len = src.len7_bounded(expected)?;
    if packed_len != expected {
        return Err(bad("pack length mismatch"));
    }
    Ok((syms, packed_len))
}

fn unpack(data: &[u8], syms: &[u8], len: usize) -> Result<Vec<u8>> {
    let per = match syms.len() {
        1 => return Ok(vec![syms[0]; len]),
        2 => 8,
        3..=4 => 4,
        5..=16 => 2,
        _ => return Err(bad("pack symbol count")),
    };
    let bits = 8_usize.div_euclid(per);
    let mask = (1_u8 << bits) - 1;
    let mut out = Vec::with_capacity(len);
    for i in 0..len {
        let b = *data
            .get(i.div_euclid(per))
            .ok_or_else(|| bad("pack truncated"))?;
        let k = (b >> ((i % per) * bits)) & mask;
        out.push(*syms.get(usize::from(k)).ok_or_else(|| bad("pack symbol"))?);
    }
    Ok(out)
}

/// `RLE` metadata (decompressed) and the literal length, both bounded against `packed_len`.
fn rle_meta(src: &mut Src<'_>, packed_len: usize, n: usize) -> Result<(Vec<u8>, usize)> {
    let meta_raw = src.uint7()?;
    let is_raw = meta_raw & 1 != 0;
    let meta_ulen = usize::try_from(meta_raw >> 1).map_err(|_| bad("length"))?;
    let lit_len = src.len7_bounded(packed_len)?;
    // Header is at most 1 + 256 bytes; each literal consumes at most one 5-byte uint7 run length.
    let max_meta = 257_usize
        .saturating_add(lit_len.saturating_mul(5))
        .min(MAX_LEN);
    if meta_ulen > max_meta {
        return Err(bad("RLE metadata length too large"));
    }
    let meta = if is_raw {
        src.take(meta_ulen)?.to_vec()
    } else {
        let comp_len = src.len7_bounded(src.0.len())?;
        decode_o0(&mut Src(src.take(comp_len)?), meta_ulen, n)?
    };
    Ok((meta, lit_len))
}

fn unrle(lit: &[u8], meta: &[u8], len: usize) -> Result<Vec<u8>> {
    let mut m = Src(meta);
    let n = match m.u8()? {
        0 => 256,
        n => usize::from(n),
    };
    let mut is_run = [false; 256];
    for &s in m.take(n)? {
        is_run[usize::from(s)] = true;
    }
    let mut out = Vec::with_capacity(len);
    for &b in lit {
        let run = if is_run[usize::from(b)] {
            m.len7_bounded(len)?
        } else {
            0
        };
        if run >= len.saturating_sub(out.len()) {
            return Err(bad("RLE overrun"));
        }
        out.extend(std::iter::repeat_n(b, run + 1));
    }
    if out.len() != len {
        return Err(bad("RLE length"));
    }
    Ok(out)
}

/// The run-length-coded symbol alphabet.
fn alphabet(src: &mut Src<'_>) -> Result<[bool; 256]> {
    let mut a = [false; 256];
    let mut sym = src.u8()?;
    let mut last = sym;
    let mut run = 0_u8;
    loop {
        a[usize::from(sym)] = true;
        if run > 0 {
            run -= 1;
            sym = sym.wrapping_add(1);
        } else {
            sym = src.u8()?;
            if u16::from(sym) == u16::from(last) + 1 {
                run = src.u8()?;
            }
        }
        last = sym;
        if sym == 0 {
            return Ok(a);
        }
    }
}

/// One context's frequencies with its cumulative-frequency-to-symbol table.
struct Model {
    freq: [u32; 256],
    cum: [u32; 256],
    sym: Vec<u8>,
}

impl Model {
    /// Scales `freq` up to `1 << bits` (the encoder stores a smaller power of two) and builds
    /// the lookup table.
    fn new(mut freq: [u32; 256], bits: u32) -> Result<Self> {
        let full = 1_u32 << bits;
        // Each frequency is at most `full`, so the sum of 256 cannot wrap.
        if freq.iter().any(|&f| f > full) {
            return Err(bad("frequency too large"));
        }
        let total: u32 = freq.iter().sum();
        if total > 0 && total < full {
            let shift = full.div_euclid(total).ilog2();
            for f in &mut freq {
                *f <<= shift;
            }
        }
        let total: u32 = freq.iter().sum();
        if total != full && total != 0 {
            return Err(bad("frequency total"));
        }
        let mut cum = [0_u32; 256];
        let mut sym = vec![0_u8; if total == 0 { 0 } else { full as usize }];
        let mut c = 0_u32;
        for s in 0..=255_u8 {
            let i = usize::from(s);
            cum[i] = c;
            sym[c as usize..(c + freq[i]) as usize].fill(s);
            c += freq[i];
        }
        Ok(Self { freq, cum, sym })
    }

    /// Decodes one symbol from `state` with `bits` of precision.
    fn step(&self, state: &mut u32, bits: u32, src: &mut Src<'_>) -> Result<u8> {
        let f = *state & ((1 << bits) - 1);
        let s = *self.sym.get(f as usize).ok_or_else(|| bad("empty model"))?;
        let i = usize::from(s);
        *state = self.freq[i] * (*state >> bits) + (f - self.cum[i]);
        if *state < LOWER {
            *state = (*state << 16) | src.u16()?;
        }
        Ok(s)
    }
}

fn order0_model(src: &mut Src<'_>) -> Result<Model> {
    let a = alphabet(src)?;
    let mut freq = [0_u32; 256];
    for (f, _) in freq.iter_mut().zip(a).filter(|(_, on)| *on) {
        *f = src.uint7()?;
    }
    Model::new(freq, 12)
}

fn states(src: &mut Src<'_>, n: usize) -> Result<Vec<u32>> {
    let mut out = Vec::with_capacity(n);
    for _ in 0..n {
        let r = src.u32()?;
        if !(LOWER..(1 << 31)).contains(&r) {
            return Err(bad("rANS Nx16 state out of range"));
        }
        out.push(r);
    }
    Ok(out)
}

fn decode_o0(src: &mut Src<'_>, len: usize, n: usize) -> Result<Vec<u8>> {
    let model = order0_model(src)?;
    let mut r = states(src, n)?;
    let mut out = vec![0_u8; len];
    for (o, j) in out.iter_mut().zip((0..n).cycle()) {
        *o = model.step(&mut r[j], 12, src)?;
    }
    Ok(out)
}

/// Order-1 frequency tables, read from `src` (one row per context in the alphabet).
fn order1_models(src: &mut Src<'_>, bits: u32) -> Result<Vec<Option<Model>>> {
    let a = alphabet(src)?;
    let mut models: Vec<Option<Model>> = (0..256).map(|_| None).collect();
    for (ctx, _) in a.iter().enumerate().filter(|(_, on)| **on) {
        let mut freq = [0_u32; 256];
        let mut run = 0_u8;
        for (f, _) in freq.iter_mut().zip(a).filter(|(_, on)| *on) {
            if run > 0 {
                run -= 1;
                continue;
            }
            *f = src.uint7()?;
            if *f == 0 {
                run = src.u8()?;
            }
        }
        models[ctx] = Some(Model::new(freq, bits)?);
    }
    Ok(models)
}

fn decode_o1(src: &mut Src<'_>, len: usize, n: usize) -> Result<Vec<u8>> {
    let comp = src.u8()?;
    let bits = u32::from(comp >> 4);
    if !(1..=15).contains(&bits) {
        return Err(bad("order-1 shift"));
    }
    let models = if comp & 1 != 0 {
        let ulen = src.len7_bounded(MAX_O1_TABLE_LEN)?;
        let comp_len = src.len7_bounded(src.0.len())?;
        let table = decode_o0(&mut Src(src.take(comp_len)?), ulen, 4)?;
        order1_models(&mut Src(&table), bits)?
    } else {
        order1_models(src, bits)?
    };
    let mut r = states(src, n)?;
    let mut ctx = vec![0_u8; n];
    let mut out = vec![0_u8; len];
    let isz = len.div_euclid(n);
    let mut one = |j: usize, i: usize, src: &mut Src<'_>| -> Result<()> {
        let m = models[usize::from(ctx[j])]
            .as_ref()
            .ok_or_else(|| bad("order-1 context"))?;
        let s = m.step(&mut r[j], bits, src)?;
        out[i] = s;
        ctx[j] = s;
        Ok(())
    };
    for i in 0..isz {
        for j in 0..n {
            one(j, i + j * isz, src)?;
        }
    }
    for i in isz * n..len {
        one(n - 1, i, src)?;
    }
    Ok(out)
}

#[cfg(test)]
#[path = "rans_nx16_tests.rs"]
mod tests;
