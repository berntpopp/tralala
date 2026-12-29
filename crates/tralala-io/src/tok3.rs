//! Name tokeniser (`tok3`, `CRAMcodecs` §6) decoder, written from the specification. Each
//! name's tokens are kept as ranges into the output, in one flat buffer reused across names.

use std::io::Result;

use crate::rans_nx16::{Src, bad, decode_bounded as rans_decode, unsupported};

const MAX_LEN: usize = 1 << 30;
/// Maximum token positions per name (`htslib` `MAX_TOKENS = 1024`; SAM `QNAME` is <= 254 bp).
const MAX_POS: usize = 1024;

const TYPE: usize = 0;
const ALPHA: usize = 1;
const CHAR: usize = 2;
const DIGITS0: usize = 3;
const DZLEN: usize = 4;
const DUP: usize = 5;
const DIFF: usize = 6;
const DIGITS: usize = 7;
const DELTA: usize = 8;
const DELTA0: usize = 9;
const MATCH: usize = 10;
const NOP: usize = 11;
const END: usize = 12;
const NTYPES: usize = 16;

/// One decoded token: its bytes in the output and its numeric value (digit tokens).
#[derive(Clone, Copy, Default)]
struct Token {
    start: usize,
    len: usize,
    value: u32,
}

/// Token byte streams, `pos * NTYPES + type`, each with a read cursor.
#[derive(Default)]
struct Streams(Vec<(Vec<u8>, usize)>);

impl Streams {
    fn slot(&mut self, pos: usize, ty: usize) -> &mut (Vec<u8>, usize) {
        let i = pos * NTYPES + ty;
        if self.0.len() <= i {
            self.0.resize_with(i + 1, Default::default);
        }
        &mut self.0[i]
    }
    fn get_slice(&self, pos: usize, ty: usize) -> Option<&[u8]> {
        self.0.get(pos * NTYPES + ty).map(|(b, _)| b.as_slice())
    }
    fn len_of(&self, pos: usize, ty: usize) -> usize {
        self.get_slice(pos, ty).map_or(0, <[u8]>::len)
    }
    fn get_mut(&mut self, pos: usize, ty: usize) -> Result<&mut (Vec<u8>, usize)> {
        self.0
            .get_mut(pos * NTYPES + ty)
            .ok_or_else(|| bad("tok3 stream truncated"))
    }
    fn take(&mut self, pos: usize, ty: usize, n: usize) -> Result<&[u8]> {
        let (buf, at) = self.get_mut(pos, ty)?;
        let end = at
            .checked_add(n)
            .ok_or_else(|| bad("tok3 stream truncated"))?;
        let s = buf
            .get(*at..end)
            .ok_or_else(|| bad("tok3 stream truncated"))?;
        *at = end;
        Ok(s)
    }
    fn u8(&mut self, pos: usize, ty: usize) -> Result<u8> {
        Ok(self.take(pos, ty, 1)?[0])
    }
    fn u32(&mut self, pos: usize, ty: usize) -> Result<u32> {
        let b = self.take(pos, ty, 4)?;
        Ok(u32::from_le_bytes([b[0], b[1], b[2], b[3]]))
    }
    fn cstr(&mut self, pos: usize, ty: usize) -> Result<&[u8]> {
        let (buf, at) = self.get_mut(pos, ty)?;
        let rest = buf.get(*at..).unwrap_or_default();
        let n = rest
            .iter()
            .position(|&b| b == 0)
            .ok_or_else(|| bad("tok3 string"))?;
        *at += n + 1;
        Ok(&rest[..n])
    }
}

fn charge(used: &mut usize, budget: usize, add: usize) -> Result<()> {
    let next = used
        .checked_add(add)
        .ok_or_else(|| bad("tok3 budget overflow"))?;
    if next > budget {
        return Err(bad("tok3 stream budget exceeded"));
    }
    *used = next;
    Ok(())
}

fn read_stream_data(
    src: &mut Src<'_>,
    st: &Streams,
    (ttype, p, arith): (u8, usize, bool),
    (used, budget): (&mut usize, usize),
) -> Result<Vec<u8>> {
    if ttype & 64 != 0 {
        let (dp, dt) = (usize::from(src.u8()?), usize::from(src.u8()?));
        if dp > p || dt >= NTYPES {
            return Err(bad("tok3 dup stream out of range"));
        }
        let src_slice = st.get_slice(dp, dt).unwrap_or_default();
        charge(used, budget, src_slice.len())?;
        return Ok(src_slice.to_vec());
    }
    let comp_len = usize::try_from(src.uint7()?).map_err(|_| bad("tok3 length"))?;
    let comp = src.take(comp_len)?;
    // Left to `noodles` (`samtools`' `archive` profile writes them).
    if arith {
        return Err(unsupported("tok3 arithmetic streams"));
    }
    let decoded = rans_decode(comp, 0, budget.saturating_sub(*used))?;
    charge(used, budget, decoded.len())?;
    Ok(decoded)
}

fn read_streams(src: &mut Src<'_>, ulen: usize, n_names: usize, arith: bool) -> Result<Streams> {
    let mut st = Streams::default();
    let max_pos = ulen.saturating_sub(n_names).saturating_add(1).min(MAX_POS);
    let budget = if ulen == 0 {
        0
    } else {
        ulen.saturating_mul(8).saturating_add(64).min(MAX_LEN)
    };
    let (mut used, mut pos) = (0_usize, None);
    while !src.0.is_empty() {
        let ttype = src.u8()?;
        let ty = usize::from(ttype & 63);
        if ty >= NTYPES {
            return Err(bad("tok3 token type"));
        }
        if ttype & 128 != 0 {
            let p = pos.map_or(0, |p| p + 1);
            if p > max_pos {
                return Err(bad("tok3 position exceeds budget"));
            }
            pos = Some(p);
            if ty != TYPE {
                // An omitted type stream is this type once, then `MATCH` for every later name.
                let n = n_names.max(1);
                charge(&mut used, budget, n)?;
                let mut types = vec![10_u8; n]; // MATCH
                types[0] = ttype & 63;
                *st.slot(p, TYPE) = (types, 0);
            }
        }
        let p = pos.ok_or_else(|| bad("tok3 stream before a position"))?;
        let data = read_stream_data(src, &st, (ttype, p, arith), (&mut used, budget))?;
        *st.slot(p, ty) = (data, 0);
    }
    Ok(st)
}

/// Decodes a `tok3` block to its `NUL`-terminated names.
/// `block_len` is the block's uncompressed size, which the `tok3` header must repeat.
pub(crate) fn decode(src: &[u8], block_len: usize) -> Result<Vec<u8>> {
    let mut src = Src(src);
    let ulen = usize::try_from(src.u32()?).map_err(|_| bad("tok3 length"))?;
    let n_names = usize::try_from(src.u32()?).map_err(|_| bad("tok3 count"))?;
    // Every name ends in a NUL, so it takes at least one byte.
    if ulen != block_len || ulen > MAX_LEN || n_names > ulen || (ulen > 0 && n_names == 0) {
        return Err(bad("tok3 header length"));
    }
    let arith = src.u8()? != 0;
    let mut st = read_streams(&mut src, ulen, n_names, arith)?;
    if n_names > 0 && st.len_of(0, TYPE) < n_names {
        return Err(bad("tok3 stream truncated"));
    }
    let max_toks = ulen.saturating_mul(4).saturating_add(256);
    let mut out = Vec::with_capacity(ulen);
    // Per name: (first token index, token count) into `toks`.
    let mut names: Vec<(usize, usize)> = Vec::with_capacity(n_names);
    let mut toks: Vec<Token> = Vec::new();
    for n in 0..n_names {
        let max_out = ulen - (n_names - n);
        let ty = usize::from(st.u8(0, TYPE)?);
        let dist = if ty == DUP || ty == DIFF {
            st.u32(0, ty)?
        } else {
            0
        };
        let m = n
            .checked_sub(usize::try_from(dist).map_err(|_| bad("tok3 distance"))?)
            .ok_or_else(|| bad("tok3 distance"))?;
        let prev = names.get(m).copied().unwrap_or_default();
        if ty == DUP {
            let dup_name = copy_dup_name(&mut out, &mut toks, prev, (max_out, max_toks))?;
            names.push(dup_name);
        } else {
            let first = toks.len();
            decode_name(&mut st, &mut out, &mut toks, prev, (max_out, max_toks))?;
            names.push((first, toks.len() - first));
        }
        out.push(0);
    }
    if out.len() != ulen {
        return Err(bad("tok3 output length"));
    }
    Ok(out)
}

fn copy_dup_name(
    out: &mut Vec<u8>,
    toks: &mut Vec<Token>,
    prev: (usize, usize),
    (max_out, max_toks): (usize, usize),
) -> Result<(usize, usize)> {
    let (start, end) = name_span(toks, prev);
    if end - start > max_out.saturating_sub(out.len()) {
        return Err(bad("tok3 DUP output overflow"));
    }
    if prev.1 > max_toks.saturating_sub(toks.len()) {
        return Err(bad("tok3 token budget exceeded"));
    }
    let at = out.len();
    out.extend_from_within(start..end);
    let first = toks.len();
    toks.extend_from_within(prev.0..prev.0 + prev.1);
    toks[first..]
        .iter_mut()
        .for_each(|t| t.start = t.start - start + at);
    Ok((first, prev.1))
}

/// Output range `[start, end)` of a decoded name (empty for a name with no tokens).
fn name_span(toks: &[Token], (first, count): (usize, usize)) -> (usize, usize) {
    match (
        toks.get(first),
        count.checked_sub(1).and_then(|l| toks.get(first + l)),
    ) {
        (Some(a), Some(b)) if count > 0 => (a.start, b.start + b.len),
        _ => (0, 0),
    }
}

fn check_out_room(out: &[u8], add: usize, max_out: usize) -> Result<()> {
    if add > max_out.saturating_sub(out.len()) {
        return Err(bad("tok3 output overflow"));
    }
    Ok(())
}

/// Decodes the tokens of one `DIFF` name against the earlier name `prev`.
fn decode_name(
    st: &mut Streams,
    out: &mut Vec<u8>,
    toks: &mut Vec<Token>,
    prev: (usize, usize),
    (max_out, max_toks): (usize, usize),
) -> Result<()> {
    for t in 1.. {
        let ty = usize::from(st.u8(t, TYPE)?);
        if ty == END {
            return Ok(());
        }
        if toks.len() >= max_toks {
            return Err(bad("tok3 token budget exceeded"));
        }
        let old = (t <= prev.1).then(|| toks[prev.0 + t - 1]);
        let start = out.len();
        let value = decode_token(st, out, (t, ty), old, max_out)?;
        toks.push(Token {
            start,
            len: out.len() - start,
            value,
        });
    }
    Ok(())
}

fn decode_token(
    st: &mut Streams,
    out: &mut Vec<u8>,
    (t, ty): (usize, usize),
    old: Option<Token>,
    max_out: usize,
) -> Result<u32> {
    Ok(match ty {
        ALPHA => {
            let s = st.cstr(t, ALPHA)?;
            check_out_room(out, s.len(), max_out)?;
            out.extend_from_slice(s);
            0
        }
        CHAR => {
            check_out_room(out, 1, max_out)?;
            out.push(st.u8(t, CHAR)?);
            0
        }
        DIGITS0 => {
            let d = st.u32(t, DIGITS0)?;
            push_num(out, d, usize::from(st.u8(t, DZLEN)?), max_out)?;
            d
        }
        DIGITS => {
            let d = st.u32(t, DIGITS)?;
            push_num(out, d, 0, max_out)?;
            d
        }
        DELTA | DELTA0 => {
            let o = old.ok_or_else(|| bad("tok3 delta without a token"))?;
            let d = o.value.wrapping_add(u32::from(st.u8(t, ty)?));
            push_num(out, d, if ty == DELTA0 { o.len } else { 0 }, max_out)?;
            d
        }
        MATCH => {
            let o = old.ok_or_else(|| bad("tok3 match without a token"))?;
            check_out_room(out, o.len, max_out)?;
            out.extend_from_within(o.start..o.start + o.len);
            o.value
        }
        NOP => 0,
        _ => return Err(bad("tok3 token type")),
    })
}

/// Appends `d` in decimal, zero-padded to `width`, rejecting output past `max_out`.
fn push_num(out: &mut Vec<u8>, d: u32, width: usize, max_out: usize) -> Result<()> {
    let mut buf = [0_u8; 10];
    let mut i = buf.len();
    let mut v = d;
    loop {
        i -= 1;
        buf[i] = b'0' + u8::try_from(v % 10).unwrap_or(0);
        v /= 10;
        if v == 0 {
            break;
        }
    }
    let digits = &buf[i..];
    let pad = width.saturating_sub(digits.len());
    check_out_room(out, pad.saturating_add(digits.len()), max_out)?;
    out.extend(std::iter::repeat_n(b'0', pad));
    out.extend_from_slice(digits);
    Ok(())
}
