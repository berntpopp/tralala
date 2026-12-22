//! Name tokeniser (`tok3`, `CRAMcodecs` §6) decoder, written from the specification. Each
//! name's tokens are kept as ranges into the output, in one flat buffer reused across names.

use std::io::Result;

use crate::rans_nx16::{Src, bad, decode as rans_decode, unsupported};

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
    fn take(&mut self, pos: usize, ty: usize, n: usize) -> Result<&[u8]> {
        let (buf, at) = self.slot(pos, ty);
        let s = buf
            .get(*at..*at + n)
            .ok_or_else(|| bad("tok3 stream truncated"))?;
        *at += n;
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
        let (buf, at) = self.slot(pos, ty);
        let rest = buf.get(*at..).unwrap_or_default();
        let n = rest
            .iter()
            .position(|&b| b == 0)
            .ok_or_else(|| bad("tok3 string"))?;
        *at += n + 1;
        Ok(&rest[..n])
    }
}

fn read_streams(src: &mut Src<'_>, n_names: usize, arith: bool) -> Result<Streams> {
    let mut st = Streams::default();
    let mut pos: Option<usize> = None;
    while !src.0.is_empty() {
        let ttype = src.u8()?;
        let ty = usize::from(ttype & 63);
        if ty >= NTYPES {
            return Err(bad("tok3 token type"));
        }
        if ttype & 128 != 0 {
            let p = pos.map_or(0, |p| p + 1);
            pos = Some(p);
            if ty != TYPE {
                // An omitted type stream is this type once, then `MATCH` for every later name.
                let mut types = vec![10_u8; n_names.max(1)]; // MATCH
                types[0] = ttype & 63;
                *st.slot(p, TYPE) = (types, 0);
            }
        }
        let p = pos.ok_or_else(|| bad("tok3 stream before a position"))?;
        let data = if ttype & 64 != 0 {
            let (dp, dt) = (usize::from(src.u8()?), usize::from(src.u8()?));
            st.slot(dp, dt).0.clone()
        } else {
            let comp_len = usize::try_from(src.uint7()?).map_err(|_| bad("tok3 length"))?;
            let comp = src.take(comp_len)?;
            // Left to `noodles` (`samtools`' `archive` profile writes them).
            if arith {
                return Err(unsupported("tok3 arithmetic streams"));
            }
            rans_decode(comp, 0)?
        };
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
    if ulen != block_len || n_names > ulen {
        return Err(bad("tok3 header length"));
    }
    let arith = src.u8()? != 0;
    let mut st = read_streams(&mut src, n_names, arith)?;
    let mut out = Vec::with_capacity(ulen);
    // Per name: (first token index, token count) into `toks`.
    let mut names: Vec<(usize, usize)> = Vec::with_capacity(n_names);
    let mut toks: Vec<Token> = Vec::new();
    for n in 0..n_names {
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
            let (start, end) = name_span(&toks, prev);
            let at = out.len();
            out.extend_from_within(start..end);
            let first = toks.len();
            toks.extend_from_within(prev.0..prev.0 + prev.1);
            toks[first..]
                .iter_mut()
                .for_each(|t| t.start = t.start - start + at);
            names.push((first, prev.1));
        } else {
            let first = toks.len();
            decode_name(&mut st, &mut out, &mut toks, prev)?;
            names.push((first, toks.len() - first));
        }
        out.push(0);
    }
    if out.len() != ulen {
        return Err(bad("tok3 output length"));
    }
    Ok(out)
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

/// Decodes the tokens of one `DIFF` name against the earlier name `prev`.
fn decode_name(
    st: &mut Streams,
    out: &mut Vec<u8>,
    toks: &mut Vec<Token>,
    prev: (usize, usize),
) -> Result<()> {
    for t in 1.. {
        let ty = usize::from(st.u8(t, TYPE)?);
        let old = (t <= prev.1).then(|| toks[prev.0 + t - 1]);
        let start = out.len();
        let value = match ty {
            END => return Ok(()),
            ALPHA => {
                out.extend_from_slice(st.cstr(t, ALPHA)?);
                0
            }
            CHAR => {
                out.push(st.u8(t, CHAR)?);
                0
            }
            DIGITS0 => {
                let d = st.u32(t, DIGITS0)?;
                push_num(out, d, usize::from(st.u8(t, DZLEN)?));
                d
            }
            DIGITS => {
                let d = st.u32(t, DIGITS)?;
                push_num(out, d, 0);
                d
            }
            DELTA | DELTA0 => {
                let o = old.ok_or_else(|| bad("tok3 delta without a token"))?;
                let d = o.value.wrapping_add(u32::from(st.u8(t, ty)?));
                push_num(out, d, if ty == DELTA0 { o.len } else { 0 });
                d
            }
            MATCH => {
                let o = old.ok_or_else(|| bad("tok3 match without a token"))?;
                out.extend_from_within(o.start..o.start + o.len);
                o.value
            }
            NOP => 0,
            _ => return Err(bad("tok3 token type")),
        };
        toks.push(Token {
            start,
            len: out.len() - start,
            value,
        });
    }
    Ok(())
}

/// Appends `d` in decimal, zero-padded to `width`.
fn push_num(out: &mut Vec<u8>, d: u32, width: usize) {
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
    out.extend(std::iter::repeat_n(
        b'0',
        width.saturating_sub(digits.len()),
    ));
    out.extend_from_slice(digits);
}
