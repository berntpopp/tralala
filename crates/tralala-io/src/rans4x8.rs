//! rANS 4x8 decoder (`CRAMcodecs` §2, block method 4 of CRAM 3.0): order 0 and order 1 with
//! four interleaved states, 12-bit frequencies and byte-wise renormalisation. Written from the
//! specification; symbols are found with one cumulative-frequency-to-symbol table per context.

use std::io::Result;

use crate::rans_nx16::{Src, bad};

/// Frequencies of one context sum to this (or to one less, written by older encoders).
const TOTAL: usize = 1 << 12;
const LOWER: u32 = 1 << 23;
/// Largest output accepted (guards a corrupt length against a huge allocation).
const MAX_LEN: usize = 1 << 30;

/// One context's frequencies with its cumulative-frequency-to-symbol table.
struct Table {
    freq: [u32; 256],
    cum: [u32; 256],
    sym: Box<[u8; TOTAL]>,
}

/// Decodes one rANS 4x8 stream whose header length must equal the block's `ulen`.
pub(crate) fn decode(src: &[u8], ulen: usize) -> Result<Vec<u8>> {
    let mut src = Src(src);
    let order = src.u8()?;
    let comp = usize::try_from(src.u32()?).map_err(|_| bad("size"))?;
    let raw = usize::try_from(src.u32()?).map_err(|_| bad("size"))?;
    if raw != ulen || raw > MAX_LEN {
        return Err(bad("rANS 4x8 length"));
    }
    let mut data = Src(src.take(comp)?);
    match order {
        0 => decode_o0(&mut data, raw),
        1 => decode_o1(&mut data, raw),
        _ => Err(bad("rANS 4x8 order")),
    }
}

/// Visits a run-length-coded ascending symbol list, ended by symbol 0.
fn runs<'a>(src: &mut Src<'a>, mut each: impl FnMut(&mut Src<'a>, u8) -> Result<()>) -> Result<()> {
    let mut sym = src.u8()?;
    let mut last = sym;
    let mut run = 0_u8;
    loop {
        each(src, sym)?;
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
            return Ok(());
        }
    }
}

/// One frequency: a byte, or two when the first has its high bit set.
fn freq(src: &mut Src<'_>) -> Result<usize> {
    let b = usize::from(src.u8()?);
    if b < 0x80 {
        return Ok(b);
    }
    Ok(((b & 0x7f) << 8) | usize::from(src.u8()?))
}

fn read_table(src: &mut Src<'_>) -> Result<Table> {
    let mut t = Table {
        freq: [0; 256],
        cum: [0; 256],
        sym: Box::new([0; TOTAL]),
    };
    let mut seen = [false; 256];
    let (mut c, mut last) = (0, None);
    runs(src, |src, s| {
        let i = usize::from(s);
        let f = freq(src)?;
        if std::mem::replace(&mut seen[i], true) || c + f > TOTAL {
            return Err(bad("rANS 4x8 frequency table"));
        }
        // Both are at most `TOTAL` (checked above).
        t.freq[i] = u32::try_from(f).map_err(|_| bad("frequency"))?;
        t.cum[i] = u32::try_from(c).map_err(|_| bad("frequency"))?;
        t.sym[c..c + f].fill(s);
        c += f;
        last = if f > 0 { Some(s) } else { last };
        Ok(())
    })?;
    match (c, last) {
        (TOTAL, _) => Ok(t),
        // Older encoders sum to one less: the last slot repeats the last symbol.
        (n, Some(s)) if n == TOTAL - 1 => {
            t.sym[n] = s;
            Ok(t)
        }
        _ => Err(bad("rANS 4x8 frequency total")),
    }
}

impl Table {
    fn step(&self, r: &mut u32, src: &mut Src<'_>) -> Result<u8> {
        let f = *r & 0xfff;
        let s = self.sym[f as usize];
        let i = usize::from(s);
        // `cum <= f` and `freq * (r >> 12) + f - cum < 2^32` for any table `read_table` built.
        *r = self.freq[i] * (*r >> 12) + (f - self.cum[i]);
        while *r < LOWER {
            *r = (*r << 8) | u32::from(src.u8()?);
        }
        Ok(s)
    }
}

fn states(src: &mut Src<'_>) -> Result<[u32; 4]> {
    Ok([src.u32()?, src.u32()?, src.u32()?, src.u32()?])
}

fn decode_o0(src: &mut Src<'_>, len: usize) -> Result<Vec<u8>> {
    let t = read_table(src)?;
    let mut r = states(src)?;
    let mut out = vec![0_u8; len];
    for (o, j) in out.iter_mut().zip((0..4).cycle()) {
        *o = t.step(&mut r[j], src)?;
    }
    Ok(out)
}

fn decode_o1(src: &mut Src<'_>, len: usize) -> Result<Vec<u8>> {
    let mut tables: [Option<Box<Table>>; 256] = std::array::from_fn(|_| None);
    runs(src, |src, ctx| {
        tables[usize::from(ctx)] = Some(Box::new(read_table(src)?));
        Ok(())
    })?;
    let [mut r0, mut r1, mut r2, mut r3] = states(src)?;
    let mut out = vec![0_u8; len];
    let quarter = len >> 2;
    let table = |c: u8| {
        tables[usize::from(c)]
            .as_deref()
            .ok_or_else(|| bad("rANS 4x8 order-1 context"))
    };
    // Four states, one per quarter of the output, each in its own variable (registers).
    let (q0, rest) = out.split_at_mut(quarter);
    let (q1, rest) = rest.split_at_mut(quarter);
    let (q2, q3) = rest.split_at_mut(quarter);
    let (mut c0, mut c1, mut c2, mut c3) = (0_u8, 0_u8, 0_u8, 0_u8);
    for (((o0, o1), o2), o3) in q0
        .iter_mut()
        .zip(q1.iter_mut())
        .zip(q2.iter_mut())
        .zip(&mut *q3)
    {
        c0 = table(c0)?.step(&mut r0, src)?;
        c1 = table(c1)?.step(&mut r1, src)?;
        c2 = table(c2)?.step(&mut r2, src)?;
        c3 = table(c3)?.step(&mut r3, src)?;
        (*o0, *o1, *o2, *o3) = (c0, c1, c2, c3);
    }
    for o in q3.iter_mut().skip(quarter) {
        c3 = table(c3)?.step(&mut r3, src)?;
        *o = c3;
    }
    Ok(out)
}
