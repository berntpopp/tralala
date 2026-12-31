//! rANS 4x8 decoder (`CRAMcodecs` §2, block method 4 of CRAM 3.0): order 0 and order 1 with
//! four interleaved states, 12-bit frequencies and byte-wise renormalisation. Written from the
//! specification; symbols are found with one cumulative-frequency-to-symbol table per context.

use std::hint::select_unpredictable;
use std::io::Result;

use crate::rans_nx16::{Src, bad};

/// Frequencies of one context sum to this (or to one less, written by older encoders).
const TOTAL: usize = 1 << 12;
const LOWER: u32 = 1 << 23;
/// Largest output accepted (guards a corrupt length against a huge allocation).
const MAX_LEN: usize = 1 << 30;

/// One context's frequencies with its cumulative-frequency-to-symbol table.
struct Table {
    /// Packed `(freq << 16) | cum` per symbol (`freq, cum <= TOTAL = 4096`).
    fc: [u32; 256],
    sym: [u8; TOTAL],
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

fn read_table_into(src: &mut Src<'_>, t: &mut Table) -> Result<()> {
    let mut seen = [false; 256];
    let (mut c, mut last) = (0, None);
    runs(src, |src, s| {
        let i = usize::from(s);
        let f = freq(src)?;
        if std::mem::replace(&mut seen[i], true) || c + f > TOTAL {
            return Err(bad("rANS 4x8 frequency table"));
        }
        let f32 = u32::try_from(f).map_err(|_| bad("frequency"))?;
        let c32 = u32::try_from(c).map_err(|_| bad("frequency"))?;
        t.fc[i] = (f32 << 16) | c32;
        t.sym[c..c + f].fill(s);
        c += f;
        last = if f > 0 { Some(s) } else { last };
        Ok(())
    })?;
    match (c, last) {
        (TOTAL, _) => Ok(()),
        // Older encoders sum to one less: the last slot repeats the last symbol.
        (n, Some(s)) if n == TOTAL - 1 => {
            t.sym[n] = s;
            Ok(())
        }
        _ => Err(bad("rANS 4x8 frequency total")),
    }
}

/// Refills a state below `LOWER` from the next one or two bytes. Whether it needs any is close to
/// random, so with two bytes left the result is selected instead of branched to.
#[inline]
fn renorm(r: &mut u32, src: &mut Src<'_>) -> Result<()> {
    let Some(&[a, b]) = src.0.first_chunk::<2>() else {
        while *r < LOWER {
            *r = (*r << 8) | u32::from(src.u8()?);
        }
        return Ok(());
    };
    // `advance` leaves at least `LOWER >> 12`: two bytes always do.
    let one = (*r << 8) | u32::from(a);
    let two = (one << 8) | u32::from(b);
    let (low, very_low) = (*r < LOWER, *r < LOWER >> 8);
    *r = select_unpredictable(very_low, two, select_unpredictable(low, one, *r));
    let used = usize::from(low) + usize::from(very_low);
    src.0 = &src.0[used..];
    Ok(())
}

impl Table {
    #[inline]
    fn advance(&self, r: u32) -> (u8, u32) {
        let f = r & 0xfff;
        let s = self.sym[f as usize];
        let fc = self.fc[usize::from(s)];
        // `cum <= f` and `freq * (r >> 12) + f - cum < 2^32` for any valid table.
        let next = (fc >> 16) * (r >> 12) + (f - (fc & 0xffff));
        (s, next)
    }

    #[inline]
    fn step(&self, r: &mut u32, src: &mut Src<'_>) -> Result<u8> {
        let (s, next) = self.advance(*r);
        *r = next;
        renorm(r, src)?;
        Ok(s)
    }
}

fn states(src: &mut Src<'_>) -> Result<[u32; 4]> {
    let s = [src.u32()?, src.u32()?, src.u32()?, src.u32()?];
    if !s.iter().all(|&r| (LOWER..(1 << 31)).contains(&r)) {
        return Err(bad("rANS 4x8 state out of range"));
    }
    Ok(s)
}

fn decode_o0(src: &mut Src<'_>, len: usize) -> Result<Vec<u8>> {
    let mut t = Box::new(Table {
        fc: [0; 256],
        sym: [0; TOTAL],
    });
    read_table_into(src, &mut t)?;
    let [mut r0, mut r1, mut r2, mut r3] = states(src)?;
    let mut out = vec![0_u8; len];
    let (chunks, rem) = out.as_chunks_mut::<4>();
    for dst in chunks {
        let (s0, n0) = t.advance(r0);
        let (s1, n1) = t.advance(r1);
        let (s2, n2) = t.advance(r2);
        let (s3, n3) = t.advance(r3);
        (r0, r1, r2, r3) = (n0, n1, n2, n3);
        renorm(&mut r0, src)?;
        renorm(&mut r1, src)?;
        renorm(&mut r2, src)?;
        renorm(&mut r3, src)?;
        *dst = [s0, s1, s2, s3];
    }
    let mut rem_r = [r0, r1, r2, r3];
    for (o, r) in rem.iter_mut().zip(&mut rem_r) {
        *o = t.step(r, src)?;
    }
    Ok(out)
}

fn decode_o1(src: &mut Src<'_>, len: usize) -> Result<Vec<u8>> {
    let mut ctx_map = [u16::MAX; 256];
    let mut tables: Vec<Table> = Vec::with_capacity(32);
    runs(src, |src, ctx| {
        if ctx_map[usize::from(ctx)] != u16::MAX {
            return Err(bad("duplicate rANS context"));
        }
        let idx = u16::try_from(tables.len()).map_err(|_| bad("rANS 4x8 contexts"))?;
        ctx_map[usize::from(ctx)] = idx;
        tables.push(Table {
            fc: [0; 256],
            sym: [0; TOTAL],
        });
        let slot = tables.last_mut().ok_or_else(|| bad("rANS 4x8 table"))?;
        read_table_into(src, slot)
    })?;
    let [mut r0, mut r1, mut r2, mut r3] = states(src)?;
    let mut out = vec![0_u8; len];
    let quarter = len >> 2;
    let by_ctx = ctx_map.map(|i| tables.get(usize::from(i)));
    let get_tbl = |c: u8| by_ctx[usize::from(c)].ok_or_else(|| bad("rANS 4x8 order-1 context"));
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
        let (t0, t1, t2, t3) = (get_tbl(c0)?, get_tbl(c1)?, get_tbl(c2)?, get_tbl(c3)?);
        let (s0, n0) = t0.advance(r0);
        let (s1, n1) = t1.advance(r1);
        let (s2, n2) = t2.advance(r2);
        let (s3, n3) = t3.advance(r3);
        (c0, c1, c2, c3) = (s0, s1, s2, s3);
        (r0, r1, r2, r3) = (n0, n1, n2, n3);
        renorm(&mut r0, src)?;
        renorm(&mut r1, src)?;
        renorm(&mut r2, src)?;
        renorm(&mut r3, src)?;
        (*o0, *o1, *o2, *o3) = (c0, c1, c2, c3);
    }
    for o in q3.iter_mut().skip(quarter) {
        c3 = get_tbl(c3)?.step(&mut r3, src)?;
        *o = c3;
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_refill_equals_reading_byte_by_byte() {
        let mut rng = tralala_core::rng::RngStream::new(48, "RANS4X8_REFILL");
        for _ in 0..20_000 {
            // Any state `advance` can leave: from `LOWER >> 12` to below `1 << 31`.
            let top = 1 << (11 + rng.below(20));
            let state = u32::try_from(top + rng.below(top)).unwrap();
            let bytes = rng.next_u64().to_le_bytes();
            let bytes = &bytes[..usize::try_from(rng.below(5)).unwrap()];
            let (mut got, mut left) = (state, Src(bytes));
            let done = renorm(&mut got, &mut left).is_ok();
            let (mut want, mut used) = (state, 0);
            while want < LOWER && used < bytes.len() {
                want = (want << 8) | u32::from(bytes[used]);
                used += 1;
            }
            assert_eq!(done, want >= LOWER);
            if done {
                assert_eq!((got, left.0), (want, &bytes[used..]));
            }
        }
    }

    #[test]
    fn corrupt_rans_start_state_is_rejected_without_overflow() {
        // Order-0 single-symbol table (sym 0, freq 4096 = 0x8000 | 0x1000? ITF-8 4096 = 0x90, 0x00)
        // followed by 4 start states; state >= 1<<31 or < LOWER must fail cleanly.
        for bad_state in [0_u32, LOWER - 1, 1 << 31, u32::MAX] {
            let mut buf = vec![0_u8]; // order 0
            buf.extend_from_slice(&20_u32.to_le_bytes()); // compressed size (unused by decode)
            buf.extend_from_slice(&4_u32.to_le_bytes()); // raw len = 4
            buf.extend_from_slice(&[b'A', 0x90, 0x00, 0x00]); // sym 'A' freq 4096, end
            for r in [bad_state, LOWER, LOWER, LOWER] {
                buf.extend_from_slice(&r.to_le_bytes());
            }
            assert!(decode(&buf, 4).is_err(), "state {bad_state:#x} must fail");
        }
    }

    #[test]
    fn duplicate_order1_rans_context_is_rejected() {
        let mut buf = vec![1_u8]; // order 1
        buf.extend_from_slice(&32_u32.to_le_bytes()); // compressed size (unused by decode)
        buf.extend_from_slice(&4_u32.to_le_bytes()); // raw len = 4
        // Context 0, then context 1, then duplicate context 0 (cannot be run-length encoded).
        for ctx in [0_u8, 1, 0] {
            buf.push(ctx);
            buf.extend_from_slice(&[b'A', 0x90, 0x00, 0x00]); // sym 'A' freq 4096, end
        }
        buf.push(0x00); // end of contexts
        for _ in 0..4 {
            buf.extend_from_slice(&LOWER.to_le_bytes());
        }
        assert!(decode(&buf, 4).is_err());
    }
}
