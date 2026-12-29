//! Security bounds, state-range, strict `PACK`, and deterministic `RngStream` fuzz tests
//! for `rans_nx16`.

use std::io::ErrorKind;

use tralala_core::rng::RngStream;

use super::*;

/// Encodes `v` as CRAM `uint7` (big-endian 7-bit groups, MSB set on all but the last byte).
fn push_uint7(out: &mut Vec<u8>, v: u32) {
    let mut parts = [0_u8; 5];
    let mut n = 0_usize;
    let mut cur = v;
    loop {
        parts[n] = u8::try_from(cur & 0x7f).unwrap();
        cur >>= 7;
        n += 1;
        if cur == 0 {
            break;
        }
    }
    for i in (0..n).rev() {
        let hi = if i == 0 { 0 } else { 0x80 };
        out.push(parts[i] | hi);
    }
}

/// Builds a minimal valid order-0 body (`{b'A': 4096}`) with the given start states.
fn push_o0_single_a(out: &mut Vec<u8>, start_states: &[u32]) {
    out.extend_from_slice(&[b'A', 0, 0xa0, 0x00]); // alphabet {'A'}, freq 4096 (0x1000)
    for &st in start_states {
        out.extend_from_slice(&st.to_le_bytes());
    }
}

/// Builds a minimal valid order-1 body (bits=12, contexts {0, 'A'} -> {'A': 4096}).
fn push_o1_single_a(out: &mut Vec<u8>, start_states: &[u32]) {
    out.push(12 << 4); // bits = 12, uncompressed table
    // Alphabet {0, 'A'}: sym=0, next='A', end=0.
    out.extend_from_slice(&[0, b'A', 0]);
    // Context 0: freq[0]=0, run=0, freq['A']=4096.
    out.extend_from_slice(&[0, 0, 0xa0, 0x00]);
    // Context 'A': freq[0]=0, run=0, freq['A']=4096.
    out.extend_from_slice(&[0, 0, 0xa0, 0x00]);
    for &st in start_states {
        out.extend_from_slice(&st.to_le_bytes());
    }
}

#[test]
fn crafted_8byte_1gib_header_inside_ulen_16_fails_before_allocating() {
    // 8-byte ORDER0 stream declaring 1 GiB (1 << 30 = [0x84, 0x80, 0x80, 0x80, 0x00]).
    let hdr = [0x00_u8, 0x84, 0x80, 0x80, 0x80, 0x00, 0x00, 0x00];
    let err = decode(&hdr, 16).unwrap_err();
    assert_eq!(err.kind(), ErrorKind::InvalidData);
    assert!(
        err.to_string().contains("length"),
        "expected length budget error, got: {err}"
    );
    let err0 = decode_bounded(&hdr, 0, 0).unwrap_err();
    assert_eq!(err0.kind(), ErrorKind::InvalidData);
    assert!(err0.to_string().contains("length"), "got: {err0}");
}

#[test]
fn outer_pack_and_rle_1gib_sites_rejected_inside_ulen_16() {
    let one_gib = 1_u32 << 30;

    // Site 1: outer length > ulen (PACK | CAT with 1 symbol = 9 bytes declaring 1 GiB).
    let mut s1 = vec![PACK | CAT];
    push_uint7(&mut s1, one_gib);
    s1.extend_from_slice(&[1, b'A', 0]);
    assert_eq!(decode(&s1, 16).unwrap_err().kind(), ErrorKind::InvalidData);

    // Site 2: pack_meta packed_len = 1 GiB inside ulen = 16.
    let mut s2 = vec![PACK];
    push_uint7(&mut s2, 16);
    s2.extend_from_slice(&[2, b'A', b'B']);
    push_uint7(&mut s2, one_gib);
    let e2 = decode(&s2, 16).unwrap_err();
    assert_eq!(e2.kind(), ErrorKind::InvalidData, "site 2: {e2}");
    assert!(e2.to_string().contains("pack") || e2.to_string().contains("length"));

    // Site 3a: rle_meta meta_len declaring 512 MiB decompressed metadata inside ulen = 16.
    let mut s3a = vec![RLE];
    push_uint7(&mut s3a, 16);
    push_uint7(&mut s3a, one_gib);
    push_uint7(&mut s3a, 1);
    let e3a = decode(&s3a, 16).unwrap_err();
    assert_eq!(e3a.kind(), ErrorKind::InvalidData, "site 3a: {e3a}");
    assert!(e3a.to_string().contains("length") || e3a.to_string().contains("RLE"));

    // Site 3b: rle_meta lit_len = 1 GiB inside ulen = 16.
    let mut s3b = vec![RLE];
    push_uint7(&mut s3b, 16);
    push_uint7(&mut s3b, 5);
    push_uint7(&mut s3b, one_gib);
    let e3b = decode(&s3b, 16).unwrap_err();
    assert_eq!(e3b.kind(), ErrorKind::InvalidData, "site 3b: {e3b}");
    assert!(e3b.to_string().contains("length"));
}

#[test]
fn stripe_and_order1_table_1gib_sites_rejected_inside_ulen_16() {
    let one_gib = 1_u32 << 30;

    // Site 4: stripe lane 0 declaring 1 GiB inside outer ulen = 16.
    let mut lane0 = vec![PACK | CAT];
    push_uint7(&mut lane0, one_gib);
    lane0.extend_from_slice(&[1, b'A', 0]);
    let lane1 = [
        CAT | NO_SIZE,
        b'B',
        b'B',
        b'B',
        b'B',
        b'B',
        b'B',
        b'B',
        b'B',
    ];
    let mut s4 = vec![STRIPE, 16, 2];
    push_uint7(&mut s4, u32::try_from(lane0.len()).unwrap());
    push_uint7(&mut s4, u32::try_from(lane1.len()).unwrap());
    s4.extend_from_slice(&lane0);
    s4.extend_from_slice(&lane1);
    assert_eq!(decode(&s4, 16).unwrap_err().kind(), ErrorKind::InvalidData);

    // Site 5: decode_o1 compressed frequency table declaring 1 GiB inside ulen = 16.
    let mut s5 = vec![ORDER, 16, (12 << 4) | 1];
    push_uint7(&mut s5, one_gib);
    push_uint7(&mut s5, 20);
    push_o0_single_a(&mut s5, &[LOWER; 4]);
    let e5 = decode(&s5, 16).unwrap_err();
    assert_eq!(e5.kind(), ErrorKind::InvalidData, "site 5: {e5}");
    assert!(e5.to_string().contains("length"));
}

#[test]
fn out_of_range_rans_nx16_states_are_rejected_and_boundary_states_accepted() {
    for bad_state in [0_u32, 0x7fff, 0x8000_0000, u32::MAX] {
        // Order-0 N4
        let mut o0 = vec![NO_SIZE];
        push_o0_single_a(&mut o0, &[bad_state, LOWER, LOWER, LOWER]);
        o0.extend_from_slice(&[0_u8; 8]); // extra padding so renorm doesn't fail with truncated
        let err = decode(&o0, 4).unwrap_err();
        assert_eq!(
            err.kind(),
            ErrorKind::InvalidData,
            "o0 {bad_state:#x}: {err}"
        );

        // Order-0 N32
        let mut n32_states = [LOWER; 32];
        n32_states[31] = bad_state;
        let mut o0_32 = vec![NO_SIZE | N32];
        push_o0_single_a(&mut o0_32, &n32_states);
        o0_32.extend_from_slice(&[0_u8; 8]);
        let err = decode(&o0_32, 32).unwrap_err();
        assert_eq!(
            err.kind(),
            ErrorKind::InvalidData,
            "n32 {bad_state:#x}: {err}"
        );

        // Order-1 N4
        let mut o1 = vec![NO_SIZE | ORDER];
        push_o1_single_a(&mut o1, &[LOWER, bad_state, LOWER, LOWER]);
        o1.extend_from_slice(&[0_u8; 8]);
        let err = decode(&o1, 4).unwrap_err();
        assert_eq!(
            err.kind(),
            ErrorKind::InvalidData,
            "o1 {bad_state:#x}: {err}"
        );
    }

    // Valid boundary states: LOWER (0x8000) and (1 << 31) - 1 (0x7fff_ffff).
    let mut ok = vec![NO_SIZE];
    push_o0_single_a(&mut ok, &[LOWER, 0x7fff_ffff, LOWER, 0x7fff_ffff]);
    assert_eq!(decode(&ok, 4).unwrap(), b"AAAA");

    let mut ok_o1 = vec![NO_SIZE | ORDER];
    push_o1_single_a(&mut ok_o1, &[LOWER, 0x7fff_ffff, LOWER, LOWER]);
    assert_eq!(decode(&ok_o1, 4).unwrap(), b"AAAA");
}

#[test]
fn strict_packed_len_accepts_exact_and_rejects_mismatched_sizes() {
    // Valid n=1 (packed_len=0), n=2 (len=16 -> 2), n=4 (len=5 -> 2), n=5 (len=5 -> 3).
    assert_eq!(decode(&[PACK | CAT, 6, 1, b'Z', 0], 6).unwrap(), b"ZZZZZZ");
    let p2 = [PACK | CAT, 16, 2, b'A', b'B', 2, 0b1010_1010, 0b0101_0101];
    assert_eq!(decode(&p2, 16).unwrap(), b"ABABABABBABABABA");
    let p4 = [
        PACK | CAT,
        5,
        4,
        b'A',
        b'C',
        b'G',
        b'T',
        2,
        0b1110_0100,
        0b0000_0010,
    ];
    assert_eq!(decode(&p4, 5).unwrap(), b"ACGTG");

    // Invalid symbol counts (0 and 17).
    assert_eq!(
        decode(&[PACK | CAT, 4, 0, 0], 4).unwrap_err().kind(),
        ErrorKind::InvalidData
    );
    let mut s17 = vec![PACK | CAT, 4, 17];
    s17.extend(0_u8..17);
    s17.extend_from_slice(&[2, 0, 0]);
    assert_eq!(decode(&s17, 4).unwrap_err().kind(), ErrorKind::InvalidData);

    // Mismatched packed_len (too large or too small by 1).
    let bad_cases: &[(&[u8], usize)] = &[
        (&[PACK | CAT, 6, 1, b'Z', 1, 0], 6),         // n=1 expects 0
        (&[PACK | CAT, 16, 2, b'A', b'B', 1, 0], 16), // n=2 expects 2
        (&[PACK | CAT, 16, 2, b'A', b'B', 3, 0, 0, 0], 16), // n=2 expects 2
        (&[PACK | CAT, 5, 4, b'A', b'C', b'G', b'T', 3, 0, 0, 0], 5), // n=4 expects 2
    ];
    for &(buf, ulen) in bad_cases {
        let err = decode(buf, ulen).unwrap_err();
        assert_eq!(err.kind(), ErrorKind::InvalidData, "{buf:x?}");
    }
}

fn mutate_bytes(rng: &mut RngStream, src: &[u8]) -> Vec<u8> {
    let mut out = src.to_vec();
    let ops = 1 + usize::try_from(rng.below(4)).unwrap();
    for _ in 0..ops {
        match rng.below(5) {
            0 if !out.is_empty() => {
                let i = usize::try_from(rng.below(out.len() as u64)).unwrap();
                let bit = u8::try_from(rng.below(8)).unwrap();
                out[i] ^= 1 << bit;
            }
            1 if !out.is_empty() => {
                let i = usize::try_from(rng.below(out.len() as u64)).unwrap();
                out[i] = u8::try_from(rng.below(256)).unwrap();
            }
            2 if out.len() > 1 => {
                let n = usize::try_from(rng.below(out.len() as u64)).unwrap();
                out.truncate(n);
            }
            3 if out.len() < 96 => {
                let pos = usize::try_from(rng.below((out.len() + 1) as u64)).unwrap();
                out.splice(pos..pos, [0x84_u8, 0x80, 0x80, 0x80, 0x00]);
            }
            _ if out.len() < 96 => {
                out.push(u8::try_from(rng.below(256)).unwrap());
            }
            _ => {}
        }
    }
    out
}

#[test]
fn deterministic_rngstream_rans_nx16_mutation_fuzz_respects_budget_and_never_panics() {
    let mut rng = RngStream::new(0x5241_4E53, "W0_2_RANS_NX16_FUZZ");
    let mut o0_seed = vec![0_u8, 12];
    push_o0_single_a(&mut o0_seed, &[LOWER; 4]);
    let mut o1_seed = vec![ORDER, 12];
    push_o1_single_a(&mut o1_seed, &[LOWER; 4]);
    let seeds: Vec<Vec<u8>> = vec![
        o0_seed,
        o1_seed,
        vec![
            STRIPE,
            5,
            2,
            4,
            3,
            CAT | NO_SIZE,
            b'a',
            b'c',
            b'e',
            CAT | NO_SIZE,
            b'b',
            b'd',
        ],
        vec![PACK | CAT, 16, 2, b'A', b'B', 2, 0xAA, 0x55],
        vec![RLE | CAT, 6, 5, 1, b'A', 1, b'A', 5],
    ];
    let budgets = [0_usize, 1, 8, 16, 64, 256];
    for iter in 0..2_000_usize {
        let ulen = budgets[iter % budgets.len()];
        let buf = if iter % 3 == 0 {
            let n = usize::try_from(rng.below(65)).unwrap();
            (0..n)
                .map(|_| u8::try_from(rng.below(256)).unwrap())
                .collect()
        } else {
            let base = &seeds[iter % seeds.len()];
            mutate_bytes(&mut rng, base)
        };
        if let Ok(out) = decode_bounded(&buf, ulen, ulen) {
            assert!(out.len() <= ulen, "iter {iter}: {} > {ulen}", out.len());
        }
    }
}
