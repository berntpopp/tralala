//! Unit tests of [`super`]: integer forms, canonical Huffman codes, the substitution matrix,
//! tag lines and the encodings a light decode may leave unread.

use super::*;

type TestResult = std::result::Result<(), Box<dyn std::error::Error>>;

#[test]
fn ltf8_reads_one_to_nine_bytes() -> TestResult {
    for (bytes, want) in [
        (&[0x05][..], 5_u64),
        (&[0x81, 0x02], 0x102),
        (&[0xc1, 0x02, 0x03], 0x1_0203),
        (&[0xff, 1, 2, 3, 4, 5, 6, 7, 8], 0x0102_0304_0506_0708),
    ] {
        let mut src = Src(bytes);
        assert_eq!(ltf8(&mut src)?, want);
        assert_eq!(src.0, &[] as &[u8]);
    }
    Ok(())
}

#[test]
fn canonical_huffman_codes_follow_length_then_symbol() -> TestResult {
    // Symbols 7 (1 bit), 3 and 9 (2 bits): codes 0, 10, 11.
    let h = Huffman::new(&[9, 7, 3], &[2, 1, 2])?;
    let core = [0b0101_1000_u8];
    let mut st = Streams::new(&core, Vec::new());
    let e = Enc::Huffman(h);
    let got: Vec<i32> = (0..3).map(|_| st.int(&e)).collect::<Result<_>>()?;
    assert_eq!(got, [7, 3, 9]);
    // One zero-length symbol reads no bits.
    let one = Enc::Huffman(Huffman::new(&[42], &[0])?);
    let mut st = Streams::new(&[], Vec::new());
    assert_eq!(st.int(&one)?, 42);
    Ok(())
}

#[test]
fn substitution_codes_pick_the_other_bases_in_order() {
    // Reference A: C=0, G=1, T=2, N=3 (0b00_01_10_11); reference T: N=0, A=1, C=2, G=3.
    let m = substitution_matrix(&[0b0001_1011, 0, 0, 0b0110_1100, 0]);
    assert_eq!(m[0], *b"CGTN");
    assert_eq!(m[3], *b"NACG");
}

#[test]
fn tag_lines_split_on_nul() {
    let lines = tag_lines(b"NMcMDZ\0\0dxc\0");
    assert_eq!(lines, vec![vec![*b"NMc", *b"MDZ"], vec![], vec![*b"dxc"]]);
}

#[test]
fn only_encodings_on_blocks_no_kept_series_reads_are_skippable() {
    let used: FxHashSet<i32> = [11, 12].into_iter().collect();
    assert!(skippable(&Enc::External(30), &used));
    assert!(!skippable(&Enc::External(12), &used));
    let len_ext = Enc::ByteArrayLen(Box::new((Enc::External(40), Enc::External(40))));
    assert!(skippable(&len_ext, &used));
    assert!(!skippable(&Enc::Beta { offset: 0, bits: 3 }, &used));
}

#[test]
fn an_unknown_encoding_is_never_skippable() {
    // It may read core bits (GAMMA, SUBEXP, ...): left unread, later core reads would shift.
    let used = FxHashSet::default();
    assert!(!skippable(&Enc::Unknown, &used));
    assert!(!skippable(&Enc::Unreadable(2), &used));
    let len_unknown = Enc::ByteArrayLen(Box::new((Enc::Unknown, Enc::External(40))));
    assert!(!skippable(&len_unknown, &used));
}

#[test]
fn core_bits_left_over_are_an_error() -> TestResult {
    let e = Enc::Beta { offset: 0, bits: 4 };
    let mut st = Streams::new(&[0b1010_0110, 0b1000_0000], Vec::new());
    assert_eq!(st.int(&e)?, 0b1010);
    assert!(st.core_consumed().is_err(), "a whole byte and a half left");
    st.int(&e)?;
    assert!(st.core_consumed().is_err(), "one byte left");
    st.int(&e)?;
    // The rest of the last byte is padding.
    st.core_consumed()?;
    Ok(())
}

#[test]
fn huffman_lut8_matches_slow_across_byte_boundaries_and_long_codes() -> TestResult {
    // Complete canonical tree with code lengths 1, 3, 5, 8, 9, 10 (Kraft sum = 1).
    let syms = [
        10, 20, 21, 22, 30, 31, 32, 40, 41, 42, 43, 44, 45, 46, 50, 60, 61,
    ];
    let lens = [1, 3, 3, 3, 5, 5, 5, 8, 8, 8, 8, 8, 8, 8, 9, 10, 10];
    let h = Huffman::new(&syms, &lens)?;
    let seq = [10, 21, 32, 44, 50, 61, 60, 40, 20, 30, 10, 22];
    let mut bits = vec![true, false, true]; // 3-bit prefix -> odd starting bit offset
    for &want in &seq {
        let &(len, _, code) = h.codes.iter().find(|&&(_, s, _)| s == want).ok_or("sym")?;
        for shift in (0..len).rev() {
            bits.push((code >> shift) & 1 != 0);
        }
    }
    let mut buf = vec![0_u8; bits.len().div_ceil(8)];
    for (i, &b) in bits.iter().enumerate() {
        if b {
            buf[i >> 3] |= 1_u8 << (7 - (i & 7));
        }
    }
    let (mut fast, mut slow) = (
        Streams::new(&buf, Vec::new()),
        Streams::new(&buf, Vec::new()),
    );
    let prefix = Enc::Beta { offset: 0, bits: 3 };
    assert_eq!(fast.int(&prefix)?, 0b101);
    assert_eq!(slow.int(&prefix)?, 0b101);
    let enc = Enc::Huffman(h.clone());
    for &want in &seq {
        assert_eq!(fast.int(&enc)?, want);
        assert_eq!(slow.huffman_slow(&h)?, want);
        assert_eq!(fast.core.at, slow.core.at);
    }
    fast.core_consumed()?;
    Ok(())
}

#[test]
fn malformed_huffman_alphabets_are_rejected_without_overflow() {
    // 0-length code in a multi-symbol alphabet is invalid.
    assert!(Huffman::new(&[0, 1], &[0, 1]).is_err());
    // Over-subscribed lengths (`1, 1, 31`: Kraft sum > 1) must error, not overflow `u32` shift.
    assert!(Huffman::new(&[0, 1, 2], &[1, 1, 31]).is_err());
    assert!(Huffman::new(&[0, 1, 2], &[1, 1, 1]).is_err());
}

#[test]
fn only_an_encoding_noodles_reads_is_unsupported_rather_than_an_error() -> TestResult {
    use std::io::ErrorKind;
    // GAMMA goes to `noodles`; GOLOMB, SUBEXP and GOLOMB_RICE make it panic.
    for (codec, kind) in [
        (9, ErrorKind::Unsupported),
        (2, ErrorKind::Other),
        (7, ErrorKind::Other),
        (8, ErrorKind::Other),
    ] {
        let enc = read_enc(&mut Src(&[codec, 2, 0, 0]))?.map_ids(&|_| 0);
        let mut st = Streams::new(&[], Vec::new());
        let err = st.int(&enc).err().map(|e| e.kind());
        assert_eq!(err, Some(kind), "codec {codec}");
    }
    Ok(())
}
