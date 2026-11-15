//! Synthetic long-read windows and reads shared by the long-read integration tests.
#![allow(
    dead_code,
    reason = "each test file uses a different subset of the helpers"
)]

use std::error::Error;

use tralala_core::catalog::LocusSpec;
use tralala_core::genotype::{LocusRefContext, RawReadRecord};
use tralala_core::rng::RngStream;

pub(crate) type TestResult<T = ()> = Result<T, Box<dyn Error>>;

pub(crate) fn make_flank(len: usize, seed: u64) -> Vec<u8> {
    let mut rng = RngStream::new(seed, "LONG_FLANK");
    let bases = *b"ACGT";
    let mut out = Vec::with_capacity(len);
    for _ in 0..len {
        let idx = usize::try_from(rng.below(4)).unwrap_or(0);
        out.push(bases[idx]);
    }
    out
}

pub(crate) struct SynthLongWindow {
    pub(crate) locus: LocusSpec,
    pub(crate) ref_ctx: LocusRefContext,
    pub(crate) left_flank: Vec<u8>,
    pub(crate) right_flank: Vec<u8>,
}

pub(crate) fn build_long_window(
    mut locus: LocusSpec,
    ref_repeat: &[u8],
    seed: u64,
) -> Result<SynthLongWindow, Box<dyn Error>> {
    let flank_len = 3_000_usize;
    let left_flank = make_flank(flank_len, seed);
    let right_flank = make_flank(flank_len, seed ^ 0x517C);
    locus.start0 = flank_len as u64;
    locus.end = (flank_len + ref_repeat.len()) as u64;

    let mut win = Vec::with_capacity(flank_len * 2 + ref_repeat.len());
    win.extend_from_slice(&left_flank);
    win.extend_from_slice(ref_repeat);
    win.extend_from_slice(&right_flank);
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &win)?;
    Ok(SynthLongWindow {
        locus,
        ref_ctx,
        left_flank,
        right_flank,
    })
}

pub(crate) fn make_spanning_long_read(
    qname: &[u8],
    win: &SynthLongWindow,
    repeat_seq: &[u8],
    snv_override: Option<(usize, u8)>,
    rq_and_q: (f32, u8),
) -> RawReadRecord {
    let left_len = 1_200_usize;
    let right_len = 1_200_usize;
    let mut left_slice = win.left_flank[win.left_flank.len() - left_len..].to_vec();
    if let Some((offset_from_locus, alt_base)) = snv_override
        && offset_from_locus <= left_len
    {
        left_slice[left_len - offset_from_locus] = alt_base;
    }
    let right_slice = &win.right_flank[..right_len];

    let mut seq = Vec::with_capacity(left_len + repeat_seq.len() + right_len);
    seq.extend_from_slice(&left_slice);
    seq.extend_from_slice(repeat_seq);
    seq.extend_from_slice(right_slice);

    let ref_rep_bp = usize::try_from(win.locus.ref_len_bp()).unwrap_or(0);
    let mut cigar = Vec::new();
    cigar.push(u32::try_from(left_len).unwrap_or(1_200) << 4);
    if repeat_seq.len() >= ref_rep_bp {
        if ref_rep_bp > 0 {
            cigar.push(u32::try_from(ref_rep_bp).unwrap_or(0) << 4);
        }
        let ins_bp = repeat_seq.len() - ref_rep_bp;
        if ins_bp > 0 {
            cigar.push((u32::try_from(ins_bp).unwrap_or(0) << 4) | 1);
        }
    } else {
        if !repeat_seq.is_empty() {
            cigar.push(u32::try_from(repeat_seq.len()).unwrap_or(0) << 4);
        }
        let del_bp = ref_rep_bp - repeat_seq.len();
        cigar.push((u32::try_from(del_bp).unwrap_or(0) << 4) | 2);
    }
    cigar.push(u32::try_from(right_len).unwrap_or(1_200) << 4);

    let pos0 = i64::try_from(win.locus.start0).unwrap_or(3_000) - 1_200;
    let end0 = i64::try_from(win.locus.end).unwrap_or(3_060) + 1_200;
    let (rq, q) = rq_and_q;
    RawReadRecord {
        qname: qname.to_vec(),
        seq: seq.clone(),
        qual: vec![q; seq.len()],
        ref_id: 0,
        pos0,
        end0,
        mapq: 60,
        flag: 0,
        next_ref_id: -1,
        next_pos0: -1,
        tlen: 0,
        rq: Some(rq),
        cigar_ops: cigar,
        ..RawReadRecord::default()
    }
}

pub(crate) fn censored_long_read(
    win: &SynthLongWindow,
    name: &str,
    tail: &[u8],
) -> TestResult<RawReadRecord> {
    let left_len = 800_usize;
    let mut seq = win.left_flank[win.left_flank.len() - left_len..].to_vec();
    seq.extend_from_slice(tail);
    let clip = u32::try_from(tail.len())?;
    Ok(RawReadRecord {
        qname: name.as_bytes().to_vec(),
        qual: vec![28; seq.len()],
        seq,
        ref_id: 0,
        pos0: i64::try_from(win.locus.start0)? - 800,
        end0: i64::try_from(win.locus.start0)?,
        mapq: 60,
        flag: 0,
        next_ref_id: -1,
        next_pos0: -1,
        tlen: 0,
        rq: Some(0.99),
        trail_soft_clip: clip,
        cigar_ops: vec![(800_u32 << 4), (clip << 4) | 4],
        ..RawReadRecord::default()
    })
}

pub(crate) fn deep_spanning_reads(
    win: &SynthLongWindow,
    n: usize,
    units: usize,
) -> Vec<RawReadRecord> {
    (0..n)
        .map(|i| {
            make_spanning_long_read(
                format!("deep_{i:05}").as_bytes(),
                win,
                &b"CAG".repeat(units),
                None,
                (0.999, 35),
            )
        })
        .collect()
}
