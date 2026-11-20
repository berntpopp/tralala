//! Synthetic short-read windows and read pairs shared by the short-read integration tests.
#![allow(
    dead_code,
    reason = "each test file uses a different subset of the helpers"
)]

use std::error::Error;

use tralala_core::catalog::LocusSpec;
use tralala_core::genotype::{LocusRefContext, RawReadRecord};
use tralala_core::rng::RngStream;

pub(crate) fn make_non_repetitive_flank(len: usize, seed: u64) -> Vec<u8> {
    let mut rng = RngStream::new(seed, "SYNTH_FLANK");
    let alphabet = *b"ACGT";
    let mut out = Vec::with_capacity(len);
    for _ in 0..len {
        let idx = usize::try_from(rng.below(4)).unwrap_or(0);
        out.push(alphabet[idx]);
    }
    out
}

pub(crate) struct SynthShortWindow {
    pub(crate) locus: LocusSpec,
    pub(crate) ref_ctx: LocusRefContext,
    pub(crate) left_flank: Vec<u8>,
    pub(crate) right_flank: Vec<u8>,
}

pub(crate) fn build_synth_window(
    mut locus: LocusSpec,
    ref_repeat: &[u8],
    seed: u64,
) -> Result<SynthShortWindow, Box<dyn Error>> {
    let flank_len = 2_000_usize;
    let left_flank = make_non_repetitive_flank(flank_len, seed);
    let right_flank = make_non_repetitive_flank(flank_len, seed ^ 0x9E37);
    locus.start0 = flank_len as u64;
    locus.end = (flank_len + ref_repeat.len()) as u64;

    let mut window = Vec::with_capacity(flank_len * 2 + ref_repeat.len());
    window.extend_from_slice(&left_flank);
    window.extend_from_slice(ref_repeat);
    window.extend_from_slice(&right_flank);
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    Ok(SynthShortWindow {
        locus,
        ref_ctx,
        left_flank,
        right_flank,
    })
}

pub(crate) fn make_fr_pair(
    qname: &[u8],
    r1_seq_pos: (Vec<u8>, i64, i32),
    r2_seq_pos: (Vec<u8>, i64, i32),
    qual_val: u8,
) -> [RawReadRecord; 2] {
    let (s1, p1, tlen) = r1_seq_pos;
    let (s2, p2, _) = r2_seq_pos;
    let l1 = i64::try_from(s1.len()).unwrap_or(150);
    let l2 = i64::try_from(s2.len()).unwrap_or(150);
    let c1 = u32::try_from(s1.len()).unwrap_or(150) << 4;
    let c2 = u32::try_from(s2.len()).unwrap_or(150) << 4;
    [
        RawReadRecord {
            qname: qname.to_vec(),
            seq: s1.clone(),
            qual: vec![qual_val; s1.len()],
            ref_id: 0,
            pos0: p1,
            end0: p1 + l1,
            mapq: 60,
            flag: 0x1 | 0x2 | 0x20 | 0x40,
            next_ref_id: 0,
            next_pos0: p2,
            tlen,
            cigar_ops: vec![c1],
            ..RawReadRecord::default()
        },
        RawReadRecord {
            qname: qname.to_vec(),
            seq: s2.clone(),
            qual: vec![qual_val; s2.len()],
            ref_id: 0,
            pos0: p2,
            end0: p2 + l2,
            mapq: 60,
            flag: 0x1 | 0x2 | 0x10 | 0x80,
            next_ref_id: 0,
            next_pos0: p1,
            tlen: -tlen,
            cigar_ops: vec![c2],
            ..RawReadRecord::default()
        },
    ]
}

#[expect(
    clippy::integer_division,
    reason = "synthetic test read-spacing step calculation"
)]
pub(crate) fn add_flank_background_pairs(
    reads: &mut Vec<RawReadRecord>,
    win: &SynthShortWindow,
    pairs_per_1kb: usize,
    insert_bp: usize,
) {
    let read_len = 150_usize;
    let step = 1_000_usize / pairs_per_1kb.max(1);
    let mut pos = 50_usize;
    let mut idx = 0_usize;
    while pos + insert_bp <= 1_800 {
        let r1 = win.left_flank[pos..pos + read_len].to_vec();
        let r2_end = pos + insert_bp;
        let r2 = win.left_flank[r2_end - read_len..r2_end].to_vec();
        let p1 = i64::try_from(pos).unwrap_or(0);
        let p2 = i64::try_from(r2_end - read_len).unwrap_or(0);
        let ins_i = i32::try_from(insert_bp).unwrap_or(400);
        let qn = format!("bg_l_{idx}").into_bytes();
        reads.extend(make_fr_pair(&qn, (r1, p1, ins_i), (r2, p2, ins_i), 35));
        pos += step.max(8);
        idx += 1;
    }

    let r_base = usize::try_from(win.locus.end).unwrap_or(2_060);
    let mut r_off = 200_usize;
    while r_off + insert_bp <= 1_900 {
        let r1 = win.right_flank[r_off..r_off + read_len].to_vec();
        let r2_end = r_off + insert_bp;
        let r2 = win.right_flank[r2_end - read_len..r2_end].to_vec();
        let p1 = i64::try_from(r_base + r_off).unwrap_or(0);
        let p2 = i64::try_from(r_base + r2_end - read_len).unwrap_or(0);
        let ins_i = i32::try_from(insert_bp).unwrap_or(400);
        let qn = format!("bg_r_{idx}").into_bytes();
        reads.extend(make_fr_pair(&qn, (r1, p1, ins_i), (r2, p2, ins_i), 35));
        r_off += step.max(8);
        idx += 1;
    }
}

pub(crate) fn tile_haplotype_short_pairs(
    reads: &mut Vec<RawReadRecord>,
    win: &SynthShortWindow,
    allele_seq: &[u8],
    tag: &str,
    step_and_ins: (usize, usize),
) {
    let (step_bp, insert_bp) = step_and_ins;
    let read_len = 150_usize;
    let mut hap =
        Vec::with_capacity(win.left_flank.len() + allele_seq.len() + win.right_flank.len());
    hap.extend_from_slice(&win.left_flank);
    hap.extend_from_slice(allele_seq);
    hap.extend_from_slice(&win.right_flank);

    let repeat_start = win.left_flank.len();
    let repeat_end = repeat_start + allele_seq.len();
    let first = repeat_start.saturating_sub(insert_bp + 40);
    let last = (repeat_end + 40).min(hap.len().saturating_sub(insert_bp));
    let mut h_pos = first;
    let mut idx = 0_usize;

    while h_pos <= last {
        let r1 = hap[h_pos..h_pos + read_len].to_vec();
        let r2_start = h_pos + insert_bp - read_len;
        let r2 = hap[r2_start..r2_start + read_len].to_vec();
        if h_pos + insert_bp > repeat_start && h_pos < repeat_end {
            let p1 = map_hap_pos_to_ref(h_pos, repeat_start, repeat_end, win.locus.end);
            let p2 = map_hap_pos_to_ref(r2_start, repeat_start, repeat_end, win.locus.end);
            let r1_pure = h_pos >= repeat_start && h_pos + read_len <= repeat_end;
            let r2_pure = r2_start >= repeat_start && r2_start + read_len <= repeat_end;
            let obs_tlen = if r1_pure || r2_pure {
                0
            } else {
                i32::try_from((p2 + 150) - p1).unwrap_or(400)
            };
            let mut pair = make_fr_pair(
                format!("{tag}_{idx}").as_bytes(),
                (r1, p1, obs_tlen),
                (r2, p2, obs_tlen),
                35,
            );
            mark_pure_repeat_mate(&mut pair[0], r1_pure, r2_pure, p2);
            mark_pure_repeat_mate(&mut pair[1], r2_pure, r1_pure, p1);
            reads.extend(pair);
        }
        h_pos += step_bp.max(4);
        idx += 1;
    }
}

pub(crate) fn map_hap_pos_to_ref(
    h_pos: usize,
    rep_start: usize,
    rep_end: usize,
    ref_rep_end: u64,
) -> i64 {
    if h_pos < rep_start {
        i64::try_from(h_pos).unwrap_or(0)
    } else if h_pos >= rep_end {
        i64::try_from(ref_rep_end).unwrap_or(0) + i64::try_from(h_pos - rep_end).unwrap_or(0)
    } else {
        i64::try_from(rep_start).unwrap_or(0)
    }
}

pub(crate) fn mark_pure_repeat_mate(
    rec: &mut RawReadRecord,
    self_pure: bool,
    mate_pure: bool,
    mate_pos0: i64,
) {
    if self_pure && mate_pure {
        rec.ref_id = -1;
        rec.pos0 = -1;
        rec.end0 = -1;
        rec.next_ref_id = -1;
        rec.next_pos0 = -1;
        rec.mapq = 0;
        rec.flag |= 0x4 | 0x8;
        rec.flag &= !0x2;
        rec.cigar_ops.clear();
    } else if self_pure {
        rec.pos0 = mate_pos0;
        rec.end0 = mate_pos0 + 1;
        rec.mapq = 0;
        rec.flag |= 0x4;
        rec.flag &= !0x2;
        rec.cigar_ops.clear();
    } else if mate_pure {
        rec.flag |= 0x8;
        rec.flag &= !0x2;
        rec.next_pos0 = rec.pos0;
    }
}

pub(crate) fn sample_diploid_cag(
    win: &SynthShortWindow,
    u1: usize,
    u2: usize,
) -> Vec<RawReadRecord> {
    let mut reads = Vec::new();
    add_flank_background_pairs(&mut reads, win, 100, 420);
    tile_haplotype_short_pairs(&mut reads, win, &b"CAG".repeat(u1), "h1", (20, 420));
    tile_haplotype_short_pairs(&mut reads, win, &b"CAG".repeat(u2), "h2", (20, 420));
    reads
}
