//! Synthetic VNTR locus windows and noisy long reads shared by the repeat-mutation tests.
#![allow(
    dead_code,
    reason = "each test file uses a different subset of the helpers"
)]

use std::collections::BTreeMap;
use std::error::Error;

use tralala_core::catalog::{CompiledSegment, LocusSpec};
use tralala_core::genotype::{LocusRefContext, RawReadRecord};
use tralala_core::rng::RngStream;

pub(crate) struct LocusFixture {
    pub(crate) spec: LocusSpec,
    pub(crate) ref_ctx: LocusRefContext,
    pub(crate) lf: Vec<u8>,
    pub(crate) rf: Vec<u8>,
}

pub(crate) fn muc1_unit_map(locus: &LocusSpec) -> BTreeMap<String, Vec<u8>> {
    let mut map = BTreeMap::new();
    for seg in &locus.branches[0].segments {
        if let CompiledSegment::Repeat { units, .. } = seg {
            for u in units {
                map.insert(u.symbol.clone(), u.seq.clone());
            }
        }
    }
    map
}

pub(crate) fn synth_flanks(seed: u64, flank_len: usize) -> (Vec<u8>, Vec<u8>) {
    let mut rng = RngStream::new(seed, "flanks");
    let bases = b"ACGT";
    let mut mk = || {
        (0..flank_len)
            .map(|_| bases[(rng.next_u64() & 3) as usize])
            .collect::<Vec<u8>>()
    };
    (mk(), mk())
}

pub(crate) fn make_locus_window(
    mut spec: LocusSpec,
    ref_repeat_plus: &[u8],
    flank_len: usize,
    seed: u64,
) -> Result<LocusFixture, Box<dyn Error>> {
    let (lf, rf) = synth_flanks(seed, flank_len);
    spec.start0 = flank_len as u64;
    spec.end = (flank_len + ref_repeat_plus.len()) as u64;
    let win = [lf.as_slice(), ref_repeat_plus, rf.as_slice()].concat();
    let ref_ctx = LocusRefContext::from_window(&spec, 0, &win)?;
    Ok(LocusFixture {
        spec,
        ref_ctx,
        lf,
        rf,
    })
}

pub(crate) fn add_noisy_ont_spanning_reads(
    out: &mut Vec<RawReadRecord>,
    lf: &[u8],
    rep_plus: &[u8],
    rf: &[u8],
    params: (&str, usize, u64),
) {
    let (tag, count, seed) = params;
    let mut rng = RngStream::new(seed, tag);
    let fl = lf.len().min(600);
    let lf_tail = &lf[lf.len() - fl..];
    let rf_head = &rf[..rf.len().min(600)];
    let pos0 = i64::try_from(lf.len() - fl).unwrap_or(0);

    for i in 0..count {
        let mut seq = [lf_tail, rep_plus, rf_head].concat();
        for b in &mut seq[lf_tail.len()..lf_tail.len() + rep_plus.len()] {
            if (rng.next_u64() % 1000) < 18 {
                *b = match *b {
                    b'A' => b'G',
                    b'G' => b'A',
                    b'C' => b'T',
                    _ => b'C',
                };
            }
        }
        let len = seq.len();
        out.push(RawReadRecord {
            qname: format!("{tag}_{i}").into_bytes(),
            seq,
            qual: vec![18; len],
            ref_id: 0,
            pos0,
            end0: pos0 + i64::try_from(len).unwrap_or(0),
            mapq: 60,
            flag: if (i & 1) == 1 { 0x10 } else { 0 },
            cigar_ops: vec![u32::try_from(len).unwrap_or(0) << 4],
            ..RawReadRecord::default()
        });
    }
}

/// Tiles 2x150 bp pairs (420 bp inserts) every `step_bp` across one plus-strand molecule.
pub(crate) fn tile_short_reads(
    out: &mut Vec<RawReadRecord>,
    full_mol_plus: &[u8],
    tag: &str,
    step_bp: usize,
) {
    let (rlen, ins_len) = (150_usize, 420_usize);
    let (mut pos, mut idx) = (0_usize, 0_usize);
    while pos + ins_len <= full_mol_plus.len() {
        let qn = format!("{tag}_{idx}").into_bytes();
        let r2_start = pos + ins_len - rlen;
        out.push(RawReadRecord {
            qname: qn.clone(),
            seq: full_mol_plus[pos..pos + rlen].to_vec(),
            qual: vec![35; rlen],
            ref_id: 0,
            pos0: i64::try_from(pos).unwrap_or(0),
            end0: i64::try_from(pos + rlen).unwrap_or(0),
            mapq: 60,
            flag: 0x1 | 0x2 | 0x20 | 0x40,
            next_ref_id: 0,
            next_pos0: i64::try_from(r2_start).unwrap_or(0),
            tlen: 420,
            cigar_ops: vec![150_u32 << 4],
            ..RawReadRecord::default()
        });
        out.push(RawReadRecord {
            qname: qn,
            seq: full_mol_plus[r2_start..pos + ins_len].to_vec(),
            qual: vec![35; rlen],
            ref_id: 0,
            pos0: i64::try_from(r2_start).unwrap_or(0),
            end0: i64::try_from(pos + ins_len).unwrap_or(0),
            mapq: 60,
            flag: 0x1 | 0x2 | 0x10 | 0x80,
            next_ref_id: 0,
            next_pos0: i64::try_from(pos).unwrap_or(0),
            tlen: -420,
            cigar_ops: vec![150_u32 << 4],
            ..RawReadRecord::default()
        });
        pos += step_bp;
        idx += 1;
    }
}
