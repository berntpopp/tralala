//! Synthetic VNTR locus windows and noisy long reads shared by the repeat-mutation tests.
#![allow(
    dead_code,
    reason = "each test file uses a different subset of the helpers"
)]

use std::collections::BTreeMap;
use std::error::Error;
use std::fs;
use std::path::Path;

use tralala_core::catalog::{CompiledSegment, LocusSpec, load_pack_json};
use tralala_core::genotype::{LocusRefContext, RawReadRecord};
use tralala_core::rng::RngStream;

pub(crate) struct LocusFixture {
    pub(crate) spec: LocusSpec,
    pub(crate) ref_ctx: LocusRefContext,
    pub(crate) lf: Vec<u8>,
    pub(crate) rf: Vec<u8>,
}

pub(crate) fn load_bundled_muc1() -> Result<LocusSpec, Box<dyn Error>> {
    let p = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../packs/ADTKD_MUC1/pack.json");
    Ok(load_pack_json(&fs::read_to_string(p)?, "hg38")?)
}

pub(crate) fn build_muc1_pack_array(
    umap: &BTreeMap<String, Vec<u8>>,
    total_units: usize,
    mut_inject: Option<(usize, &str, &[u8])>,
) -> Vec<u8> {
    let prefix = ["1", "2", "3", "4", "5", "C"];
    let suffix = ["6p", "7", "8", "9"];
    let mid_len = total_units.saturating_sub(prefix.len() + suffix.len());
    let cycle = ["X", "A", "B", "X", "D", "E", "C", "X"];
    let mut syms: Vec<&str> = Vec::with_capacity(total_units);
    syms.extend_from_slice(&prefix);
    for i in 0..mid_len {
        syms.push(cycle[i % cycle.len()]);
    }
    syms.extend_from_slice(&suffix);

    let mut out = Vec::with_capacity(total_units * 60 + 32);
    for (idx0, &default_sym) in syms.iter().enumerate() {
        if let Some((target_idx0, _unit_sym, mut_bytes)) = mut_inject
            && idx0 == target_idx0
        {
            out.extend_from_slice(mut_bytes);
        } else {
            out.extend_from_slice(&umap[default_sym]);
        }
    }
    out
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
    tile_pairs(out, full_mol_plus, (tag, step_bp), (420, false));
}

/// Tiles 2x150 bp pairs of `ins_len`-bp inserts every `step_bp`: `F1R2` (R1 forward on the
/// insert's left end), or `F2R1` when `f2r1` (R2 forward on the left, R1 reverse on the right).
pub(crate) fn tile_pairs(
    out: &mut Vec<RawReadRecord>,
    full_mol_plus: &[u8],
    (tag, step_bp): (&str, usize),
    (ins_len, f2r1): (usize, bool),
) {
    let rlen = 150_usize;
    let (left_flag, right_flag) = if f2r1 { (0xA0, 0x50) } else { (0x60, 0x90) };
    let tlen = i32::try_from(ins_len).unwrap_or(0);
    let (mut pos, mut idx) = (0_usize, 0_usize);
    while pos + ins_len <= full_mol_plus.len() {
        let qn = format!("{tag}_{idx}").into_bytes();
        let right = pos + ins_len - rlen;
        let mate = |start: usize, mate_start: usize, flag: u16, tlen: i32| RawReadRecord {
            qname: qn.clone(),
            seq: full_mol_plus[start..start + rlen].to_vec(),
            qual: vec![35; rlen],
            ref_id: 0,
            pos0: i64::try_from(start).unwrap_or(0),
            end0: i64::try_from(start + rlen).unwrap_or(0),
            mapq: 60,
            flag: 0x1 | 0x2 | flag,
            next_ref_id: 0,
            next_pos0: i64::try_from(mate_start).unwrap_or(0),
            tlen,
            cigar_ops: vec![150_u32 << 4],
            ..RawReadRecord::default()
        };
        out.push(mate(pos, right, left_flag, tlen));
        out.push(mate(right, pos, right_flag, -tlen));
        pos += step_bp;
        idx += 1;
    }
}
