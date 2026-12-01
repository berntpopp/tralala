//! #111: short reads whose flanks do not truly match their locus.

use super::locate_read_anchors;
use crate::automaton::{DecompScratch, decompose_slice};
use crate::catalog::{LocusSpec, parse_trgt_catalog};
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::fragment::reconcile_and_classify_short;
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::{LocusRefContext, RawReadRecord};
use crate::rng::RngStream;

fn rand_dna(n: usize, label: &str) -> Vec<u8> {
    let mut rng = RngStream::new(0x111, label);
    (0..n)
        .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
        .collect()
}

/// The `(unit)n` locus over `[start0, start0 + tract)` of a reference window at 0.
fn locus_over(
    reference: &[u8],
    (start0, tract): (usize, usize),
    unit: &str,
) -> Result<(LocusSpec, LocusRefContext), String> {
    let end = start0 + tract;
    let bed = format!("chr9\t{start0}\t{end}\tID=S;MOTIFS={unit};STRUC=({unit})n\n");
    let locus = parse_trgt_catalog(&bed)
        .map_err(|e| e.to_string())?
        .remove(0);
    let ctx = LocusRefContext::from_window(&locus, 0, reference).map_err(|e| e.to_string())?;
    Ok((locus, ctx))
}

/// The 150 bp read of `hap` at `h`, aligned gap-free there (`150M`, `MAPQ` 60), with a base
/// substituted at each of `errs` (read offsets).
fn gap_free_read(hap: &[u8], h: usize, errs: &[usize]) -> RawReadRecord {
    let mut seq = hap[h..h + 150].to_vec();
    for &i in errs {
        seq[i] = if seq[i] == b'G' { b'C' } else { b'G' };
    }
    let pos0 = i64::try_from(h).unwrap_or(0);
    RawReadRecord {
        qname: format!("q{h}").into_bytes(),
        seq,
        qual: vec![37; 150],
        pos0,
        end0: pos0 + 150,
        mapq: 60,
        cigar_ops: vec![150 << 4],
        ..RawReadRecord::default()
    }
}

/// `(offset, repcn)` of every gap-free 150 bp read of `hap` that anchors both flanks of `locus`.
fn enclosed(
    hap: &[u8],
    (locus, ctx): (&LocusSpec, &LocusRefContext),
    errs: &dyn Fn(usize) -> Vec<usize>,
) -> Vec<(usize, u32)> {
    let (p, mut scratch) = (ShortModelParams::default(), DecompScratch::default());
    let mut out = Vec::new();
    for h in 0..=hap.len() - 150 {
        let hit = locate_read_anchors(&gap_free_read(hap, h, &errs(h)), locus, ctx, &p);
        if let (Some(le), Some(rs)) = (hit.left_end, hit.right_start)
            && le <= rs
        {
            let cn = decompose_slice(locus, &hit.seq_plus[le..rs], None, false, &mut scratch);
            out.push((h, cn.repcn));
        }
    }
    out
}

/// D (HG002 `chr10:29833662` `(TA)13` before a `TA`-rich flank of period 22): a reference read
/// ending under a probe's length into that flank fit the 64 bp probe 22 bp early, inside the
/// tract, and counted 2. With 1-2 sequencing errors the shifted reference fit it at 20 bp too
/// (a tie off the alignment's junction: kept); with 3 (an untrusted alignment) it was kept as
/// it was. Errors sit far into the left flank. Every enclosing read counts 13.
#[test]
fn a_periodic_flank_probe_inside_the_tract_never_encloses_short() -> Result<(), String> {
    let near_left = b"GTCATTAGTGTATGTGTGTTTG";
    let period = b"TGTATATATATGTGTATATATA";
    let near_right = [period.repeat(4), b"TGCATCCAGT".to_vec()].concat();
    let left = [
        rand_dna(300 - near_left.len(), "D_left"),
        near_left.to_vec(),
    ]
    .concat();
    let right = [
        near_right.clone(),
        rand_dna(300 - near_right.len(), "D_right"),
    ]
    .concat();
    let reference = [&left[..], &b"TA".repeat(13), &right[..]].concat();
    let (locus, ctx) = locus_over(&reference, (300, 26), "TA")?;
    for n_err in 1..=3 {
        // Errors 30-50 bp before the tract, inside the read.
        let errs = |h: usize| {
            (0..n_err)
                .map(|k| 250 + 10 * k)
                .filter_map(|x: usize| x.checked_sub(h))
                .filter(|&i| i < 150)
                .collect::<Vec<_>>()
        };
        let got = enclosed(&reference, (&locus, &ctx), &errs);
        let bad: Vec<_> = got.iter().filter(|g| g.1 != 13).collect();
        assert!(
            !got.is_empty() && bad.is_empty(),
            "{n_err} errors: (offset, repcn) off 13: {bad:?}"
        );
    }
    Ok(())
}

/// HG002 `chr4:181403849` `(AG)9` with a 95%-identical copy `(AG)5` a few hundred bp upstream: mates the
/// aligner placed on that copy (`MAPQ` 60, 151M) merged and anchored this locus's flanks with
/// 3 errors each, enclosing 5 units; and a copy mate merged with a locus mate 470 bp away by a
/// sequence overlap the copy fakes. Reads placed clear of the tract enclose nothing here, and
/// mates whose alignments are further apart than the tract allows do not merge.
#[test]
fn reads_aligned_on_a_nearby_copy_enclose_nothing() -> Result<(), String> {
    let (l, r) = (rand_dna(70, "C_l"), rand_dna(70, "C_r"));
    let diverge = |s: &[u8], at: &[usize]| {
        let mut v = s.to_vec();
        for &i in at {
            v[i] = if v[i] == b'A' { b'C' } else { b'A' };
        }
        v
    };
    let (cl, cr) = (diverge(&l, &[8, 30, 52]), diverge(&r, &[15, 40, 61]));
    let copy = [&cl[..], &b"AG".repeat(5), &cr[..]].concat();
    let gap = rand_dna(60, "C_gap");
    let head = [rand_dna(150, "C_head"), copy.clone(), gap].concat();
    let tract0 = head.len() + l.len();
    let reference = [
        &head[..],
        &l,
        &b"AG".repeat(9),
        &r,
        &rand_dna(400, "C_tail"),
    ]
    .concat();
    let (locus, ctx) = locus_over(&reference, (tract0, 18), "AG")?;
    let cfg = crate::genotype::GenotypeConfig::default();
    let prof = SampleProfile::calibrate(&[], &locus, &ctx, 2, &cfg);
    let mut scratch = DecompScratch::default();
    // One sequencing error at each fragment end: no exact reference read of the copy.
    let pair = |a: usize, b: usize| {
        let (mut r1, mut r2) = (
            gap_free_read(&reference, a, &[2]),
            gap_free_read(&reference, b, &[147]),
        );
        (r1.flag, r2.flag) = (0x63, 0x93);
        (r1.next_pos0, r2.next_pos0) = (r2.pos0, r1.pos0);
        r2.qname.clone_from(&r1.qname);
        [r1, r2]
    };
    let copy0 = 150;
    // Both mates on the copy, overlapping by 100 bp.
    for a in copy0 - 10..copy0 + 5 {
        let f = reconcile_and_classify_short(&pair(a, a + 50), &locus, &ctx, &prof, &mut scratch);
        let units: Vec<u32> = f.enclosing.iter().map(|e| e.best_decomp.repcn).collect();
        assert!(units.iter().all(|&u| u == 9), "copy pair at {a}: {units:?}");
    }
    // A copy mate and a locus mate whose sequences overlap through the copy's right flank.
    let locus_mate = tract0 + 18 - 6;
    let [r1, mut r2] = pair(copy0 + 20, locus_mate);
    // Two sequencing errors: no longer a reference read, whose alignment must overlap exactly.
    r2.seq[100] = if r2.seq[100] == b'G' { b'C' } else { b'G' };
    r2.seq[120] = if r2.seq[120] == b'G' { b'C' } else { b'G' };
    let ok = super::refine::mates_overlap_as_aligned(
        (&r1, &r2),
        40,
        (&ctx, &locus, &prof.short_model, None),
    );
    assert!(!ok, "mates 300+ bp apart merged");
    Ok(())
}
