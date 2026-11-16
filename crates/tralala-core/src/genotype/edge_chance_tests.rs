use super::{EdgeChance, shift_far_llrs};
use crate::catalog::parse_trgt_catalog;
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::LocusRefContext;
use crate::rng::RngStream;

fn random(len: usize, rng: &mut RngStream) -> Vec<u8> {
    (0..len)
        .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
        .collect()
}

/// `(GCN)15` (HPE5 ZIC2) between random 200 bp flanks, its edge model and the repeat.
fn gcn_model(rng: &mut RngStream) -> Option<(EdgeChance, Vec<u8>)> {
    let bed = "chr13\t200\t245\tID=Z;MOTIFS=GCN;STRUC=(GCN)n\n";
    let locus = parse_trgt_catalog(bed).ok()?.remove(0);
    let rep = b"GCGGCGGCGGCGGCAGCGGCGGCGGCTGCGGCGGCGGCGGCCGCG".to_vec();
    let window = [random(200, rng), rep.clone(), random(200, rng)].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window).ok()?;
    Some((
        EdgeChance::new(&locus, &ref_ctx, &ShortModelParams::default()),
        rep,
    ))
}

/// A 30 bp junk run at either end of the repeat is cut, less the few junk bases next to it that
/// fit by chance; the pure repeat, a sequencing error next to its end, an indel near it and a
/// tail with one error per 10 bases are not.
#[test]
fn junk_end_is_cut_and_repeat_ends_are_kept() -> Result<(), String> {
    let p = ShortModelParams::default();
    let mut rng = RngStream::new(7, "WS2K_EDGE");
    let (model, rep) = gcn_model(&mut rng).ok_or("locus setup failed")?;
    assert_eq!(model.cut_bp(&rep, 1, &p), 0);
    let junk = [rep.clone(), random(30, &mut rng)].concat();
    let cut = model.cut_bp(&junk, 1, &p);
    assert!((24..=30).contains(&cut), "junk end cut {cut}");
    let junk_start = [random(30, &mut rng), rep.clone()].concat();
    let cut = model.cut_bp(&junk_start, 0, &p);
    assert!((24..=30).contains(&cut), "junk start cut {cut}");
    let mut err = rep.clone();
    err[43] = b'A';
    assert_eq!(model.cut_bp(&err, 1, &p), 0);
    let indel = [&rep[..], &rep[..20], &rep[21..]].concat();
    assert_eq!(model.cut_bp(&indel, 1, &p), 0, "phase shift cut");
    let mut noisy = [rep.clone(), rep.clone()].concat();
    for i in (50..90).step_by(10) {
        noisy[i] = if noisy[i] == b'G' { b'T' } else { b'G' };
    }
    assert_eq!(model.cut_bp(&noisy, 1, &p), 0, "noisy repeat tail cut");
    Ok(())
}

/// Review of b36d03e: a reference end the motif does not cover (`(CAG)14CTT`) offsets the
/// threshold by its own score, so two errors next to it do not cut; junk past it still does.
#[test]
fn reference_end_offsets_the_threshold() -> Result<(), String> {
    let mut rng = RngStream::new(11, "WS2K_REF");
    let rep = [b"CAG".repeat(14), b"CTT".to_vec()].concat();
    let bed = "chr1\t200\t245\tID=R;MOTIFS=CAG;STRUC=(CAG)n\n";
    let locus = parse_trgt_catalog(bed)
        .map_err(|e| e.to_string())?
        .remove(0);
    let window = [random(200, &mut rng), rep.clone(), random(200, &mut rng)].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window).map_err(|e| e.to_string())?;
    let p = ShortModelParams::default();
    let model = EdgeChance::new(&locus, &ref_ctx, &p);
    let mut err = rep.clone();
    let n = err.len();
    err[n - 4] = b'T';
    err[n - 5] = b'C';
    assert_eq!(
        model.cut_bp(&err, 1, &p),
        0,
        "errors next to the reference end cut"
    );
    let junk = [rep, random(30, &mut rng)].concat();
    let cut = model.cut_bp(&junk, 1, &p);
    assert!(cut >= 20, "junk past the reference end cut only {cut}");
    Ok(())
}

/// A cut keeps the far-flank ratios of the uncut tail for alleles shorter than the cut tail.
#[test]
fn shifted_far_llrs_keep_shorter_alleles() {
    let far = vec![0.0, -1.0, -2.0, 5.0, -4.0];
    assert_eq!(shift_far_llrs(far.clone(), 0), far);
    assert_eq!(shift_far_llrs(far.clone(), 2), vec![0.0, 5.0, -4.0]);
    assert_eq!(shift_far_llrs(far, 9), vec![0.0]);
}
