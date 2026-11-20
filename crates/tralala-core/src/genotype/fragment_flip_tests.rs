//! ws-16 literal rules on a flipped locus (gene-oriented units, `-` strand): the pack holds
//! `(GCC)n` then a 120 bp literal, the `+` strand `revcomp(literal) (GGC)n`.

use crate::automaton::DecompScratch;
use crate::catalog::{LocusSpec, load_pack_json};
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::fragment::{ClassifiedFragments, reconcile_and_classify_short};
use crate::genotype::types::{GenotypeConfig, LocusRefContext, RawReadRecord};
use crate::rng::RngStream;
use crate::seq::revcomp_bytes;

const N: usize = 10;

/// The flipped locus at `200..` whose `+`-strand literal is `lit_ref` (pack: its reverse
/// complement), and the classified fragments of one 150 bp read at `pos0`.
fn classify(
    lit_ref: &[u8],
    (lf, rf): (&[u8], &[u8]),
    (seq, pos0): (Vec<u8>, i64),
) -> ClassifiedFragments {
    let end = 200 + lit_ref.len() + 3 * N;
    let lit = String::from_utf8_lossy(&revcomp_bytes(lit_ref)).into_owned();
    let json = format!(
        r#"{{"schema": "tralala-locus-pack/1", "id": "FLIP", "chrom_class": "autosome",
        "unit_orientation": "gene", "identity": {{ "strand": "-" }},
        "builds": {{ "hg38": {{ "chrom": "chr1", "start0": 200, "end": {end} }} }},
        "units": {{ "GCC": "GCC" }},
        "segments": [
          {{ "id": "body", "kind": "repeat", "length": {{ "kind": "uniform", "min": 1, "max": 200 }},
            "chain": {{ "start": {{ "GCC": 1.0 }}, "transitions": {{ "GCC": {{ "GCC": 1.0 }} }},
                       "end_states": ["GCC"] }} }},
          {{ "id": "tail", "kind": "fixed", "sequence": "{lit}" }}
        ]}}"#
    );
    let locus: LocusSpec = load_pack_json(&json, "hg38").expect("pack");
    assert!(locus.orientation_flip);
    let window = [lf, lit_ref, &b"GGC".repeat(N), rf].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window).expect("window");
    let read = RawReadRecord {
        qname: b"r".to_vec(),
        seq,
        qual: vec![37; 150],
        pos0,
        end0: pos0 + 150,
        mapq: 60,
        cigar_ops: vec![150 << 4],
        ..RawReadRecord::default()
    };
    let cfg = GenotypeConfig::default();
    let prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &cfg);
    let mut scratch = DecompScratch::default();
    reconcile_and_classify_short(&[read], &locus, &ref_ctx, &prof, &mut scratch)
}

fn rnd(rng: &mut RngStream, n: usize) -> Vec<u8> {
    (0..n)
        .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
        .collect()
}

/// A read anchored in the `+` right flank through `(GGC)10` and 20 bases of the literal: in
/// pack space a 5' tail through the body into the edge literal, so it shows the count.
#[test]
fn a_flipped_tail_into_the_edge_literal_closes_the_count() {
    let mut rng = RngStream::new(16, "WS16_FLIP_CLOSE");
    let (lf, rf, lit_ref) = (rnd(&mut rng, 200), rnd(&mut rng, 200), rnd(&mut rng, 120));
    let seq = [&lit_ref[100..], &b"GGC".repeat(N), &rf[..100]].concat();
    let f = classify(&lit_ref, (&lf, &rf), (seq, 300));
    let p = f.flanking_partials.first().expect("one partial");
    assert!(p.from_seg0 && p.closes_count && p.min_units == 10, "{p:?}");
}

/// A read anchored in the `+` left flank ending in the literal on a copy of the right flank's
/// first 7 bases: those are the literal's, not a short 3' anchor of a 0-unit enclosing allele.
#[test]
fn a_flipped_short_flank_piece_inside_the_literal_is_no_anchor() {
    let mut rng = RngStream::new(16, "WS16_FLIP_ANCHOR");
    let (lf, rf) = (rnd(&mut rng, 200), rnd(&mut rng, 200));
    let lit_ref = [&rnd(&mut rng, 45)[..], &rf[..7], &rnd(&mut rng, 68)].concat();
    let seq = [&lf[102..], &lit_ref[..52]].concat();
    let f = classify(&lit_ref, (&lf, &rf), (seq, 102));
    assert!(f.enclosing.is_empty(), "{}", f.enclosing.len());
}
