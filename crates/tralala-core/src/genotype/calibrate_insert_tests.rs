//! Insert histogram weighting: fixed insert window and locus exclusion (ws-7i).

use super::SampleProfile;
use crate::catalog::parse_trgt_catalog;
use crate::genotype::types::{GenotypeConfig, LocusRefContext, RawReadRecord};

/// Equal numbers of 300 and 900 bp fragments start every 5 bp over a 5 kb region holding the
/// locus, plus one stray read mapped 1 Mb away on the same contig. Flank pairs exclude the locus,
/// which a 900 bp fragment overlaps three times as often, and the stray read stretched the
/// covered span to 1 Mb: the weights went flat (`pmf(900)/pmf(300)` 0.72) and the thin upper
/// insert tail pulled sizes from spanning pairs one unit low (deepedge FRAXE/C9/DM1, ws-7i).
/// The 40 kb reference window must not be used either (issue #21.1).
#[test]
fn insert_pmf_reweights_locus_exclusion_and_ignores_stray_reads() {
    let Ok(mut loci) = parse_trgt_catalog("chr1\t27000\t27030\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n")
    else {
        return;
    };
    let locus = loci.remove(0);
    let window: Vec<u8> = (0..40_000_usize)
        .map(|i| b"ACGT"[(i * 7 + (i >> 2)) % 4])
        .collect();
    let Ok(ref_ctx) = LocusRefContext::from_window(&locus, 0, &window) else {
        return;
    };
    let mk = |name: String, pos: usize, (flag, tlen): (u16, i32)| RawReadRecord {
        qname: name.into_bytes(),
        seq: window[pos % 39_000..pos % 39_000 + 100].to_vec(),
        qual: vec![35; 100],
        pos0: i64::try_from(pos).unwrap_or(0),
        end0: i64::try_from(pos + 100).unwrap_or(0),
        mapq: 60,
        flag,
        tlen,
        cigar_ops: vec![100 << 4],
        ..RawReadRecord::default()
    };
    let mut reads = Vec::new();
    for x in [300_usize, 900] {
        let t = i32::try_from(x).unwrap_or(0);
        for p in (25_000..30_000 - x).step_by(5) {
            reads.push(mk(format!("{x}_{p}"), p, (0x1 | 0x2 | 0x20 | 0x40, t)));
            let mate = (0x1 | 0x2 | 0x10 | 0x80, -t);
            reads.push(mk(format!("{x}_{p}"), p + x - 100, mate));
        }
    }
    reads.push(mk("stray".to_owned(), 1_025_000, (0x1 | 0x8, 0)));
    let prof = SampleProfile::calibrate(&reads, &locus, &ref_ctx, 2, &GenotypeConfig::default());
    let ratio = prof.insert_prob(900) / prof.insert_prob(300);
    assert!(
        (0.95..=1.05).contains(&ratio),
        "pmf(900)/pmf(300) = {ratio}"
    );
}

/// A pure in-repeat pair's mates may each read up to `min_rescue_anchor_bp - 1` bp into a
/// flank before a rescue anchor places them: fragments inside the allele alone left DM1 100
/// units expecting 6.0 pure pairs where 7-9 came, and the pure-pair count called it 2-13 units
/// high once the insert histogram was right (ws-7j).
#[test]
fn pure_pairs_count_mates_reaching_unanchored_into_the_flanks() {
    let Ok(mut loci) = parse_trgt_catalog("chr1\t2000\t2030\tID=T;MOTIFS=CTG;STRUC=(CTG)n\n")
    else {
        return;
    };
    let locus = loci.remove(0);
    let window = vec![b'A'; 5_000];
    let Ok(ref_ctx) = LocusRefContext::from_window(&locus, 0, &window) else {
        return;
    };
    let prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &GenotypeConfig::default());
    let pad = u32::try_from(prof.short_model.min_rescue_anchor_bp - 1).unwrap_or(0);
    for len in [0_u32, 150, 300, 900] {
        let want = prof.expected_excess_span(len + 2 * pad);
        let got = prof.pure_pair_positions(len);
        assert!((got - want).abs() < 1e-9, "{len}: {got} vs {want}");
    }
    assert!(prof.pure_pair_positions(300) > 1.2 * prof.expected_excess_span(300));
}

/// A single-end read is its own fragment: an allele holds `len + 2 pad - read` pure-read starts.
/// The paired insert span left HTT se150 17/40 with no in-repeat expectation, so no missing
/// in-repeat read bounded the 40 from above (`REPCI` 40-216, ws-30).
#[test]
fn single_end_pure_reads_start_inside_the_allele_less_a_read() {
    let Ok(mut loci) = parse_trgt_catalog("chr1\t2000\t2030\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n")
    else {
        return;
    };
    let locus = loci.remove(0);
    let Ok(ref_ctx) = LocusRefContext::from_window(&locus, 0, &[b'A'; 5_000]) else {
        return;
    };
    let mut prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &GenotypeConfig::default());
    (prof.is_paired_end, prof.mean_read_len) = (false, 150.0);
    let pad = u32::try_from(prof.short_model.min_rescue_anchor_bp - 1).unwrap_or(0);
    for (len, want) in [(100_u32, 0.0), (142, 0.0), (300, f64::from(150 + 2 * pad))] {
        let got = prof.pure_pair_positions(len);
        assert!((got - want).abs() < 1e-9, "{len}: {got} vs {want}");
    }
}

/// A `GC` 0.93 tract (hg38 `TOF_TBX1`) keeps 0.714 of the pure pairs of an allele past
/// 1.5 mean inserts; an allele no longer than an insert keeps all, and off is exact (ws-11a).
#[test]
fn pure_pairs_of_a_gc_rich_tract_keep_their_fragment_gc_share() {
    let Ok(mut loci) = parse_trgt_catalog("chr1\t2000\t2030\tID=T;MOTIFS=GCC;STRUC=(GCN)n\n")
    else {
        return;
    };
    let locus = loci.remove(0);
    let Ok(ref_ctx) = LocusRefContext::from_window(&locus, 0, &[b'A'; 5_000]) else {
        return;
    };
    let mut prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &GenotypeConfig::default());
    let pad = u32::try_from(prof.short_model.min_rescue_anchor_bp - 1).unwrap_or(0);
    prof.tract_gc = Some(0.93);
    prof.short_model.gc_dropout.tract_efficiency_enabled = true;
    let kept = |len: u32| prof.pure_pair_positions(len) / prof.expected_excess_span(len + 2 * pad);
    assert!((kept(1_500) - 0.714).abs() < 1e-9, "{}", kept(1_500));
    assert!((kept(300) - 1.0).abs() < 1e-12, "{}", kept(300));
    let mut off = prof.clone();
    off.short_model.gc_dropout.tract_efficiency_enabled = false;
    for len in [300_u32, 1_500] {
        let plain = off.expected_excess_span(len + 2 * pad);
        assert!(
            off.pure_pair_positions(len).to_bits() == plain.to_bits(),
            "{len}"
        );
    }
}
