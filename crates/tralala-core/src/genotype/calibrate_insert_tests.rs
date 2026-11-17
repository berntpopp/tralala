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
