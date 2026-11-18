//! Degenerate unit families in the pure-`IRR` pool: a codon-mix pair of a `(GCN)n` tract counts
//! under the one family label (`CNG`) that every locus of the family also weighs under.

use std::collections::BTreeSet;

use tralala_core::catalog::LocusSpec;
use tralala_core::degenerate::{catalogue_families, class_hits};
use tralala_core::num::usize_to_f64;

use crate::harvest::sink::CatalogMotifTable;

/// A family label and the canonical motifs (`AGC`, `CCG`) its loci's units score as.
#[derive(Debug, Clone)]
pub struct DegenerateFamily {
    /// IUPAC family label ([`tralala_core::degenerate::degenerate_family`]).
    pub label: Vec<u8>,
    /// Canonical motifs of the family units across the catalogue.
    pub members: BTreeSet<Vec<u8>>,
}

/// Every family of the catalogue loci ([`catalogue_families`]: the table the locus weights use).
pub(crate) fn compile_families(loci: &[LocusSpec]) -> Vec<DegenerateFamily> {
    catalogue_families(loci)
        .into_iter()
        .map(|(label, members)| DegenerateFamily { label, members })
        .collect()
}

/// `best` relabelled to the family whose class explains `seq` best when `seq` is a codon mix of
/// it (at least `pure_irr.family_min_explained_bases` more bases than any single member) and the class
/// purity is no lower than `best`'s. Pure reads and other motifs keep `best`.
pub(crate) fn family_relabel<'a>(
    seq: &[u8],
    best: (&'a [u8], f64),
    table: &'a CatalogMotifTable,
) -> (&'a [u8], f64) {
    let min_extra = table.pure_irr.family_min_explained_bases;
    let (motif, pur) = best;
    let mut out = best;
    let mut top = 0;
    for fam in table.families.iter().filter(|f| f.members.contains(motif)) {
        let hits = class_hits(seq, &fam.label);
        let single = fam
            .members
            .iter()
            .map(|m| class_hits(seq, m))
            .max()
            .unwrap_or(0);
        let fam_pur = usize_to_f64(hits) / usize_to_f64(seq.len().max(1));
        if hits > top && hits >= single + min_extra && fam_pur >= pur {
            top = hits;
            out = (fam.label.as_slice(), fam_pur);
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use tralala_core::catalog::{LocusSpec, load_pack_json};
    use tralala_core::seq::revcomp_bytes;

    use crate::harvest::sink::{compile_catalog_motif_table, pair_pure_irr};

    fn full_packs() -> Vec<LocusSpec> {
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../packs");
        let mut paths: Vec<_> = std::fs::read_dir(dir)
            .into_iter()
            .flatten()
            .flatten()
            .map(|e| e.path().join("pack.json"))
            .collect();
        paths.sort();
        paths
            .iter()
            .filter_map(|p| std::fs::read_to_string(p).ok())
            .filter_map(|j| load_pack_json(&j, "hg38").ok())
            .collect()
    }

    fn locus<'a>(loci: &'a [LocusSpec], id: &str) -> &'a LocusSpec {
        loci.iter()
            .find(|l| l.id == id)
            .unwrap_or_else(|| unreachable!("{id}"))
    }

    /// 150 bp of a codon mix: `major` six times, then `major` and the three `others`.
    fn mixed_read(major: &str, others: [&str; 3]) -> Vec<u8> {
        let block = [major.repeat(7), others.concat()].concat();
        block.repeat(5).into_bytes()
    }

    /// FOXL2's `NGC` mix pairs count under FOXL2's family label whether `CGC` (`CCG`) or `AGC`
    /// leads the mix, so FOXL2, SOX3 and TBX1 (`GCN`) weigh for the same pool pairs (WS-7V2).
    #[test]
    fn codon_mix_pairs_count_under_the_family_label() {
        let loci = full_packs();
        assert!(loci.len() >= 70, "{}", loci.len());
        let table = compile_catalog_motif_table(&loci);
        let foxl2 = locus(&loci, "BPES_FOXL2").degenerate_families();
        let label = foxl2.keys().next().cloned();
        assert_eq!(label.as_deref(), Some(&b"CNG"[..]));
        for id in ["TOF_TBX1", "XLID_SOX3", "CCHS_PHOX2B", "HFG_HOXA13-I"] {
            assert!(
                locus(&loci, id)
                    .degenerate_families()
                    .keys()
                    .eq(foxl2.keys()),
                "{id}"
            );
        }
        let ccg_major = mixed_read("CGC", ["AGC", "GGC", "TGC"]);
        let agc_major = mixed_read("AGC", ["CGC", "GGC", "TGC"]);
        for r in [&ccg_major, &agc_major] {
            let pair = pair_pure_irr(r, &revcomp_bytes(r), &table);
            assert_eq!(pair, label.as_deref(), "{}", String::from_utf8_lossy(r));
        }
    }

    /// A pure `CAG` pair (one sequencing error each, one at the varying codon position) stays on
    /// HTT's `AGC`: HTT's `CAG` and `CCG` are separate segments, not a family.
    #[test]
    fn pure_cag_pair_keeps_its_motif() {
        let loci = full_packs();
        let table = compile_catalog_motif_table(&loci);
        assert!(locus(&loci, "HD_HTT").degenerate_families().is_empty());
        let mut r1 = b"CAG".repeat(50);
        let mut r2 = b"CTG".repeat(50);
        r1[41] = b'T';
        r2[61] = b'A';
        assert_eq!(pair_pure_irr(&r1, &r2, &table), Some(&b"AGC"[..]));
    }

    /// `family_min_explained_bases` (JSON `sink_gate.pure_irr`) sets how mixed a read must be:
    /// past the 15 explained bases of the 70 % `AGC` mix, it keeps its majority motif `AGC`.
    #[test]
    fn family_min_explained_bases_is_a_knob() {
        let j = r#"{"sink_gate":{"pure_irr":{"family_min_explained_bases":16}}}"#;
        let params = tralala_core::genotype::ShortModelParams::from_json(j);
        let pure_irr = params.map(|p| p.sink_gate.pure_irr).unwrap_or_default();
        assert_eq!(pure_irr.family_min_explained_bases, 16);
        let loci = full_packs();
        let mut table = compile_catalog_motif_table(&loci);
        let r = mixed_read("AGC", ["CGC", "GGC", "TGC"]);
        let rc = revcomp_bytes(&r);
        assert_eq!(pair_pure_irr(&r, &rc, &table), Some(&b"CNG"[..]));
        table.pure_irr = pure_irr;
        assert_eq!(pair_pure_irr(&r, &rc, &table), Some(&b"AGC"[..]));
    }

    /// Pure-locus reads relabelled into a family (core then hands those pairs back to the `CAG`
    /// locus by its `AGC` weight): three middle-slot errors make a `CAG` read `CNG`, `TBP`-like
    /// `CAA` interruptions make it `ATXN1`'s `ANC`. Mates under two families meet on `AGC`.
    #[test]
    fn pure_locus_reads_relabel_and_mixed_family_mates_meet() {
        let loci = full_packs();
        let table = compile_catalog_motif_table(&loci);
        let anc = locus(&loci, "SCA1_ATXN1").degenerate_families();
        let anc = anc.keys().next().map(Vec::as_slice);
        assert_eq!(anc, Some(&b"ANC"[..]));
        let mut cag = b"CAG".repeat(50);
        for i in [1, 61, 121] {
            cag[i] = b'C';
        }
        assert_eq!(
            pair_pure_irr(&cag, &revcomp_bytes(&cag), &table),
            Some(&b"CNG"[..])
        );
        let tbp = [b"CAG".repeat(4), b"CAA".to_vec()].concat().repeat(10);
        assert_eq!(pair_pure_irr(&tbp, &revcomp_bytes(&tbp), &table), anc);
        assert_eq!(table.pair_motif(b"CNG", b"ANC"), Some(&b"AGC"[..]));
    }
}
