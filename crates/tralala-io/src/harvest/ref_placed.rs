//! Pure reads the reference explains (ws-42): a GC-rich or same-motif reference tract's own
//! reads reach the pure-read purity, and under a family label (`FMR1`'s `CCN`) codon mixes do
//! too, so the pool's background depended on which loci were in scope. Such a read aligns where
//! it came from with fewer edits than a pure repeat explains it. An in-repeat read of an
//! expansion is protected by the clip or indel cost past a reference tract shorter than the
//! read; that weakens where a tract nearly holds the read (100 bp reads at `TBP` 114 bp,
//! `RUNX2` 123 bp, `CNBP` 156 bp reference tracts).

use tralala_core::num::usize_to_f64;
use tralala_core::seq::repeat_edits;

use crate::bam::{BamRecord, CigarKind};
use crate::harvest::sink::CatalogMotifTable;

/// `MAPQ` `255`: unavailable.
const MAPQ_UNAVAILABLE: u8 = 255;

/// Whether pure read `rec` (best motif or family label `motif`) is placed where the reference
/// explains it: `MAPQ` >= `pure_irr.placed_min_mapq` and `NM` plus soft-clipped bp below
/// `pure_irr.placed_edit_ratio` times its edits to the pure repeat of `motif` (the nearest
/// member of a family label). Unknown `NM`, unmapped reads and `VNTR` entries never are.
pub(crate) fn reference_placed(
    rec: &BamRecord,
    (motif, purity): (&[u8], f64),
    table: &CatalogMotifTable,
) -> bool {
    let p = table.pure_irr;
    let Some(nm) = rec.nm else {
        return false;
    };
    let mapq_ok = rec.mapq >= p.placed_min_mapq && rec.mapq != MAPQ_UNAVAILABLE;
    if p.placed_edit_ratio <= 0.0 || rec.is_unmapped() || !mapq_ok {
        return false;
    }
    let clip: u32 = (rec.cigar.iter())
        .filter(|o| o.kind() == CigarKind::SoftClip)
        .map(|o| o.len())
        .sum();
    let placed = f64::from(nm.saturating_add(clip));
    let members: Vec<&[u8]> = match table.families.iter().find(|f| f.label == motif) {
        Some(f) => f.members.iter().map(Vec::as_slice).collect(),
        None if table.cyclic_motifs.iter().any(|c| c.0 == motif) => {
            // A cyclic purity's misses in its best phase bound the repeat edits from above.
            let misses = (1.0 - purity) * usize_to_f64(rec.seq.len());
            if placed >= p.placed_edit_ratio * misses.round() {
                return false;
            }
            vec![motif]
        }
        None => return false,
    };
    let repeat = (members.iter()).map(|m| repeat_edits(&rec.seq, m)).min();
    placed < p.placed_edit_ratio * usize_to_f64(repeat.unwrap_or(0))
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

    use tralala_core::catalog::{LocusSpec, load_pack_json};
    use tralala_core::seq::revcomp_bytes;

    use crate::bam::{BamRecord, CigarKind, CigarOp};
    use crate::harvest::sink::{PendingIrrTracker, compile_catalog_motif_table, irr_read_purity};

    fn packs(ids: &[&str]) -> Vec<LocusSpec> {
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../packs");
        let load = |id: &&str| {
            let json = std::fs::read_to_string(dir.join(id).join("pack.json")).ok()?;
            load_pack_json(&json, "hg38").ok()
        };
        ids.iter().filter_map(load).collect()
    }

    fn op(kind: CigarKind, len: u32) -> CigarOp {
        CigarOp::new(kind, len).unwrap_or_else(|_| unreachable!())
    }

    /// One mate pair: `seq` and its reverse complement, both placed at `mapq` with `cigar`, `nm`.
    fn pair(
        q: &str,
        seq: &[u8],
        (mapq, nm): (u8, Option<u32>),
        cigar: &[CigarOp],
    ) -> [BamRecord; 2] {
        let mate = |s: Vec<u8>, flag| BamRecord {
            qname: q.as_bytes().to_vec(),
            qual: vec![37; s.len()],
            seq: s,
            flag,
            mapq,
            nm,
            ref_id: 3,
            pos0: 70_910_046,
            cigar: cigar.to_vec(),
            ..BamRecord::default()
        };
        [mate(seq.to_vec(), 0x41), mate(revcomp_bytes(seq), 0x91)]
    }

    fn tally(ids: &[&str], recs: &[BamRecord]) -> BTreeMap<Vec<u8>, u32> {
        let table = compile_catalog_motif_table(&packs(ids));
        let mut tracker = PendingIrrTracker::default();
        for r in recs {
            tracker.ingest_bam_record(r, irr_read_purity(r, &table), &table);
        }
        tracker.into_counts(|_| false)
    }

    /// ws-42 gcreal FRA2A 20/250 sweep-0000: 17 gapped `CCG` expansion pairs at the sink tract,
    /// plus `MAPQ` 60 `151M` `CCG`/`CCT` mix pairs of a reference tract. With `FMR1` (`CGG`/`AGG`,
    /// family `CCN`) in scope the mixes counted as `CCN` and `FRA2A` claimed them (20/275 alone,
    /// 20/298 with it). The mix pairs count in no scope; the expansion pairs count in every one.
    #[test]
    fn reference_placed_mix_pairs_do_not_depend_on_scope() {
        let mix = b"CCGCCGCCTCCT".repeat(13)[..151].to_vec();
        let pure = b"CCG".repeat(51)[..151].to_vec();
        let gapped = [
            op(CigarKind::Match, 60),
            op(CigarKind::Del, 13),
            op(CigarKind::Match, 91),
        ];
        let clean = [op(CigarKind::Match, 151)];
        let mut recs = Vec::new();
        recs.extend(pair("exp", &pure, (40, Some(14)), &gapped));
        recs.extend(pair("bg", &mix, (60, Some(0)), &clean));
        for ids in [&["FRA2A_AFF3"][..], &["FRA2A_AFF3", "FXS_FMR1"]] {
            let got = tally(ids, &recs);
            assert_eq!(got.values().sum::<u32>(), 1, "{ids:?}: {got:?}");
            assert_eq!(got.get(b"CCG".as_slice()), Some(&1), "{ids:?}: {got:?}");
        }
    }

    /// Without placement evidence the mix pair still counts: unknown `NM`, `MAPQ` below the
    /// floor, unmapped, or the rule switched off (`placed_edit_ratio` 0).
    #[test]
    fn mix_pairs_without_a_clean_placement_still_count() {
        let mix = b"CCGCCGCCTCCT".repeat(13)[..151].to_vec();
        let clean = [op(CigarKind::Match, 151)];
        let ids = ["FRA2A_AFF3", "FXS_FMR1"];
        for (mapq, nm) in [(60, None), (4, Some(0))] {
            assert_eq!(tally(&ids, &pair("bg", &mix, (mapq, nm), &clean)).len(), 1);
        }
        let mut unmapped = pair("bg", &mix, (60, Some(0)), &clean);
        for r in &mut unmapped {
            r.flag |= 0x4;
        }
        assert_eq!(tally(&ids, &unmapped).len(), 1);
        let mut table = compile_catalog_motif_table(&packs(&ids));
        table.pure_irr.placed_edit_ratio = 0.0;
        let recs = pair("bg", &mix, (60, Some(0)), &clean);
        assert!((recs.iter()).all(|r| irr_read_purity(r, &table).is_some()));
    }

    /// A single-motif read the reference explains (a `CCG` tract with `CCA` codons, `MAPQ` 60,
    /// `NM` 0) leaves the pool; placed with more edits than its best-phase misses it stays.
    #[test]
    fn a_cyclic_motif_read_the_reference_explains_leaves_the_pool() {
        let impure = b"CCGCCGCCGCCGCCGCCGCCA".repeat(8)[..151].to_vec();
        let clean = [op(CigarKind::Match, 151)];
        assert!(tally(&["FRA2A_AFF3"], &pair("bg", &impure, (60, Some(0)), &clean)).is_empty());
        let edits = pair("bg", &impure, (60, Some(8)), &clean);
        assert_eq!(
            tally(&["FRA2A_AFF3"], &edits).get(b"CCG".as_slice()),
            Some(&1)
        );
    }

    /// ws-42 r2: an `FMR1` expansion read of `(CGG)9 AGG` blocks (family `CCN`) placed
    /// `90M61S` at `MAPQ` 60, `NM` 2 counts: its 61 clipped bp outweigh its ~5 `AGG` edits.
    #[test]
    fn a_clipped_fmr1_interrupted_read_still_counts() {
        let read = b"CGGCGGCGGCGGCGGCGGCGGCGGCGGAGG".repeat(6)[..151].to_vec();
        let cigar = [op(CigarKind::Match, 90), op(CigarKind::SoftClip, 61)];
        let got = tally(&["FXS_FMR1"], &pair("exp", &read, (60, Some(2)), &cigar));
        assert_eq!(got.get(b"CCN".as_slice()), Some(&1), "{got:?}");
    }

    /// A pure read placed cleanly in a longer pure tract ties its repeat edits: it counts.
    #[test]
    fn a_pure_read_in_a_pure_tract_is_never_reference_placed() {
        let mut pure = b"CCG".repeat(51)[..151].to_vec();
        pure[70] = b'A';
        let recs = pair("exp", &pure, (60, Some(1)), &[op(CigarKind::Match, 151)]);
        assert_eq!(
            tally(&["FRA2A_AFF3"], &recs).get(b"CCG".as_slice()),
            Some(&1)
        );
    }
}
