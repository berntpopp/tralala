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

/// Canonical motifs of the shipped packs' single-motif loci, one per line
/// (`resources/single_motifs.txt`, checked against `packs/` by a test).
const SHIPPED_SINGLE_MOTIFS: &str = include_str!("../../resources/single_motifs.txt");

/// [`SHIPPED_SINGLE_MOTIFS`]: the single-motif set does not depend on which packs a run
/// loads, so a pack's pool does not change when an unrelated one joins it.
pub(crate) fn shipped_single_motifs() -> impl Iterator<Item = Vec<u8>> {
    (SHIPPED_SINGLE_MOTIFS.lines())
        .map(str::trim)
        .filter(|l| !l.is_empty())
        .map(|l| l.as_bytes().to_vec())
}

/// `MAPQ` `255`: unavailable.
const MAPQ_UNAVAILABLE: u8 = 255;

/// Whether pure read `rec`, scored under `motif`, is placed where the reference explains it:
/// `MAPQ` >= `pure_irr.placed_min_mapq` and `NM` plus soft-clipped bp below
/// `pure_irr.placed_edit_ratio` times its edits to the pure repeat of `motif` (the nearest
/// member of a family label). Tested only where the label may hand the read to a locus that
/// is not its source, the scores that depend on which other loci are in scope (ws-42b): a
/// family label, or a single-motif locus's motif the read reaches only through another
/// locus's `VNTR` 12-mers (`periodic` false; whole pack set: `CAG`/`TAG` and `ACC` reference
/// reads scored as the `CCG` canon, gcreal219 FRA2A +18u). A multi-unit locus's own `VNTR`
/// canon (fame3x `SAMD12` `AAAAT`) and a periodic single-motif read placed on another
/// same-motif tract (`SAMD12` junction reads on a chr3 tract, `MAPQ` 60, `NM` 2-4) may be an
/// expansion's own: never tested. Unknown `NM` and unmapped reads never are.
pub(crate) fn reference_placed(
    rec: &BamRecord,
    motif: &[u8],
    table: &CatalogMotifTable,
    periodic: impl FnOnce() -> bool,
) -> bool {
    let p = table.pure_irr;
    let Some(nm) = rec.nm else {
        return false;
    };
    let mapq_ok = rec.mapq >= p.placed_min_mapq && rec.mapq != MAPQ_UNAVAILABLE;
    if p.placed_edit_ratio <= 0.0 || rec.is_unmapped() || !mapq_ok {
        return false;
    }
    let members: Vec<&[u8]> = match table.families.iter().find(|f| f.label == motif) {
        Some(f) => f.members.iter().map(Vec::as_slice).collect(),
        None if table.single_motifs.contains(motif) && !periodic() => vec![motif],
        None => return false,
    };
    let clip: u32 = (rec.cigar.iter())
        .filter(|o| o.kind() == CigarKind::SoftClip)
        .map(|o| o.len())
        .sum();
    let placed = f64::from(nm.saturating_add(clip));
    let repeat = (members.iter()).map(|m| repeat_edits(&rec.seq, m)).min();
    placed < p.placed_edit_ratio * usize_to_f64(repeat.unwrap_or(0))
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

    use tralala_core::seq::revcomp_bytes;

    use crate::bam::{BamRecord, CigarKind, CigarOp};
    use crate::harvest::sink::{PendingIrrTracker, compile_catalog_motif_table, irr_read_purity};
    use crate::harvest::test_packs::{full_packs, packs};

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

    /// ws-42b: a single-motif read placed cleanly counts, whether a reference tract (a `CCG`
    /// tract with `CCA` codons) or an expansion read parked on another same-motif tract (sim
    /// fame3x `SAMD12` `TTTCA` reads at `MAPQ` >= 5 on AT-rich tracts, median -13u): the
    /// placement cannot tell them apart. Only a family label's codon mix is tested.
    #[test]
    fn a_single_motif_read_placed_cleanly_still_counts() {
        let impure = b"CCGCCGCCGCCGCCGCCGCCA".repeat(8)[..151].to_vec();
        let clean = [op(CigarKind::Match, 151)];
        let got = tally(&["FRA2A_AFF3"], &pair("bg", &impure, (60, Some(0)), &clean));
        assert_eq!(got.get(b"CCG".as_slice()), Some(&1), "{got:?}");
    }

    /// ws-42b gcreal219 FRA2A, whole pack set: a `MAPQ` 60 `151M` `CAG`/`TAG` reference read
    /// scores the `CCG` canon only through a multi-unit locus's `VNTR` 12-mers, not as a
    /// periodic `CCG` read, so its placement is tested and it leaves the pool.
    #[test]
    fn a_vntr_scored_reference_read_leaves_the_pool() {
        let loci = full_packs();
        let ids: Vec<&str> = loci.iter().map(|l| l.id.as_str()).collect();
        let read = b"AGCAGCAGCAGCAGCAGCAGCAGCAGTAGTAGTAGTAGTAGTGGTGGTGGTAGTAGTACTAGAAGATAGTAGTAGTAGTAGCAGTAGTAGTAGTAGTAGAAGATAGTAGTGGTAGTAGTAGTAGTAGTAGTAGT";
        let clean = [op(CigarKind::Match, 151)];
        let table = compile_catalog_motif_table(&loci);
        let rec = &pair("bg", read, (60, None), &clean)[0];
        let label = irr_read_purity(rec, &table).map(|(m, _)| m.to_vec());
        assert_eq!(
            label.as_deref(),
            Some(b"CCG".as_slice()),
            "the shape needs the canon"
        );
        assert!(tally(&ids, &pair("bg", read, (60, Some(0)), &clean)).is_empty());
    }

    /// `resources/single_motifs.txt` is the shipped packs' single-motif set. After a pack
    /// change, rewrite it with one canonical motif per line from this test's `want`.
    #[test]
    fn shipped_single_motifs_match_the_packs() {
        let want: Vec<String> = crate::harvest::sink::loaded_single_motifs(&full_packs())
            .collect::<std::collections::BTreeSet<_>>()
            .into_iter()
            .map(|m| String::from_utf8_lossy(&m).into_owned())
            .collect();
        let got: Vec<String> = (super::shipped_single_motifs())
            .map(|m| String::from_utf8_lossy(&m).into_owned())
            .collect();
        assert_eq!(got, want, "{}", want.join("\n"));
    }

    /// ws-42b r2: the same `CAG`/`TAG` reference read pools alike whether `FRA2A_AFF3` (a
    /// single-motif `CCG` locus) is loaded beside `SPD1_HOXD13` and `SCA4_ZFHX3` or not: the single-motif set
    /// comes from the shipped packs, not the loaded scope.
    #[test]
    fn the_single_motif_set_does_not_depend_on_scope() {
        let read = b"AGCAGCAGCAGCAGCAGCAGCAGCAGTAGTAGTAGTAGTAGTGGTGGTGGTAGTAGTACTAGAAGATAGTAGTAGTAGTAGCAGTAGTAGTAGTAGTAGAAGATAGTAGTGGTAGTAGTAGTAGTAGTAGTAGT";
        let recs = pair("bg", read, (60, Some(0)), &[op(CigarKind::Match, 151)]);
        // `SCA4_ZFHX3`'s `ACT` units give the read its `CCG`-canon 12-mer score.
        let alone = tally(&["SPD1_HOXD13", "SCA4_ZFHX3"], &recs);
        let with = tally(&["SPD1_HOXD13", "SCA4_ZFHX3", "FRA2A_AFF3"], &recs);
        assert_eq!(alone, with);
        assert!(alone.is_empty(), "{alone:?}");
    }

    /// ws-42b fame3x `SAMD12`: a noisy `TTTCA` expansion read scored as the `AAAAT` canon
    /// through `SAMD12`'s own `VNTR` 12-mers, placed `151M` at `MAPQ` 57 with `NM` 9 on a chr3
    /// tract, counts: no single-motif locus weighs under that canon.
    #[test]
    fn a_noisy_vntr_scored_expansion_read_still_counts() {
        let read = b"TTCATTTCATTTCATTTCATTTCATTTCATTTCATTTCATTTCATTTCATTTCATTTCATTTCATTGCATTTCTTTCATTTCATTTCATTTCATTTCATTTCATTTCATTTCATTTCATTTCATTTCATTTCATTTCATTTCATTTCATTT";
        let ids = ["FAME1_SAMD12", "FAME3_MARCHF6", "FAME8_RAI1", "SCA37_DAB1"];
        let clean = [op(CigarKind::Match, 151)];
        let got = tally(&ids, &pair("exp", read, (57, Some(9)), &clean));
        assert_eq!(got.values().sum::<u32>(), 1, "{got:?}");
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
