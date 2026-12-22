//! Pure reads the reference explains (ws-42): a GC-rich or same-motif reference tract's own
//! reads reach the pure-read purity, and under a family label (`FMR1`'s `CCN`) codon mixes do
//! too, so the pool's background depended on which loci were in scope. Such a read aligns where
//! it came from with fewer edits than a pure repeat explains it. An in-repeat read of an
//! expansion is protected by the clip or indel cost past a reference tract shorter than the
//! read; that weakens where a tract nearly holds the read (100 bp reads at `TBP` 114 bp,
//! `RUNX2` 123 bp, `CNBP` 156 bp reference tracts).

use std::collections::{BTreeMap, BTreeSet};

use tralala_core::num::usize_to_f64;
use tralala_core::seq::{repeat_edits, revcomp_bytes};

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
/// `NM` plus soft-clipped bp below `pure_irr.placed_edit_ratio` times its edits to the pure
/// repeat of `motif` (the nearest member of a family label), by `pure_irr.placed_tie_margin`
/// more below `MAPQ` `pure_irr.placed_min_mapq` (ws-42f: a multi-mapped expansion read's edge
/// can match some reference tract's flank by chance). Tested only where the label may hand
/// the read to a locus that is not its source (ws-42b): a family label, or a single-motif
/// locus's motif, whether the
/// read is periodic in it (ws-42c gcreal219: `GAA` reference-tract reads pooled at
/// `SCA27B_FGF14`, 50u -> ~310u) or reaches it only through another locus's `VNTR` 12-mers
/// (whole pack set: `CAG`/`TAG` reference reads scored as the `CCG` canon, FRA2A +18u), or a
/// multi-unit locus's unit whose pair canon is such a motif ([`placement_labels`]). Other
/// multi-unit labels (fame3x `SAMD12` `AAAAT`, junction reads on a chr3 tract at `MAPQ` 60,
/// `NM` 2-4) may be an expansion's own: never tested. Unknown `NM` and unmapped reads never
/// are.
pub(crate) fn reference_placed(rec: &BamRecord, motif: &[u8], table: &CatalogMotifTable) -> bool {
    let p = table.pure_irr;
    let Some(nm) = rec.nm else {
        return false;
    };
    if p.placed_edit_ratio <= 0.0 || rec.is_unmapped() || rec.mapq == MAPQ_UNAVAILABLE {
        return false;
    }
    let clip: u32 = (rec.cigar.iter())
        .filter(|o| o.kind() == CigarKind::SoftClip)
        .map(|o| o.len())
        .sum();
    let margin = if rec.mapq < p.placed_min_mapq {
        p.placed_tie_margin
    } else {
        0
    };
    let placed = f64::from(nm.saturating_add(clip)) + usize_to_f64(margin);
    // Exact: a read's edits to any pure repeat never exceed its length.
    if placed >= p.placed_edit_ratio * usize_to_f64(rec.seq.len()) {
        return false;
    }
    let members: Vec<&[u8]> = match table.families.iter().find(|f| f.label == motif) {
        Some(f) => f.members.iter().map(Vec::as_slice).collect(),
        None if table.placement_labels.contains(motif) => vec![motif],
        None => return false,
    };
    let below = |edits: usize| placed < p.placed_edit_ratio * usize_to_f64(edits);
    // ws-42d: the DP runs only where its bounds disagree on the answer.
    let bounds = members.iter().map(|m| repeat_edit_bounds(&rec.seq, m));
    let Some((lo, hi)) = bounds.reduce(|(a, b), (c, d)| (a.min(c), b.min(d))) else {
        return false;
    };
    if !below(hi) {
        return false;
    }
    if below(lo) {
        return true;
    }
    let repeat = (members.iter()).map(|m| repeat_edits(&rec.seq, m)).min();
    below(repeat.unwrap_or(0))
}

/// `(lower, upper)` bounds on [`repeat_edits`]`(seq, motif)`, any label source.
///
/// Upper: the fewest mismatches of `seq` against the repeat of `motif` (either strand, any
/// phase), a substitution-only alignment. Lower: of the `L` lags `i` with `seq[i]` unequal to
/// `seq[i + p]` (`p` = motif length), an alignment breaks at most `p + 1` per edit: a lag
/// whose two bases align cost-free with only diagonal moves between them sits `p` apart on the
/// repeat, so its bases are equal. A substitution breaks the 2 lags ending on it, an inserted
/// base the `p + 1` spanning it, a deletion run the `p` spanning its gap. So edits >= `ceil(L /
/// (p + 1))`, and >= 1 unless the read is exactly periodic in `motif` (upper 0).
fn repeat_edit_bounds(seq: &[u8], motif: &[u8]) -> (usize, usize) {
    let p = motif.len();
    if p == 0 {
        return (seq.len(), seq.len());
    }
    let mismatches = |unit: &[u8]| {
        (0..p)
            .map(|phase| {
                let cycle = unit.iter().cycle().skip(phase);
                (seq.iter().zip(cycle))
                    .filter(|(a, b)| !a.eq_ignore_ascii_case(b))
                    .count()
            })
            .min()
            .unwrap_or(seq.len())
    };
    let (fwd, rev) = (mismatches(motif), mismatches(&revcomp_bytes(motif)));
    let upper = fwd.min(rev);
    let lags = (seq.iter().zip(seq.iter().skip(p)))
        .filter(|(a, b)| !a.eq_ignore_ascii_case(b))
        .count();
    (lags.div_ceil(p + 1).max(usize::from(upper > 0)), upper)
}

/// Labels whose reads can count under a single-motif locus's motif: the `single` motifs and
/// every unit a multi-unit locus pairs into one (`pair_canon`; ws-42c: `FRDA_FXN`'s `AAGGAG`
/// unit pairs into its canon `AAG`, which `SCA27B_FGF14` weighs; gcreal219 `FGF14` 191u with it
/// untested).
pub(crate) fn placement_labels(
    single: impl Iterator<Item = Vec<u8>>,
    pair_canon: &BTreeMap<(Vec<u8>, Vec<u8>), Vec<u8>>,
) -> BTreeSet<Vec<u8>> {
    let mut labels: BTreeSet<Vec<u8>> = single.collect();
    let paired: Vec<Vec<u8>> = (pair_canon.iter())
        .filter(|(_, canon)| labels.contains(*canon))
        .flat_map(|((a, b), _)| [a.clone(), b.clone()])
        .collect();
    labels.extend(paired);
    labels
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

    use tralala_core::num::usize_to_f64;
    use tralala_core::rng::RngStream;
    use tralala_core::seq::{repeat_edits, revcomp_bytes};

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
            tracker.ingest_bam_record(r, irr_read_purity(r, &table), &table, (false, None));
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

    /// Without placement evidence the mix pair still counts: unknown `NM` or `MAPQ`, `MAPQ`
    /// below the floor saving fewer edits than `placed_tie_margin`, unmapped, or the rule
    /// switched off (`placed_edit_ratio` 0).
    #[test]
    fn mix_pairs_without_a_clean_placement_still_count() {
        let mix = b"CCGCCGCCTCCT".repeat(13)[..151].to_vec();
        let clean = [op(CigarKind::Match, 151)];
        let ids = ["FRA2A_AFF3", "FXS_FMR1"];
        for (mapq, nm) in [(60, None), (255, Some(0))] {
            assert_eq!(tally(&ids, &pair("bg", &mix, (mapq, nm), &clean)).len(), 1);
        }
        let mut unmapped = pair("bg", &mix, (60, Some(0)), &clean);
        for r in &mut unmapped {
            r.flag |= 0x4;
        }
        assert_eq!(tally(&ids, &unmapped).len(), 1);
        let mut table = compile_catalog_motif_table(&packs(&ids));
        table.pure_irr.placed_tie_margin = mix.len();
        let recs = pair("bg", &mix, (4, Some(0)), &clean);
        assert!((recs.iter()).all(|r| irr_read_purity(r, &table).is_some()));
        table.pure_irr.placed_edit_ratio = 0.0;
        let recs = pair("bg", &mix, (60, Some(0)), &clean);
        assert!((recs.iter()).all(|r| irr_read_purity(r, &table).is_some()));
    }

    /// ws-42c gcreal219 `SCA27B_FGF14` (not simulated, truth 50u): `MAPQ` 60 `151M` `NM` 0
    /// reads of interrupted genome-wide `GAA` reference tracts (sinks up to 187 bp) are periodic
    /// `AAG` reads; ws-42b never tested those, so they pooled and `FGF14`'s long allele read
    /// ~310u. With `FRDA_FXN` (`GAA`) in scope too, they leave the pool, as do periodic `CCG`
    /// reads of a `CCA`-codon reference tract; a pure expansion read still counts.
    #[test]
    fn a_periodic_single_motif_reference_read_leaves_the_pool() {
        let clean = [op(CigarKind::Match, 151)];
        let ids = ["SCA27B_FGF14", "FRDA_FXN", "FRA2A_AFF3"];
        for unit in [
            &b"GAAGAAGAAGAAGAAGAAGAAGAGGAA"[..],
            b"CCGCCGCCGCCGCCGCCGCCA",
        ] {
            let impure = unit.repeat(8)[..151].to_vec();
            let got = tally(&ids, &pair("bg", &impure, (60, Some(0)), &clean));
            assert!(got.is_empty(), "{got:?}");
        }
        let pure = b"GAA".repeat(51)[..151].to_vec();
        let got = tally(&ids, &pair("exp", &pure, (60, Some(0)), &clean));
        assert_eq!(got.get(b"AAG".as_slice()), Some(&1), "{got:?}");
    }

    /// ws-42c gcreal219 FMR1 gcrealx sweep-0013: `FRDA_FXN`'s second unit `GAAGGA` (canon
    /// `AAGGAG`) pairs with `AAG` into `FXN`'s canon `AAG`, which `SCA27B_FGF14` weighs too, so
    /// a `MAPQ` 60 `151M` `NM` 0 `GAAGGA` reference read is tested and leaves the pool (with
    /// `AAGGAG` untested 11 `AAG` pool pairs, `FGF14` 191u; tested 4, 50u).
    #[test]
    fn a_unit_pairing_into_a_single_motif_canon_is_tested() {
        let clean = [op(CigarKind::Match, 151)];
        let ids = ["SCA27B_FGF14", "FRDA_FXN"];
        let impure = b"GAAGGAGAAGGAGAAGGAGAAGGAGAAAGA".repeat(6)[..151].to_vec();
        let got = tally(&ids, &pair("bg", &impure, (60, Some(0)), &clean));
        assert!(got.is_empty(), "{got:?}");
    }

    /// ws-42f gaarep (FXN 19/150, FGF14 102/250): `MAPQ` 0 `151M` `NM` 0 reads (`AS` = `XS`) of
    /// the `(GAGAAGGAGAAGAGG)n` reference tract at chr4:48.66 Mb (~30 edits to pure `AAG`)
    /// pooled under `AAG`, ~1.2 pairs per sweep, `FXN` +8u: they leave the pool. Pure `GAA`
    /// expansion reads at `MAPQ` 0 still count, also the FXN 19/150 sweep-0002 edge read
    /// (12 flank `T`s; `MAPQ` 2 `149M2S` `NM` 1 on a reference `GAA` tract, 3 edits vs 4) that
    /// a `MAPQ` 60 placement would remove.
    #[test]
    fn a_multi_mapped_reference_read_leaves_the_pool() {
        let clean = [op(CigarKind::Match, 151)];
        let ids = ["SCA27B_FGF14", "FRDA_FXN"];
        let aag = |got: &BTreeMap<Vec<u8>, u32>| got.get(b"AAG".as_slice()).copied();
        let bg = b"GAGAAGGAGAAGAGG".repeat(11)[..151].to_vec();
        assert_eq!(
            aag(&tally(&ids, &pair("bg", &bg, (0, None), &clean))),
            Some(1)
        );
        assert_eq!(
            aag(&tally(&ids, &pair("bg", &bg, (0, Some(0)), &clean))),
            None
        );
        let mut pure = b"GAA".repeat(51)[..151].to_vec();
        for nm in [0, 1] {
            assert_eq!(
                aag(&tally(&ids, &pair("exp", &pure, (0, Some(nm)), &clean))),
                Some(1)
            );
            pure[70] = b'C';
        }
        let mut edge = b"CTT".repeat(47)[..139].to_vec();
        edge.extend_from_slice(b"TTTTTTTTTTTT");
        let cigar = [op(CigarKind::Match, 149), op(CigarKind::SoftClip, 2)];
        for (mapq, want) in [(2, Some(1)), (60, None)] {
            assert_eq!(
                aag(&tally(&ids, &pair("exp", &edge, (mapq, Some(1)), &cigar))),
                want
            );
        }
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
        let want: Vec<String> = crate::harvest::motif_table::loaded_single_motifs(&full_packs())
            .collect::<std::collections::BTreeSet<_>>()
            .into_iter()
            .map(|m| String::from_utf8_lossy(&m).into_owned())
            .collect();
        let got: Vec<String> = (super::shipped_single_motifs())
            .map(|m| String::from_utf8_lossy(&m).into_owned())
            .collect();
        assert_eq!(got, want, "{}", want.join("\n"));
    }

    /// ws-42c review: every label the whole pack set tests is tested with only the loci that
    /// carry it loaded, so a pack joining the scope never starts testing a label.
    #[test]
    fn placement_labels_do_not_depend_on_scope() {
        let all = full_packs();
        for label in compile_catalog_motif_table(&all).placement_labels {
            let own: Vec<_> = (all.iter())
                .filter(|l| l.canonical_motifs.contains(&label))
                .cloned()
                .collect();
            let alone = compile_catalog_motif_table(&own).placement_labels;
            assert!(
                alone.contains(&label),
                "{}",
                String::from_utf8_lossy(&label)
            );
        }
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

    /// A read of `motif` repeats (random strand-free phase) with `edits` random substitutions,
    /// insertions, deletions, `N`s or lowercase bytes.
    fn edited_read(rng: &mut RngStream, motif: &[u8], n: usize, edits: u64) -> Vec<u8> {
        let pick = |rng: &mut RngStream, k: usize| {
            usize::try_from(rng.below(u64::try_from(k).unwrap_or(1))).unwrap_or(0)
        };
        let phase = pick(rng, motif.len());
        let mut seq: Vec<u8> = motif.iter().cycle().skip(phase).take(n).copied().collect();
        for _ in 0..edits {
            let i = pick(rng, seq.len());
            let b = b"ACGTNacgt"[pick(rng, 9)];
            match rng.below(3) {
                0 => seq[i] = b,
                1 => seq.insert(i, b),
                _ if seq.len() > 1 => drop(seq.remove(i)),
                _ => {}
            }
        }
        if rng.below(2) == 0 {
            revcomp_bytes(&seq)
        } else {
            seq
        }
    }

    fn random_motif(rng: &mut RngStream) -> Vec<u8> {
        let len = usize::try_from(1 + rng.below(12)).unwrap_or(1);
        (0..len)
            .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
            .collect()
    }

    /// ws-42d: the cheap bounds bracket the DP on random edited reads of random motifs.
    #[test]
    fn repeat_edit_bounds_bracket_the_dp() {
        // Reads empty or shorter than the motif: the DP and both bounds are 0.
        for (read, motif) in [(&b""[..], &b"AGC"[..]), (&b"AG"[..], &b"AGCAG"[..])] {
            assert_eq!(repeat_edits(read, motif), 0);
            assert_eq!(super::repeat_edit_bounds(read, motif), (0, 0));
        }
        let mut rng = RngStream::new(42, "REF_PLACED_BOUNDS");
        for _ in 0..4000 {
            let motif = random_motif(&mut rng);
            let edits = rng.below(25);
            let read = edited_read(&mut rng, &motif, 151, edits);
            let (lo, hi) = super::repeat_edit_bounds(&read, &motif);
            let dp = repeat_edits(&read, &motif);
            assert!(lo <= dp && dp <= hi, "{lo} {dp} {hi} {read:?} {motif:?}");
        }
        assert_eq!(super::repeat_edit_bounds(b"CAGCAGCA", b"AGC"), (0, 0));
        assert_eq!(super::repeat_edit_bounds(b"CTGCTGCT", b"AGC"), (0, 0));
        assert_eq!(super::repeat_edit_bounds(b"CCGCCGCCG", b"AGC"), (1, 3));
        assert_eq!(super::repeat_edit_bounds(b"ACGT", b""), (4, 4));
    }

    /// ws-42d: with the bounds, every decision is the DP-only decision ws-42c shipped, across
    /// labels (single motifs, a family) and placements near the edit ratio.
    #[test]
    fn bounded_decision_matches_the_dp() {
        let table =
            compile_catalog_motif_table(&packs(&["FRA2A_AFF3", "FXS_FMR1", "SCA27B_FGF14"]));
        let mut rng = RngStream::new(42, "REF_PLACED_DECISION");
        let labels: Vec<Vec<u8>> = [&b"CCG"[..], b"AAG", b"CCN"].map(<[u8]>::to_vec).into();
        let members = |label: &[u8]| -> Vec<Vec<u8>> {
            (table.families.iter().find(|f| f.label == label)).map_or_else(
                || vec![label.to_vec()],
                |f| f.members.iter().cloned().collect(),
            )
        };
        // Reads each branch took: kept by the upper bound, placed by the lower, the DP.
        let mut branch = [0_usize; 3];
        for trial in 0..3000 {
            let label = &labels[trial % labels.len()];
            let pool = members(label);
            let source = &pool[trial % pool.len()];
            let edits = rng.below(40);
            let read = edited_read(&mut rng, source, 151, edits);
            let nm = u32::try_from(rng.below(16)).unwrap_or(0);
            // Half below `placed_min_mapq`, where the tie margin joins every comparison.
            let mapq = if rng.below(2) == 0 { 0 } else { 60 };
            let margin = if mapq < table.pure_irr.placed_min_mapq {
                table.pure_irr.placed_tie_margin
            } else {
                0
            };
            let cost = f64::from(nm) + usize_to_f64(margin);
            let rec = &pair("r", &read, (mapq, Some(nm)), &[op(CigarKind::Match, 151)])[0];
            let dp = pool
                .iter()
                .map(|m| repeat_edits(&read, m))
                .min()
                .unwrap_or(0);
            let want = cost < table.pure_irr.placed_edit_ratio * usize_to_f64(dp);
            assert_eq!(
                super::reference_placed(rec, label, &table),
                want,
                "{read:?} {nm} {mapq}"
            );
            let bounds = pool.iter().map(|m| super::repeat_edit_bounds(&read, m));
            let (lo, hi) = bounds.fold((usize::MAX, usize::MAX), |(a, b), (c, d)| {
                (a.min(c), b.min(d))
            });
            let below = |e| cost < table.pure_irr.placed_edit_ratio * usize_to_f64(e);
            branch[if !below(hi) {
                0
            } else if below(lo) {
                1
            } else {
                2
            }] += 1;
        }
        assert!(branch.iter().all(|&b| b > 0), "{branch:?}");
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
