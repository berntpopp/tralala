//! Reference "sink" tracts: long pure tracts of a catalogue motif elsewhere in the genome.
//!
//! A read pair lying wholly inside an expanded repeat aligns equally well to every reference tract
//! of that motif at least a read long, so bwa-mem scatters it across those tracts with `MAPQ` 0.
//! On reseq2 hg38, the four sinks of the FGF14 (GAA)n locus' in-repeat pairs were exactly the four
//! longest pure GAA tracts (186–150 bp), and only ~1/5 of those pairs stayed at the locus. Fetching
//! the tracts recovers the pairs with a few index seeks instead of a whole-BAM pass.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;

use tralala_core::seq::{canonical_motif, iupac_mask};

/// A pure reference tract `[start0, end)` of canonical motif `motif` on `chrom`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SinkTract {
    /// Reference contig name.
    pub chrom: String,
    /// 0-based tract start.
    pub start0: u64,
    /// 0-based exclusive tract end.
    pub end: u64,
    /// Canonical motif (smallest rotation over both strands).
    pub motif: Vec<u8>,
    /// A [`find_period_tracts`] tract (BED column 5 `long`): only long-read harvests fetch it.
    pub long_read: bool,
}

/// Pure tracts of `seq` at least `min_bp` long whose canonical motif is in `wanted`.
/// A tract is a maximal run with `seq[i] == seq[i - p]` for the motif's period `p`.
#[must_use]
pub fn find_pure_tracts(
    seq: &[u8],
    wanted: &BTreeSet<Vec<u8>>,
    min_bp: usize,
) -> Vec<(u64, u64, Vec<u8>)> {
    let periods: BTreeSet<usize> = wanted.iter().map(Vec::len).filter(|&p| p > 0).collect();
    let mut out = Vec::new();
    for &p in &periods {
        let mut run_start = 0_usize;
        for i in p..=seq.len() {
            let same = i < seq.len() && seq[i] == seq[i - p] && seq[i] != b'N';
            if same {
                continue;
            }
            let end = i;
            if end - run_start >= min_bp.max(2 * p) {
                let motif = canonical_motif(&seq[run_start..run_start + p]);
                if motif.len() == p && wanted.contains(&motif) {
                    out.push((
                        u64::try_from(run_start).unwrap_or(0),
                        u64::try_from(end).unwrap_or(0),
                        motif,
                    ));
                }
            }
            run_start = i + 1 - p;
        }
    }
    out.sort_unstable();
    out
}

/// Every canonical motif of 1 to `max_len` bp (smallest rotation over both strands, primitive
/// only: `ATAT` is `AT`), for `tralala sinks --all-motifs-up-to`.
#[must_use]
pub fn all_canonical_motifs(max_len: usize) -> BTreeSet<Vec<u8>> {
    let mut out = BTreeSet::new();
    // Capped at 8 bp (65,536 words): the 2-bit code overflows at 32 bp and the loop explodes long before.
    for len in 1..=max_len.min(8) {
        let mut word = vec![b'A'; len];
        for code in 0..1_u64 << (2 * len) {
            for (i, b) in word.iter_mut().enumerate() {
                *b = b"ACGT"[usize::try_from((code >> (2 * i)) & 3).unwrap_or(0)];
            }
            let m = canonical_motif(&word);
            if m.len() == len {
                out.insert(m);
            }
        }
    }
    out
}

/// Period-similarity window of [`find_period_tracts`] in bp (or 3 motif lengths if longer).
const PERIOD_WINDOW_BP: usize = 50;
/// Share of a window's bases equal to the base one period back (`60` %): the DM2 chr17 sink,
/// hg38's longest CCTG-dominated tract, scores 71 % overall with no 30 bp pure run.
const PERIOD_WINDOW_MIN_PCT: usize = 60;

/// Degenerate (interrupted, unit-varying) tracts of `seq` at least `min_bp` long whose most
/// frequent canonical unit is in `wanted`: maximal runs of 50 bp windows where
/// `seq[i] == seq[i - p]` for at least 60 % of the bases.
/// minimap2 parks a long read of an expanded allele with short flanks (an amplicon) on the
/// longest such tract of its motif, which [`find_pure_tracts`] misses.
#[must_use]
pub fn find_period_tracts(
    seq: &[u8],
    wanted: &BTreeSet<Vec<u8>>,
    min_bp: usize,
) -> Vec<(u64, u64, Vec<u8>)> {
    let periods: BTreeSet<usize> = wanted.iter().map(Vec::len).filter(|&p| p > 0).collect();
    let mut out = Vec::new();
    for &p in &periods {
        let w = PERIOD_WINDOW_BP.max(3 * p);
        if seq.len() < w {
            continue;
        }
        let eq = |i: usize| {
            usize::from(
                i >= p
                    && seq[i].eq_ignore_ascii_case(&seq[i - p])
                    && !matches!(seq[i], b'N' | b'n'),
            )
        };
        let need = w * PERIOD_WINDOW_MIN_PCT;
        let mut sum: usize = (0..w).map(eq).sum();
        let mut run: Option<usize> = None;
        for j in 0..=seq.len() - w {
            if j > 0 {
                sum = sum + eq(j + w - 1) - eq(j - 1);
            }
            match (sum * 100 >= need, run) {
                (true, None) => run = Some(j),
                (false, Some(s)) => {
                    push_period_tract(seq, (s, j - 1 + w, p), (wanted, min_bp), &mut out);
                    run = None;
                }
                _ => {}
            }
        }
        if let Some(s) = run {
            push_period_tract(seq, (s, seq.len(), p), (wanted, min_bp), &mut out);
        }
    }
    out.sort_unstable();
    out
}

fn push_period_tract(
    seq: &[u8],
    (start, end, p): (usize, usize, usize),
    (wanted, min_bp): (&BTreeSet<Vec<u8>>, usize),
    out: &mut Vec<(u64, u64, Vec<u8>)>,
) {
    if end - start < min_bp {
        return;
    }
    let mut counts: BTreeMap<Vec<u8>, usize> = BTreeMap::new();
    for i in (start..end - p).step_by(p) {
        *counts.entry(canonical_motif(&seq[i..i + p])).or_default() += 1;
    }
    // Ties go to the smallest motif (BTreeMap order) for a deterministic label.
    let top = counts.iter().max_by(|a, b| a.1.cmp(b.1).then(b.0.cmp(a.0)));
    if let Some((motif, _)) = top
        && motif.len() == p
        && wanted.contains(motif)
    {
        let to64 = |x: usize| u64::try_from(x).unwrap_or(0);
        out.push((to64(start), to64(end), motif.clone()));
    }
}

/// A degenerate tract tolerates mismatched bases at least this many bp apart (one per 20 bp).
const DEGENERATE_MISMATCH_SPACING_BP: usize = 20;
/// A degenerate tract whose most frequent unit fills at least this % of it is a pure tract, which
/// [`find_pure_tracts`] reports: only mixed-unit tracts are kept.
const DEGENERATE_MAX_TOP_UNIT_PCT: usize = 80;

/// The IUPAC class of a locus' units when they share one length and differ at exactly one
/// position (`AGC CGC GGC TGC` -> `NGC`), as its smallest rotation over both strands (`CNG`).
#[must_use]
pub fn degenerate_motif(units: &[Vec<u8>]) -> Option<Vec<u8>> {
    let p = units.first()?.len();
    if p < 2 || units.iter().any(|u| u.len() != p) {
        return None;
    }
    let masks: Vec<u8> = (0..p)
        .map(|j| units.iter().fold(0, |m, u| m | iupac_mask(u[j])))
        .collect();
    let n_degenerate = masks.iter().filter(|m| m.count_ones() > 1).count();
    (n_degenerate == 1 && !masks.contains(&0)).then(|| {
        let rc: Vec<u8> = masks.iter().rev().map(|&m| complement_mask(m)).collect();
        (0..p)
            .flat_map(|r| [&masks, &rc].map(|m| [&m[r..], &m[..r]].concat()))
            .map(|m| m.iter().map(|&x| IUPAC_BY_MASK[usize::from(x)]).collect())
            .min()
            .unwrap_or_default()
    })
}

/// IUPAC letter of each 4-bit allele mask (`A=1 C=2 G=4 T=8`).
const IUPAC_BY_MASK: &[u8; 16] = b"-ACMGRSVTWYHKDBN";

const fn complement_mask(m: u8) -> u8 {
    ((m & 1) << 3) | ((m & 2) << 1) | ((m & 4) >> 1) | ((m & 8) >> 3)
}

/// Mixed-unit tracts of `seq` at least `min_bp` long matching a degenerate class of `classes`
/// ([`degenerate_motif`]) in phase on either strand, with isolated mismatched bases at least
/// 20 bp apart. bwa scatters in-repeat pairs of a mixed-codon allele (FOXL2's `(GCN)n`) over such
/// tracts, which [`find_pure_tracts`] misses. Labelled by the most frequent canonical unit, which
/// must be in `wanted`; tracts inside another are dropped.
#[must_use]
pub fn find_degenerate_tracts(
    seq: &[u8],
    classes: &BTreeSet<Vec<u8>>,
    wanted: &BTreeSet<Vec<u8>>,
    min_bp: usize,
) -> Vec<(u64, u64, Vec<u8>)> {
    let mut out = Vec::new();
    for class in classes {
        let pat: Vec<u8> = class.iter().map(|&b| iupac_mask(b)).collect();
        let rc: Vec<u8> = pat.iter().rev().map(|&m| complement_mask(m)).collect();
        let strands = if rc == pat { vec![pat] } else { vec![pat, rc] };
        for pat in &strands {
            for frame in 0..pat.len() {
                for (s, e) in degenerate_runs(seq, pat, frame) {
                    if e - s >= min_bp
                        && let Some(label) = mixed_label(&seq[s..e], pat.len(), wanted)
                    {
                        let to64 = |x: usize| u64::try_from(x).unwrap_or(0);
                        out.push((to64(s), to64(e), label));
                    }
                }
            }
        }
    }
    out.sort_unstable_by(|a, b| a.0.cmp(&b.0).then(b.1.cmp(&a.1)).then(a.2.cmp(&b.2)));
    let mut max_end = 0;
    out.retain(|t| {
        let keep = t.1 > max_end;
        max_end = max_end.max(t.1);
        keep
    });
    out
}

/// Maximal runs where base `k` matches `pat[(k - frame) mod p]`, starting and ending on a match.
fn degenerate_runs(seq: &[u8], pat: &[u8], frame: usize) -> Vec<(usize, usize)> {
    let period = pat.len();
    let mut out = Vec::new();
    // (start, end after the last match, last mismatch)
    let mut run: Option<(usize, usize, Option<usize>)> = None;
    // Pattern index of each base, rolled instead of `(k - frame) mod p` per base.
    let mut idx = (period - frame % period) % period;
    for (k, &base) in seq.iter().enumerate() {
        let mask = iupac_mask(base);
        let hit = mask.is_power_of_two() && mask & pat[idx] != 0;
        idx = if idx + 1 == period { 0 } else { idx + 1 };
        run = match (run, hit) {
            (None, true) => Some((k, k + 1, None)),
            (None, false) => None,
            (Some((start, _, last)), true) => Some((start, k + 1, last)),
            (Some((start, end, last)), false)
                if end == k && last.is_none_or(|x| k - x >= DEGENERATE_MISMATCH_SPACING_BP) =>
            {
                Some((start, end, Some(k)))
            }
            (Some((start, end, _)), false) => {
                out.push((start, end));
                None
            }
        };
    }
    out.extend(run.map(|(start, end, _)| (start, end)));
    out
}

/// The most frequent canonical `p`-bp unit of `tract` (ties: smallest) if it is in `wanted` and
/// no single unit fills 80 % of the tract.
fn mixed_label(tract: &[u8], p: usize, wanted: &BTreeSet<Vec<u8>>) -> Option<Vec<u8>> {
    let mut exact: BTreeMap<Vec<u8>, usize> = BTreeMap::new();
    let mut canon: BTreeMap<Vec<u8>, usize> = BTreeMap::new();
    for u in tract.chunks_exact(p) {
        *exact.entry(u.to_ascii_uppercase()).or_default() += 1;
        *canon.entry(canonical_motif(u)).or_default() += 1;
    }
    let n: usize = exact.values().sum();
    let top = exact.values().max().copied().unwrap_or(n);
    if top * 100 >= n * DEGENERATE_MAX_TOP_UNIT_PCT {
        return None;
    }
    let best = canon
        .iter()
        .max_by(|a, b| a.1.cmp(b.1).then(b.0.cmp(a.0)))?;
    (best.0.len() == p && wanted.contains(best.0)).then(|| best.0.clone())
}

/// The `n` longest tracts of each motif, in input order. bwa parks a pure read on the motif's
/// best-scoring (longest) tracts, read-length or not: on reseq2 hg38 the 32 longest per motif held
/// 97.7 % of all in-repeat reads (16: 95.8 %; tracts >= 120 bp only: 26.5 %, missing TCF4's 72 bp
/// CAG sink). Low-complexity motifs (AT, AC) have thousands of short tracts; the cap bounds fetches.
/// `per_motif` overrides `n` for its motifs (hg38 AGC needs every >= 30 bp tract: see gen-sinks.sh).
#[must_use]
pub fn keep_longest_per_motif(
    tracts: Vec<SinkTract>,
    n: usize,
    per_motif: &BTreeMap<Vec<u8>, usize>,
) -> Vec<SinkTract> {
    let mut by_motif: BTreeMap<Vec<u8>, Vec<(u64, usize)>> = BTreeMap::new();
    for (i, t) in tracts.iter().enumerate() {
        by_motif
            .entry(t.motif.clone())
            .or_default()
            .push((t.end - t.start0, i));
    }
    let mut keep: BTreeSet<usize> = BTreeSet::new();
    for (m, v) in &mut by_motif {
        v.sort_unstable_by(|a, b| b.0.cmp(&a.0).then(a.1.cmp(&b.1)));
        let cap = per_motif.get(m).copied().unwrap_or(n);
        keep.extend(v.iter().take(cap).map(|&(_, i)| i));
    }
    tracts
        .into_iter()
        .enumerate()
        .filter_map(|(i, t)| keep.contains(&i).then_some(t))
        .collect()
}

/// `chrom start end motif` lines, one per tract, with a 5th column `long` on long-read tracts.
#[must_use]
pub fn write_sink_bed(tracts: &[SinkTract]) -> String {
    let mut s = String::new();
    for t in tracts {
        let _ = writeln!(
            s,
            "{}\t{}\t{}\t{}{}",
            t.chrom,
            t.start0,
            t.end,
            String::from_utf8_lossy(&t.motif),
            if t.long_read { "\tlong" } else { "" }
        );
    }
    s
}

/// Parses [`write_sink_bed`] output; `#` lines and blank lines are skipped.
///
/// # Errors
/// Names the 1-based line that is not `chrom start end motif` with `start < end`.
pub fn parse_sink_bed(text: &str) -> Result<Vec<SinkTract>, String> {
    text.lines()
        .enumerate()
        .filter(|(_, line)| !line.trim().is_empty() && !line.starts_with('#'))
        .map(|(n, line)| {
            parse_sink_line(line)
                .ok_or_else(|| format!("sink BED line {}: expected 'chrom start end motif'", n + 1))
        })
        .collect()
}

fn parse_sink_line(line: &str) -> Option<SinkTract> {
    let mut fields = line.split('\t');
    let chrom = fields.next()?;
    let start0 = fields.next()?.parse::<u64>().ok()?;
    let end = fields.next()?.parse::<u64>().ok()?;
    let motif = fields.next().filter(|m| !m.is_empty())?;
    let long_read = match fields.next() {
        None => false,
        Some("long") => true,
        Some(_) => return None,
    };
    (start0 < end).then(|| SinkTract {
        chrom: chrom.to_owned(),
        start0,
        end,
        motif: canonical_motif(motif.as_bytes()),
        long_read,
    })
}

#[cfg(test)]
mod tests {
    use super::{SinkTract, find_pure_tracts, parse_sink_bed, write_sink_bed};
    use std::collections::{BTreeMap, BTreeSet};

    fn wanted(m: &[&str]) -> BTreeSet<Vec<u8>> {
        m.iter()
            .map(|x| tralala_core::seq::canonical_motif(x.as_bytes()))
            .collect()
    }

    /// Both strands and any phase count; short tracts and other motifs do not.
    #[test]
    fn finds_long_pure_tracts_of_wanted_motifs_only() {
        let seq = [
            b"ACGTTGCA".repeat(3),
            b"TTC".repeat(20), // 60 bp, GAA on the minus strand
            b"ACGTTGCA".repeat(3),
            b"AGA".repeat(5), // 15 bp, too short
            b"ACGTTGCA".repeat(3),
            b"CAG".repeat(30), // wanted? no
        ]
        .concat();
        let t = find_pure_tracts(&seq, &wanted(&["GAA"]), 50);
        assert_eq!(t, vec![(24, 84, b"AAG".to_vec())]);
    }

    /// A homopolymer is not a period-3 tract, and a wanted tract may end the sequence.
    #[test]
    fn homopolymers_rejected_and_tract_at_sequence_end_kept() {
        let seq = [b"A".repeat(80), b"CGTACGGT".to_vec(), b"GAA".repeat(20)].concat();
        let t = find_pure_tracts(&seq, &wanted(&["GAA"]), 50);
        assert_eq!(t, vec![(88, 148, b"AAG".to_vec())]);
    }

    #[test]
    fn keeps_the_longest_tracts_per_motif() {
        let tr = |s: u64, e: u64, m: &[u8]| SinkTract {
            chrom: "c".into(),
            start0: s,
            end: e,
            motif: m.to_vec(),
            long_read: false,
        };
        let all = vec![
            tr(0, 100, b"AAG"),
            tr(200, 400, b"AAG"),
            tr(500, 650, b"AAG"),
            tr(0, 90, b"AC"),
        ];
        let none = BTreeMap::new();
        let kept = super::keep_longest_per_motif(all.clone(), 2, &none);
        assert_eq!(
            kept,
            vec![tr(200, 400, b"AAG"), tr(500, 650, b"AAG"), tr(0, 90, b"AC")]
        );
        let aag3 = BTreeMap::from([(b"AAG".to_vec(), 3)]);
        assert_eq!(super::keep_longest_per_motif(all.clone(), 2, &aag3), all);
    }

    #[test]
    fn sink_bed_round_trips_and_rejects_junk() -> Result<(), String> {
        let mut t = vec![SinkTract {
            chrom: "chr1".into(),
            start0: 10,
            end: 190,
            motif: b"AAG".to_vec(),
            long_read: false,
        }];
        t.push(SinkTract {
            long_read: true,
            ..t[0].clone()
        });
        let bed = write_sink_bed(&t);
        assert!(bed.ends_with("chr1\t10\t190\tAAG\nchr1\t10\t190\tAAG\tlong\n"));
        assert_eq!(parse_sink_bed(&bed)?, t);
        assert!(parse_sink_bed("chr1\t5\t3\tGAA\n").is_err());
        assert!(parse_sink_bed("chr1\t5\t9\tGAA\tshort\n").is_err());
        Ok(())
    }

    /// Rotation + reverse-complement classes of primitive words, by brute force: a word's class
    /// is the smallest of its rotations and its reverse complement's rotations.
    #[test]
    fn all_canonical_motifs_counts_rotation_revcomp_classes() {
        let rc = |w: &[u8]| -> Vec<u8> {
            w.iter()
                .rev()
                .map(|&b| match b {
                    b'A' => b'T',
                    b'C' => b'G',
                    b'G' => b'C',
                    _ => b'A',
                })
                .collect()
        };
        let rot = |w: &[u8], r: usize| [&w[r..], &w[..r]].concat();
        let all = super::all_canonical_motifs(6);
        for (k, want) in [(1, 2), (2, 4), (3, 10), (4, 33), (5, 102), (6, 350)] {
            let mut classes = BTreeSet::new();
            for code in 0..4_usize.pow(u32::try_from(k).unwrap()) {
                let w: Vec<u8> = (0..k).map(|i| b"ACGT"[(code >> (2 * i)) & 3]).collect();
                if (1..k).any(|r| rot(&w, r) == w) {
                    continue; // not primitive
                }
                let r = rc(&w);
                classes.insert((0..k).flat_map(|i| [rot(&w, i), rot(&r, i)]).min().unwrap());
            }
            assert_eq!(classes.len(), want, "k={k}");
            let got: BTreeSet<Vec<u8>> = all.iter().filter(|m| m.len() == k).cloned().collect();
            assert_eq!(got, classes, "k={k}");
        }
        assert_eq!(all.len(), 501);
    }

    fn random_seq(len: usize, rng: &mut tralala_core::rng::RngStream) -> Vec<u8> {
        (0..len)
            .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
            .collect()
    }

    /// DM2's chr17 sink is ~670 bp of CCTG mixed with TCTG/CCAT/CCGT units (no 30 bp pure run).
    #[test]
    fn finds_degenerate_long_tracts_by_dominant_motif() {
        let mut rng = tralala_core::rng::RngStream::new(17, "PERIOD_TRACTS");
        let units: [&[u8]; 4] = [b"CCTG", b"TCTG", b"CCAT", b"CCGT"];
        // Runs of one unit (CCTG half the time), as in the reference tract.
        let (mut tract, mut unit) = (Vec::new(), units[0]);
        for _ in 0..170 {
            if rng.below(4) == 0 {
                unit = units[usize::try_from(rng.below(6).saturating_sub(2)).unwrap_or(0)];
            }
            tract.extend_from_slice(unit);
        }
        let seq = [
            random_seq(2_000, &mut rng),
            tract,
            random_seq(2_000, &mut rng),
        ]
        .concat();
        let t = super::find_period_tracts(&seq, &wanted(&["CAGG"]), 150);
        assert_eq!(t.len(), 1, "{t:?}");
        let (start, end, motif) = &t[0];
        assert!(
            (1_960..=2_000).contains(start) && (2_660..=2_720).contains(end),
            "{start}-{end}"
        );
        assert_eq!(motif, b"AGGC");
        assert_eq!(
            super::find_period_tracts(&seq, &wanted(&["GAA"]), 150),
            vec![]
        );
        assert_eq!(
            super::find_period_tracts(&seq, &wanted(&["CAGG"]), 800),
            vec![]
        );
    }

    /// Same-length units differing at one position name their IUPAC class (both strands, any
    /// rotation): FOXL2's `NGC` and TBX1's `GCN` are one class; other unit sets have none.
    #[test]
    fn degenerate_motif_of_units() {
        let u = |m: &[&str]| m.iter().map(|x| x.as_bytes().to_vec()).collect::<Vec<_>>();
        let ngc = super::degenerate_motif(&u(&["AGC", "CGC", "GGC", "TGC"]));
        assert_eq!(ngc.as_deref(), Some(&b"CNG"[..]));
        let gcn = super::degenerate_motif(&u(&["GCA", "GCC", "GCG", "GCT"]));
        assert_eq!(gcn, ngc);
        let gcy = super::degenerate_motif(&u(&["GCC", "GCT"]));
        assert_eq!(gcy.as_deref(), Some(&b"CRG"[..]));
        assert_eq!(super::degenerate_motif(&u(&["CAG"])), None);
        assert_eq!(super::degenerate_motif(&u(&["ACC", "ACT", "GCC"])), None);
        assert_eq!(super::degenerate_motif(&u(&["GAA", "GAAGGA"])), None);
    }

    /// A mixed-codon GCN tract (FOXL2's hg38 chr17 sink) is found on either strand, labelled by
    /// its most frequent canonical codon; one bad base is tolerated, pure tracts are not mixed.
    #[test]
    fn finds_mixed_codon_tracts_of_degenerate_classes() {
        let mut rng = tralala_core::rng::RngStream::new(5, "DEGENERATE_TRACTS");
        let mixed = b"GCAGCTGCGGCAGCCGCAGCAGCGGCTGCAGCTGTAGCAGCC".to_vec(); // GTA: one bad base
        let seq = [
            random_seq(500, &mut rng),
            mixed.clone(),
            random_seq(500, &mut rng),
            tralala_core::seq::revcomp_bytes(&mixed),
            random_seq(500, &mut rng),
            b"CAG".repeat(20),
            random_seq(500, &mut rng),
        ]
        .concat();
        let classes = BTreeSet::from([b"CNG".to_vec()]);
        let t = super::find_degenerate_tracts(&seq, &classes, &wanted(&["CAG", "CCG"]), 30);
        let spans: Vec<(u64, u64)> = t.iter().map(|x| (x.0, x.1)).collect();
        assert!(t.iter().all(|x| x.2 == b"AGC"), "{t:?}");
        assert_eq!(spans.len(), 2, "{t:?}");
        assert!(spans[0].0 <= 500 && spans[0].1 >= 542, "{spans:?}");
        assert!(spans[1].0 <= 1042 && spans[1].1 >= 1084, "{spans:?}");
        assert_eq!(
            super::find_degenerate_tracts(&seq, &classes, &wanted(&["GAA"]), 30),
            vec![]
        );
    }
}
