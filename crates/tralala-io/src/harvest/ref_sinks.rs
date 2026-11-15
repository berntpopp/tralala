//! Reference "sink" tracts: long pure tracts of a catalogue motif elsewhere in the genome.
//!
//! A read pair lying wholly inside an expanded repeat aligns equally well to every reference tract
//! of that motif at least a read long, so bwa-mem scatters it across those tracts with `MAPQ` 0.
//! On reseq2 hg38, the four sinks of the FGF14 (GAA)n locus' in-repeat pairs were exactly the four
//! longest pure GAA tracts (186–150 bp), and only ~1/5 of those pairs stayed at the locus. Fetching
//! the tracts recovers the pairs with a few index seeks instead of a whole-BAM pass.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;

use tralala_core::seq::canonical_motif;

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

/// The `n` longest tracts of each motif, in input order. bwa parks a pure read on the motif's
/// best-scoring (longest) tracts, read-length or not: on reseq2 hg38 the 32 longest per motif held
/// 97.7 % of all in-repeat reads (16: 95.8 %; tracts >= 120 bp only: 26.5 %, missing TCF4's 72 bp
/// CAG sink). Low-complexity motifs (AT, AC) have thousands of short tracts; the cap bounds fetches.
#[must_use]
pub fn keep_longest_per_motif(tracts: Vec<SinkTract>, n: usize) -> Vec<SinkTract> {
    let mut by_motif: BTreeMap<Vec<u8>, Vec<(u64, usize)>> = BTreeMap::new();
    for (i, t) in tracts.iter().enumerate() {
        by_motif
            .entry(t.motif.clone())
            .or_default()
            .push((t.end - t.start0, i));
    }
    let mut keep: BTreeSet<usize> = BTreeSet::new();
    for v in by_motif.values_mut() {
        v.sort_unstable_by(|a, b| b.0.cmp(&a.0).then(a.1.cmp(&b.1)));
        keep.extend(v.iter().take(n).map(|&(_, i)| i));
    }
    tracts
        .into_iter()
        .enumerate()
        .filter_map(|(i, t)| keep.contains(&i).then_some(t))
        .collect()
}

/// `chrom start end motif` lines, one per tract.
#[must_use]
pub fn write_sink_bed(tracts: &[SinkTract]) -> String {
    let mut s = String::new();
    for t in tracts {
        let _ = writeln!(
            s,
            "{}\t{}\t{}\t{}",
            t.chrom,
            t.start0,
            t.end,
            String::from_utf8_lossy(&t.motif)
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
    (start0 < end).then(|| SinkTract {
        chrom: chrom.to_owned(),
        start0,
        end,
        motif: canonical_motif(motif.as_bytes()),
    })
}

#[cfg(test)]
mod tests {
    use super::{SinkTract, find_pure_tracts, parse_sink_bed, write_sink_bed};
    use std::collections::BTreeSet;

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
        };
        let all = vec![
            tr(0, 100, b"AAG"),
            tr(200, 400, b"AAG"),
            tr(500, 650, b"AAG"),
            tr(0, 90, b"AC"),
        ];
        let kept = super::keep_longest_per_motif(all, 2);
        assert_eq!(
            kept,
            vec![tr(200, 400, b"AAG"), tr(500, 650, b"AAG"), tr(0, 90, b"AC")]
        );
    }

    #[test]
    fn sink_bed_round_trips_and_rejects_junk() -> Result<(), String> {
        let t = vec![SinkTract {
            chrom: "chr1".into(),
            start0: 10,
            end: 190,
            motif: b"AAG".to_vec(),
        }];
        assert_eq!(parse_sink_bed(&write_sink_bed(&t))?, t);
        assert!(parse_sink_bed("chr1\t5\t3\tGAA\n").is_err());
        Ok(())
    }
}
