//! Motif-gated allele classes (`"class_motif"` JSON section, ws-15).
//!
//! A pack without length bands whose class is defined by a motif the default lacks (FAME
//! `TTTCA` insertions in a `TTTTA` repeat) is called from reads showing that motif, never from
//! length: the short-read branch posterior put pure 300-unit `TAAAA` alleles on the FAME1
//! pathogenic branch (its one-unit-length geometry fits partials better than the default's
//! mixed `TAAAA`/`TAA` one), and left FAME3/FAME8 carriers on the default branch.

use std::collections::BTreeSet;

use serde::{Deserialize, Serialize};

use crate::clinical::ClinicalSpec;
use crate::genotype::types::{CalledAllele, EvidenceCounts, LocusJob, RawReadRecord};
use crate::seq::revcomp_bytes;

/// The `"class_motif"` JSON section.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct ClassMotifParams {
    /// Consecutive class-motif units (either strand) a read must show to evidence the class (`5`).
    pub min_units: usize,
    /// Reads showing them that call the class (`2`): one chimeric or mismapped read does not.
    pub min_reads: usize,
    /// In-repeat reads (flank partials, anchored `IRR`s, censored long reads) that, none showing
    /// a class motif, resolve a sequence-less allele as the default class (`5`).
    pub absent_min_reads: u32,
}

impl ClassMotifParams {
    /// The defaults.
    pub const DEFAULT: Self = Self {
        min_units: 5,
        min_reads: 2,
        absent_min_reads: 5,
    };

    /// Validation rules.
    #[must_use]
    pub(crate) fn rules(self) -> [(&'static str, bool); 2] {
        [
            ("class_motif.min_units >= 2", self.min_units >= 2),
            ("class_motif.min_reads >= 1", self.min_reads >= 1),
        ]
    }
}

impl Default for ClassMotifParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

/// A read's `(qname, seq)`.
type NamedSeq<'a> = (&'a [u8], &'a [u8]);

/// Whether `seq` holds `n` consecutive units of `motif` in any phase, on either strand.
fn has_run(seq: &[u8], motif: &[u8], n: usize) -> bool {
    let k = motif.len();
    if k == 0 || seq.len() < k * n {
        return false;
    }
    [motif.to_vec(), revcomp_bytes(motif)].iter().any(|m| {
        (0..k).any(|r| {
            let unit = [&m[r..], &m[..r]].concat();
            seq.windows(k * n).any(|w| w.chunks(k).all(|c| c == unit))
        })
    })
}

/// The first class of `spec` whose motif `seq` shows as a run of `n` units.
fn class_in<'a>(spec: &'a ClinicalSpec, seq: &[u8], n: usize) -> Option<&'a str> {
    (spec.classes.iter())
        .find(|c| c.motifs.iter().any(|m| has_run(seq, m, n)))
        .map(|c| c.id.as_str())
}

/// Whether `r` is locus evidence: placed in the window (uniquely, or with its mate there), or
/// an in-repeat read whose mate is there; unplaced pairs (FASTQ baiting) count too. Sink-tract
/// pairs placed elsewhere and `MAPQ` 0 reads of another `AAATG` locus do not.
fn at_locus(r: &RawReadRecord, (lo, hi): (i64, i64)) -> bool {
    let inside = |p: i64| p >= lo && p < hi;
    let placed_here = r.pos0 >= 0 && r.end0 > lo && r.pos0 < hi;
    (r.pos0 < 0 && r.next_pos0 < 0) || (placed_here && r.mapq > 0) || inside(r.next_pos0)
}

/// `(qname, seq)` of the non-duplicate locus-evidence reads in window `win`.
fn locus_reads(reads: &[RawReadRecord], win: (i64, i64)) -> Vec<NamedSeq<'_>> {
    (reads.iter())
        .filter(|r| !r.is_duplicate() && at_locus(r, win))
        .map(|r| (r.qname.as_slice(), r.seq.as_slice()))
        .collect()
}

/// [`assign_motif_classes`] on `job`'s locus reads and in-repeat read counts: whether a shown
/// class found no allele to hold it.
pub(crate) fn apply(
    job: &LocusJob<'_>,
    alleles: &mut [CalledAllele],
    counts: &EvidenceCounts,
) -> bool {
    let Some(spec) = job.locus.clinical.as_ref().filter(|c| c.motif_gated()) else {
        return false;
    };
    let [lo, hi] = [job.ref_ctx.win_start0, job.ref_ctx.win_end0]
        .map(|x| i64::try_from(x).unwrap_or(i64::MAX));
    let reads = locus_reads(job.reads, (lo, hi));
    let in_repeat = counts.flanking_partial + counts.anchored_irr + counts.censored_long;
    assign_motif_classes(alleles, spec, (&reads, in_repeat), &job.class_motif)
}

/// The class at least `min_reads` molecules (distinct `qname`s) of `reads` show, and whether any
/// read shows a class motif at all.
fn shown_class<'a>(
    spec: &'a ClinicalSpec,
    reads: &[NamedSeq<'_>],
    p: &ClassMotifParams,
) -> (Option<&'a str>, bool) {
    let hits: BTreeSet<(&str, &[u8])> = (reads.iter())
        .filter_map(|&(q, s)| class_in(spec, s, p.min_units).map(|c| (c, q)))
        .collect();
    let shown = (spec.classes.iter())
        .map(|c| c.id.as_str())
        .find(|&c| hits.iter().filter(|h| h.0 == c).count() >= p.min_reads);
    (shown, !hits.is_empty())
}

/// Re-assigns the class of each allele of a motif-gated locus from motif evidence (`reads` as
/// `(qname, seq)`): a class needs `min_reads` molecules showing its motif. An allele sequence
/// showing the shown class takes it; one without a class motif is the default, resolved; one
/// showing an unshown class (a one-read medoid, a branch-guided consensus) is the default,
/// unresolved. A sequence-less allele keeps a shown class, else is the default, resolved only
/// when `in_repeat` reads showed no class motif at all. A shown class no allele holds goes to
/// the longest sequence-less allele; returns `true` when there is none (shown but unplaced).
pub(crate) fn assign_motif_classes(
    alleles: &mut [CalledAllele],
    spec: &ClinicalSpec,
    (reads, in_repeat): (&[NamedSeq<'_>], u32),
    p: &ClassMotifParams,
) -> bool {
    if !spec.motif_gated() {
        return false;
    }
    let (shown, any_hit) = shown_class(spec, reads, p);
    let absent = !any_hit && in_repeat >= p.absent_min_reads;
    for a in alleles.iter_mut() {
        let own = a.alt_seq.as_ref().map(|s| class_in(spec, s, p.min_units));
        let (class, resolved) = match own {
            Some(None) => (None, true),
            Some(Some(c)) => (shown.filter(|&s| s == c), shown == Some(c)),
            None => (
                shown.filter(|&s| s == a.branch_id),
                shown == Some(a.branch_id.as_str()) || absent,
            ),
        };
        class.unwrap_or("default").clone_into(&mut a.branch_id);
        a.class_resolved = resolved;
    }
    let Some(c) = shown.filter(|&c| alleles.iter().all(|a| a.branch_id != c)) else {
        return false;
    };
    let free = alleles.iter_mut().filter(|a| a.alt_seq.is_none());
    let Some(a) = free.max_by_key(|a| a.repcn) else {
        return true;
    };
    c.clone_into(&mut a.branch_id);
    a.class_resolved = true;
    false
}

#[cfg(test)]
mod tests {
    use super::{ClassMotifParams, assign_motif_classes, has_run, locus_reads};
    use crate::clinical::{ClassClinical, ClinicalSpec, locus_fields};
    use crate::genotype::types::{CalledAllele, RawReadRecord};

    fn fame() -> ClinicalSpec {
        ClinicalSpec {
            bands: Vec::new(),
            classes: vec![ClassClinical {
                id: "pathogenic".to_owned(),
                label: Some("pathogenic".to_owned()),
                bands: Vec::new(),
                min_units: Some(27),
                motifs: vec![b"AAATG".to_vec()],
            }],
            zygosity_rule: Some("monoallelic".to_owned()),
            risk_zygosity_rule: None,
        }
    }

    fn allele(repcn: u32, branch: &str, seq: Option<Vec<u8>>, resolved: bool) -> CalledAllele {
        CalledAllele {
            repcn,
            ci_lo: repcn,
            ci_hi: repcn,
            allele_bp: 5 * repcn,
            motif_counts: vec![repcn],
            branch_id: branch.to_owned(),
            alt_seq: seq,
            class_resolved: resolved,
            purity: None,
            somatic_sd: None,
            cpg_meth: None,
            spread: None,
        }
    }

    type Called = (Option<&'static str>, Vec<Option<String>>, bool);

    /// `(STR_ZYG, STR_BAND, shown but unplaced)` after the gate over `(qname, seq)` reads.
    fn call(alleles: &mut [CalledAllele], reads: &[(&[u8], &[u8])], in_repeat: u32) -> Called {
        let p = ClassMotifParams::DEFAULT;
        let unplaced = assign_motif_classes(alleles, &fame(), (reads, in_repeat), &p);
        let (bands, zyg, _) = locus_fields(&fame(), alleles, 2);
        (zyg, bands, unplaced)
    }

    fn motif_read() -> Vec<u8> {
        [b"TTTAT".repeat(10), b"TTCAT".repeat(6)].concat()
    }

    #[test]
    fn runs_are_found_in_any_phase_on_either_strand() {
        let ins = b"GGTTTTATTCATTTCATTTCATTTCATTTCATTTTACC";
        assert!(has_run(ins, b"AAATG", 5));
        assert!(has_run(&crate::seq::revcomp_bytes(ins), b"AAATG", 5));
        assert!(!has_run(ins, b"AAATG", 6));
        assert!(!has_run(&b"TTTTA".repeat(40), b"AAATG", 5));
    }

    #[test]
    fn long_default_motif_allele_is_never_the_class() {
        let normal = Some(b"TAAAA".repeat(21));
        let mut al = [
            allele(21, "default", normal, true),
            allele(300, "pathogenic", None, false),
        ];
        let plain = b"TAAAA".repeat(30);
        let reads: [(&[u8], &[u8]); 2] = [(b"a", &plain), (b"b", &plain)];
        assert_eq!(call(&mut al, &reads, 40).0, Some("unaffected"));
        assert_eq!(al[1].branch_id, "default");
        // Few in-repeat reads: default but unresolved: `uncertain`, never `pathogenic`.
        let mut al = [
            allele(21, "default", None, false),
            allele(300, "pathogenic", None, true),
        ];
        let (zyg, bands, _) = call(&mut al, &[], 2);
        assert_eq!(zyg, Some("inconclusive"));
        assert_eq!(bands[1].as_deref(), Some("uncertain"));
        assert!(!al[1].class_resolved && al[1].branch_id == "default");
    }

    /// Review 1: the length posterior's `resolved` does not survive one motif read.
    #[test]
    fn posterior_resolution_is_dropped_without_enough_reads() {
        let m = motif_read();
        let mut al = [
            allele(13, "default", None, true),
            allele(400, "default", None, true),
        ];
        let (zyg, _, _) = call(&mut al, &[(b"a", &m)], 2);
        assert_eq!(zyg, Some("inconclusive"));
        assert!(!al[1].class_resolved);
    }

    #[test]
    fn class_motif_reads_make_the_long_allele_the_class() {
        let normal = Some(b"TTTAT".repeat(13));
        let mut al = [
            allele(13, "default", normal, true),
            allele(400, "default", None, false),
        ];
        let m = motif_read();
        assert_eq!(
            call(&mut al, &[(b"a", &m), (b"b", &m)], 40).0,
            Some("affected")
        );
        assert_eq!(al[1].branch_id, "pathogenic");
    }

    /// Review 2: two records of one molecule (mates) are one read.
    #[test]
    fn mates_count_once() {
        let m = motif_read();
        let mut al = [
            allele(13, "default", None, true),
            allele(400, "default", None, false),
        ];
        assert_ne!(
            call(&mut al, &[(b"a", &m), (b"a", &m)], 40).0,
            Some("affected")
        );
    }

    /// Review 2 and 4: duplicates and MAPQ-0 reads without a mate at the locus are no evidence.
    #[test]
    fn locus_reads_drop_duplicates_and_unanchored_mapq0() {
        let rec = |q: &[u8], flag: u16, mapq: u8, mate: i64| RawReadRecord {
            qname: q.to_vec(),
            seq: motif_read(),
            pos0: 1_100,
            end0: 1_250,
            mapq,
            flag,
            next_pos0: mate,
            ..RawReadRecord::default()
        };
        let reads = [
            rec(b"a", 0, 60, 1_400),
            rec(b"b", 0x400, 60, 1_400),
            rec(b"c", 0, 0, 900_000),
            rec(b"d", 0, 0, 1_400),
        ];
        let kept: Vec<&[u8]> = locus_reads(&reads, (1_000, 3_000))
            .iter()
            .map(|r| r.0)
            .collect();
        assert_eq!(kept, [b"a".as_slice(), b"d"]);
    }

    /// Review 3: an allele sequence showing the motif that too few reads show (a single-read
    /// medoid, a branch-guided consensus filling unread units) is no class call.
    #[test]
    fn sequence_motif_needs_read_support() {
        let mut al = [
            allele(13, "default", Some(b"TTTAT".repeat(13)), true),
            allele(60, "pathogenic", Some(motif_read()), true),
        ];
        let (zyg, _, _) = call(&mut al, &[], 40);
        assert_ne!(zyg, Some("affected"));
        assert_ne!(zyg, Some("unaffected"));
        assert!(al[1].branch_id == "default" && !al[1].class_resolved);
        let m = motif_read();
        let mut al = [allele(60, "default", Some(motif_read()), true)];
        assert_eq!(
            call(&mut al, &[(b"a", &m), (b"b", &m)], 40).0,
            Some("affected")
        );
    }

    /// Review 5: a motif no allele can hold (all sequence-resolved without it) is reported.
    #[test]
    fn shown_but_unplaced_is_flagged() {
        let normal = || Some(b"TTTAT".repeat(13));
        let mut al = [
            allele(13, "default", normal(), true),
            allele(13, "default", normal(), true),
        ];
        let m = motif_read();
        assert!(call(&mut al, &[(b"a", &m), (b"b", &m)], 40).2);
    }
}
