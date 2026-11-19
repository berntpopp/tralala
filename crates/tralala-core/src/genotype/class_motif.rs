//! Motif-gated allele classes (`"class_motif"` JSON section, ws-15).
//!
//! A pack without length bands whose class is defined by a motif the default lacks (FAME
//! `TTTCA` insertions in a `TTTTA` repeat) is called from reads showing that motif, never from
//! length: the short-read branch posterior put pure 300-unit `TAAAA` alleles on the FAME1
//! pathogenic branch (its one-unit-length geometry fits partials better than the default's
//! mixed `TAAAA`/`TAA` one), and left FAME3/FAME8 carriers on the default branch.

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

/// Whether `r` (or, for an in-repeat read, its mate) is placed in the locus window; unplaced
/// pairs (FASTQ baiting) count too. Sink-tract pairs placed elsewhere do not.
fn at_locus(r: &RawReadRecord, (lo, hi): (i64, i64)) -> bool {
    let inside = |p: i64| p >= lo && p < hi;
    (r.pos0 < 0 && r.next_pos0 < 0)
        || (r.pos0 >= 0 && r.end0 > lo && r.pos0 < hi)
        || inside(r.next_pos0)
}

/// [`assign_motif_classes`] on `job`'s locus reads and in-repeat read counts.
pub(crate) fn apply(job: &LocusJob<'_>, alleles: &mut [CalledAllele], counts: &EvidenceCounts) {
    let Some(spec) = job.locus.clinical.as_ref().filter(|c| c.motif_gated()) else {
        return;
    };
    let win = [job.ref_ctx.win_start0, job.ref_ctx.win_end0]
        .map(|x| i64::try_from(x).unwrap_or(i64::MAX));
    let reads: Vec<&[u8]> = (job.reads.iter())
        .filter(|r| at_locus(r, (win[0], win[1])))
        .map(|r| r.seq.as_slice())
        .collect();
    let in_repeat = counts.flanking_partial + counts.anchored_irr + counts.censored_long;
    assign_motif_classes(alleles, spec, (&reads, in_repeat), &job.class_motif);
}

/// Re-assigns the class of each allele of a motif-gated locus from motif evidence: an allele
/// with sequence takes the class its own sequence shows (else default); a sequence-less one
/// keeps a class `min_reads` of `reads` show, else becomes default (resolved once
/// `in_repeat` reads saw none). A shown class no allele holds goes to the longest
/// sequence-less allele.
pub(crate) fn assign_motif_classes(
    alleles: &mut [CalledAllele],
    spec: &ClinicalSpec,
    (reads, in_repeat): (&[&[u8]], u32),
    p: &ClassMotifParams,
) {
    if !spec.motif_gated() {
        return;
    }
    let hits: Vec<&str> = (reads.iter())
        .filter_map(|r| class_in(spec, r, p.min_units))
        .collect();
    let shown =
        (spec.classes.iter()).find(|c| hits.iter().filter(|&&h| h == c.id).count() >= p.min_reads);
    let absent = hits.is_empty() && in_repeat >= p.absent_min_reads;
    for a in alleles.iter_mut() {
        if let Some(seq) = &a.alt_seq {
            a.branch_id = class_in(spec, seq, p.min_units)
                .unwrap_or("default")
                .to_owned();
            a.class_resolved = true;
        } else if shown.is_some_and(|c| c.id == a.branch_id) {
            a.class_resolved = true;
        } else {
            "default".clone_into(&mut a.branch_id);
            a.class_resolved |= absent;
        }
    }
    let Some(c) = shown.filter(|c| alleles.iter().all(|a| a.branch_id != c.id)) else {
        return;
    };
    if let Some(a) = (alleles.iter_mut().filter(|a| a.alt_seq.is_none())).max_by_key(|a| a.repcn) {
        a.branch_id.clone_from(&c.id);
        a.class_resolved = true;
    }
}

#[cfg(test)]
mod tests {
    use super::{ClassMotifParams, assign_motif_classes, has_run};
    use crate::clinical::{ClassClinical, ClinicalSpec, locus_fields};
    use crate::genotype::types::CalledAllele;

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

    fn zyg(alleles: &mut [CalledAllele], reads: &[&[u8]], in_repeat: u32) -> Option<&'static str> {
        let p = ClassMotifParams::DEFAULT;
        assign_motif_classes(alleles, &fame(), (reads, in_repeat), &p);
        locus_fields(&fame(), alleles, 2).1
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
        assert_eq!(zyg(&mut al, &[&plain, &plain], 40), Some("unaffected"));
        assert_eq!(al[1].branch_id, "default");
        // Few in-repeat reads: still default, but unresolved, so never `affected`.
        let mut al = [
            allele(21, "default", None, false),
            allele(300, "pathogenic", None, false),
        ];
        assert_ne!(zyg(&mut al, &[], 2), Some("affected"));
        assert_eq!(al[1].branch_id, "default");
    }

    #[test]
    fn class_motif_reads_make_the_long_allele_the_class() {
        let normal = Some(b"TTTAT".repeat(13));
        let mut al = [
            allele(13, "default", normal, true),
            allele(400, "default", None, false),
        ];
        let motif = [b"TTTAT".repeat(10), b"TTCAT".repeat(6)].concat();
        assert_eq!(zyg(&mut al, &[&motif, &motif], 40), Some("affected"));
        assert_eq!(al[1].branch_id, "pathogenic");
        // One read is not enough.
        let mut al = [
            allele(13, "default", None, true),
            allele(400, "default", None, false),
        ];
        assert_ne!(zyg(&mut al, &[&motif], 40), Some("affected"));
    }
}
