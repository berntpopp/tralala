//! Auto-detection of the sequencing platform, the assay and the `PCR` regime of a locus's reads.

use std::collections::BTreeMap;

use crate::catalog::LocusSpec;
use crate::genotype::calibrate::HARD_MAX_INSERT;
use crate::genotype::types::{AssayMode, GenotypeConfig, PcrMode, RawReadRecord, TechMode};
use crate::num::usize_to_f64;

pub(super) fn detect_tech_mode(reads: &[RawReadRecord], requested: TechMode) -> TechMode {
    if requested != TechMode::Auto {
        return requested;
    }
    let mut lengths: Vec<usize> = Vec::new();
    let mut quals: Vec<f64> = Vec::new();
    let mut paired_cnt = 0_usize;
    let mut has_high_rq = false;
    for r in reads {
        if r.is_secondary() || r.is_supplementary() || r.is_qc_fail() || r.seq.is_empty() {
            continue;
        }
        lengths.push(r.seq.len());
        quals.push(r.mean_qual());
        if r.is_paired() {
            paired_cnt += 1;
        }
        if r.rq.is_some_and(|rq| rq >= 0.98) {
            has_high_rq = true;
        }
    }
    if lengths.is_empty() {
        return TechMode::ShortRead;
    }
    lengths.sort_unstable();
    let med_len = lengths[lengths.len() >> 1];
    if med_len <= 350 || paired_cnt * 2 >= lengths.len() {
        return TechMode::ShortRead;
    }
    quals.sort_by(f64::total_cmp);
    let med_q = quals[quals.len() >> 1];
    if has_high_rq || med_q >= 25.0 {
        TechMode::HiFi
    } else if med_q >= 12.0 {
        TechMode::Ont
    } else {
        TechMode::Clr
    }
}

/// The median coordinate of the two neighbouring 10 bp bins with the most `coords`.
fn best_cluster_center(coords: &[i64]) -> i64 {
    let mut bins: BTreeMap<i64, usize> = BTreeMap::new();
    for &c in coords {
        *bins.entry(c.div_euclid(10)).or_insert(0) += 1;
    }
    let best_bin = bins
        .iter()
        .max_by_key(|&(b, cnt)| {
            let neighbor = bins.get(&(*b + 1)).copied().unwrap_or(0);
            (*cnt + neighbor, -*b)
        })
        .map_or(0, |(&b, _)| b);
    // Not the bins' own centre: that is up to 14 bp from the reads of the second one.
    let mut near: Vec<i64> = (coords.iter().copied())
        .filter(|c| (best_bin..=best_bin + 1).contains(&c.div_euclid(10)))
        .collect();
    near.sort_unstable();
    near.get(near.len() >> 1).copied().unwrap_or(0)
}

/// The template ends `r` shows (reference start, end): of a forward/reverse pair the forward mate
/// its start and the reverse mate its end, any other read both of its own. Of a two-primer
/// amplicon each mate alone shows one primer, so half the reads missed the modal ends (#38).
/// `TLEN` says only whether the pair is one template: some aligners write the molecule's length
/// there, not the reference span. A mate placed farther than an insert reaches (a mismapped one)
/// says nothing about the template.
fn template_ends(r: &RawReadRecord) -> (Option<i64>, Option<i64>) {
    let reach = i32::try_from(HARD_MAX_INSERT).unwrap_or(i32::MAX);
    let paired = r.is_paired()
        && r.is_reverse() != r.is_mate_reverse()
        && (1..=reach.unsigned_abs()).contains(&r.tlen.unsigned_abs());
    (
        (!paired || !r.is_reverse()).then_some(r.pos0),
        (!paired || r.is_reverse()).then_some(r.end0),
    )
}

/// Whether `reads`' anchored templates' start/end coordinates cluster like an `Amplicon` or `Cas9`
/// target (`>= 8` anchored templates, `>= 60%` within `12 bp` of modal ends, `<= 5%` outside by
/// `> 25 bp`).
#[must_use]
pub fn is_targeted_long_assay(
    reads: &[RawReadRecord],
    locus: &LocusSpec,
    min_anchor_bp: usize,
) -> bool {
    fixed_ends(reads, locus, min_anchor_bp) == Some(true)
}

/// [`is_targeted_long_assay`], `None` with too few anchored templates to tell.
pub(super) fn fixed_ends(
    reads: &[RawReadRecord],
    locus: &LocusSpec,
    min_anchor_bp: usize,
) -> Option<bool> {
    // Amplicon ends are primers in the flanks; reads parked on the repeat tract without an
    // anchor of flank (pure in-repeat reads of another locus) all start alike but prove nothing.
    let anchor = i64::try_from(min_anchor_bp).unwrap_or(i64::MAX);
    let lo = i64::try_from(locus.start0)
        .unwrap_or(i64::MAX)
        .saturating_sub(anchor);
    let hi = i64::try_from(locus.end)
        .unwrap_or(i64::MAX)
        .saturating_add(anchor);
    let mut anchored = Vec::new();
    let placed = |r: &&RawReadRecord| {
        !r.is_unmapped() && !r.is_secondary() && !r.is_supplementary() && r.pos0 >= 0
    };
    for (start, end) in reads.iter().filter(placed).map(template_ends) {
        if start.is_some_and(|s| s <= lo) || end.is_some_and(|e| e >= hi) {
            anchored.push((start, end));
        }
    }
    let starts: Vec<i64> = anchored.iter().filter_map(|a| a.0).collect();
    let ends: Vec<i64> = anchored.iter().filter_map(|a| a.1).collect();
    // Mates of one template show one end each.
    if starts.len().max(ends.len()) < 8 {
        return None;
    }
    let s_center = best_cluster_center(&starts);
    let e_center = best_cluster_center(&ends);
    if e_center <= s_center || e_center - s_center > 20_000 {
        return Some(false);
    }
    let mut clustered = 0_usize;
    let mut outside = 0_usize;
    for (s, e) in &anchored {
        let at = |x: &Option<i64>, center: i64| x.is_some_and(|x| (x - center).abs() <= 12);
        if at(s, s_center) || at(e, e_center) {
            clustered += 1;
        }
        if s.is_some_and(|s| s < s_center - 25) || e.is_some_and(|e| e > e_center + 25) {
            outside += 1;
        }
    }
    let n = usize_to_f64(anchored.len());
    Some(usize_to_f64(clustered) / n >= 0.60 && usize_to_f64(outside) / n <= 0.05)
}

pub(super) fn detect_assay_mode(
    reads: &[RawReadRecord],
    locus: &LocusSpec,
    tech: TechMode,
    cfg: &GenotypeConfig,
) -> AssayMode {
    if cfg.assay != AssayMode::Auto {
        return cfg.assay;
    }
    if is_targeted_long_assay(reads, locus, cfg.short_model.min_anchor_bp) {
        let has_meth = reads.iter().any(|r| r.cpg_meth.is_some());
        if tech.is_long_read() && (cfg.pcr == PcrMode::PcrFree || has_meth) {
            AssayMode::Cas9
        } else {
            AssayMode::Amplicon
        }
    } else {
        AssayMode::Wgs
    }
}

pub(super) fn detect_pcr_mode(
    reads: &[RawReadRecord],
    assay: AssayMode,
    cfg: &GenotypeConfig,
) -> PcrMode {
    let requested = cfg.pcr;
    if requested != PcrMode::Auto {
        return requested;
    }
    match assay {
        AssayMode::Amplicon | AssayMode::Capture => PcrMode::Pcr,
        AssayMode::Cas9 => PcrMode::PcrFree,
        AssayMode::Wgs | AssayMode::Auto => {
            let primary: Vec<&RawReadRecord> = reads
                .iter()
                .filter(|r| !r.is_secondary() && !r.is_supplementary() && !r.is_qc_fail())
                .collect();
            let dup = primary.iter().filter(|r| r.is_duplicate()).count();
            if !primary.is_empty()
                && usize_to_f64(dup) / usize_to_f64(primary.len())
                    > cfg.short_model.pcr_dup_fraction_min
            {
                PcrMode::Pcr
            } else {
                PcrMode::PcrFree
            }
        }
    }
}

#[cfg(test)]
#[path = "assay_detect_tests.rs"]
mod tests;
