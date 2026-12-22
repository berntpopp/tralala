//! Which spanning reads belong to which haplotype, for the long-read mutation tests.

use crate::genotype::long_phase::{PhaseAssignment, SpanningLongObs};
use crate::num::{u64_to_f64, usize_to_f64};
use crate::repeat_mut::long_absence::LongMutParams;
use crate::repeat_mut::long_call::LongMutEvalEnv;

/// The spanning reads split by haplotype: by the sizing's two clusters, or, where it calls one
/// (haplotags alone never separate two alleles of one length there), by haplotags. Without a
/// split every read counts for haplotype 0.
pub(super) struct HapSplit {
    /// Per spanning read: haplotype 0 (`true`), 1, or neither. `None`: no split.
    sides: Option<Vec<Option<bool>>>,
    pub(super) n_h0: usize,
    pub(super) n_h1: usize,
    /// The numbers haplotypes 0 and 1 are reported under.
    pub(super) hap_nums: (u8, u8),
    pub(super) minor_reads: Option<u32>,
    /// The haplotags leave one haplotype without its share of the spanning reads (#108).
    pub(super) tag_dropout: bool,
}

impl HapSplit {
    pub(super) fn new(env: &LongMutEvalEnv<'_>) -> Self {
        let by_length = env.phase.filter(|p| env.ploidy >= 2 && p.is_heterozygous);
        if let Some(p) = by_length {
            return Self::by_length(env.spanning, p);
        }
        let mut whole = Self {
            sides: None,
            n_h0: env.spanning.len(),
            n_h1: 0,
            hap_nums: (1, 2),
            minor_reads: length_outliers(env),
            tag_dropout: false,
        };
        if env.ploidy != 2 {
            return whole;
        }
        let tags = TagCounts::new(env.spanning);
        if tags.is_dropout(&env.mut_long) {
            whole.tag_dropout = true;
            whole.minor_reads = Some(to_u32(tags.minor()));
            return whole;
        }
        if tags.usable(&env.mut_long) && tags.minor() >= env.mut_long.hap_min_reads {
            return Self::by_sides(tags.sides, (1, 2));
        }
        whole
    }

    /// Whether the reads fall into two haplotypes.
    pub(super) const fn is_split(&self) -> bool {
        self.n_h0 > 0 && self.n_h1 > 0
    }

    /// Spanning read `ord`'s haplotype: 0 (`true`), 1, or neither.
    pub(super) fn side(&self, ord: usize) -> Option<bool> {
        (self.sides.as_ref()).map_or(Some(true), |s| s.get(ord).copied().flatten())
    }

    fn by_sides(sides: Vec<Option<bool>>, hap_nums: (u8, u8)) -> Self {
        let count = |h0: bool| sides.iter().filter(|s| **s == Some(h0)).count();
        let (n_h0, n_h1) = (count(true), count(false));
        Self {
            sides: Some(sides),
            n_h0,
            n_h1,
            hap_nums,
            minor_reads: Some(to_u32(n_h0.min(n_h1))),
            tag_dropout: false,
        }
    }

    /// Alleles of two lengths: haplotype 1 is the shorter one.
    fn by_length(spanning: &[SpanningLongObs], p: &PhaseAssignment) -> Self {
        let sides: Vec<Option<bool>> = p.resp_h0.iter().map(|&r| Some(r >= 0.5)).collect();
        let mean = |h0: bool| {
            let of_side = || spanning.iter().zip(&sides).filter(|(_, s)| **s == Some(h0));
            let sum: u64 = of_side().map(|(o, _)| u64::from(o.decomp.repcn)).sum();
            u64_to_f64(sum) / usize_to_f64(of_side().count().max(1))
        };
        let (h0, h1) = if mean(true) <= mean(false) {
            (1, 2)
        } else {
            (2, 1)
        };
        Self::by_sides(sides, (h0, h1))
    }
}

/// Spanning reads by haplotag.
struct TagCounts {
    sides: Vec<Option<bool>>,
    n1: usize,
    n2: usize,
}

impl TagCounts {
    fn new(spanning: &[SpanningLongObs]) -> Self {
        let side = |o: &SpanningLongObs| match o.hp {
            Some(1) => Some(true),
            Some(2) => Some(false),
            _ => None,
        };
        let sides: Vec<Option<bool>> = spanning.iter().map(side).collect();
        let count = |h1: bool| sides.iter().filter(|s| **s == Some(h1)).count();
        let (n1, n2) = (count(true), count(false));
        Self { sides, n1, n2 }
    }

    fn minor(&self) -> usize {
        self.n1.min(self.n2)
    }

    /// Enough of the spanning reads carry a tag for the tags to speak for all of them.
    fn usable(&self, p: &LongMutParams) -> bool {
        usize_to_f64(self.n1 + self.n2) >= p.hap_min_tagged_frac * usize_to_f64(self.sides.len())
    }

    fn is_dropout(&self, p: &LongMutParams) -> bool {
        let tagged = self.n1 + self.n2;
        tagged >= p.dropout_min_tagged
            && self.usable(p)
            && usize_to_f64(self.minor()) < p.dropout_max_minor_frac * usize_to_f64(tagged)
    }
}

/// Reads of another length than the sample's one allele: a possible second allele's.
fn length_outliers(env: &LongMutEvalEnv<'_>) -> Option<u32> {
    if env.ploidy < 2 || env.spanning.is_empty() {
        return None;
    }
    let mut units: Vec<u32> = env.spanning.iter().map(|o| o.decomp.repcn).collect();
    units.sort_unstable();
    let med = units[units.len() >> 1];
    let outliers = units.iter().filter(|&&u| u.abs_diff(med) >= 5).count();
    if outliers > 0 {
        Some(to_u32(outliers))
    } else {
        (env.censored_count >= 2).then_some(0)
    }
}

fn to_u32(n: usize) -> u32 {
    u32::try_from(n).unwrap_or(u32::MAX)
}
