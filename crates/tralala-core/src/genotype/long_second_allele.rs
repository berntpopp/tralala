//! Whether a one-allele long-read call could have missed its second allele
//! (`"long_second_allele"` JSON section).
//!
//! The support floor and the length tests of a small read minority ([`super::support`]) and the
//! 20 % rule of censored reads keep stutter, chimeras and fold-backs from founding an allele. The
//! reads they discard are not always artefacts: an even het shows two or fewer reads of one
//! allele in 5 % of 10-read loci. Such a call stays as it is, but it says so
//! ([`SECOND_ALLELE_FLAG`]), and its status is `inconclusive` when that allele would change it.
//! Two more one-allele calls say what they rest on: a status that needs both copies, from too few
//! reads to have seen both or from one haplotype's only ([`SECOND_COPY_FLAG`]), and a haplotagged locus whose reads are
//! (almost) all of one haplotype ([`MISSING_HAPLOTYPE_FLAG`]).

use serde::{Deserialize, Serialize};

use super::{
    CensoredLongObs, call_spanning_cluster, long_scratch, past_call, rescue_censored_allele,
};
use crate::genotype::calibrate::SampleProfile;
use crate::genotype::long_phase::{PhaseAssignment, SpanningLongObs, tech_unit_sd};
use crate::genotype::params::ShortModelParams;
use crate::genotype::types::{AssayMode, CalledAllele, LocusCall, LocusJob, TechMode};
use crate::num::{exact_binomial_tail_ln, u32_to_f64, usize_to_f64};
use crate::repeat_mut::RepeatMutReport;

/// `STR_FLAGS` value of a one-allele call that leaves out reads of a possible second allele.
pub(crate) const SECOND_ALLELE_FLAG: &str = "SECOND_ALLELE_SUSPECT";
/// `STR_FLAGS` value of a status that needs both copies from reads that may show only one.
pub(crate) const SECOND_COPY_FLAG: &str = "SECOND_COPY_UNSEEN";
/// `STR_FLAGS` value of a one-allele call whose haplotagged reads are almost all one haplotype.
pub(crate) const MISSING_HAPLOTYPE_FLAG: &str = "HAPLOTYPE_MISSING";

/// `STR_FLAGS` value of a one-allele call beside many reads across the locus without its repeat.
pub(crate) const UNREAD_FLAG: &str = "READS_WITHOUT_REPEAT";

/// `VCF` header lines of the four flags, each written when a call carries it.
const FLAG_META: [(&str, &str); 4] = [
    (
        SECOND_ALLELE_FLAG,
        "##tralala_str_flag=<ID=SECOND_ALLELE_SUSPECT,Description=\"Long reads: one allele is called, but as many reads as an undersampled heterozygote could give (long_second_allele.min_het_p) span a clearly different length or end inside a clearly longer repeat; when that allele would change STR_ZYG, STR_ZYG is inconclusive and FILTER is LowSupport\">",
    ),
    (
        SECOND_COPY_FLAG,
        "##tralala_str_flag=<ID=SECOND_COPY_UNSEEN,Description=\"Long reads: the clinical status needs both copies, and all reads could come from one of them (chance above long_second_allele.max_one_copy_p, no haplotags or flank SNVs showing both) or are haplotagged to one haplotype: STR_ZYG inconclusive\">",
    ),
    (
        MISSING_HAPLOTYPE_FLAG,
        "##tralala_str_flag=<ID=HAPLOTYPE_MISSING,Description=\"Long reads: one allele is called and the haplotagged (HP) reads are almost all of one haplotype, less often than chance (long_second_allele.missing_hap_max_p) for two sampled copies: possible allele dropout or a deletion\">",
    ),
    (
        UNREAD_FLAG,
        "##tralala_str_flag=<ID=READS_WITHOUT_REPEAT,Description=\"Long reads: one allele is called, but at least long_second_allele.max_unread_share of the uniquely placed reads across the locus show no readable repeat (deleted with its flank edges, or replaced or interrupted by other sequence), so an allele may be left out: GQ capped under the PASS floor, a STR_ZYG that needs both copies inconclusive\">",
    ),
];

/// The [`FLAG_META`] lines of the flags `calls` carry.
pub(crate) fn header_lines(calls: &[LocusCall]) -> impl Iterator<Item = String> + '_ {
    let used = |flag: &str| (calls.iter()).any(|c| c.str_flags.iter().any(|f| f == flag));
    (FLAG_META.iter())
        .filter(move |(flag, _)| used(flag))
        .map(|(_, line)| (*line).to_owned())
}

/// The `"long_second_allele"` JSON section.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct LongSecondAlleleParams {
    /// `false` turns the three flags and the haplotag split off (`true`).
    pub enabled: bool,
    /// A left-out read is of another allele only when this many read-noise sds (the technology's
    /// at that length and the other reads' own spread; at least `long_small_allele_min_sep_units`
    /// units) separate it from the other reads (`4.0`: +5 units at 17, +30 at 300 ONT units).
    pub min_sep_sds: f64,
    /// Reads left out are a possible allele while a real one would give that few with at least
    /// this probability (`0.01`): one read of up to 10, two of up to 38, five of 60, 80 of 500.
    pub min_het_p: f64,
    /// Share of the reads a second allele is expected to give when one read shows it (`0.5`, an
    /// even het): a lone read may be a chimera, so it counts at low depth only. Also for two or
    /// more reads two to a few units away, a length sampled like the other's.
    pub one_read_share: f64,
    /// ... and when two or more do (`0.2`: expansions are under-sampled, by `PCR`, by read length
    /// and in mapping, and two reads do not agree on a chimera by chance).
    pub few_reads_share: f64,
    /// A status needing both copies stands when `n` one-allele reads all come from one copy with
    /// at most this chance, `0.5^n` (`0.01`: 7 reads), or when haplotags or a flank `SNV` show
    /// both copies on `long_min_allele_reads` reads each; not when the tags show only one.
    pub max_one_copy_p: f64,
    /// Chance, for two evenly sampled copies, of at most the minor haplotype's tagged reads under
    /// which that haplotype is missing (`0.001`: none of 10, one of 14, two of 20) ...
    pub missing_hap_max_p: f64,
    /// ... with at most this share of the tagged reads (`0.1`: an uneven split is no dropout) ...
    pub missing_hap_max_share: f64,
    /// ... and at least this share of the locus's reads tagged (`0.8`: untagged reads may be the
    /// other haplotype's, or the locus lies in a run of homozygosity).
    pub missing_hap_min_tagged: f64,
    /// Share of the reads across the locus that may show no readable repeat beside a one-allele
    /// call (`0.2`; one read always may): from there on they may be the other allele's.
    pub max_unread_share: f64,
    /// Flank such a read must be aligned over on both sides to count (`100` bp).
    pub min_crossing_flank_bp: u64,
    /// Units from the other reads' median at which two or more reads the phaser splits off are
    /// no one-unit stutter (`2`).
    pub near_sep_units: u32,
}

impl LongSecondAlleleParams {
    /// The defaults.
    pub const DEFAULT: Self = Self {
        enabled: true,
        min_sep_sds: 4.0,
        min_het_p: 0.01,
        one_read_share: 0.5,
        few_reads_share: 0.2,
        max_one_copy_p: 0.01,
        missing_hap_max_p: 0.001,
        missing_hap_max_share: 0.1,
        missing_hap_min_tagged: 0.8,
        max_unread_share: 0.2,
        min_crossing_flank_bp: 100,
        near_sep_units: 2,
    };

    /// Validation rules.
    #[must_use]
    pub(crate) fn rules(&self) -> [(&'static str, bool); 4] {
        let share = |x: f64| x > 0.0 && x <= 0.5;
        let prob = |x: f64| (0.0..=1.0).contains(&x);
        [
            (
                "long_second_allele.min_sep_sds >= 0",
                self.min_sep_sds >= 0.0,
            ),
            (
                "long_second_allele.min_het_p, max_one_copy_p, missing_hap_max_p in [0, 1]",
                [self.min_het_p, self.max_one_copy_p, self.missing_hap_max_p].map(prob)
                    == [true; 3],
            ),
            (
                "long_second_allele.one_read_share, few_reads_share in (0, 0.5]",
                share(self.one_read_share) && share(self.few_reads_share),
            ),
            (
                "long_second_allele.missing_hap_max_share, missing_hap_min_tagged, max_unread_share in [0, 1]",
                [
                    self.missing_hap_max_share,
                    self.missing_hap_min_tagged,
                    self.max_unread_share,
                ]
                .map(prob)
                    == [true; 3],
            ),
        ]
    }

    /// Whether a real second allele could have given only `k` of `n` reads.
    pub(super) fn plausible_allele(&self, k: usize, n: usize, ploidy: usize) -> bool {
        // One copy has no second allele: a lone read is an artefact, more may be a mosaic.
        if ploidy < 2 && k < 2 {
            return false;
        }
        let share = if k == 1 {
            self.one_read_share
        } else {
            self.few_reads_share
        };
        k > 0 && at_most_p(k, n, share) >= self.min_het_p
    }

    /// Units (at least `floor`) that separate another allele's reads from `rest` (non-empty,
    /// ascending).
    fn separation(&self, rest: &[u32], tech: TechMode, floor: u32) -> f64 {
        let mid = u32_to_f64(rest[rest.len() >> 1]);
        let sd = tech_unit_sd(mid, tech).hypot(sample_sd(rest));
        (self.min_sep_sds * sd).max(u32_to_f64(floor))
    }
}

impl Default for LongSecondAlleleParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

/// `P(X <= k)` for `X ~ Binomial(n, share)`.
fn at_most_p(k: usize, n: usize, share: f64) -> f64 {
    // The mirrored upper tail: at least `n - k` of `n` at `1 - share`.
    let (Ok(n), Ok(others)) = (u64::try_from(n), u64::try_from(n.saturating_sub(k))) else {
        return 0.0;
    };
    exact_binomial_tail_ln(others, n, 1.0 - share).map_or(0.0, f64::exp)
}

/// Sample standard deviation of `units` (`0` below two).
fn sample_sd(units: &[u32]) -> f64 {
    let n = usize_to_f64(units.len());
    let mean = units.iter().map(|&u| u32_to_f64(u)).sum::<f64>() / n.max(1.0);
    let ss: f64 = units.iter().map(|&u| (u32_to_f64(u) - mean).powi(2)).sum();
    (ss / (n - 1.0).max(1.0)).sqrt()
}

/// The spanning reads of one end of the lengths, and all others.
struct GapSplit<'a> {
    minor: Vec<&'a SpanningLongObs>,
    rest: Vec<&'a SpanningLongObs>,
}

/// The largest minority of `spanning` at the `longer` (else the shorter) end of the lengths that
/// a clear gap ([`LongSecondAlleleParams::separation`]) parts from all other reads.
fn gap_split<'a>(
    spanning: &'a [SpanningLongObs],
    longer: bool,
    (tech, p): (TechMode, &ShortModelParams),
) -> Option<GapSplit<'a>> {
    let mut by_units: Vec<&SpanningLongObs> = spanning.iter().collect();
    by_units.sort_by_key(|o| o.decomp.repcn);
    let units: Vec<u32> = by_units.iter().map(|o| o.decomp.repcn).collect();
    let (n, floor) = (units.len(), p.long_small_allele_min_sep_units);
    let cut = (1..=n >> 1).rev().find_map(|k| {
        let cut = if longer { n - k } else { k };
        let gap = units[cut] - units[cut - 1];
        let rest = if longer { &units[..cut] } else { &units[cut..] };
        let clear = gap >= floor.max(1)
            && u32_to_f64(gap) >= p.long_second_allele.separation(rest, tech, floor);
        clear.then_some(cut)
    })?;
    let long = by_units.split_off(cut);
    let (minor, rest) = if longer {
        (long, by_units)
    } else {
        (by_units, long)
    };
    Some(GapSplit { minor, rest })
}

/// The haplotype (`1` or `2`) every read of `minor` is tagged with, when no read of `rest` is and
/// most of `rest` carry the other tag.
fn own_haplotype(minor: &[Option<u8>], rest: &[Option<u8>]) -> Option<u8> {
    let hap = (*minor.first()?).filter(|h| matches!(h, 1 | 2))?;
    let other = Some(3 - hap);
    let clean = minor.iter().all(|&h| h == Some(hap)) && !rest.contains(&Some(hap));
    let tagged = rest.iter().filter(|&&h| h == other).count();
    (clean && 2 * tagged > rest.len()).then_some(hap)
}

fn tags(reads: &[&SpanningLongObs]) -> Vec<Option<u8>> {
    reads.iter().map(|o| o.hp).collect()
}

type ReadCluster<'a> = Vec<&'a SpanningLongObs>;

/// Two alleles of a phase split refused for its few-read minority, when the haplotags show both:
/// the minority (at least `long_min_allele_reads` reads) holds every read of one haplotype and
/// the others none, a clear gap apart. Its length is then one haplotype's, not stutter or a
/// chimera of the other; under the support floor the call is still flagged as low support. Not on
/// amplicons, whose duplicate chimeras share their tags.
pub(super) fn haplotagged_split<'a>(
    spanning: &'a [SpanningLongObs],
    (tech, assay): (TechMode, AssayMode),
    p: &ShortModelParams,
) -> Option<(ReadCluster<'a>, ReadCluster<'a>)> {
    if !p.long_second_allele.enabled || matches!(assay, AssayMode::Amplicon) {
        return None;
    }
    let shown = |s: &GapSplit<'_>| {
        u32::try_from(s.minor.len()).is_ok_and(|n| n >= p.long_min_allele_reads)
            && own_haplotype(&tags(&s.minor), &tags(&s.rest)).is_some()
    };
    [true, false]
        .into_iter()
        .filter_map(|longer| gap_split(spanning, longer, (tech, p)))
        .find(shown)
        .map(|s| (s.rest, s.minor))
}

/// Reads of a possible second allele next to a one-allele call.
struct Suspect<'a> {
    spanning: Vec<&'a SpanningLongObs>,
    censored: Vec<&'a CensoredLongObs>,
}

/// The reads the one-allele call `called` leaves out at the `longer` (else the shorter) end of the
/// lengths and a second allele could have given: a spanning minority past a clear gap, at the
/// longer end with the censored reads past both the call and such a gap.
fn left_out<'a>(
    (called, ploidy, longer): (&CalledAllele, usize, bool),
    (spanning, censored): (&'a [SpanningLongObs], &'a [CensoredLongObs]),
    profile: &SampleProfile,
) -> Option<Suspect<'a>> {
    let (tech, p) = (profile.tech, &profile.short_model);
    let q = &p.long_second_allele;
    let (minor, rest) = gap_split(spanning, longer, (tech, p)).map_or_else(
        || (Vec::new(), spanning.iter().collect()),
        |s| (s.minor, s.rest),
    );
    let mut units: Vec<u32> = rest.iter().map(|o| o.decomp.repcn).collect();
    units.sort_unstable();
    let edge = u32_to_f64(*units.last()?) + q.separation(&units, tech, 0);
    let past = |c: &&CensoredLongObs| {
        longer && past_call(c.min_units, called) && u32_to_f64(c.min_units) >= edge
    };
    let past: Vec<&CensoredLongObs> = censored.iter().filter(past).collect();
    let k = minor.len() + past.len();
    let hp: Vec<Option<u8>> = (tags(&minor).into_iter())
        .chain(past.iter().map(|c| c.hp))
        .collect();
    let one_haplotype = ploidy >= 2
        && !matches!(profile.assay, AssayMode::Amplicon)
        && own_haplotype(&hp, &tags(&rest)).is_some();
    (one_haplotype || q.plausible_allele(k, k + rest.len(), ploidy)).then_some(Suspect {
        spanning: minor,
        censored: past,
    })
}

/// The minority of a heterozygous phase split that [`super::support`] refused, when an even het
/// (`one_read_share`: lengths this close are sampled alike) could have given that few reads: two
/// or more, all to one side of the others' median and at least `near_sep_units` from it. The
/// phaser tells two alleles from noise by likelihood, so they need no gap as wide as
/// [`gap_split`]'s (HTT 35/39 with 10 + 2 reads).
fn refused_split<'a>(
    spanning: &'a [SpanningLongObs],
    phase: Option<&PhaseAssignment>,
    p: &ShortModelParams,
) -> Option<Suspect<'a>> {
    let phase = phase.filter(|x| x.is_heterozygous)?;
    let (mut minor, mut major): (Vec<_>, Vec<_>) =
        (spanning.iter().zip(&phase.resp_h0)).partition(|&(_, &r0)| r0 >= 0.5);
    if minor.len() > major.len() {
        std::mem::swap(&mut minor, &mut major);
    }
    let units = |c: &[(&SpanningLongObs, &f64)]| {
        let mut u: Vec<u32> = c.iter().map(|(o, _)| o.decomp.repcn).collect();
        u.sort_unstable();
        u
    };
    let (few, rest) = (units(&minor), units(&major));
    let mid = *rest.get(rest.len() >> 1)?;
    let sep = p.long_second_allele.near_sep_units;
    let apart = few.iter().all(|&u| u >= mid + sep) || few.iter().all(|&u| u + sep <= mid);
    let q = &p.long_second_allele;
    let p_even = at_most_p(few.len(), spanning.len(), q.one_read_share);
    (q.enabled && few.len() >= 2 && apart && p_even >= q.min_het_p).then(|| Suspect {
        spanning: minor.into_iter().map(|(o, _)| o).collect(),
        censored: Vec::new(),
    })
}

/// Calls the allele formed by `suspect`'s left-out spanning or censored reads.
fn suspect_allele(
    suspect: &Suspect<'_>,
    job: &LocusJob<'_>,
    profile: &SampleProfile,
) -> CalledAllele {
    if suspect.spanning.is_empty() {
        let tails: Vec<CensoredLongObs> = suspect.censored.iter().map(|&c| c.clone()).collect();
        rescue_censored_allele(&tails, job.locus, profile, job.ploidy)
    } else {
        let mut scratch = long_scratch(profile, job);
        call_spanning_cluster(&suspect.spanning, job.locus, profile, &mut scratch)
    }
}

/// `STR_ZYG` were the left-out reads' allele the call's last (a haploid call's only) one.
fn status_with(
    call: &LocusCall,
    suspect: &Suspect<'_>,
    job: &LocusJob<'_>,
    profile: &SampleProfile,
) -> Option<String> {
    let other = suspect_allele(suspect, job, profile);
    let mut alleles = call.alleles.clone();
    alleles.pop();
    alleles.push(other);
    let none = RepeatMutReport::default();
    job.finish_call(alleles, (0, false), none, call.read_counts)
        .str_zyg
}

/// Read fraction of a mosaic component rounded to four decimal places.
pub(super) fn mosaic_share(k: usize, total: usize) -> f64 {
    ((usize_to_f64(k) / usize_to_f64(total.max(1))) * 1e4).round() / 1e4
}

/// Records a haploid mosaic minority on `call` (`MOSAIC_REPCN`/`MOSAIC_FRAC`, `MOSAIC_<BAND>`),
/// preserving `affected` on confirmed expansions and demoting `unaffected` (or non-`affected`
/// with `MOSAIC_PATHOGENIC`) to `inconclusive`.
pub(super) fn push_haploid_mosaic(
    call: &mut LocusCall,
    minor: &CalledAllele,
    frac: f64,
    locus: &crate::catalog::LocusSpec,
) {
    call.mosaic_repcn.push(minor.repcn);
    call.mosaic_frac.push(frac);
    let Some(spec) = locus.clinical.as_ref() else {
        return;
    };
    let Some((flag, risky)) = crate::clinical::mosaic_flag(spec, &minor.branch_id, minor.repcn)
    else {
        return;
    };
    let pathogenic = flag == "MOSAIC_PATHOGENIC";
    if !call.str_flags.contains(&flag) {
        call.str_flags.push(flag);
    }
    let zyg = call.str_zyg.as_deref();
    if (risky && zyg == Some("unaffected")) || (pathogenic && zyg.is_some_and(|z| z != "affected"))
    {
        call.str_zyg = Some("inconclusive".to_owned());
    }
}

/// [`SECOND_ALLELE_FLAG`] on a call that leaves out reads a second allele could have given. On a
/// haploid locus (`ploidy == 1`), a supported minority is recorded as a mosaic component instead
/// of clobbering a confirmed `affected` status. When a diploid/triploid second allele would change
/// `STR_ZYG`, the status is `inconclusive` and the call `LowSupport` at `single_read_allele_gq`,
/// as a call that does take in so thin an allele (`SINGLE_READ_ALLELE`).
fn flag_left_out(
    call: &mut LocusCall,
    job: &LocusJob<'_>,
    (spanning, censored, phase): (
        &[SpanningLongObs],
        &[CensoredLongObs],
        Option<&PhaseAssignment>,
    ),
    profile: &SampleProfile,
) {
    let reads = (spanning, censored);
    let Some(called) = call.alleles.first().filter(|a| super::single::spanned(a)) else {
        return;
    };
    let mut suspects: Vec<Suspect<'_>> = [true, false]
        .into_iter()
        .filter_map(|longer| left_out((called, job.ploidy, longer), reads, profile))
        .collect();
    suspects.extend(refused_split(spanning, phase, &profile.short_model));
    if suspects.is_empty() {
        return;
    }
    if job.ploidy == 1 {
        let total = reads.0.len() + reads.1.len();
        for s in &suspects {
            let other = suspect_allele(s, job, profile);
            let k = s.spanning.len() + s.censored.len();
            push_haploid_mosaic(call, &other, mosaic_share(k, total), job.locus);
        }
        return;
    }
    call.str_flags.push(SECOND_ALLELE_FLAG.to_owned());
    let same = |s: &Suspect<'_>| status_with(call, s, job, profile) == call.str_zyg;
    if call.str_zyg.is_none() || suspects.iter().all(same) {
        return;
    }
    call.low_support = true;
    call.gq = call.gq.min(profile.short_model.single_read_allele_gq);
    call.str_zyg = Some("inconclusive".to_owned());
}

/// Whether the haplotags `hp` show one haplotype only: most reads are tagged, all to the same one,
/// or almost all of many ([`haplotype_missing`]).
fn one_haplotype_read(hp: &[Option<u8>], q: &LongSecondAlleleParams) -> bool {
    let of = |h: u8| hp.iter().filter(|&&x| x == Some(h)).count();
    let tagged = usize_to_f64(of(1) + of(2));
    let mostly = tagged > 0.0 && tagged >= q.missing_hap_min_tagged * usize_to_f64(hp.len());
    (mostly && of(1).min(of(2)) == 0) || haplotype_missing(hp, q)
}

/// Whether a heterozygous flank `SNV` shows two haplotypes, each on at least `min_reads` reads.
fn snvs_show_both(spanning: &[SpanningLongObs], min_reads: usize) -> bool {
    let sites = spanning.first().map_or(0, |o| o.snv_calls.len());
    (0..sites).any(|i| {
        let calls = || spanning.iter().filter_map(|o| *o.snv_calls.get(i)?);
        [0, 1].map(|b| calls().filter(|&c| c == b).count() >= min_reads) == [true; 2]
    })
}

/// [`SECOND_COPY_FLAG`] on a homozygous call whose status needs both copies (`unaffected`, or a
/// biallelic rule) when all reads may come from one: `inconclusive`. So few reads may, unless haplotags or flank
/// `SNV`s show both copies; any number does when they are tagged to one haplotype.
fn flag_second_copy(
    call: &mut LocusCall,
    job: &LocusJob<'_>,
    (hp, spanning, unread): (&[Option<u8>], &[SpanningLongObs], bool),
    p: &ShortModelParams,
) {
    let Some(spec) = job.locus.clinical.as_ref().filter(|_| job.ploidy >= 2) else {
        return;
    };
    let mut one_copy = vec![None; job.ploidy];
    one_copy[0] = call.str_band.first().cloned().flatten();
    let rules = (
        spec.zygosity_rule.as_deref(),
        spec.risk_zygosity_rule.as_deref(),
    );
    let needs_both =
        crate::clinical::zygosity(rules, &one_copy, job.ploidy) != call.str_zyg.as_deref();
    let of = |h: u8| hp.iter().filter(|&&x| x == Some(h)).count();
    let min_reads = usize::try_from(p.long_min_allele_reads).unwrap_or(usize::MAX);
    let both_seen = of(1).min(of(2)) >= min_reads || snvs_show_both(spanning, min_reads);
    let q = &p.long_second_allele;
    let too_few = !both_seen && 0.5_f64.powf(usize_to_f64(hp.len())) > q.max_one_copy_p;
    if needs_both && (unread || too_few || one_haplotype_read(hp, q)) {
        call.str_flags.push(SECOND_COPY_FLAG.to_owned());
        call.str_zyg = Some("inconclusive".to_owned());
    }
}

/// Whether the locus's reads are haplotagged, and almost all to one haplotype.
fn haplotype_missing(hp: &[Option<u8>], q: &LongSecondAlleleParams) -> bool {
    let of = |h: u8| hp.iter().filter(|&&x| x == Some(h)).count();
    let (tagged, minor) = (of(1) + of(2), of(1).min(of(2)));
    let share = |k: usize, n: usize| usize_to_f64(k) / usize_to_f64(n.max(1));
    tagged > 0
        && share(tagged, hp.len()) >= q.missing_hap_min_tagged
        && share(minor, tagged) <= q.missing_hap_max_share
        && at_most_p(minor, tagged, 0.5) <= q.missing_hap_max_p
}

/// Flags what a one-allele call may have missed (see the module docs); a call of two different
/// alleles is left as it is.
pub(super) fn review(
    call: &mut LocusCall,
    job: &LocusJob<'_>,
    (spanning, censored, phase, unread): (
        &[SpanningLongObs],
        &[CensoredLongObs],
        Option<&PhaseAssignment>,
        usize,
    ),
    profile: &SampleProfile,
) {
    let q = &profile.short_model.long_second_allele;
    let same = |w: &[CalledAllele]| super::super::hemizygous::one_allele(&w[0], &w[1]);
    if !q.enabled || call.alleles.is_empty() || !call.alleles.windows(2).all(same) {
        return;
    }
    flag_left_out(call, job, (spanning, censored, phase), profile);
    let crossing = usize_to_f64(spanning.len() + censored.len() + unread);
    let unread = unread >= 2 && usize_to_f64(unread) >= q.max_unread_share * crossing;
    if unread {
        call.str_flags.push(UNREAD_FLAG.to_owned());
        call.gq = call.gq.min(profile.short_model.long_gq.ambiguous_gq);
    }
    let hp: Vec<Option<u8>> = (spanning.iter().map(|o| o.hp))
        .chain(censored.iter().map(|c| c.hp))
        .collect();
    flag_second_copy(call, job, (&hp, spanning, unread), &profile.short_model);
    if job.ploidy >= 2 && haplotype_missing(&hp, q) {
        call.str_flags.push(MISSING_HAPLOTYPE_FLAG.to_owned());
    }
}

#[cfg(test)]
#[path = "long_second_allele_tests.rs"]
mod tests;
