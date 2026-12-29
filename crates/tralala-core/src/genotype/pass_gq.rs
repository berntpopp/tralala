//! What a `PASS` `GQ` means (`"pass_gq"` JSON section): the per-read-type `LowGQ` floor (WS-4D).

use serde::{Deserialize, Serialize};

use super::calibrate::SampleProfile;
use super::fragment::ClassifiedFragments;
use super::long::gq::SOMATIC_SE_FLAG;
use super::{CalledAllele, LocusCall};

/// `STR_FLAGS` value of a short-read het one unit apart whose minor allele has few enclosing
/// fragments (ws-9d): its `GQ` is capped at the `PASS` floor.
pub const THIN_PM1_FLAG: &str = "THIN_PM1";

/// `STR_FLAGS` value of a short-read call no read encloses whose allele no read could enclose
/// and no partial pins (#84): its `GQ` is capped under the `PASS` floor (`LowGQ`).
pub const UNENCLOSABLE_FLAG: &str = "UNENCLOSABLE";

/// `VCF` header line for [`THIN_PM1_FLAG`] (written when a call carries it).
pub const THIN_PM1_META: &str = "##tralala_str_flag=<ID=THIN_PM1,Description=\"Het one repeat unit apart whose minor allele has at most pass_gq.thin_pm1_max_minor_fragments enclosing fragments: GQ capped at the PASS floor (sim: such hets are ~10 % wrong at GQ < 40)\">";

/// `STR_FLAGS` value of a band-certain long-read `PASS` whose `GQ` is under the floor (#83).
pub const SIZE_UNCERTAIN_FLAG: &str = "SizeUncertain";

/// The `"pass_gq"` JSON section.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct PassGqParams {
    /// `FILTER=LowGQ` below this `GQ` on a short-read run (`15`).
    pub low_gq_below_short: u32,
    /// `FILTER=LowGQ` below this `GQ` on a long-read run (`10`).
    pub low_gq_below_long: u32,
    /// A het one unit apart whose minor allele has at most this many enclosing fragments
    /// reports `GQ` at most the floor, flagged `THIN_PM1` (`3`; `0` turns it off, ws-9d).
    pub thin_pm1_max_minor_fragments: u32,
    /// A long-read call whose clinical bands are certain skips `LowGQ` and `WideCI` (`true`,
    /// ws-12c): see [`Self::band_confident`]. `GQ` is an exact-length probability; past read
    /// length the band, not the unit, is what a report needs (sim ONT C9 7/400: `GQ` 1).
    pub long_band_pass: bool,
    /// `GQ` cap (`14`, under the short-read floor: `LowGQ`) of a short-read call no read encloses
    /// with an allele longer than a read can enclose and no partial pins (`cap_unenclosable`); `99` turns it
    /// off. Partials and pairs alone set its exact size (#84 sim exome: 2 of 12 such `PASS`
    /// calls wrong, `RCPS_EIF4A3` 10/10 as 8/8 `GQ` 16, against 1.1 % of enclosed ones).
    pub unenclosable_max_gq: u32,
    /// A short-read het whose minor allele has at most this many reads (enclosing reads nearer
    /// it in bp, plus partials past the other allele when it is the longer one) is `LowSupport`
    /// (`2`, #111 HG002: 12/14 from 12:14, 14:2 `GQ` 22 on a hom-ref locus).
    pub thin_het_max_minor_reads: u32,
    /// ...with at least this many enclosing reads at the locus (`10`: 9/28 from 9:9, 28:1).
    pub thin_het_min_enclosing: u32,
    /// ...and the minor allele under this share of them (`0.15`; `0` turns it off). A 2-of-8
    /// minor (25%) stays: HG002 real hets show that split (14/16 from 14:6, 16:2).
    pub thin_het_max_minor_share: f64,
}

/// What the reads that do not enclose the tract show of an allele's length.
#[derive(Debug, Default)]
pub(crate) struct TailLengths {
    /// `(units, bp)` of an allele whose far end the tail shows too (fixed-end libraries).
    pub(crate) shown: Vec<(u32, u32)>,
    /// Length of every other tail: the allele is at least as long.
    pub(crate) open_bp: Vec<u32>,
}

impl TailLengths {
    /// Every flanking partial an open tail.
    pub(crate) fn open(frags: &ClassifiedFragments) -> Self {
        Self {
            shown: Vec::new(),
            open_bp: (frags.flanking_partials.iter())
                .map(|f| f.overhang_bp)
                .collect(),
        }
    }
}

impl PassGqParams {
    /// The defaults.
    pub const DEFAULT: Self = Self {
        low_gq_below_short: 15,
        low_gq_below_long: 10,
        thin_pm1_max_minor_fragments: 3,
        long_band_pass: true,
        unenclosable_max_gq: 14,
        thin_het_max_minor_reads: 2,
        thin_het_min_enclosing: 10,
        thin_het_max_minor_share: 0.15,
    };

    /// The short-read caps and flags of a finished call: [`Self::cap_thin_pm1`] (ws-9d),
    /// [`Self::cap_unenclosable`] (#84) and [`Self::flag_thin_het`] (#111). `tails`: what the
    /// reads that do not enclose the tract show of it.
    pub(crate) fn short_caps(
        &self,
        call: &mut LocusCall,
        prof: &SampleProfile,
        (frags, tails): (&ClassifiedFragments, &TailLengths),
    ) {
        let enclosed = |e: &super::fragment::EnclosingFrag| {
            let bp = u32::try_from(e.repeat_seq.len()).unwrap_or(u32::MAX);
            (e.best_decomp.repcn, bp)
        };
        let reads: Vec<(u32, u32)> = (frags.enclosing.iter())
            .map(enclosed)
            .chain(tails.shown.iter().copied())
            .collect();
        self.cap_thin_pm1(call, &units_by_bp(&call.alleles, &reads));
        self.cap_unenclosable(call, prof, frags);
        let reads_bp: Vec<u32> = reads.iter().map(|r| r.1).collect();
        self.flag_thin_het(call, &reads_bp, &tails.open_bp);
    }

    /// Sets `LowSupport` on a short-read het whose minor allele is thin (`thin_het_*`):
    /// `enclosing_bp` are the enclosing reads' tract lengths, each a read of the allele nearer
    /// in bp (both on a tie), as the length model sees it: a unit count can differ from the
    /// allele's at an impure edge (#111 HG002 14,18 bp `CT` from 7 and 8 units). `partial_bp`
    /// are the flanking partials' overhangs. The genotype and `GQ` stay; only `FILTER` changes.
    pub fn flag_thin_het(&self, call: &mut LocusCall, enclosing_bp: &[u32], partial_bp: &[u32]) {
        let [a, b] = call.alleles.as_slice() else {
            return;
        };
        let (a, b) = (a.allele_bp, b.allele_bp);
        let near = |x: u32, y: u32| {
            enclosing_bp
                .iter()
                .filter(|&&l| l.abs_diff(x) <= l.abs_diff(y))
                .count()
        };
        let (minor, other) = if near(a, b) <= near(b, a) {
            (a, b)
        } else {
            (b, a)
        };
        let reads = near(minor, other);
        // A partial past the other allele can only be a read of the longer minor allele.
        let past = (partial_bp.iter())
            .filter(|&&p| minor > other && p > other)
            .count();
        let depth = enclosing_bp.len();
        let share = crate::num::usize_to_f64(reads) / crate::num::usize_to_f64(depth.max(1));
        let thin = minor != other
            && u32::try_from(depth).is_ok_and(|d| d >= self.thin_het_min_enclosing)
            && u32::try_from(reads + past).is_ok_and(|r| r <= self.thin_het_max_minor_reads)
            && share < self.thin_het_max_minor_share;
        if thin && !call.low_support {
            super::no_reads::apply_low_support(call, true);
        }
    }

    /// The `LowGQ` floor for a call of this read technology (`Auto` counts as short).
    #[must_use]
    pub const fn for_tech(&self, tech: super::TechMode) -> u32 {
        if tech.is_long_read() {
            self.low_gq_below_long
        } else {
            self.low_gq_below_short
        }
    }

    /// `long_band_pass` and a long-read call with an allele past `normal`, every allele's 95% CI
    /// inside one clinical band (no `uncertain` or missing `STR_BAND`), no low-support allele and
    /// no somatic allele (sim: a split somatic spread was the one wrong-band flip in 123), and a
    /// status that is not `inconclusive` (an unresolved class's band is its worst case, review).
    #[must_use]
    pub fn band_confident(&self, call: &LocusCall) -> bool {
        let certain = |b: &Option<String>| b.as_deref().is_some_and(|l| l != "uncertain");
        self.long_band_pass
            && call.read_tech.is_long_read()
            && !call.low_support
            && !call.str_band.is_empty()
            && call.str_band.iter().all(certain)
            && call.str_band.iter().any(|b| b.as_deref() != Some("normal"))
            && !call.alleles.iter().any(|a| a.somatic_sd.is_some())
            && !call.str_flags.iter().any(|f| f == SOMATIC_SE_FLAG)
            && call.str_zyg.as_deref() != Some("inconclusive")
    }

    /// Flags [`SIZE_UNCERTAIN_FLAG`] on a [`Self::band_confident`] call whose `GQ` is under its
    /// floor: it stays `PASS` on its bands, but not even its size to the tolerance is confident.
    pub fn flag_size_uncertain(&self, call: &mut LocusCall) {
        let low = call.gq < self.for_tech(call.read_tech);
        let has = call.str_flags.iter().any(|f| f == SIZE_UNCERTAIN_FLAG);
        if low && !has && self.band_confident(call) {
            call.str_flags.push(SIZE_UNCERTAIN_FLAG.to_owned());
        }
    }

    /// Caps `call`'s `GQ` at its floor and flags it [`THIN_PM1_FLAG`] when it is a het one
    /// unit apart whose minor allele has at most `thin_pm1_max_minor_fragments` of the
    /// enclosing fragments (`enclosing_units`: their unit counts). The floor stays `PASS`.
    pub fn cap_thin_pm1(&self, call: &mut LocusCall, enclosing_units: &[u32]) {
        let [a, b] = call.alleles.as_slice() else {
            return;
        };
        if self.thin_pm1_max_minor_fragments == 0 || a.repcn.abs_diff(b.repcn) != 1 {
            return;
        }
        let n = |u: u32| enclosing_units.iter().filter(|&&x| x == u).count();
        let minor = n(a.repcn).min(n(b.repcn));
        if u32::try_from(minor).is_ok_and(|m| m <= self.thin_pm1_max_minor_fragments) {
            call.gq = call.gq.min(self.for_tech(call.read_tech));
            call.str_flags.push(THIN_PM1_FLAG.to_owned());
        }
    }

    /// Lowers `call`'s `GQ` to `unenclosable_max_gq` and flags it [`UNENCLOSABLE_FLAG`] when it has
    /// no enclosing read and an unpinned allele whose bp plus both `enclosing_min_anchor_bp`
    /// anchors exceed the read length. A flanking partial that reads through every variable
    /// counted repeat into the next segment (`closes_count`) at the allele's count pins it:
    /// `DM2_CNBP` CCTG beside its TCTG/TG runs, never the all-counted `RCPS_EIF4A3` (#84).
    pub(crate) fn cap_unenclosable(
        &self,
        call: &mut LocusCall,
        prof: &SampleProfile,
        frags: &ClassifiedFragments,
    ) {
        let anchor = prof.short_model.enclosing_min_anchor_bp;
        let longest = super::calibrate::enclosable_bp(prof.mean_read_len, anchor);
        let pinned =
            |n: u32| (frags.flanking_partials.iter()).any(|f| f.closes_count && f.min_units == n);
        let open = |a: &CalledAllele| f64::from(a.allele_bp) > longest && !pinned(a.repcn);
        // Flagged only where the cap lowers `GQ`: a call already under it says nothing new.
        let cap = self.unenclosable_max_gq;
        if call.gq > cap && call.read_counts.enclosing == 0 && call.alleles.iter().any(open) {
            call.gq = cap;
            call.str_flags.push(UNENCLOSABLE_FLAG.to_owned());
        }
    }
}

/// The enclosing `reads` (`(units, bp)`) as the unit counts of a het's `alleles`: a read within
/// half the alleles' bp gap of one is a read of it (of both on a tie), any other keeps to neither.
/// A read's decomposed count can be a unit off the call's at an impure tract edge or an
/// interruption (#111), so equal counts are no test; alleles of one length have only the counts.
fn units_by_bp(alleles: &[CalledAllele], reads: &[(u32, u32)]) -> Vec<u32> {
    let [a, b] = alleles else {
        return Vec::new();
    };
    let gap = a.allele_bp.abs_diff(b.allele_bp);
    if gap == 0 {
        return reads.iter().map(|r| r.0).collect();
    }
    let of = |x: &CalledAllele, bp: u32| {
        (bp.abs_diff(x.allele_bp).saturating_mul(2) <= gap).then_some(x.repcn)
    };
    (reads.iter())
        .flat_map(|&(_, bp)| [of(a, bp), of(b, bp)].into_iter().flatten())
        .collect()
}

impl Default for PassGqParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}
