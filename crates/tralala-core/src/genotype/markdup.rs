//! Duplicate flags at a repeat (ws-32). `markdup` keys a template on its reads' unclipped 5'
//! ends, which an aligner parks on one spot of a tract it cannot place reads in: distinct
//! molecules whose 5' end lies in the repeat share a key and all but one are
//! flagged (HTT se150 17/40: the one read showing 40 CAG into the interruption was flagged).
//! Such a template is judged by its sequence instead: read from the shared 5' end, a PCR copy
//! differs from a counted read only by base errors, while another molecule's flank comes in at
//! another offset. A flag anywhere else stands. Mapped or unclipped spans cannot tell them apart:
//! a copy's mapped 3' end moves with errors and clips, and a single-end read's unclipped span is
//! fixed by its 5' end.

use std::collections::BTreeMap;

use crate::catalog::LocusSpec;
use crate::genotype::types::RawReadRecord;

/// Bases and qualities of a counted read.
type Read = (Vec<u8>, Vec<u8>);

/// Per `markdup` key (unclipped 5' end, strand) of a read whose 5' end lies in the tract, the
/// reads of the templates counted there: the unflagged ones and those taken back.
#[derive(Debug, Default)]
pub(super) struct DupJudge {
    kept: BTreeMap<(i64, bool), Vec<Read>>,
    /// [`super::params::ShortModelParams::markdup_copy`].
    copy: (u32, u8, u32),
}

impl DupJudge {
    /// Seeds the judge with the unflagged templates the stride keeps; `copy`: the most bases at
    /// or above the base quality that a PCR copy differs in, read from the 5' end, and the most
    /// whole units a stutter copy is shifted by.
    pub(super) fn new(
        (groups, stride): (&[Vec<&RawReadRecord>], &dyn Fn(usize) -> bool),
        locus: &LocusSpec,
        copy: (u32, u8, u32),
    ) -> Self {
        let mut kept: BTreeMap<_, Vec<_>> = BTreeMap::new();
        let unflagged = (groups.iter().enumerate())
            .filter(|&(i, g)| stride(i) && !g.iter().any(|r| r.is_duplicate()))
            .map(|(_, g)| g);
        for r in unflagged.flatten().filter(|r| ends_in_repeat(r, locus)) {
            kept.entry(markdup_key(r))
                .or_default()
                .push((r.seq.clone(), r.qual.clone()));
        }
        Self { kept, copy }
    }

    /// Whether a dup-flagged template is a false positive of the repeat: its read whose 5' end
    /// lies in the tract differs, from that end, from every template counted on its key by more
    /// than a PCR copy's errors, also when shifted by up to `k` whole units (a stutter copy's
    /// flank comes in a unit nearer or farther). Another molecule's flank reaches the read at
    /// another offset. A different allele's molecule shifted by whole units is collapsed too:
    /// losing one of its reads costs less than a stutter copy faking allele evidence.
    pub(super) fn takes_back(&mut self, grp: &[&RawReadRecord], locus: &LocusSpec) -> bool {
        let Some(r) = grp.iter().find(|r| ends_in_repeat(r, locus)) else {
            return false;
        };
        let (max, min_q, k) = self.copy;
        let unit = isize::try_from(locus.primary_motif_len).unwrap_or(0);
        let shifts: Vec<isize> = (-isize::try_from(k).unwrap_or(0)
            ..=isize::try_from(k).unwrap_or(0))
            .map(|u| u * unit)
            .collect();
        let seen = self.kept.entry(markdup_key(r)).or_default();
        let read = (r.seq.clone(), r.qual.clone());
        let at = |s: &Read, d: isize| mismatches_from_5p((s, &read), (r.is_reverse(), d), min_q);
        let copy = |s: &Read| shifts.iter().any(|&d| at(s, d) <= max);
        if !grp.iter().any(|r| r.is_duplicate()) || seen.iter().any(copy) {
            return false;
        }
        seen.push(read);
        true
    }
}

/// `markdup`'s key of a read: its unclipped 5' end and strand.
fn markdup_key(r: &RawReadRecord) -> (i64, bool) {
    let five = if r.is_reverse() {
        r.end0 + i64::from(r.trail_soft_clip)
    } else {
        r.pos0 - i64::from(r.lead_soft_clip)
    };
    (five, r.is_reverse())
}

/// Mismatched bases, both called at `min_q` or better, of two reads read from the 5' end with
/// the second shifted by `shift` bases (stored `+`-strand, so a reverse read's 5' end is its
/// last base), over their overlap. A read without qualities counts every base.
fn mismatches_from_5p(
    (one, two): (&Read, &Read),
    (reverse, shift): (bool, isize),
    min_q: u8,
) -> u32 {
    let called = |read: &Read, at: usize| read.1.get(at).copied().unwrap_or(u8::MAX) >= min_q;
    let index = |len: usize, k: usize| if reverse { len - 1 - k } else { k };
    let differs = |k1: usize| {
        let k2 = k1
            .checked_add_signed(shift)
            .filter(|&k2| k2 < two.0.len())?;
        let (at1, at2) = (index(one.0.len(), k1), index(two.0.len(), k2));
        Some(one.0[at1] != two.0[at2] && called(one, at1) && called(two, at2))
    };
    let n = (0..one.0.len())
        .filter(|&k| differs(k) == Some(true))
        .count();
    u32::try_from(n).unwrap_or(u32::MAX)
}

/// A mapped read whose 5' alignment end (what `markdup` keys on, clipped or not) lies in the
/// locus tract; a 5' end in a flank keys the template as reliably as anywhere else.
fn ends_in_repeat(r: &RawReadRecord, locus: &LocusSpec) -> bool {
    let tract = i64::try_from(locus.start0).unwrap_or(i64::MAX)
        ..=i64::try_from(locus.end).unwrap_or(i64::MIN);
    let five_prime = if r.is_reverse() { r.end0 } else { r.pos0 };
    !r.is_unmapped() && tract.contains(&five_prime)
}

#[cfg(test)]
mod tests {
    use super::DupJudge;
    use crate::automaton::DecompScratch;
    use crate::catalog::parse_trgt_catalog;
    use crate::genotype::calibrate::SampleProfile;
    use crate::genotype::fragment::reconcile_and_classify_short;
    use crate::genotype::types::{GenotypeConfig, LocusRefContext, RawReadRecord};
    use crate::rng::RngStream;

    /// A reverse 150 bp read of an expanded `CAG` allele: `flank` bp of the left flank, then
    /// repeat, its last 80 bases parked on the tract (`70S80M` at 170..250): every such read has
    /// `markdup`'s unclipped 5' end 250 whatever its flank.
    fn parked(name: &str, lf: &[u8], flank: usize, flag: u16) -> RawReadRecord {
        let seq = [&lf[200 - flank..], &b"CAG".repeat(50)[..150 - flank]].concat();
        RawReadRecord {
            qname: name.as_bytes().to_vec(),
            seq,
            qual: vec![37; 150],
            pos0: 170,
            end0: 250,
            mapq: 60,
            flag: 0x10 | flag,
            cigar_ops: vec![(70 << 4) | 4, 80 << 4],
            lead_soft_clip: 70,
            ..RawReadRecord::default()
        }
    }

    /// Two molecules parked on one repeat 5' end count once each; flagged PCR copies of one,
    /// exact or with a 3' base error, five low-quality 3' errors and a moved mapped end, do not
    /// count, nor do its stutter copies one unit shorter or longer (flank 3 bp nearer or
    /// farther: ws-32 review).
    #[test]
    fn parked_molecules_count_and_their_pcr_copies_do_not() {
        let bed = "chr1\t200\t260\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n";
        let Some(locus) = parse_trgt_catalog(bed).ok().and_then(|mut v| v.pop()) else {
            return;
        };
        let mut rng = RngStream::new(32, "WS32_PARKED");
        let mut rnd = |n: usize| -> Vec<u8> {
            (0..n)
                .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
                .collect()
        };
        let (lf, rf) = (rnd(200), rnd(200));
        let window = [&lf[..], &b"CAG".repeat(20), &rf].concat();
        let Ok(ref_ctx) = LocusRefContext::from_window(&locus, 0, &window) else {
            return;
        };
        let kept = parked("a", &lf, 30, 0);
        let other = parked("b", &lf, 40, 0x400);
        let copy = parked("c", &lf, 30, 0x400);
        let mut err = parked("d", &lf, 30, 0x400);
        err.seq[0] = if err.seq[0] == b'A' { b'C' } else { b'A' };
        for i in 1..6 {
            err.seq[i] = if err.seq[i] == b'A' { b'C' } else { b'A' };
            err.qual[i] = 2;
        }
        (err.pos0, err.lead_soft_clip, err.cigar_ops) = (171, 71, vec![(71 << 4) | 4, 79 << 4]);
        let shorter = parked("e", &lf, 33, 0x400);
        let longer = parked("f", &lf, 27, 0x400);
        let reads = [kept, other, copy, err, shorter, longer];
        let cfg = GenotypeConfig::default();
        let prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &cfg);
        let mut scratch = DecompScratch::default();
        let frags = reconcile_and_classify_short(&reads, &locus, &ref_ctx, &prof, &mut scratch);
        let units: Vec<u32> = frags
            .flanking_partials
            .iter()
            .map(|f| f.min_units)
            .collect();
        assert_eq!(units.len(), 2, "{units:?}");
        let seed = vec![vec![&reads[0]]];
        let mut judge = DupJudge::new((&seed, &|_| true), &locus, (3, 20, 3));
        let back: Vec<bool> = (1..6)
            .map(|i| judge.takes_back(&[&reads[i]], &locus))
            .collect();
        assert_eq!(back, [true, false, false, false, false]);
    }
}
