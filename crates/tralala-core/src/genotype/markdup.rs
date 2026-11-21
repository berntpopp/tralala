//! Duplicate flags at a repeat (ws-32). `markdup` keys a template on its reads' unclipped 5'
//! ends, which an aligner parks on one spot of a tract it cannot place reads in: distinct
//! molecules whose 5' end lies in the repeat share a key and all but one are
//! flagged (HTT se150 17/40: the one read showing 40 CAG into the interruption was flagged).
//! Such a template is judged by the caller's own molecule key instead (its mapped outer span and
//! strand: PCR copies align alike, while molecules parked on one repeat end are clipped
//! differently); a flag anywhere else stands. Unclipped ends would not do: a single-end read's
//! unclipped span is fixed by its 5' end.

use std::collections::BTreeSet;

use super::fragment::molecule_key;
use crate::catalog::LocusSpec;
use crate::genotype::types::RawReadRecord;

/// Molecule keys of the unflagged templates and of the flagged ones already taken back.
#[derive(Debug, Default)]
pub(super) struct DupJudge {
    seen: BTreeSet<Vec<u8>>,
}

impl DupJudge {
    /// Seeds the judge with every unflagged template's molecule key.
    pub(super) fn new<'r>(groups: impl IntoIterator<Item = &'r [&'r RawReadRecord]>) -> Self {
        let seen = groups
            .into_iter()
            .filter(|g| !g.iter().any(|r| r.is_duplicate()))
            .map(molecule_key)
            .collect();
        Self { seen }
    }

    /// Whether a dup-flagged template is a false positive of the repeat: a read's 5' end lies in
    /// the tract and no other template has its molecule key.
    pub(super) fn takes_back(&mut self, grp: &[&RawReadRecord], locus: &LocusSpec) -> bool {
        grp.iter().any(|r| r.is_duplicate())
            && grp.iter().any(|r| ends_in_repeat(r, locus))
            && self.seen.insert(molecule_key(grp))
    }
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
    use crate::catalog::parse_trgt_catalog;
    use crate::genotype::types::RawReadRecord;

    fn read(name: &str, (pos0, end0, lead): (i64, i64, u32), flag: u16) -> RawReadRecord {
        RawReadRecord {
            qname: name.as_bytes().to_vec(),
            pos0,
            end0,
            lead_soft_clip: lead,
            flag,
            ..RawReadRecord::default()
        }
    }

    /// Two molecules parked on one repeat end (same 5' end, different clips): the flagged one
    /// comes back once. A PCR copy (same alignment) and a flagged forward read starting in the
    /// flank (its 3' end in the tract) stay duplicates.
    #[test]
    fn only_flagged_reads_ending_in_the_repeat_with_a_new_molecule_come_back() {
        let Ok(mut loci) = parse_trgt_catalog("chr1\t1000\t1090\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n")
        else {
            return;
        };
        let locus = loci.remove(0);
        let rev = 0x400 | 0x10;
        let kept = read("a", (1000, 1077, 73), 0x10);
        let false_pos = read("b", (1010, 1077, 83), rev);
        let copy = read("c", (1000, 1077, 73), rev);
        let flank = read("d", (800, 1050, 0), 0x400);
        let again = read("e", (1010, 1077, 83), rev);
        let groups = [[&kept], [&false_pos], [&copy], [&flank], [&again]];
        let mut judge = DupJudge::new(groups.iter().map(|g| &g[..]));
        let back: Vec<bool> = groups
            .iter()
            .map(|g| judge.takes_back(&g[..], &locus))
            .collect();
        assert_eq!(back, [false, true, false, false, false]);
    }
}
