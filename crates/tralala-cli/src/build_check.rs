//! Whether the reference is the genome build the packs were read on. A pack holds one set of
//! coordinates per build; on another build they point at unrelated sequence, and a locus read
//! there looks normal.

use std::collections::{BTreeSet, HashSet};
use std::io::{self, Write as _};
use std::path::Path;

use tralala_core::catalog::{CompiledSegment, LocusSpec, load_pack_json};
use tralala_core::num::usize_to_f64;
use tralala_core::seq::revcomp_bytes;
use tralala_io::bam::BamHeader;
use tralala_io::fasta::IndexedFasta;
use tralala_io::harvest::{resolve_bam_contig_id, resolve_fasta_contig_name};

use crate::catalog::{LoadedCatalog, pack_builds};
use crate::sinks::{detect_build, reference_build};

/// Longest word the reference tract is matched by: a longer unit (a `VNTR`) counts by its words
/// of this length, so that single base differences between units do not matter.
const WORD_BP: usize = 12;
/// Share of a pack locus's reference bases that the pack's own motifs and spacers must cover.
/// The shipped packs' reference alleles are at 0.84 and above on every build; unrelated sequence
/// is mostly under 0.3 (a (GCN)n pack in GC-rich sequence: 0.55).
const MIN_TRACT_SHARE: f64 = 0.5;
/// Checked pack loci from which "none holds its repeat" stops a run on a confirmed build. With
/// fewer, the odd ones may be packs whose reference allele differs much from their motifs.
const MIN_ALL_WRONG: usize = 3;

/// Other names of the builds [`detect_build`] knows, lower case.
const BUILD_ALIASES: [(&str, &[&str]); 3] = [
    ("hg38", &["grch38", "hg38"]),
    ("hg19", &["grch37", "hg19", "b37", "hs37d5"]),
    ("t2t", &["chm13", "chm13v2", "hs1", "t2t", "t2t-chm13"]),
];

/// The known build a `--build` key means, `None` for a key of the user's own packs.
fn known_build(key: &str) -> Option<&'static str> {
    let key = key.to_ascii_lowercase();
    BUILD_ALIASES
        .iter()
        .find(|(_, names)| names.contains(&key.as_str()))
        .map(|(b, _)| *b)
}

/// The build an alignment header names, from its chromosome 1 length.
fn header_build(header: &BamHeader) -> Option<&'static str> {
    let id = resolve_bam_contig_id(header, "chr1")?;
    detect_build(header.contigs().get(id).map(|c| c.len))
}

/// What is checked: the build key in use, the reference and the readable alignment headers.
#[derive(Debug)]
pub(crate) struct BuildCheck<'a> {
    pub(crate) build: &'a str,
    pub(crate) reference: &'a Path,
    pub(crate) fasta: &'a IndexedFasta,
    pub(crate) headers: &'a [&'a BamHeader],
}

impl BuildCheck<'_> {
    /// Fails when the reference or the reads are on another build than the packs of `catalog`:
    /// by the length of chromosome 1, else by the sequence at the pack loci. Loci whose sequence
    /// alone looks wrong are named on stderr, and their IDs returned for the outputs. A run
    /// without packs has no build to check.
    pub(crate) fn run(&self, catalog: &LoadedCatalog) -> Result<Vec<String>, String> {
        let packs: Vec<&LocusSpec> = pack_loci(&catalog.loci).collect();
        if packs.is_empty() {
            return Ok(Vec::new());
        }
        let detected = reference_build(self.fasta);
        let by_header = self.headers.iter().find_map(|h| header_build(h));
        let reference = format!("the reference '{}'", self.reference.display());
        for (what, found) in [
            (reference.as_str(), detected),
            ("the alignment header", by_header),
        ] {
            if let (Some(want), Some(found)) = (known_build(self.build), found)
                && want != found
            {
                return Err(format!(
                    "{what} is {found} (by the length of chromosome 1), but the packs are read on build {} (-b, default hg38): pass -b {found}, or a reference and reads on {}",
                    self.build, self.build
                ));
            }
        }
        let confirmed = known_build(self.build).is_some() && detected.or(by_header).is_some();
        self.check_sequence(&packs, confirmed, catalog)
    }

    /// The sequence half of [`Self::run`]. With the build confirmed by a contig length, or with
    /// most loci in order, a mismatch is about single loci: a warning, unless no locus fits.
    fn check_sequence(
        &self,
        packs: &[&LocusSpec],
        confirmed: bool,
        catalog: &LoadedCatalog,
    ) -> Result<Vec<String>, String> {
        let (checked, wrong) = mismatches(self.fasta, packs.iter().copied());
        if wrong.is_empty() {
            return Ok(Vec::new());
        }
        let shown: Vec<String> = (wrong.iter().take(3))
            .map(|l| format!("{} {}:{}-{}", l.id, l.chrom, l.start0 + 1, l.end))
            .collect();
        let more = if wrong.len() > 3 { ", ..." } else { "" };
        let list = format!("{}{more}", shown.join(", "));
        if !confirmed && 2 * wrong.len() > checked {
            let fits = self.fitting_build(catalog);
            let hint = fits.map_or_else(
                || "pass the reference's build with -b".to_owned(),
                |b| format!("the sequence fits {b}: pass -b {b}"),
            );
            return Err(format!(
                "the reference '{}' does not look like build {} (-b, default hg38): {} of {checked} pack loci do not hold their repeat there ({list}); {hint}",
                self.reference.display(),
                self.build,
                wrong.len(),
            ));
        }
        if wrong.len() == checked && checked >= MIN_ALL_WRONG {
            return Err(format!(
                "none of the {checked} pack loci holds its repeat in the reference '{}' ({list}), though chromosome 1 has the length of build {}: check the packs' coordinates and the reference",
                self.reference.display(),
                self.build
            ));
        }
        let _ = writeln!(
            io::stderr().lock(),
            "tralala: warning: the reference does not hold the pack's repeat at {} of {checked} pack loci ({list}): calls there are not reliable",
            wrong.len()
        );
        Ok(wrong.iter().map(|l| l.id.clone()).collect())
    }

    /// Another build of the same packs whose coordinates do hold their repeats here.
    fn fitting_build(&self, catalog: &LoadedCatalog) -> Option<String> {
        let texts: Vec<String> = (catalog.sources.iter())
            .filter_map(|s| std::fs::read_to_string(&s.path).ok())
            .collect();
        let builds: BTreeSet<String> = texts.iter().flat_map(|t| pack_builds(t)).collect();
        builds.into_iter().filter(|b| b != self.build).find(|b| {
            let loci: Vec<LocusSpec> = (texts.iter())
                .filter_map(|t| load_pack_json(t, b).ok())
                .collect();
            let (checked, wrong) = mismatches(self.fasta, loci.iter());
            checked > 0 && 2 * wrong.len() < checked
        })
    }
}

/// The loci compiled from packs: only they carry a build's coordinates.
pub(crate) fn pack_loci(loci: &[LocusSpec]) -> impl Iterator<Item = &LocusSpec> {
    loci.iter().filter(|l| l.pack_gene.is_some())
}

/// How many loci could be checked, and the ones without their repeat.
fn mismatches<'a>(
    fasta: &IndexedFasta,
    loci: impl Iterator<Item = &'a LocusSpec>,
) -> (usize, Vec<&'a LocusSpec>) {
    let (mut checked, mut wrong) = (0, Vec::new());
    for l in loci {
        let Some(share) = locus_share(fasta, l) else {
            continue;
        };
        checked += 1;
        if share < MIN_TRACT_SHARE {
            wrong.push(l);
        }
    }
    (checked, wrong)
}

/// The [`tract_share`] of `l` on this reference; 0 past the end of the contig. `None` where the
/// reference says nothing about the build: a locus the pack patches (its reference is known to
/// be incomplete) or takes from the reference itself, or a missing contig (the harvest says so).
fn locus_share(fasta: &IndexedFasta, l: &LocusSpec) -> Option<f64> {
    let from_reference = (l.branches.iter().flat_map(|b| &b.segments))
        .any(|s| matches!(s, CompiledSegment::ReferenceGap { .. }));
    if !l.patches.is_empty() || from_reference {
        return None;
    }
    let contig = resolve_fasta_contig_name(fasta, &l.chrom)?;
    if l.end > fasta.contig_len(contig)? {
        return Some(0.0);
    }
    tract_share(l, &fasta.fetch_slice(contig, l.start0, l.end).ok()?)
}

/// Share of the known bases of `tract` covered by the motifs and spacers of `l`, `None` for a
/// mostly masked (`N`) one.
fn tract_share(l: &LocusSpec, tract: &[u8]) -> Option<f64> {
    let known = tract.iter().filter(|b| b"ACGT".contains(b)).count();
    if known == 0 || 2 * known < tract.len() {
        return None;
    }
    let mut words = HashSet::new();
    for m in &l.motifs_ref_oriented {
        add_unit_words(m, &mut words);
    }
    for s in l.branches.iter().flat_map(|b| &b.segments) {
        for spacer in spacers(s) {
            let on_ref = if l.orientation_flip {
                revcomp_bytes(spacer)
            } else {
                spacer.to_vec()
            };
            words.extend(on_ref.windows(WORD_BP).map(<[u8]>::to_vec));
        }
    }
    Some(usize_to_f64(covered(tract, &words)) / usize_to_f64(known))
}

/// The fixed sequences of a segment.
fn spacers(s: &CompiledSegment) -> Vec<&[u8]> {
    match s {
        CompiledSegment::Fixed { seq, .. } => vec![seq.as_slice()],
        CompiledSegment::Choice { options, .. } => options.iter().map(|o| o.0.as_slice()).collect(),
        _ => Vec::new(),
    }
}

/// The words a tandem run of `unit` is recognised by: the unit, or every [`WORD_BP`] word of the
/// run when the unit is longer.
fn add_unit_words(unit: &[u8], words: &mut HashSet<Vec<u8>>) {
    if unit.len() <= WORD_BP {
        words.insert(unit.to_vec());
        return;
    }
    let run = [unit, &unit[..WORD_BP - 1]].concat();
    words.extend(run.windows(WORD_BP).map(<[u8]>::to_vec));
}

/// Bases of `tract` inside an occurrence of any word.
fn covered(tract: &[u8], words: &HashSet<Vec<u8>>) -> usize {
    let lengths: BTreeSet<usize> = words.iter().map(Vec::len).filter(|&n| n > 0).collect();
    let mut hit = vec![false; tract.len()];
    for n in lengths {
        for (i, w) in tract.windows(n).enumerate() {
            if words.contains(w) {
                hit[i..i + n].fill(true);
            }
        }
    }
    hit.iter().filter(|h| **h).count()
}

#[cfg(test)]
#[path = "build_check_tests.rs"]
mod tests;
