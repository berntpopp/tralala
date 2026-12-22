//! The headers of the alignment inputs, read before the harvest: for the build check, the note
//! on contigs the reads do not have, and the provenance.

use std::collections::BTreeSet;
use std::io::{self, Write as _};
use std::path::{Path, PathBuf};

use tralala_core::catalog::LocusSpec;
use tralala_io::IoError;
use tralala_io::bam::BamHeader;
use tralala_io::harvest::resolve_bam_contig_id;

use crate::cli::CallArgs;

/// One `-r` input. `header` is `None` for stdin and pipes, which can be read only once, and for a
/// file that cannot be read: the harvest reports that.
#[derive(Debug)]
pub(crate) struct ReadsFile {
    pub(crate) path: PathBuf,
    pub(crate) header: Option<BamHeader>,
}

/// Every `-r` input with its header.
pub(crate) fn read_all(args: &CallArgs) -> Vec<ReadsFile> {
    crate::run::read_paths(args)
        .into_iter()
        .map(|path| ReadsFile {
            header: (path.is_file())
                .then(|| alignment_header(&path, &args.reference).ok())
                .flatten(),
            path,
        })
        .collect()
}

/// The header of a `BAM`, or of a `CRAM` decoded against `reference`.
fn alignment_header(path: &Path, reference: &Path) -> Result<BamHeader, IoError> {
    #[cfg(feature = "cram")]
    if crate::run::is_cram(path) {
        let r = tralala_io::cram::CramIndexedReader::open(path, reference)?;
        return Ok(r.header().clone());
    }
    #[cfg(not(feature = "cram"))]
    let _ = reference;
    let r = tralala_io::bam::BamStreamReader::open(path)?;
    Ok(r.header().clone())
}

/// The contigs of `loci` that no readable header names. Empty when there is no header to ask.
fn missing_contigs<'a>(headers: &[&BamHeader], loci: &'a [LocusSpec]) -> BTreeSet<&'a str> {
    if headers.is_empty() {
        return BTreeSet::new();
    }
    let chroms: BTreeSet<&str> = loci.iter().map(|l| l.chrom.as_str()).collect();
    chroms
        .into_iter()
        .filter(|c| {
            headers
                .iter()
                .all(|h| resolve_bam_contig_id(h, c).is_none())
        })
        .collect()
}

/// Notes on stderr the loci whose contig the reads were not aligned to: they end as `NoReads`,
/// which looks like an uncovered locus.
pub(crate) fn note_missing_contigs(headers: &[&BamHeader], loci: &[LocusSpec]) {
    let missing = missing_contigs(headers, loci);
    if missing.is_empty() {
        return;
    }
    let n = (loci.iter())
        .filter(|l| missing.contains(l.chrom.as_str()))
        .count();
    let shown: Vec<&str> = missing.iter().copied().take(5).collect();
    let more = if missing.len() > 5 { ", ..." } else { "" };
    let _ = writeln!(
        io::stderr().lock(),
        "tralala: note: {n} of {} loci lie on contigs the alignment header does not have ({}{more}) and get no reads; were the reads aligned to this reference?",
        loci.len(),
        shown.join(", ")
    );
}
