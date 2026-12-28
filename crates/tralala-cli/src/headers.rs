//! The headers of the alignment inputs, read before the harvest: for the build check and the
//! provenance.

use std::path::{Path, PathBuf};

use tralala_io::IoError;
use tralala_io::bam::BamHeader;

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
                .then(|| alignment_header(&path).ok())
                .flatten(),
            path,
        })
        .collect()
}

/// The header of a `BAM` or `CRAM` (reads only the header, with no `.crai` or `.fai` I/O).
fn alignment_header(path: &Path) -> Result<BamHeader, IoError> {
    #[cfg(feature = "cram")]
    if crate::run::is_cram(path) {
        return tralala_io::cram::read_cram_header(path);
    }
    let r = tralala_io::bam::BamStreamReader::open(path)?;
    Ok(r.header().clone())
}
