//! Pure-Rust BGZF/BAM, FASTA, and FASTQ streaming I/O for `tralala`.

use thiserror::Error;
use tralala_core::error::CoreError;

/// Errors produced by `tralala-io` readers and indexers.
#[derive(Debug, Error)]
pub enum IoError {
    /// Underlying operating-system I/O error.
    #[error("I/O error: {0}")]
    Io(#[from] std::io::Error),

    /// Domain validation error from `tralala-core`.
    #[error(transparent)]
    Core(#[from] CoreError),
}

/// Returns the `tralala-core` engine version linked into `tralala-io`.
#[must_use]
pub const fn core_version() -> &'static str {
    tralala_core::VERSION
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn links_core_version_and_wraps_core_error() {
        assert_eq!(core_version(), "0.1.0");
        let err = IoError::from(CoreError::NumericDomain("bad".to_owned()));
        assert!(err.to_string().contains("numeric domain error"));
    }
}
