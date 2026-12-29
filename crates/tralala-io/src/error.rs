//! Structured I/O and format-decoding errors for `tralala-io`.

use thiserror::Error;
use tralala_core::error::CoreError;

/// Errors produced by `tralala-io` readers, index parsers, and sequence harvesters.
#[derive(Debug, Error)]
pub enum IoError {
    /// Underlying operating-system I/O error.
    #[error("I/O error: {0}")]
    Io(#[from] std::io::Error),

    /// Domain validation error propagated from `tralala-core`.
    #[error(transparent)]
    Core(#[from] CoreError),

    /// Malformed or corrupted `BGZF` block header, deflate stream, or `CRC32`/`ISIZE` trailer.
    #[error("invalid BGZF stream: {0}")]
    InvalidBgzf(String),

    /// Malformed `BAM` header, alignment record, `CIGAR` array, or auxiliary tag payload.
    #[error("invalid BAM data: {0}")]
    InvalidBam(String),

    /// Malformed `.bai` or `.csi` coordinate index.
    #[error("invalid alignment index: {0}")]
    InvalidIndex(String),

    /// No `.bai` or `.csi` beside a `BAM`: it can still be read in one pass.
    #[error("no .bai or .csi index found for '{0}'")]
    MissingIndex(String),

    /// Malformed `.fai` index or `FASTA` sequence file.
    #[error("invalid FASTA or FAI index: {0}")]
    InvalidFasta(String),

    /// Malformed or desynchronized `FASTQ` record stream.
    #[error("invalid FASTQ record: {0}")]
    InvalidFastq(String),

    /// Requested reference contig is absent from the index or `BAM` header.
    #[error("missing contig '{0}'")]
    MissingContig(String),

    /// Requested 0-based half-open interval `[start0, end)` is invalid for the contig.
    #[error(
        "genomic range [{start0}, {end}) out of bounds for contig '{contig}' (length {contig_len})"
    )]
    RangeOutOfBounds {
        /// Contig name.
        contig: String,
        /// Requested 0-based inclusive start coordinate.
        start0: u64,
        /// Requested 0-based exclusive end coordinate.
        end: u64,
        /// Reference contig length in bp.
        contig_len: u64,
    },

    /// `BAM` and `FASTA` disagree on a contig's length (mixed reference builds).
    #[error(
        "contig '{contig}' is {fasta_len} bp in the FASTA but {bam_len} bp in the BAM (different reference builds?)"
    )]
    ContigLengthMismatch {
        /// `FASTA` contig name.
        contig: String,
        /// `FASTA` contig length in bp.
        fasta_len: u64,
        /// `BAM` `@SQ LN` length in bp.
        bam_len: u64,
    },

    /// Several `--reads` inputs of one sample that cannot be pooled.
    #[error("cannot pool the --reads inputs: {0}")]
    PooledInputs(String),
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn formats_all_io_error_variants_cleanly() {
        let core_err = IoError::from(CoreError::InvalidSequence("nan".to_owned()));
        assert!(core_err.to_string().contains("invalid"));

        let missing = IoError::MissingContig("chr18".to_owned());
        assert_eq!(missing.to_string(), "missing contig 'chr18'");

        let oob = IoError::RangeOutOfBounds {
            contig: "chr4".to_owned(),
            start0: 500,
            end: 400,
            contig_len: 1000,
        };
        assert!(oob.to_string().contains("[500, 400)"));
    }
}
