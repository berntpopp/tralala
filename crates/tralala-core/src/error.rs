//! Structured domain errors for `tralala-core`.

use thiserror::Error;

/// Errors produced by `tralala-core` primitives.
#[derive(Debug, Clone, PartialEq, Error)]
pub enum CoreError {
    /// Invalid or empty DNA/IUPAC motif or sequence.
    #[error("invalid sequence or motif: {0}")]
    InvalidSequence(String),

    /// IUPAC pattern expansion exceeded `max_combinations`.
    #[error("IUPAC motif '{pattern}' expands to more than {max_combinations} combinations")]
    IupacExpansionOverflow {
        /// Original IUPAC pattern string.
        pattern: String,
        /// Configured upper bound on concrete expansions.
        max_combinations: usize,
    },

    /// Numeric domain violation (e.g. `NaN`, negative rate, `ln_sub_exp` with `a < b`).
    #[error("numeric domain error: {0}")]
    NumericDomain(String),

    /// Buffer or slice capacity mismatch.
    #[error("buffer capacity mismatch: expected at least {expected}, got {actual}")]
    BufferTooSmall {
        /// Minimum required length.
        expected: usize,
        /// Provided slice length.
        actual: usize,
    },

    /// Invalid catalog or locus specification.
    #[error("invalid catalog specification: {0}")]
    InvalidCatalog(String),

    /// Output serialization (`VCF` or `JSON`) failure.
    #[error("serialization error: {0}")]
    Serialization(String),
}
