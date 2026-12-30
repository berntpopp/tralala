//! Pure-Rust indexed `BGZF`/`BAM`/`.bai`/`.csi`, optional `CRAM` 3.0/3.1 (`.crai`), `CachedFai` `FASTA`, and streaming `FASTQ` I/O.
//!
//! # Quick Example
//!
//! ```
//! use std::io::Cursor;
//! use tralala_io::bgzf::{BgzfReader, VirtualOffset, write_bgzf_stream};
//! use tralala_io::fasta::CachedFai;
//!
//! let fai = CachedFai::from_bytes(b"chr4\t190214555\t6\t60\t61\n").unwrap();
//! assert_eq!(fai.contig_names(), &["chr4"]);
//! assert_eq!(fai.contig_len("chr4"), Some(190_214_555));
//!
//! let mut buf = Vec::new();
//! write_bgzf_stream(&mut buf, b"BAM_PAYLOAD", 65_280).unwrap();
//! let mut reader = BgzfReader::new(Cursor::new(buf));
//! reader.seek_virtual(VirtualOffset::new(0, 4)).unwrap();
//! let mut out = Vec::new();
//! reader.read_exact_into(&mut out, 7).unwrap();
//! assert_eq!(out, b"PAYLOAD");
//! ```

#![forbid(unsafe_code)]

pub mod bai;
pub mod bam;
pub mod bgzf;
#[cfg(feature = "cram")]
pub mod cram;
#[cfg(feature = "cram")]
mod cram_blocks;
#[cfg(feature = "cram")]
mod cram_lite;
#[cfg(feature = "cram")]
mod cram_map;
pub mod error;
pub mod fasta;
pub mod fastq;
pub mod harvest;
pub mod input_check;
pub mod io_stats;
pub mod lr_session;
#[cfg(feature = "cram")]
mod rans4x8;
#[cfg(feature = "cram")]
mod rans_nx16;
#[cfg(any(test, feature = "test-support"))]
pub mod test_support;
#[cfg(feature = "cram")]
mod tok3;

pub use error::IoError;

/// Upper bound on any count (`n_ref`, `n_bin`, `n_chunk`, ...) read from `BAM`/`BAI`/`CSI`
/// headers, so a tiny hostile file cannot drive a multi-GB allocation loop.
pub(crate) const MAX_INDEX_COUNT: usize = 1 << 24;

#[cfg(test)]
mod tests {
    use super::*;
    use tralala_core::error::CoreError;

    #[test]
    fn wraps_core_error() {
        let err = IoError::from(CoreError::InvalidSequence("bad".to_owned()));
        assert!(err.to_string().contains("invalid"));
    }
}
