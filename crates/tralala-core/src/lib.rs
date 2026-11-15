//! Pure, deterministic statistical, sequence, and bit-parallel alignment core for `tralala`.
//!
//! # Quick Example
//!
//! ```
//! use tralala_core::seq::{BitSeq, canonical_motif};
//! use tralala_core::simd::locate_flank_anchors;
//!
//! assert_eq!(canonical_motif(b"CTGCTG"), b"AGC");
//!
//! let read = b"ACGTACGTACGTAAAGGGAAAGGGAAGGTTTGCATGCATGCA";
//! let anchors = locate_flank_anchors(read, b"ACGTACGTACGT", b"TTGCATGCATGCA", 0.10);
//! assert_eq!(anchors.repeat_slice(read), Some(&b"AAAGGGAAAGGGAAGGT"[..]));
//!
//! let packed = BitSeq::from_bases(b"CAGCAGCAGCAGCAG");
//! assert!((packed.period_purity(3) - 1.0).abs() < 1e-12);
//! ```

#![forbid(unsafe_code)]

/// Workspace crate version string.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

pub mod automaton;
pub mod catalog;
pub mod clinical;
pub mod error;
pub mod genotype;
pub mod num;
pub mod repeat_mut;
pub mod rng;
pub mod seq;
pub mod simd;
pub mod vcf;
pub(crate) mod vcf_mut;
