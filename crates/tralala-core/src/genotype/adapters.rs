//! Sequencing-adapter read-through (the `"adapters"` JSON section): a read longer than its
//! insert reads on into the library adapter, whose bases are neither genome nor repeat.

use serde::{Deserialize, Serialize};

/// Longest adapter sequence an [`AdapterSeq`] holds (bp).
const MAX_ADAPTER_BP: usize = 32;

/// One adapter sequence (`ACGT`, at most 32 bp; `""` disables its slot), `Copy` for the params.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(try_from = "String", into = "String")]
pub struct AdapterSeq {
    bytes: [u8; MAX_ADAPTER_BP],
    len: usize,
}

impl AdapterSeq {
    /// `seq`, cut to 32 bp (`const` for the defaults).
    #[must_use]
    pub const fn new(seq: &[u8]) -> Self {
        let mut bytes = [0_u8; MAX_ADAPTER_BP];
        let mut i = 0;
        while i < seq.len() && i < MAX_ADAPTER_BP {
            bytes[i] = seq[i];
            i += 1;
        }
        Self { bytes, len: i }
    }

    /// The sequence.
    #[must_use]
    pub fn as_bytes(&self) -> &[u8] {
        &self.bytes[..self.len]
    }
}

impl TryFrom<String> for AdapterSeq {
    type Error = String;

    fn try_from(s: String) -> Result<Self, Self::Error> {
        let b = s.as_bytes();
        if b.len() > MAX_ADAPTER_BP || !b.iter().all(|c| b"ACGT".contains(c)) {
            return Err(format!(
                "adapter {s:?}: at most {MAX_ADAPTER_BP} bp of ACGT"
            ));
        }
        Ok(Self::new(b))
    }
}

impl From<AdapterSeq> for String {
    fn from(a: AdapterSeq) -> Self {
        String::from_utf8_lossy(a.as_bytes()).into_owned()
    }
}

/// The `"adapters"` section. The defaults are the adapter prefixes the short-read repeat-mutation
/// caller trimmed since before ws-24 (`repeat_mut::short_call`), now shared with flanking partials.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct AdapterParams {
    /// 3' adapters as read on the `+` strand; a match ends the read: Illumina `TruSeq`
    /// `AGATCGGAAGAGC` (shared prefix of its R1/R2 adapters) and Nextera `CTGTCTCTTATAC`.
    pub fwd: [AdapterSeq; 2],
    /// Reverse complements: a match starts a reverse read after it, else ends the read: Nextera
    /// `AGATGTGTATAAGAGACAG` (mosaic end with its 6 bp), `TruSeq` `GCTCTTCCGATCT`, and Nextera
    /// `GTATAAGAGACAG`. First match only.
    pub rc: [AdapterSeq; 3],
}

impl AdapterParams {
    /// The defaults, `const` for test fixtures.
    pub const DEFAULT: Self = Self {
        fwd: [
            AdapterSeq::new(b"AGATCGGAAGAGC"),
            AdapterSeq::new(b"CTGTCTCTTATAC"),
        ],
        rc: [
            AdapterSeq::new(b"AGATGTGTATAAGAGACAG"),
            AdapterSeq::new(b"GCTCTTCCGATCT"),
            AdapterSeq::new(b"GTATAAGAGACAG"),
        ],
    };

    /// `(start, start_len), (end, end_len)`: `seq[start..end]` (`+` strand) lies between its
    /// adapter read-through ends, each with the length of the adapter match that set it (`0`:
    /// none).
    #[must_use]
    pub fn span(&self, seq: &[u8], is_rev: bool) -> ((usize, usize), (usize, usize)) {
        let (mut start, mut end) = ((0_usize, 0_usize), (seq.len(), 0_usize));
        let find = |s: &[u8], pat: &[u8]| s.windows(pat.len()).position(|w| w == pat);
        for pat in self
            .fwd
            .iter()
            .map(AdapterSeq::as_bytes)
            .filter(|p| !p.is_empty())
        {
            if let Some(pos) = find(&seq[start.0..end.0], pat) {
                end = (start.0 + pos, pat.len());
            }
        }
        for pat in self
            .rc
            .iter()
            .map(AdapterSeq::as_bytes)
            .filter(|p| !p.is_empty())
        {
            if let Some(pos) = find(&seq[start.0..end.0], pat) {
                if is_rev {
                    start = (start.0 + pos + pat.len(), pat.len());
                } else {
                    end = (start.0 + pos, pat.len());
                }
                break;
            }
        }
        (start, end)
    }
}

impl Default for AdapterParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

#[cfg(test)]
mod tests {
    use super::AdapterParams;

    type TestResult = Result<(), Box<dyn std::error::Error>>;

    #[test]
    fn adapters_round_trip_and_override_from_json() -> TestResult {
        let p = AdapterParams::DEFAULT;
        let back: AdapterParams = serde_json::from_str(&serde_json::to_string(&p)?)?;
        assert_eq!(back, p);
        let j = r#"{"fwd":["AGATCGGAAGAGC",""],"rc":["","",""]}"#;
        let only: AdapterParams = serde_json::from_str(j)?;
        assert_eq!(only.span(b"CCCCAGATCGGAAGAGCTT", false), ((0, 0), (4, 13)));
        assert_eq!(only.span(b"CCCCCTGTCTCTTATACTT", false), ((0, 0), (19, 0)));
        assert!(serde_json::from_str::<AdapterParams>(r#"{"fwd":["AGATN",""]}"#).is_err());
        Ok(())
    }
}
