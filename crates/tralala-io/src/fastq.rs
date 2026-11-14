//! Streaming plain and `gzip` (`.fq`, `.fastq`, `.fq.gz`, `.fastq.gz`) single & paired
//! `FASTQ` baiting readers with zero per-read heap allocation.

use std::fmt;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use flate2::bufread::MultiGzDecoder;
use rustc_hash::FxHashSet;
use tralala_core::error::CoreError;
use tralala_core::seq::{for_each_canonical_kmer, normalize_base};

use crate::error::IoError;

const DEFAULT_BUF_CAP: usize = 64 * 1024;

/// Borrowed view of the current `FASTQ` record inside a reader's reusable scratch buffers.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct FastqRecordView<'a> {
    /// Normalized read template name (whitespace comment and `/1` or `/2` suffix stripped).
    pub qname: &'a [u8],
    /// Uppercase normalized `ACGTN` sequence bytes.
    pub seq: &'a [u8],
    /// Numeric Phred quality scores (`0..=93`, decoded from `ASCII - 33`).
    pub qual: &'a [u8],
}

impl FastqRecordView<'_> {
    /// Allocates an owned [`FastqRecord`] copy (used only when a bait predicate matches).
    #[must_use]
    pub fn to_owned_record(self) -> FastqRecord {
        FastqRecord {
            qname: self.qname.to_vec(),
            seq: self.seq.to_vec(),
            qual: self.qual.to_vec(),
        }
    }
}

/// Owned `FASTQ` record retained after passing a k-mer or motif bait predicate.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FastqRecord {
    /// Normalized read template name.
    pub qname: Vec<u8>,
    /// Uppercase normalized `ACGTN` sequence bytes.
    pub seq: Vec<u8>,
    /// Numeric Phred quality scores (`0..=93`).
    pub qual: Vec<u8>,
}

/// Zero-allocation canonical `k`-mer bait filter for alignment-free `FASTQ` harvesting.
#[derive(Debug, Clone)]
pub struct KmerBaitFilter {
    k: usize,
    canonical_kmers: FxHashSet<u64>,
}

impl KmerBaitFilter {
    /// Indexes all unambiguous canonical `k`-mers (`1 <= k <= 32`) across `bait_sequences`.
    pub fn from_sequences<S: AsRef<[u8]>>(k: usize, bait_sequences: &[S]) -> Result<Self, IoError> {
        if k == 0 || k > 32 {
            return Err(IoError::Core(CoreError::InvalidSequence(format!(
                "KmerBaitFilter requires 1 <= k <= 32, got {k}"
            ))));
        }
        let mut canonical_kmers = FxHashSet::default();
        for seq in bait_sequences {
            for_each_canonical_kmer(seq.as_ref(), k, |_, kmer, _| {
                canonical_kmers.insert(kmer);
            });
        }
        Ok(Self { k, canonical_kmers })
    }

    /// Number of indexed canonical `k`-mers.
    #[inline]
    #[must_use]
    pub fn num_kmers(&self) -> usize {
        self.canonical_kmers.len()
    }

    /// Returns `true` if `seq` contains at least one indexed canonical `k`-mer (zero alloc).
    #[must_use]
    pub fn matches(&self, seq: &[u8]) -> bool {
        if self.canonical_kmers.is_empty() || seq.len() < self.k {
            return false;
        }
        let mut hit = false;
        for_each_canonical_kmer(seq, self.k, |_, kmer, _| {
            if !hit && self.canonical_kmers.contains(&kmer) {
                hit = true;
            }
        });
        hit
    }
}

/// Streaming single-end / long-read `FASTQ` reader (`.fq`, `.fastq`, `.fq.gz`, `.fastq.gz`).
pub struct FastqReader {
    reader: Box<dyn BufRead + Send>,
    hdr_buf: Vec<u8>,
    seq_buf: Vec<u8>,
    plus_buf: Vec<u8>,
    qual_buf: Vec<u8>,
    qname_len: usize,
    records_read: u64,
}

impl fmt::Debug for FastqReader {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("FastqReader")
            .field("records_read", &self.records_read)
            .finish_non_exhaustive()
    }
}

impl FastqReader {
    /// Opens a plain or `gzip`-compressed `FASTQ` file (auto-detected by `1f 8b` magic bytes).
    pub fn open(path: impl AsRef<Path>) -> Result<Self, IoError> {
        let file = File::open(path.as_ref())?;
        Self::from_buf_read(BufReader::with_capacity(DEFAULT_BUF_CAP, file))
    }

    /// Wraps any buffered stream, transparently inflating `gzip` / multi-member `BGZF` streams.
    pub fn from_buf_read<R: BufRead + Send + 'static>(mut reader: R) -> Result<Self, IoError> {
        let peek = reader.fill_buf()?;
        let is_gzip = peek.len() >= 2 && peek[0] == 0x1f && peek[1] == 0x8b;
        let boxed: Box<dyn BufRead + Send> = if is_gzip {
            Box::new(BufReader::with_capacity(
                DEFAULT_BUF_CAP,
                MultiGzDecoder::new(reader),
            ))
        } else {
            Box::new(reader)
        };
        Ok(Self {
            reader: boxed,
            hdr_buf: Vec::with_capacity(256),
            seq_buf: Vec::with_capacity(1024),
            plus_buf: Vec::with_capacity(64),
            qual_buf: Vec::with_capacity(1024),
            qname_len: 0,
            records_read: 0,
        })
    }

    /// Total number of `FASTQ` records read so far.
    #[inline]
    #[must_use]
    pub const fn records_read(&self) -> u64 {
        self.records_read
    }

    /// Advances to the next 4-line `FASTQ` record in-place with zero heap allocation.
    pub fn next_record(&mut self) -> Result<Option<FastqRecordView<'_>>, IoError> {
        loop {
            if !read_trimmed_line(&mut *self.reader, &mut self.hdr_buf)? {
                return Ok(None);
            }
            if !self.hdr_buf.is_empty() {
                break;
            }
        }
        let rec_no = self.records_read + 1;
        if self.hdr_buf.first() != Some(&b'@') {
            return Err(IoError::InvalidFastq(format!(
                "record {rec_no} header does not start with '@'"
            )));
        }
        self.qname_len = extract_normalized_qname_len(&self.hdr_buf[1..])?;

        if !read_trimmed_line(&mut *self.reader, &mut self.seq_buf)?
            || !read_trimmed_line(&mut *self.reader, &mut self.plus_buf)?
            || !read_trimmed_line(&mut *self.reader, &mut self.qual_buf)?
        {
            return Err(IoError::InvalidFastq(format!(
                "truncated 4-line FASTQ record {rec_no}"
            )));
        }
        if self.plus_buf.first() != Some(&b'+') {
            return Err(IoError::InvalidFastq(format!(
                "record {rec_no} separator line does not start with '+'"
            )));
        }
        if self.seq_buf.len() != self.qual_buf.len() {
            return Err(IoError::InvalidFastq(format!(
                "record {rec_no} seq length ({}) != qual length ({})",
                self.seq_buf.len(),
                self.qual_buf.len()
            )));
        }

        normalize_seq_and_phred33(&mut self.seq_buf, &mut self.qual_buf, rec_no)?;
        self.records_read = rec_no;
        Ok(Some(FastqRecordView {
            qname: &self.hdr_buf[1..=self.qname_len],
            seq: &self.seq_buf,
            qual: &self.qual_buf,
        }))
    }

    /// Streams all records, invoking `on_hit` only when `predicate` matches (zero alloc).
    pub fn for_each_baited<P, F>(&mut self, mut predicate: P, mut on_hit: F) -> Result<u64, IoError>
    where
        P: FnMut(FastqRecordView<'_>) -> bool,
        F: FnMut(FastqRecordView<'_>) -> Result<(), IoError>,
    {
        let mut hits = 0_u64;
        while let Some(view) = self.next_record()? {
            if predicate(view) {
                on_hit(view)?;
                hits += 1;
            }
        }
        Ok(hits)
    }

    /// Collects owned [`FastqRecord`]s matching `predicate`, discarding non-matching reads
    /// without allocating.
    pub fn bait_records<P>(&mut self, predicate: P) -> Result<Vec<FastqRecord>, IoError>
    where
        P: FnMut(FastqRecordView<'_>) -> bool,
    {
        let mut kept = Vec::new();
        self.for_each_baited(predicate, |view| {
            kept.push(view.to_owned_record());
            Ok(())
        })?;
        Ok(kept)
    }
}

/// Synchronized paired-end (`R1` + `R2`) `FASTQ` baiting reader.
#[derive(Debug)]
pub struct PairedFastqReader {
    r1: FastqReader,
    r2: FastqReader,
}

impl PairedFastqReader {
    /// Opens `R1` and `R2` `FASTQ` files (plain or `.gz`).
    pub fn open(r1_path: impl AsRef<Path>, r2_path: impl AsRef<Path>) -> Result<Self, IoError> {
        Ok(Self::new(
            FastqReader::open(r1_path)?,
            FastqReader::open(r2_path)?,
        ))
    }

    /// Pairs two already-constructed [`FastqReader`] instances.
    #[must_use]
    pub const fn new(r1: FastqReader, r2: FastqReader) -> Self {
        Self { r1, r2 }
    }

    /// Reads the next synchronized `(R1, R2)` pair, validating matching normalized `QNAME`s.
    pub fn next_pair(
        &mut self,
    ) -> Result<Option<(FastqRecordView<'_>, FastqRecordView<'_>)>, IoError> {
        let pair_idx = self.r1.records_read() + 1;
        match (self.r1.next_record()?, self.r2.next_record()?) {
            (None, None) => Ok(None),
            (Some(_), None) => Err(IoError::InvalidFastq(
                "R2 FASTQ ended prematurely before R1".to_owned(),
            )),
            (None, Some(_)) => Err(IoError::InvalidFastq(
                "R1 FASTQ ended prematurely before R2".to_owned(),
            )),
            (Some(v1), Some(v2)) => {
                if v1.qname != v2.qname {
                    return Err(IoError::InvalidFastq(format!(
                        "paired FASTQ QNAME mismatch at pair {pair_idx}: {:?} vs {:?}",
                        String::from_utf8_lossy(v1.qname),
                        String::from_utf8_lossy(v2.qname),
                    )));
                }
                Ok(Some((v1, v2)))
            }
        }
    }

    /// Streams synchronized `(R1, R2)` pairs, invoking `on_hit` only when `predicate` matches.
    pub fn for_each_baited_pair<P, F>(
        &mut self,
        mut predicate: P,
        mut on_hit: F,
    ) -> Result<u64, IoError>
    where
        P: FnMut(FastqRecordView<'_>, FastqRecordView<'_>) -> bool,
        F: FnMut(FastqRecordView<'_>, FastqRecordView<'_>) -> Result<(), IoError>,
    {
        let mut hits = 0_u64;
        while let Some((v1, v2)) = self.next_pair()? {
            if predicate(v1, v2) {
                on_hit(v1, v2)?;
                hits += 1;
            }
        }
        Ok(hits)
    }

    /// Retains owned `(R1, R2)` pairs matching `predicate` while discarding non-matching WGS pairs
    /// with zero heap allocation.
    pub fn bait_pairs<P>(
        &mut self,
        predicate: P,
    ) -> Result<Vec<(FastqRecord, FastqRecord)>, IoError>
    where
        P: FnMut(FastqRecordView<'_>, FastqRecordView<'_>) -> bool,
    {
        let mut kept = Vec::new();
        self.for_each_baited_pair(predicate, |v1, v2| {
            kept.push((v1.to_owned_record(), v2.to_owned_record()));
            Ok(())
        })?;
        Ok(kept)
    }
}

fn read_trimmed_line(reader: &mut dyn BufRead, buf: &mut Vec<u8>) -> Result<bool, IoError> {
    buf.clear();
    let n = reader.read_until(b'\n', buf)?;
    if n == 0 {
        return Ok(false);
    }
    while matches!(buf.last(), Some(b'\n' | b'\r')) {
        buf.pop();
    }
    Ok(true)
}

fn extract_normalized_qname_len(after_at: &[u8]) -> Result<usize, IoError> {
    let ws_end = after_at
        .iter()
        .position(|&b| b == b' ' || b == b'\t')
        .unwrap_or(after_at.len());
    let mut len = ws_end;
    if len >= 3 && after_at[len - 2] == b'/' && matches!(after_at[len - 1], b'1' | b'2') {
        len -= 2;
    }
    if len == 0 {
        return Err(IoError::InvalidFastq("empty FASTQ read name".to_owned()));
    }
    Ok(len)
}

fn normalize_seq_and_phred33(
    seq_buf: &mut [u8],
    qual_buf: &mut [u8],
    rec_no: u64,
) -> Result<(), IoError> {
    for b in seq_buf {
        *b = normalize_base(*b);
    }
    for qb in qual_buf {
        if !(33..=126).contains(qb) {
            return Err(IoError::InvalidFastq(format!(
                "invalid Phred+33 ASCII byte {} in FASTQ record {rec_no}",
                *qb
            )));
        }
        *qb -= 33;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::Compression;
    use flate2::write::GzEncoder;
    use std::io::{Cursor, Write};

    #[test]
    fn streams_paired_gzip_fastq_with_kmer_baiting_and_validates_qnames() {
        let r1_plain = concat!(
            "@LH001:1:FC:1:1101:100:200 1:N:0:ATCG\n",
            "acgtacgtacgtacgtacgtacgt\n",
            "+\n",
            "IIIIIIIIIIIIIIIIIIIIIIII\n",
            "@read_hit/1\n",
            "TTGCATGCATGCACAGCAGCAGCAGCAGCAG\n",
            "+\n",
            "FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF\n",
        );
        let r2_plain = concat!(
            "@LH001:1:FC:1:1101:100:200 2:N:0:ATCG\n",
            "ggggccccaaaattttggggcccc\n",
            "+\n",
            "IIIIIIIIIIIIIIIIIIIIIIII\n",
            "@read_hit/2\n",
            "cagcagcagcagcagcagcagcagcagcagG\n",
            "+\n",
            "FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF\n",
        );

        let mut gz1 = GzEncoder::new(Vec::new(), Compression::fast());
        gz1.write_all(r1_plain.as_bytes()).unwrap();
        let mut gz2 = GzEncoder::new(Vec::new(), Compression::fast());
        gz2.write_all(r2_plain.as_bytes()).unwrap();

        let filter = KmerBaitFilter::from_sequences(15, &[b"CAGCAGCAGCAGCAGCAG"]).unwrap();
        let mut paired = PairedFastqReader::new(
            FastqReader::from_buf_read(Cursor::new(gz1.finish().unwrap())).unwrap(),
            FastqReader::from_buf_read(Cursor::new(gz2.finish().unwrap())).unwrap(),
        );

        let hits = paired
            .bait_pairs(|v1, v2| filter.matches(v1.seq) || filter.matches(v2.seq))
            .unwrap();
        assert_eq!(hits.len(), 1);
        assert_eq!(hits[0].0.qname, b"read_hit");
        assert_eq!(hits[0].1.qname, b"read_hit");
        assert_eq!(hits[0].1.seq, b"CAGCAGCAGCAGCAGCAGCAGCAGCAGCAGG");
        assert_eq!(hits[0].0.qual[0], b'F' - 33);
    }

    #[test]
    fn skips_blank_lines_before_and_after_fastq_records() {
        let r1 = b"\n@r1/1\nACGT\n+\nIIII\n\n\r\n";
        let r2 = b"@r1/2\r\nTGCA\r\n+\r\nFFFF\r\n\r\n";
        let mut paired = PairedFastqReader::new(
            FastqReader::from_buf_read(Cursor::new(&r1[..])).unwrap(),
            FastqReader::from_buf_read(Cursor::new(&r2[..])).unwrap(),
        );
        let (v1, v2) = paired.next_pair().unwrap().unwrap();
        assert_eq!(v1.qname, b"r1");
        assert_eq!(v2.seq, b"TGCA");
        assert!(paired.next_pair().unwrap().is_none());
    }
}
