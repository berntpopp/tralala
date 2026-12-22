//! Streaming plain and `gzip` (`.fq`, `.fastq`, `.fq.gz`, `.fastq.gz`) single & paired
//! `FASTQ` baiting readers with zero per-read heap allocation.

use std::fmt;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use flate2::bufread::MultiGzDecoder;
use tralala_core::seq::normalize_base;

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
        Ok(Some(self.current()))
    }

    /// The record read last (empty before the first).
    fn current(&self) -> FastqRecordView<'_> {
        FastqRecordView {
            qname: self.hdr_buf.get(1..=self.qname_len).unwrap_or(&[]),
            seq: &self.seq_buf,
            qual: &self.qual_buf,
        }
    }

    /// The mate number (`1` or `2`) the current header states: a `/1` name suffix or an
    /// Illumina `1:N:0` comment. Other headers state none.
    fn stated_mate(&self) -> Option<char> {
        let header = self.hdr_buf.get(1..)?;
        let mut fields = header.splitn(2, |b| matches!(b, b' ' | b'\t'));
        let (name, comment) = (fields.next()?, fields.next().unwrap_or(&[]));
        let digit = match (name, comment) {
            ([_, .., b'/', d @ (b'1' | b'2')], _)
            | (_, [d @ (b'1' | b'2'), b':', b'Y' | b'N', b':', ..]) => *d,
            _ => return None,
        };
        Some(char::from(digit))
    }
}

/// Reads copied out of a reader into one reusable buffer.
#[derive(Debug, Default)]
pub(crate) struct FastqBatch {
    bytes: Vec<u8>,
    /// Start of each read's name, bases and qualities in `bytes`.
    starts: Vec<[usize; 3]>,
    bases: usize,
}

impl FastqBatch {
    pub(crate) fn clear(&mut self) {
        self.bytes.clear();
        self.starts.clear();
        self.bases = 0;
    }

    pub(crate) fn push(&mut self, read: FastqRecordView<'_>) {
        let name = self.bytes.len();
        let seq = name + read.qname.len();
        self.starts.push([name, seq, seq + read.seq.len()]);
        for part in [read.qname, read.seq, read.qual] {
            self.bytes.extend_from_slice(part);
        }
        self.bases += read.seq.len();
    }

    pub(crate) const fn len(&self) -> usize {
        self.starts.len()
    }

    pub(crate) const fn bases(&self) -> usize {
        self.bases
    }

    /// Read `i`, in push order.
    pub(crate) fn get(&self, i: usize) -> FastqRecordView<'_> {
        let [name, seq, qual] = self.starts[i];
        // Qualities are as long as the bases.
        let end = qual + (qual - seq);
        FastqRecordView {
            qname: &self.bytes[name..seq],
            seq: &self.bytes[seq..qual],
            qual: &self.bytes[qual..end],
        }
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
    ///
    /// # Errors
    /// One file given as both, or either not readable.
    pub fn open(r1_path: impl AsRef<Path>, r2_path: impl AsRef<Path>) -> Result<Self, IoError> {
        let (p1, p2) = (r1_path.as_ref(), r2_path.as_ref());
        // Pipes have no canonical path: only their read headers can tell (`next_pair`).
        if let (Ok(a), Ok(b)) = (p1.canonicalize(), p2.canonicalize())
            && a == b
        {
            return Err(IoError::InvalidFastq(format!(
                "'{}' and '{}' are the same file: give the R1 and the R2 reads",
                p1.display(),
                p2.display()
            )));
        }
        Ok(Self::new(FastqReader::open(p1)?, FastqReader::open(p2)?))
    }

    /// Pairs two already-constructed [`FastqReader`] instances.
    #[must_use]
    pub const fn new(r1: FastqReader, r2: FastqReader) -> Self {
        Self { r1, r2 }
    }

    /// Reads the next synchronized `(R1, R2)` pair, validating matching normalized `QNAME`s and
    /// that the two do not state the same mate number (`/1` twice).
    pub fn next_pair(
        &mut self,
    ) -> Result<Option<(FastqRecordView<'_>, FastqRecordView<'_>)>, IoError> {
        let pair_idx = self.r1.records_read() + 1;
        let (more1, more2) = (
            self.r1.next_record()?.is_some(),
            self.r2.next_record()?.is_some(),
        );
        if more1
            && more2
            && let Some(mate) = self.r1.stated_mate()
            && self.r2.stated_mate() == Some(mate)
        {
            return Err(IoError::InvalidFastq(format!(
                "both reads of pair {pair_idx} are marked as mate {mate}: give the R1 and the \
                 R2 file of one run"
            )));
        }
        let (v1, v2) = (self.r1.current(), self.r2.current());
        match (more1.then_some(v1), more2.then_some(v2)) {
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
    fn streams_paired_gzip_fastq_and_normalizes_qnames_and_bases() {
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

        let mut paired = PairedFastqReader::new(
            FastqReader::from_buf_read(Cursor::new(gz1.finish().unwrap())).unwrap(),
            FastqReader::from_buf_read(Cursor::new(gz2.finish().unwrap())).unwrap(),
        );

        let (v1, v2) = paired.next_pair().unwrap().unwrap();
        assert_eq!(v1.qname, b"LH001:1:FC:1:1101:100:200");
        assert_eq!(v2.seq, b"GGGGCCCCAAAATTTTGGGGCCCC");
        let (v1, v2) = paired.next_pair().unwrap().unwrap();
        assert_eq!(v1.qname, b"read_hit");
        assert_eq!(v2.qname, b"read_hit");
        assert_eq!(v2.seq, b"CAGCAGCAGCAGCAGCAGCAGCAGCAGCAGG");
        assert_eq!(v1.qual[0], b'F' - 33);
        assert!(paired.next_pair().unwrap().is_none());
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

    fn pair_up(r1: &'static str, r2: &'static str) -> Result<usize, String> {
        let read = |s: &'static str| FastqReader::from_buf_read(Cursor::new(s.as_bytes())).unwrap();
        let mut paired = PairedFastqReader::new(read(r1), read(r2));
        let mut n = 0;
        while paired.next_pair().map_err(|e| e.to_string())?.is_some() {
            n += 1;
        }
        Ok(n)
    }

    #[test]
    fn two_reads_marked_as_the_same_mate_are_refused() {
        for (r1, r2) in [
            ("@a/1\nAC\n+\nII\n", "@a/1\nAC\n+\nII\n"),
            ("@a 2:N:0:ACGT\nAC\n+\nII\n", "@a 2:Y:0:ACGT\nAC\n+\nII\n"),
        ] {
            let err = pair_up(r1, r2).unwrap_err();
            assert!(err.contains("pair 1 are marked as mate"), "{err}");
        }
        // Proper mates in either order, and headers that state no mate, still pair.
        for (r1, r2) in [
            ("@a/1\nAC\n+\nII\n", "@a/2\nAC\n+\nII\n"),
            ("@a/2\nAC\n+\nII\n", "@a/1\nAC\n+\nII\n"),
            ("@a 1:N:0\nAC\n+\nII\n", "@a 2:N:0\nAC\n+\nII\n"),
            ("@a/1\nAC\n+\nII\n", "@a\nAC\n+\nII\n"),
            ("@a 1 length=2\nAC\n+\nII\n", "@a 1 length=2\nAC\n+\nII\n"),
        ] {
            assert_eq!(pair_up(r1, r2), Ok(1), "{r1} {r2}");
        }
    }

    #[test]
    fn one_file_given_as_both_mates_is_refused() {
        let dir = std::env::temp_dir().join(format!("tralala_fq_same_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let (a, b) = (dir.join("a.fq"), dir.join("b.fq"));
        for p in [&a, &b] {
            std::fs::write(p, "@r\nAC\n+\nII\n").unwrap();
        }
        let err = PairedFastqReader::open(&a, dir.join("./a.fq")).unwrap_err();
        assert!(err.to_string().contains("the same file"), "{err}");
        assert!(PairedFastqReader::open(&a, &b).is_ok());
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
