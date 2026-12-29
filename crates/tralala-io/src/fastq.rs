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

    /// Reads up to `max_reads` records into `batch`, recording each record's stated mate.
    /// Returns `(has_more, first_error)`.
    fn fill_batch(
        &mut self,
        batch: &mut FastqBatch,
        mates: &mut Vec<Option<char>>,
        max_reads: usize,
    ) -> (bool, Option<IoError>) {
        batch.clear();
        mates.clear();
        while batch.len() < max_reads {
            match self.next_record() {
                Ok(Some(view)) => {
                    batch.push(view);
                    mates.push(self.stated_mate());
                }
                Ok(None) => return (false, None),
                Err(e) => return (false, Some(e)),
            }
        }
        (true, None)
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

/// Reusable `(R1, R2)` batch buffers for paired `FASTQ` harvesting.
#[derive(Debug, Default)]
pub(crate) struct PairedFastqBatch {
    pub(crate) r1: FastqBatch,
    pub(crate) r2: FastqBatch,
    mates1: Vec<Option<char>>,
    mates2: Vec<Option<char>>,
}

impl PairedFastqBatch {
    pub(crate) const fn len(&self) -> usize {
        self.r1.len()
    }
}

/// Pairs of identical mates, from the start on, that prove one file was given twice.
const COPIED_PAIRS: u32 = 100;

/// Whether the two files of a pair hold the same reads, or only the same mate number.
#[derive(Debug)]
struct MateCheck {
    /// Pairs of identical mates so far, but those [alike by nature](low_complexity).
    identical: u32,
    /// A pair of different mates was seen: these are two files.
    distinct: bool,
    /// The mate number both reads of some pair state.
    same_mate: Option<char>,
}

/// Whether nearly all of `seq` repeats one unit of at most 6 bases (all `N` or all `G` too), or
/// it has no two bases to compare. The two mates of a fragment can be alike there.
fn low_complexity(seq: &[u8]) -> bool {
    let repeats = |unit: usize| {
        let pairs = seq.iter().zip(&seq[unit..]);
        let same = pairs.filter(|(a, b)| a == b).count();
        same * 10 >= (seq.len() - unit) * 9
    };
    seq.len() < 2 || (1..seq.len().min(7)).any(repeats)
}

impl MateCheck {
    fn see(&mut self, r1: &FastqReader, r2: &FastqReader) -> Result<(), IoError> {
        self.see_views(
            (r1.stated_mate(), &r1.seq_buf, &r1.qual_buf),
            (r2.stated_mate(), &r2.seq_buf, &r2.qual_buf),
        )
    }

    fn see_views(
        &mut self,
        (m1, seq1, qual1): (Option<char>, &[u8], &[u8]),
        (m2, seq2, qual2): (Option<char>, &[u8], &[u8]),
    ) -> Result<(), IoError> {
        if self.distinct && self.same_mate.is_some() {
            return Ok(());
        }
        if m1 == m2 {
            self.same_mate = self.same_mate.or(m1);
        }
        if self.distinct {
            return Ok(());
        }
        let marked_apart = m1.is_some() && m2.is_some() && m1 != m2;
        self.distinct = marked_apart || seq1 != seq2 || qual1 != qual2;
        self.identical += u32::from(!self.distinct && !low_complexity(seq1));
        self.refuse_copy(COPIED_PAIRS)
    }

    /// An error once `enough` pairs, and no other, had identical mates.
    fn refuse_copy(&self, enough: u32) -> Result<(), IoError> {
        if self.distinct || self.identical < enough {
            return Ok(());
        }
        Err(IoError::InvalidFastq(format!(
            "both files hold the same reads (mates identical in all of the first {} pairs): give \
             the R1 and the R2 reads",
            self.identical
        )))
    }
}

/// Synchronized paired-end (`R1` + `R2`) `FASTQ` baiting reader.
#[derive(Debug)]
pub struct PairedFastqReader {
    r1: FastqReader,
    r2: FastqReader,
    mates: MateCheck,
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
        let mates = MateCheck {
            identical: 0,
            distinct: false,
            same_mate: None,
        };
        Self { r1, r2, mates }
    }

    /// Says that both files state the same mate number, if any pair did: headers a tool rewrote,
    /// or two versions of one file.
    #[must_use]
    pub fn same_mate_note(&self) -> Option<String> {
        self.mates.same_mate.map(|mate| {
            format!(
                "both FASTQ files mark their reads as mate {mate}; the reads differ, so they are \
                 taken as R1 and R2"
            )
        })
    }

    /// Reads the next synchronized `(R1, R2)` pair, validating matching normalized `QNAME`s.
    ///
    /// # Errors
    /// Also if the mates are identical in every pair: one file copied, given as both.
    pub fn next_pair(
        &mut self,
    ) -> Result<Option<(FastqRecordView<'_>, FastqRecordView<'_>)>, IoError> {
        let pair_idx = self.r1.records_read() + 1;
        let more = (
            self.r1.next_record()?.is_some(),
            self.r2.next_record()?.is_some(),
        );
        match more {
            (true, true) => {}
            (false, false) => {
                self.mates.refuse_copy(1)?;
                return Ok(None);
            }
            (true, false) => {
                return Err(IoError::InvalidFastq(
                    "R2 FASTQ ended prematurely before R1".to_owned(),
                ));
            }
            (false, true) => {
                return Err(IoError::InvalidFastq(
                    "R1 FASTQ ended prematurely before R2".to_owned(),
                ));
            }
        }
        let (q1, q2) = (self.r1.current().qname, self.r2.current().qname);
        if q1 != q2 {
            return Err(IoError::InvalidFastq(format!(
                "paired FASTQ QNAME mismatch at pair {pair_idx}: {:?} vs {:?}",
                String::from_utf8_lossy(q1),
                String::from_utf8_lossy(q2),
            )));
        }
        self.mates.see(&self.r1, &self.r2)?;
        Ok(Some((self.r1.current(), self.r2.current())))
    }

    /// Reads up to `max_pairs` synchronized pairs into `batch`. Uses concurrent 2-way
    /// `rayon::join` R1||R2 inflation when `>= 2` threads are active, falling back to lockstep
    /// reading at `-t 1` so paired FIFOs never deadlock. Error ordering matches [`Self::next_pair`].
    pub(crate) fn fill_paired_batch(
        &mut self,
        batch: &mut PairedFastqBatch,
        max_pairs: usize,
        max_bases: usize,
    ) -> Result<bool, IoError> {
        if rayon::current_num_threads() <= 1 {
            batch.r1.clear();
            batch.r2.clear();
            while batch.r1.len() < max_pairs && batch.r1.bases() + batch.r2.bases() < max_bases {
                let Some((v1, v2)) = self.next_pair()? else {
                    return Ok(false);
                };
                batch.r1.push(v1);
                batch.r2.push(v2);
            }
            return Ok(true);
        }
        let start_pair = self.r1.records_read();
        let (r1, r2) = (&mut self.r1, &mut self.r2);
        let ((more1, err1), (more2, err2)) = rayon::join(
            || r1.fill_batch(&mut batch.r1, &mut batch.mates1, max_pairs),
            || r2.fill_batch(&mut batch.r2, &mut batch.mates2, max_pairs),
        );
        self.validate_paired_batch(batch, start_pair, (more1, err1), (more2, err2))
    }

    fn validate_paired_batch(
        &mut self,
        batch: &PairedFastqBatch,
        start_pair: u64,
        (more1, err1): (bool, Option<IoError>),
        (more2, err2): (bool, Option<IoError>),
    ) -> Result<bool, IoError> {
        let n = batch.r1.len().min(batch.r2.len());
        for k in 0..n {
            let (v1, v2) = (batch.r1.get(k), batch.r2.get(k));
            if v1.qname != v2.qname {
                let pair_idx = start_pair + u64::try_from(k).unwrap_or(0) + 1;
                return Err(IoError::InvalidFastq(format!(
                    "paired FASTQ QNAME mismatch at pair {pair_idx}: {:?} vs {:?}",
                    String::from_utf8_lossy(v1.qname),
                    String::from_utf8_lossy(v2.qname),
                )));
            }
            self.mates.see_views(
                (batch.mates1[k], v1.seq, v1.qual),
                (batch.mates2[k], v2.seq, v2.qual),
            )?;
        }
        match batch.r1.len().cmp(&batch.r2.len()) {
            std::cmp::Ordering::Equal => {
                if let Some(e) = err1.or(err2) {
                    return Err(e);
                }
                if !more1 && !more2 {
                    self.mates.refuse_copy(1)?;
                    return Ok(false);
                }
                Ok(true)
            }
            std::cmp::Ordering::Less => Err(err1.unwrap_or_else(|| {
                IoError::InvalidFastq("R1 FASTQ ended prematurely before R2".to_owned())
            })),
            std::cmp::Ordering::Greater => Err(err2.unwrap_or_else(|| {
                IoError::InvalidFastq("R2 FASTQ ended prematurely before R1".to_owned())
            })),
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

    /// The pairs read and the note on the mate numbers.
    fn pair_up(r1: &str, r2: &str) -> Result<(usize, Option<String>), String> {
        let read = |s: &str| {
            let bytes = Cursor::new(s.as_bytes().to_vec());
            FastqReader::from_buf_read(bytes).unwrap()
        };
        let mut paired = PairedFastqReader::new(read(r1), read(r2));
        let mut n = 0;
        while paired.next_pair().map_err(|e| e.to_string())?.is_some() {
            n += 1;
        }
        Ok((n, paired.same_mate_note()))
    }

    /// `n` reads named by number, `suffix` after the name, bases from `seed`; the first `n_only`
    /// are all `N`.
    fn reads(n: usize, suffix: &str, seed: u64, n_only: usize) -> String {
        let mut rng = tralala_core::rng::RngStream::new(seed, "FASTQ_MATES");
        let mut out = String::new();
        for i in 0..n {
            let base = |_| char::from(b"ACGT"[usize::try_from(rng.below(4)).unwrap()]);
            let seq: String = (0..30).map(base).collect();
            let seq = if i < n_only { "N".repeat(30) } else { seq };
            out += &["@r", &i.to_string(), suffix, "\n", &seq, "\n+\n"].concat();
            out += &["I".repeat(30), "\n".to_owned()].concat();
        }
        out
    }

    #[test]
    fn mates_marked_alike_pair_by_their_names_with_a_note() {
        for suffix in ["/1", " 1:N:0:AC", "/2"] {
            // The first mates may be all N, or alike by chance.
            for n_only in [0, 150] {
                let (r1, r2) = (reads(200, suffix, 1, n_only), reads(200, suffix, 2, n_only));
                let (n, note) = pair_up(&r1, &r2).unwrap();
                assert_eq!(n, 200, "{suffix} {n_only}");
                assert!(note.unwrap().contains("as mate"), "{suffix}");
            }
            let same = reads(1, suffix, 7, 0);
            let (r1, r2) = (reads(5, suffix, 1, 0), reads(5, suffix, 2, 0));
            let late = |r: &str| same.clone() + r;
            assert!(pair_up(&late(&r1), &late(&r2)).is_ok(), "{suffix}");
        }
        // Proper mates in either order, and headers that state no mate, need no note.
        for (s1, s2) in [
            ("/1", "/2"),
            ("/2", "/1"),
            (" 1:N:0", " 2:N:0"),
            ("/1", ""),
            ("", ""),
        ] {
            let (r1, r2) = (reads(3, s1, 1, 0), reads(3, s2, 2, 0));
            assert_eq!(pair_up(&r1, &r2), Ok((3, None)), "{s1} {s2}");
        }
    }

    #[test]
    fn a_copy_of_the_first_file_is_refused() {
        for suffix in ["/1", " 1:N:0:AC", ""] {
            // Refused early, or at the end of a short file.
            for (n, seen) in [(3, 3), (5_000, COPIED_PAIRS)] {
                let r1 = reads(n, suffix, 1, 0);
                let err = pair_up(&r1, &r1).unwrap_err();
                assert!(err.contains(&format!("first {seen} pairs")), "{err}");
            }
        }
        // Other names: not one run, whatever the mate numbers.
        let (r1, r2) = (reads(3, "/1", 1, 0), reads(4, "/1", 2, 0));
        let shifted = r2.splitn(5, '\n').nth(4).unwrap();
        assert!(
            pair_up(&r1, shifted)
                .unwrap_err()
                .contains("QNAME mismatch")
        );
    }

    /// Pairs of the same short repeat are alike by nature: they prove nothing, and hide nothing.
    #[test]
    fn identical_low_complexity_mates_are_no_proof_of_a_copy() {
        let start = |unit: &str| {
            (0..150).fold(String::new(), |out, i| {
                let seq: String = unit.chars().cycle().take(30).collect();
                out + &format!("@low{i}\n{seq}\n+\n{}\n", "I".repeat(30))
            })
        };
        let (r1, r2) = (reads(200, "", 1, 0), reads(200, "", 2, 0));
        for unit in ["G", "AT", "ACGT", "GAATTC"] {
            let low = start(unit);
            let n = pair_up(&(low.clone() + &r1), &(low.clone() + &r2));
            assert_eq!(n, Ok((350, None)), "{unit}");
            assert_eq!(pair_up(&low, &low), Ok((150, None)), "{unit}");
            let err = pair_up(&(low.clone() + &r1), &(low + &r1)).unwrap_err();
            assert!(err.contains("the same reads"), "{unit}: {err}");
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
