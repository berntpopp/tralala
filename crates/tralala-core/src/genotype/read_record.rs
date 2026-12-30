//! OS-free alignment and `FASTQ` read record representation and coordinate projection.

use crate::genotype::adapters::AdapterParams;
use crate::num::{u32_to_f64, usize_to_f64};

/// Highest Phred base quality a read can carry (`93`: SAM spec, qualities `!`..`~`).
pub const MAX_PHRED: u8 = 93;

/// Pure OS-free alignment or `FASTQ` read record (`Opus I10` clean-room blind to simulator `tll:` names).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct RawReadRecord {
    /// Template molecule identifier (used **only** for mate pairing and tie-break sort).
    pub qname: Vec<u8>,
    /// Uppercase `ACGTN` sequence (`+` reference strand when mapped).
    pub seq: Vec<u8>,
    /// Per-base `Phred` quality scores (`0..=93`, length matching `seq`).
    pub qual: Vec<u8>,
    /// Reference contig ID (`-1` if unplaced / `FASTQ`).
    pub ref_id: i32,
    /// 0-based inclusive alignment start coordinate (`-1` if unplaced).
    pub pos0: i64,
    /// 0-based exclusive alignment end coordinate (`pos0 + max(1, cigar_ref_len)` when placed).
    pub end0: i64,
    /// `Phred`-scaled mapping quality (`0..=255`).
    pub mapq: u8,
    /// Bitwise `SAM` flags.
    pub flag: u16,
    /// Mate reference contig ID (`-1` if unavailable).
    pub next_ref_id: i32,
    /// Mate 0-based start coordinate (`-1` if unavailable).
    pub next_pos0: i64,
    /// Signed `BAM` template length (`TLEN`).
    pub tlen: i32,
    /// Haplotype phase tag (`HP:i` / `HP:C`), if present.
    pub hp: Option<u8>,
    /// `PacBio` `CCS` read quality (`rq:f`), if present.
    pub rq: Option<f32>,
    /// Mean `CpG` 5mC modification fraction in `[0.0, 1.0]`, if present.
    pub cpg_meth: Option<f32>,
    /// `true` when split-alignment tag `SA:Z` is present.
    pub has_sa: bool,
    /// Leading 5' soft-clip length on `seq`.
    pub lead_soft_clip: u32,
    /// Trailing 3' soft-clip length on `seq`.
    pub trail_soft_clip: u32,
    /// Compact `BAM` `CIGAR` words `(len << 4) | op_code` for coordinate projection & flank pileup.
    pub cigar_ops: Vec<u32>,
    /// Harvested from an off-target tract of the locus motif and unplaced (`ref_id`/`pos0` `-1`,
    /// no `CIGAR`): only its own sequence places it, and only amplicon/Cas9 long reads use it.
    pub off_target: bool,
}

impl RawReadRecord {
    /// `0x1`: paired-end read template.
    #[inline]
    #[must_use]
    pub const fn is_paired(&self) -> bool {
        (self.flag & 0x1) != 0
    }

    /// `0x4`: segment unmapped.
    #[inline]
    #[must_use]
    pub const fn is_unmapped(&self) -> bool {
        (self.flag & 0x4) != 0
    }

    /// `0x8`: mate unmapped.
    #[inline]
    #[must_use]
    pub const fn is_mate_unmapped(&self) -> bool {
        (self.flag & 0x8) != 0
    }

    /// `0x10`: reverse-complemented alignment.
    #[inline]
    #[must_use]
    pub const fn is_reverse(&self) -> bool {
        (self.flag & 0x10) != 0
    }

    /// `0x20`: mate reverse-complemented.
    #[inline]
    #[must_use]
    pub const fn is_mate_reverse(&self) -> bool {
        (self.flag & 0x20) != 0
    }

    /// `[start, end)` of `seq` inside its sequenced fragment: a read longer than its insert
    /// reads on into the adapter, never genome (ws-17). Only an adapter match that overlaps the
    /// read's own adapter-side soft clip is cut: `TLEN` omits soft-clipped mate bases and
    /// trimmed reads keep genomic clips, so a `TLEN` shorter than the read is no read-through
    /// (real exomes, ws-24), while aligners often align an adapter base or two by chance.
    #[must_use]
    pub fn insert_span(&self, adapters: &AdapterParams) -> (usize, usize) {
        let len = self.seq.len();
        let clip = |c: u32| usize::try_from(c).unwrap_or(0);
        let (lead, trail) = (clip(self.lead_soft_clip), clip(self.trail_soft_clip));
        let ((s, s_len), (e, e_len)) = adapters.span(&self.seq, self.is_reverse());
        let start = if s_len > 0 && s - s_len < lead { s } else { 0 };
        let end = if e_len > 0 && e + e_len > len.saturating_sub(trail) {
            e
        } else {
            len
        };
        (start, end)
    }

    /// `0x40`: first segment in template (`R1`).
    #[inline]
    #[must_use]
    pub const fn is_first_in_pair(&self) -> bool {
        (self.flag & 0x40) != 0
    }

    /// `0x80`: second segment in template (`R2`).
    #[inline]
    #[must_use]
    pub const fn is_second_in_pair(&self) -> bool {
        (self.flag & 0x80) != 0
    }

    /// `0x100`: secondary alignment.
    #[inline]
    #[must_use]
    pub const fn is_secondary(&self) -> bool {
        (self.flag & 0x100) != 0
    }

    /// `0x200`: failed platform/vendor quality checks.
    #[inline]
    #[must_use]
    pub const fn is_qc_fail(&self) -> bool {
        (self.flag & 0x200) != 0
    }

    /// `0x400`: `PCR` or optical duplicate.
    #[inline]
    #[must_use]
    pub const fn is_duplicate(&self) -> bool {
        (self.flag & 0x400) != 0
    }

    /// `0x800`: supplementary / chimeric split alignment.
    #[inline]
    #[must_use]
    pub const fn is_supplementary(&self) -> bool {
        (self.flag & 0x800) != 0
    }

    /// Mean `Phred` base quality across `self.qual` (`30.0` fallback if empty).
    #[must_use]
    pub fn mean_qual(&self) -> f64 {
        if self.qual.is_empty() {
            return 30.0;
        }
        let sum: u32 = self.qual.iter().map(|&q| u32::from(q.min(MAX_PHRED))).sum();
        u32_to_f64(sum) / usize_to_f64(self.qual.len())
    }

    /// Projects 0-based `[ref_start0, ref_end0)` onto query indices `(q_start, q_end)`.
    /// Soft clips within 5 kb of the span project onto the clip; distant paralogs return `None`.
    #[must_use]
    pub fn project_ref_span_to_query(
        &self,
        ref_start0: u64,
        ref_end0: u64,
    ) -> Option<(usize, usize)> {
        const MAX_CLIP_DIST: u64 = 5_000;
        let mut r_cur = (!self.is_unmapped() && !self.cigar_ops.is_empty())
            .then(|| u64::try_from(self.pos0).ok())
            .flatten()?;
        if r_cur > ref_end0.saturating_add(MAX_CLIP_DIST) {
            return None;
        }
        let (mut q_cur, mut q_beg, mut q_end) = (0_usize, (r_cur >= ref_start0).then_some(0), None);
        for &raw in &self.cigar_ops {
            let (len, op) = ((raw >> 4) as usize, raw & 0xF);
            let consumes_r = matches!(op, 0 | 2 | 3 | 7 | 8);
            let consumes_q = matches!(op, 0 | 1 | 4 | 7 | 8);
            let r_next = if consumes_r {
                r_cur + len as u64
            } else {
                r_cur
            };
            let q_next = if consumes_q { q_cur + len } else { q_cur };
            let trailing_clip =
                op == 4 && q_cur > 0 && ref_start0.saturating_sub(r_cur) <= MAX_CLIP_DIST;
            if q_beg.is_none() && (r_next >= ref_start0 || trailing_clip) {
                let d = usize::try_from(ref_start0.saturating_sub(r_cur)).unwrap_or(0);
                q_beg = Some(if consumes_q && consumes_r {
                    q_cur + d.min(len)
                } else {
                    q_cur
                });
            }
            if q_end.is_none() && consumes_r && r_next >= ref_end0 {
                let d = usize::try_from(ref_end0.saturating_sub(r_cur)).unwrap_or(0);
                q_end = Some(if consumes_q {
                    q_cur + d.min(len)
                } else {
                    q_cur
                });
                break;
            }
            (r_cur, q_cur) = (r_next, q_next);
        }
        let (qb, qe) = (q_beg?, q_end.unwrap_or(q_cur.min(self.seq.len())));
        (qb <= qe && qe <= self.seq.len()).then_some((qb, qe))
    }

    /// Projects 0-based `[ref_start0, ref_end0)` strictly onto aligned query bases (`op != 4`),
    /// returning `None` when the aligned reference span is disjoint from `[ref_start0, ref_end0)`.
    #[must_use]
    pub fn project_aligned_ref_span_to_query(
        &self,
        ref_start0: u64,
        ref_end0: u64,
    ) -> Option<(usize, usize)> {
        Self::project_aligned_cigar_to_query(
            self.pos0,
            self.flag,
            self.cigar_ops.iter().copied(),
            self.seq.len(),
            (ref_start0, ref_end0),
        )
    }

    /// Borrowed-CIGAR form of [`Self::project_aligned_ref_span_to_query`] avoiding `RawReadRecord`
    /// allocation when projecting directly from a `BAM`/`CRAM` record.
    #[must_use]
    pub fn project_aligned_cigar_to_query(
        pos0: i64,
        flag: u16,
        cigar_ops: impl IntoIterator<Item = u32>,
        seq_len: usize,
        (ref_start0, ref_end0): (u64, u64),
    ) -> Option<(usize, usize)> {
        if ref_start0 >= ref_end0 || (flag & 0x4) != 0 {
            return None;
        }
        let mut r_cur = u64::try_from(pos0).ok()?;
        if r_cur >= ref_end0 {
            return None;
        }
        let (mut q_cur, mut last_aligned_q, mut q_beg, mut q_end) = (0_usize, 0_usize, None, None);
        for raw in cigar_ops {
            let (len, op) = ((raw >> 4) as usize, raw & 0xF);
            let consumes_r = matches!(op, 0 | 2 | 3 | 7 | 8);
            let consumes_q = matches!(op, 0 | 1 | 4 | 7 | 8);
            let r_next = if consumes_r {
                r_cur + len as u64
            } else {
                r_cur
            };
            let q_next = if consumes_q { q_cur + len } else { q_cur };
            if consumes_r {
                if q_beg.is_none() && r_next > ref_start0 {
                    let d = usize::try_from(ref_start0.saturating_sub(r_cur)).unwrap_or(0);
                    q_beg = Some(if consumes_q {
                        q_cur + d.min(len)
                    } else {
                        q_cur
                    });
                }
                if r_next >= ref_end0 {
                    let d = usize::try_from(ref_end0.saturating_sub(r_cur)).unwrap_or(0);
                    q_end = Some(if consumes_q {
                        q_cur + d.min(len)
                    } else {
                        q_cur
                    });
                    break;
                }
                last_aligned_q = q_next;
            }
            (r_cur, q_cur) = (r_next, q_next);
        }
        let (qb, qe) = (q_beg?, q_end.unwrap_or(last_aligned_q).min(seq_len));
        (qb < qe && qe <= seq_len).then_some((qb, qe))
    }
}
