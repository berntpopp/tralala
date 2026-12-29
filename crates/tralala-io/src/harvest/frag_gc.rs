//! Fragments near the `GC`-rich reference sink tracts, for the sample's own `GC`-rich fragment
//! survival (ws-36, [`tralala_core::genotype::tract_survival`]). A fetch of its own, beside the
//! sink sweep, so the sweep's routing stays as it is.

use std::fs::File;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use tralala_core::genotype::TechMode;
use tralala_core::genotype::tract_survival::{FragGcTally, FragWindow, SampleTractParams, tally};

use crate::bam::{BamIndexedReader, BamRecord};
use crate::bgzf::VirtualOffset;
use crate::error::IoError;
use crate::fasta::IndexedFasta;
use crate::harvest::bam_convert::{
    platform_hint_from_header, resolve_bam_contig_id, resolve_fasta_contig_name,
};
use crate::harvest::source::{
    FetchMode, Fetched, IndexedAlignments, contig_runs, fetch_jobs_in_order,
};
use crate::harvest::{SinkTract, resolve_effective_tech};

/// `SAM` flags a counted fragment must not carry: unmapped, mate unmapped, secondary,
/// `QC` fail, duplicate, supplementary (`0xF0C`, as `fraggc.py`'s `-F 3852`).
const SKIP_FLAGS: u16 = 0xF0C;
/// Proper pair (`0x2`).
const PROPER_PAIR: u16 = 0x2;

/// A merged window: contig name, `[start0, end)` and the tracts inside it.
type TractWindow<'a> = (&'a str, u64, u64, Vec<(u64, u64)>);

/// What a counted fragment needs of a record: its leftmost start and template length.
struct Frag {
    vo: VirtualOffset,
    ref_id: i32,
    end0: u64,
    /// `(start0, length)` when the record is the counted leftmost mate of a fragment.
    start_len: Option<(u64, u32)>,
}

impl Fetched for Frag {
    fn virtual_offset(&self) -> VirtualOffset {
        self.vo
    }
    fn reference_end0(&self) -> u64 {
        self.end0
    }
    fn kept(&self) -> bool {
        self.start_len.is_some()
    }
}

fn to_frag(rec: &BamRecord, p: &SampleTractParams) -> Frag {
    let len = u32::try_from(rec.tlen)
        .ok()
        .filter(|&t| t > 0 && t <= p.max_fragment_bp);
    let ok = rec.flag & SKIP_FLAGS == 0 && rec.flag & PROPER_PAIR != 0 && rec.mapq >= p.min_mapq;
    Frag {
        vo: rec.virtual_offset,
        ref_id: rec.ref_id,
        end0: rec.reference_end0(),
        start_len: len
            .filter(|_| ok)
            .and_then(|l| Some((u64::try_from(rec.pos0).ok()?, l))),
    }
}

/// `GC`-rich short-read tracts' windows per contig name, merged where they overlap.
fn tract_windows<'a>(sinks: &'a [SinkTract], p: &SampleTractParams) -> Vec<TractWindow<'a>> {
    let mut rich: Vec<&SinkTract> = sinks
        .iter()
        .filter(|t| !t.long_read && motif_gc(&t.motif) >= p.min_tract_gc)
        .collect();
    rich.sort_by(|a, b| (a.chrom.as_str(), a.start0).cmp(&(b.chrom.as_str(), b.start0)));
    let mut out: Vec<TractWindow<'a>> = Vec::new();
    for t in rich {
        let (s, e) = (
            t.start0.saturating_sub(p.window_pad_bp),
            t.end + p.window_pad_bp,
        );
        match out.last_mut() {
            Some(w) if w.0 == t.chrom && s <= w.2 => {
                w.2 = w.2.max(e);
                w.3.push((t.start0, t.end));
            }
            _ => out.push((&t.chrom, s, e, vec![(t.start0, t.end)])),
        }
    }
    out
}

fn motif_gc(m: &[u8]) -> f64 {
    let gc = m.iter().filter(|&&b| matches!(b, b'G' | b'C')).count();
    tralala_core::num::usize_to_f64(gc) / tralala_core::num::usize_to_f64(m.len().max(1))
}

/// Counted fragments of each window of `contig` (`ref_id`), fetched in window order.
fn fetch_windows<R: IndexedAlignments + Send>(
    readers: (&mut R, &(impl Fn() -> Result<R, IoError> + Sync)),
    windows: &mut [(usize, FragWindow)],
    p: &SampleTractParams,
    window_bp: u64,
) -> Result<(), IoError> {
    let mut by_ref: std::collections::BTreeMap<usize, Vec<(u64, u64)>> =
        std::collections::BTreeMap::new();
    for (ref_id, w) in windows.iter() {
        let end = w.start0 + w.seq.len() as u64;
        by_ref.entry(*ref_id).or_default().push((w.start0, end));
    }
    let jobs = contig_runs(by_ref, window_bp);
    let map = |rec: &BamRecord| to_frag(rec, p);
    fetch_jobs_in_order(
        readers,
        (&jobs, &map),
        FetchMode::HeadersOnly,
        window_bp,
        |ref_id, recs| {
            let own = |r: &&Frag| usize::try_from(r.ref_id) == Ok(ref_id);
            for f in recs.iter().filter(own).filter_map(|r| r.start_len) {
                // Windows are sorted and disjoint per contig: the one starting at or before it.
                let i = windows.partition_point(|(r, w)| (*r, w.start0) <= (ref_id, f.0));
                if let Some((r, w)) = i.checked_sub(1).and_then(|i| windows.get_mut(i))
                    && *r == ref_id
                    && f.0 + u64::from(f.1) <= w.start0 + w.seq.len() as u64
                {
                    w.frags.push(f);
                }
            }
        },
    )
}

/// Reference windows of the `GC`-rich sinks on the reader's contigs.
fn build_windows(
    header: &crate::bam::BamHeader,
    fasta: &IndexedFasta,
    sinks: &[SinkTract],
    p: &SampleTractParams,
) -> Result<Vec<(usize, FragWindow)>, IoError> {
    let mut out = Vec::new();
    for (chrom, s, e, tracts) in tract_windows(sinks, p) {
        // Sinks name `chr1`; a `1`-named BAM / FASTA resolves through the canonical alias.
        let (Some(ref_id), Some(chrom)) = (
            resolve_bam_contig_id(header, chrom),
            resolve_fasta_contig_name(fasta, chrom),
        ) else {
            continue;
        };
        let Some(len) = fasta.contig_len(chrom) else {
            continue;
        };
        let e = e.min(len);
        // A tract past the contig's end (a sink BED of another assembly's contig) has no window.
        if s >= e {
            continue;
        }
        let seq = fasta.fetch_slice(chrom, s, e)?;
        let frags = Vec::new();
        out.push((
            ref_id,
            FragWindow {
                start0: s,
                seq,
                tracts,
                frags,
            },
        ));
    }
    out.sort_by_key(|(r, w)| (*r, w.start0));
    Ok(out)
}

/// `None` for a long-read input (`tech_hint`, else its header's platform), as the harvest
/// routes no pair to its sinks.
pub(super) fn tally_reader<R: IndexedAlignments + Send>(
    readers: (&mut R, &(impl Fn() -> Result<R, IoError> + Sync)),
    (fasta, sinks, tech_hint): (&IndexedFasta, &[SinkTract], TechMode),
    p: &SampleTractParams,
    window_bp: u64,
) -> Result<Option<FragGcTally>, IoError> {
    let platform = platform_hint_from_header(readers.0.header());
    if resolve_effective_tech(tech_hint, platform).is_long_read() {
        return Ok(None);
    }
    let mut windows = build_windows(readers.0.header(), fasta, sinks, p)?;
    fetch_windows(readers, &mut windows, p, window_bp)?;
    let windows: Vec<FragWindow> = windows.into_iter().map(|w| w.1).collect();
    Ok(Some(tally(&windows, p)))
}

/// The `GC`-rich fragment tally of an indexed `BAM` (or several, pooled), or of a `CRAM` decoded against
/// `reference`; `None` for `stdin`, an unindexed `BAM` (no region fetch) or long reads.
///
/// # Errors
/// Reader, index, `FASTA` or decode failures.
pub fn sample_fragment_gc(
    (paths, reference): (&[PathBuf], &Path),
    tech_hint: TechMode,
    fasta: &IndexedFasta,
    sinks: &[SinkTract],
    (p, window_bp, merge_gap): (&SampleTractParams, u64, u64),
) -> Result<Option<FragGcTally>, IoError> {
    let ctx = (fasta, sinks, tech_hint);
    let [path] = paths else {
        let cfg = (p, window_bp, merge_gap);
        return super::pooled::pooled_fragment_gc((paths, reference), ctx, cfg);
    };
    if path == Path::new("-") {
        return Ok(None);
    }
    if path
        .extension()
        .is_some_and(|e| e.eq_ignore_ascii_case("cram"))
    {
        #[cfg(feature = "cram")]
        {
            let mut reader = crate::cram::CramIndexedReader::open_reusing(path, reference)?;
            let siblings = reader.siblings();
            let open = || siblings.open();
            return tally_reader((&mut reader, &open), ctx, p, window_bp);
        }
        #[cfg(not(feature = "cram"))]
        return Ok(None);
    }
    let _ = reference;
    let reader = match BamIndexedReader::open_reusing(path) {
        Ok(r) => r,
        Err(IoError::MissingIndex(_)) => return Ok(None),
        Err(e) => return Err(e),
    };
    let mut reader = reader.with_merge_gap_bytes(merge_gap);
    let index = reader.index_arc();
    let open = || {
        BamIndexedReader::from_parts(File::open(path)?, Arc::clone(&index))
            .map(|r| r.with_merge_gap_bytes(merge_gap))
    };
    tally_reader((&mut reader, &open), ctx, p, window_bp)
}
