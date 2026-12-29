//! Several indexed inputs of one sample read as one ([`Pooled`], #77): `call -r a.bam -r b.bam`.
//!
//! Every fetch goes to each input; the records are merged in `(position, input)` order and a
//! read seen in an earlier input is dropped, so the harvest (locus fetch, mate rescue, sinks,
//! off-target, sex counts, `GC` tally) sees one pooled, deduplicated read set. Inputs are taken
//! in sorted path order: output does not depend on the order given (but the sample name, the
//! first input's).

use std::fs::File;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

use rustc_hash::FxHashSet;
use tralala_core::catalog::LocusSpec;
use tralala_core::genotype::sink_gate::RescueGuardParams;
use tralala_core::genotype::{AssayMode, TechMode};

use super::bam_convert::{SexIndexCounts, platform_hint_from_header};
use super::source::{FetchJob, IndexedAlignments, LiteFilter};
use super::{
    HarvestedDataset, SinkSweep, SinkTract, check_bam_contig_lengths, harvest_indexed_bam,
    prepare_loci_and_contigs, resolve_effective_tech,
};
use crate::bam::{BamHeader, BamIndexedReader, BamRecord};
use crate::error::IoError;
use crate::fasta::IndexedFasta;

/// One pooled input's record counts over every fetch of the run.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct InputReads {
    /// The input as given.
    pub path: PathBuf,
    /// Records fetched from it.
    pub fetched: u64,
    /// Of those, records an earlier input (sorted path order) already held: counted once.
    pub duplicates: u64,
}

/// Flags telling a template's records apart: first/second mate, secondary, supplementary.
const KEY_FLAGS: u16 = 0x40 | 0x80 | 0x100 | 0x800;
/// Secondary or supplementary: a template may have several such records per mate.
const NON_PRIMARY: u16 = 0x100 | 0x800;
/// Each input's tag sits in the top byte of its `BAM` virtual offsets (files under 1 TiB).
const TAG_SHIFT: u32 = 56;
const MAX_INPUTS: usize = 1 << (64 - TAG_SHIFT);

/// What makes records of two inputs the same read: name, mate/secondary/supplementary flags,
/// and for a non-primary record its position.
type ReadKey = (Box<[u8]>, u16, i32);

fn read_key(rec: &BamRecord) -> ReadKey {
    let flags = rec.flag & KEY_FLAGS;
    let pos = if flags & NON_PRIMARY == 0 {
        -1
    } else {
        rec.pos0
    };
    (rec.qname.as_slice().into(), flags, pos)
}

/// Per input: `[fetched, duplicates]`, shared by a pool and its siblings.
type Counters = Arc<[[AtomicU64; 2]]>;

fn count(counts: &Counters, input: usize, fresh: bool) {
    if let Some(c) = counts.get(input) {
        c[0].fetch_add(1, Ordering::Relaxed);
        c[1].fetch_add(u64::from(!fresh), Ordering::Relaxed);
    }
}

/// The inputs (sorted paths) of one sample behind one [`IndexedAlignments`].
pub(crate) struct Pooled<R> {
    inputs: Vec<R>,
    paths: Vec<PathBuf>,
    /// The first input given: its header names the sample and platform.
    primary: usize,
    header: BamHeader,
    counts: Counters,
}

impl<R: IndexedAlignments> Pooled<R> {
    /// Errors unless every input has the primary's reference contigs (names, lengths, order).
    fn new(
        inputs: Vec<R>,
        (paths, primary): (&[PathBuf], usize),
        counts: &Counters,
    ) -> Result<Self, IoError> {
        let contigs = |r: &R| -> Vec<(String, u64)> {
            r.header()
                .contigs()
                .iter()
                .map(|c| (c.name.clone(), c.len))
                .collect()
        };
        let (Some(first), Some(head)) = (inputs.get(primary), paths.get(primary)) else {
            return Err(IoError::PooledInputs("no --reads input".to_owned()));
        };
        let want = contigs(first);
        if let Some((p, _)) = paths.iter().zip(&inputs).find(|(_, r)| contigs(r) != want) {
            return Err(IoError::PooledInputs(format!(
                "'{}' and '{}' have different reference contigs (names, lengths or order); pool only runs aligned to one reference",
                head.display(),
                p.display()
            )));
        }
        Ok(Self {
            header: first.header().clone(),
            inputs,
            paths: paths.to_vec(),
            primary,
            counts: Arc::clone(counts),
        })
    }

    fn primary_path(&self) -> PathBuf {
        self.paths.get(self.primary).cloned().unwrap_or_default()
    }

    fn input_reads(&self) -> Vec<InputReads> {
        let load = |c: &AtomicU64| c.load(Ordering::Relaxed);
        self.paths
            .iter()
            .zip(self.counts.iter())
            .map(|(p, c)| InputReads {
                path: p.clone(),
                fetched: load(&c[0]),
                duplicates: load(&c[1]),
            })
            .collect()
    }

    /// `fetch` of every input, merged: `(position, input)` order, a read's first record kept.
    fn fetch_each<T>(
        &mut self,
        mut fetch: impl FnMut(&mut R) -> Result<Vec<(i32, ReadKey, T)>, IoError>,
    ) -> Result<Vec<T>, IoError> {
        let mut all = Vec::new();
        for (i, r) in self.inputs.iter_mut().enumerate() {
            all.extend(fetch(r)?.into_iter().map(|(p, k, t)| (p, i, k, t)));
        }
        // Stable: each input's own (coordinate) order holds among equal positions.
        all.sort_by_key(|r| (r.0, r.1));
        let mut seen = FxHashSet::default();
        Ok(all
            .into_iter()
            .filter_map(|(_, i, key, t)| {
                let fresh = seen.insert(key);
                count(&self.counts, i, fresh);
                fresh.then_some(t)
            })
            .collect())
    }
}

impl<R: IndexedAlignments> IndexedAlignments for Pooled<R> {
    fn header(&self) -> &BamHeader {
        &self.header
    }
    fn fetch_intervals_by_id(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
    ) -> Result<Vec<BamRecord>, IoError> {
        self.fetch_intervals_map(ref_id, intervals, &BamRecord::clone)
    }
    fn fetch_intervals_map<T: Send>(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
        map: &(impl Fn(&BamRecord) -> T + Sync),
    ) -> Result<Vec<T>, IoError> {
        let keyed = |rec: &BamRecord| (rec.pos0, read_key(rec), map(rec));
        self.fetch_each(|r| r.fetch_intervals_map(ref_id, intervals, &keyed))
    }
    fn fetch_intervals_lite<T: Send>(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
        map: &(impl Fn(&BamRecord) -> Option<T> + Sync),
        filter: LiteFilter<'_>,
    ) -> Result<Vec<T>, IoError> {
        // Dropped only after the merge: a read's first record decides, kept or not.
        let keyed = |rec: &BamRecord| Some((rec.pos0, read_key(rec), map(rec)));
        let safe = LiteFilter {
            skip: None,
            drop_skipped: false,
            ..filter
        };
        let merged = self.fetch_each(|r| r.fetch_intervals_lite(ref_id, intervals, &keyed, safe));
        Ok(merged?.into_iter().flatten().collect())
    }
    fn prefers_two_pass_probe(&self) -> bool {
        self.inputs
            .iter()
            .any(IndexedAlignments::prefers_two_pass_probe)
    }
    fn prepare_jobs(&self, jobs: &[FetchJob]) {
        for r in &self.inputs {
            r.prepare_jobs(jobs);
        }
    }
    fn clear_jobs(&self) {
        for r in &self.inputs {
            r.clear_jobs();
        }
    }
    fn for_each_unplaced<F>(&mut self, mut on_record: F) -> Result<u64, IoError>
    where
        F: FnMut(&BamRecord) -> Result<(), IoError>,
    {
        let (mut seen, mut visited) = (FxHashSet::default(), 0);
        let last = self.inputs.len().saturating_sub(1);
        for (i, r) in self.inputs.iter_mut().enumerate() {
            visited += r.for_each_unplaced(|rec| {
                let fresh = if i == last {
                    !seen.contains(&read_key(rec))
                } else {
                    seen.insert(read_key(rec))
                };
                count(&self.counts, i, fresh);
                if fresh { on_record(rec) } else { Ok(()) }
            })?;
        }
        Ok(visited)
    }
    fn for_each_unplaced_lite<F>(
        &mut self,
        whole: &(impl Fn(&[u8]) -> bool + Sync),
        mut on_record: F,
    ) -> Result<u64, IoError>
    where
        F: FnMut(&BamRecord) -> Result<(), IoError>,
    {
        let (mut seen, mut visited) = (FxHashSet::default(), 0);
        let last = self.inputs.len().saturating_sub(1);
        for (i, r) in self.inputs.iter_mut().enumerate() {
            visited += r.for_each_unplaced_lite(whole, |rec| {
                let fresh = if i == last {
                    !seen.contains(&read_key(rec))
                } else {
                    seen.insert(read_key(rec))
                };
                count(&self.counts, i, fresh);
                if fresh { on_record(rec) } else { Ok(()) }
            })?;
        }
        Ok(visited)
    }
    fn set_nested_parallel(&mut self, allow: bool) {
        for r in &mut self.inputs {
            r.set_nested_parallel(allow);
        }
    }
    /// Mapped reads summed over the inputs (contig lengths once); `None` if one input has none.
    fn index_sex_counts(&self) -> Option<SexIndexCounts> {
        let add = |a: (u64, u64), b: (u64, u64)| (a.0, a.1 + b.1);
        let mut counts = self.inputs.iter().map(R::index_sex_counts);
        let first = counts.next()??;
        counts.try_fold(first, |mut acc, c| {
            let c = c?;
            for (a, b) in acc.autosomes.iter_mut().zip(c.autosomes) {
                *a = add(*a, b);
            }
            (acc.x, acc.y) = (add(acc.x, c.x), add(acc.y, c.y));
            Some(acc)
        })
    }
    fn estimate_records(
        &self,
        ref_id: usize,
        iv: (u64, u64),
        p: &RescueGuardParams,
    ) -> Option<f64> {
        self.inputs
            .iter()
            .map(|r| r.estimate_records(ref_id, iv, p))
            .sum()
    }
    fn pools_alignments(&self) -> bool {
        true
    }
    fn calibrated_guard(&self, p: &RescueGuardParams) -> RescueGuardParams {
        self.inputs.first().map_or(*p, |r| r.calibrated_guard(p))
    }
}

/// `paths` sorted, with the index of the first one given, and their virtual offset tags.
fn canonical(paths: &[PathBuf]) -> Result<(Vec<PathBuf>, usize), IoError> {
    if paths.len() > MAX_INPUTS {
        return Err(IoError::PooledInputs(format!(
            "at most {MAX_INPUTS} --reads inputs"
        )));
    }
    let mut sorted = paths.to_vec();
    sorted.sort();
    let primary = paths
        .first()
        .and_then(|p| sorted.iter().position(|q| q == p));
    Ok((sorted, primary.unwrap_or(0)))
}

fn offset_tag(input: usize) -> u64 {
    u64::try_from(input).unwrap_or(0) << TAG_SHIFT
}

fn counters(n: usize) -> Counters {
    (0..n)
        .map(|_| [AtomicU64::new(0), AtomicU64::new(0)])
        .collect()
}

/// The `BAM` pool of `paths` and an opener of its siblings (sharing the parsed indexes).
#[expect(
    clippy::type_complexity,
    reason = "an `impl Fn` opener has no nameable type"
)]
fn open_bam_pool(
    paths: &[PathBuf],
    merge_gap: u64,
    reuse: bool,
) -> Result<
    (
        Pooled<BamIndexedReader>,
        impl Fn() -> Result<Pooled<BamIndexedReader>, IoError> + Sync,
    ),
    IoError,
> {
    let (paths, primary) = canonical(paths)?;
    let counts = counters(paths.len());
    let mut inputs = Vec::with_capacity(paths.len());
    for (i, p) in paths.iter().enumerate() {
        let open_res = if reuse {
            BamIndexedReader::open_reusing(p)
        } else {
            BamIndexedReader::open(p)
        };
        let r = open_res.map_err(|e| match e {
            IoError::MissingIndex(_) => IoError::PooledInputs(format!(
                "{e}; every one of several --reads inputs must be indexed"
            )),
            e => e,
        })?;
        inputs.push(
            r.with_merge_gap_bytes(merge_gap)
                .with_offset_tag(offset_tag(i)),
        );
    }
    let indexes: Vec<_> = inputs.iter().map(BamIndexedReader::index_arc).collect();
    let pool = Pooled::new(inputs, (&paths, primary), &counts)?;
    let open = move || {
        let inputs = paths
            .iter()
            .zip(&indexes)
            .enumerate()
            .map(|(i, (p, index))| {
                BamIndexedReader::from_parts(File::open(p)?, Arc::clone(index)).map(|r| {
                    r.with_merge_gap_bytes(merge_gap)
                        .with_offset_tag(offset_tag(i))
                })
            });
        Pooled::new(
            inputs.collect::<Result<_, _>>()?,
            (&paths, primary),
            &counts,
        )
    };
    Ok((pool, open))
}

/// The `CRAM` pool of `paths` (decoded against `fasta_path`) and an opener of its siblings.
/// `CRAM` record offsets hash the record, so they need no tag.
#[expect(
    clippy::type_complexity,
    reason = "an `impl Fn` opener has no nameable type"
)]
#[cfg(feature = "cram")]
fn open_cram_pool(
    paths: &[PathBuf],
    fasta_path: &Path,
    reuse: bool,
) -> Result<
    (
        Pooled<crate::cram::CramIndexedReader>,
        impl Fn() -> Result<Pooled<crate::cram::CramIndexedReader>, IoError> + Sync,
    ),
    IoError,
> {
    let (paths, primary) = canonical(paths)?;
    let counts = counters(paths.len());
    let inputs = paths
        .iter()
        .map(|p| {
            if reuse {
                crate::cram::CramIndexedReader::open_reusing(p, fasta_path)
            } else {
                crate::cram::CramIndexedReader::open(p, fasta_path)
            }
        })
        .collect::<Result<Vec<_>, _>>()?;
    let siblings: Vec<_> = inputs
        .iter()
        .map(crate::cram::CramIndexedReader::siblings)
        .collect();
    let pool = Pooled::new(inputs, (&paths, primary), &counts)?;
    let open = move || {
        let inputs = siblings.iter().map(crate::cram::CramSiblings::open);
        Pooled::new(
            inputs.collect::<Result<_, _>>()?,
            (&paths, primary),
            &counts,
        )
    };
    Ok((pool, open))
}

/// `true` for all-`CRAM` `paths`, `false` for all-`BAM`; an error for a mix.
fn all_cram(paths: &[PathBuf]) -> Result<bool, IoError> {
    let cram = |p: &PathBuf| {
        p.extension()
            .is_some_and(|e| e.eq_ignore_ascii_case("cram"))
    };
    match (paths.iter().all(cram), paths.iter().any(cram)) {
        (all, any) if all == any => Ok(all),
        _ => Err(IoError::PooledInputs(
            "several --reads inputs must be all BAM or all CRAM".to_owned(),
        )),
    }
}

#[cfg(not(feature = "cram"))]
fn cram_unsupported() -> IoError {
    IoError::PooledInputs("CRAM input, but this build has no `cram` feature".to_owned())
}

/// [`super::harvest_bam_loci`] / [`super::harvest_cram_loci`] over several indexed inputs of
/// one sample (`paths`, all `BAM` or all `CRAM`), with each input's read counts.
///
/// # Errors
/// An unindexed input, a mix of `BAM` and `CRAM`, inputs on different references, or any
/// reader, index, `FASTA` or decode failure.
pub fn harvest_pooled_loci(
    (paths, fasta_path): (&[PathBuf], &Path),
    fasta: &IndexedFasta,
    raw_loci: &[LocusSpec],
    hints: (TechMode, AssayMode),
    sweep: SinkSweep<'_>,
) -> Result<(HarvestedDataset, Vec<InputReads>), IoError> {
    if all_cram(paths)? {
        #[cfg(feature = "cram")]
        {
            let (mut pool, open) = open_cram_pool(paths, fasta_path, false)?;
            return harvest_pool((&mut pool, &open), (fasta, raw_loci, hints), &sweep);
        }
        #[cfg(not(feature = "cram"))]
        return Err(cram_unsupported());
    }
    let _ = fasta_path;
    let (mut pool, open) = open_bam_pool(paths, sweep.model.io_merge_gap_bytes, false)?;
    let index_notes = pool.inputs.iter().filter_map(BamIndexedReader::index_note);
    let index_notes: Vec<String> = index_notes.map(str::to_owned).collect();
    let (mut ds, counts) = harvest_pool((&mut pool, &open), (fasta, raw_loci, hints), &sweep)?;
    ds.notes.splice(0..0, index_notes);
    Ok((ds, counts))
}

fn harvest_pool<R: IndexedAlignments + Send>(
    (pool, open): (
        &mut Pooled<R>,
        &(impl Fn() -> Result<Pooled<R>, IoError> + Sync),
    ),
    (fasta, raw_loci, (tech_hint, assay)): (&IndexedFasta, &[LocusSpec], (TechMode, AssayMode)),
    sweep: &SinkSweep<'_>,
) -> Result<(HarvestedDataset, Vec<InputReads>), IoError> {
    let platform_hint = platform_hint_from_header(pool.header());
    let effective_tech = resolve_effective_tech(tech_hint, platform_hint);
    let prep = prepare_loci_and_contigs(raw_loci, fasta, effective_tech)?;
    check_bam_contig_lengths(pool.header(), &prep.loci, fasta)?;
    let primary = pool.primary_path();
    let tech = (effective_tech, platform_hint, assay);
    let ds = harvest_indexed_bam(&primary, (&mut *pool, open), prep, tech, sweep)?;
    Ok((ds, pool.input_reads()))
}

/// [`super::frag_gc::sample_fragment_gc`] over the pooled inputs.
pub(crate) fn pooled_fragment_gc(
    (paths, reference): (&[PathBuf], &Path),
    (fasta, sinks, tech_hint): (&IndexedFasta, &[SinkTract], TechMode),
    (p, window_bp, merge_gap): (
        &tralala_core::genotype::tract_survival::SampleTractParams,
        u64,
        u64,
    ),
) -> Result<Option<tralala_core::genotype::tract_survival::FragGcTally>, IoError> {
    let ctx = (fasta, sinks, tech_hint);
    if all_cram(paths)? {
        #[cfg(feature = "cram")]
        {
            let (mut pool, open) = open_cram_pool(paths, reference, true)?;
            return super::frag_gc::tally_reader((&mut pool, &open), ctx, p, window_bp);
        }
        #[cfg(not(feature = "cram"))]
        return Err(cram_unsupported());
    }
    let _ = reference;
    let (mut pool, open) = open_bam_pool(paths, merge_gap, true)?;
    super::frag_gc::tally_reader((&mut pool, &open), ctx, p, window_bp)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn read_key_tells_mates_and_non_primary_records_apart() {
        let rec = |flag, pos0| BamRecord {
            qname: b"t1".to_vec(),
            flag,
            pos0,
            ..BamRecord::default()
        };
        // The same primary mate at another position (realigned) is the same read.
        assert_eq!(read_key(&rec(0x41, 10)), read_key(&rec(0x41 | 0x20, 99)));
        assert_ne!(read_key(&rec(0x41, 10)), read_key(&rec(0x81, 10)));
        assert_ne!(read_key(&rec(0x841, 10)), read_key(&rec(0x841, 500)));
        assert_ne!(read_key(&rec(0x841, 10)), read_key(&rec(0x41, 10)));
    }

    #[test]
    fn canonical_sorts_paths_and_keeps_the_first_given() -> Result<(), IoError> {
        let p = |s: &str| PathBuf::from(s);
        let (sorted, primary) = canonical(&[p("b.bam"), p("a.bam"), p("c.bam")])?;
        assert_eq!(sorted, [p("a.bam"), p("b.bam"), p("c.bam")]);
        assert_eq!(primary, 1);
        assert!(all_cram(&[p("a.bam"), p("b.cram")]).is_err());
        assert!(all_cram(&[p("a.CRAM"), p("b.cram")])?);
        Ok(())
    }
}
