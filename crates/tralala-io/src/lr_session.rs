//! Persistent long-read `CRAM` container-major parallel streaming with bounded RSS (`P2`).
//!
//! Instead of slicing a batch into narrow 64-locus `FetchJob`s (leaving cores idle and re-decoding
//! boundary containers across sub-batches), each `CRAM` container overlapping a batch's locus spans
//! is read via a pooled `SeekBufGuard`, decoded in parallel waves with `DecodeFilter::Intervals`
//! (except the single trailing boundary container cached for the next sub-batch), placed into
//! compact `HeldRead`s inside the worker, and dropped immediately before returning.

#[cfg(feature = "cram")]
mod cram_stream {
    use std::io::{Seek as _, SeekFrom};
    use std::path::Path;
    use std::sync::atomic::{AtomicUsize, Ordering};
    use std::sync::{Arc, Mutex};

    use rayon::prelude::*;
    use rustc_hash::FxHashSet;

    use tralala_core::genotype::{HeldRead, ReadBag};

    use crate::bam::BamRecord;
    use crate::bgzf::VirtualOffset;
    use crate::cram::cram_io::{
        DecodedContainer, RawContainer, SeekBuf, read_raw_container, run_ends,
    };
    use crate::cram::{CramIndexedReader, overlaps_any};
    use crate::cram_lite::DecodeFilter;
    use crate::error::IoError;
    use crate::harvest::coalesce_genomic_intervals;

    /// Maximum concurrent container workers (keeps peak RSS strictly `< 1.5 GB` while each
    /// worker holds at most one filtered container at a time, drops raw bytes before placement,
    /// and drops the decoded container immediately after `place`).
    const MAX_CONTAINERS_IN_FLIGHT: usize = 8;

    /// Reusable [`SeekBuf`] checked out from a shared pool and returned on drop.
    pub(crate) struct SeekBufGuard {
        buf: Option<SeekBuf>,
        pool: Arc<Mutex<Vec<SeekBuf>>>,
    }

    impl SeekBufGuard {
        pub(crate) fn checkout(
            path: &Path,
            pool: &Arc<Mutex<Vec<SeekBuf>>>,
        ) -> Result<Self, IoError> {
            let existing = pool.lock().ok().and_then(|mut p| p.pop());
            let buf = match existing {
                Some(b) => b,
                None => SeekBuf::open(path)?,
            };
            Ok(Self {
                buf: Some(buf),
                pool: Arc::clone(pool),
            })
        }

        pub(crate) fn read_container(
            &mut self,
            offset: u64,
            end: Option<u64>,
        ) -> Result<Option<RawContainer>, IoError> {
            let Some(buf) = self.buf.as_mut() else {
                return Ok(None);
            };
            buf.set_fill_end(end);
            buf.seek(SeekFrom::Start(offset))?;
            Ok(read_raw_container(buf)?)
        }
    }

    impl Drop for SeekBufGuard {
        fn drop(&mut self) {
            if let Some(buf) = self.buf.take()
                && let Ok(mut pool) = self.pool.lock()
                && pool.len() < 32
            {
                pool.push(buf);
            }
        }
    }

    type PlacedBatch = Vec<(VirtualOffset, Vec<(usize, HeldRead)>)>;

    /// Fetches all contigs in `intervals_by_ref` from `reader` using container-major parallel
    /// waves with in-worker `place` and immediate container drop. Returns `None` when
    /// `own_codecs` is disabled (test-only `noodles` fallback).
    pub(crate) fn fetch_loci_container_major(
        reader: &mut CramIndexedReader,
        intervals_by_ref: &[(usize, Vec<(u64, u64)>)],
        place: &(impl Fn(usize, &BamRecord) -> Vec<(usize, HeldRead)> + Sync),
        locus_count: usize,
    ) -> Option<Result<Vec<ReadBag>, IoError>> {
        if !reader.own_codecs {
            return None;
        }
        Some(run_container_major(
            reader,
            intervals_by_ref,
            place,
            locus_count,
        ))
    }

    fn run_container_major(
        reader: &CramIndexedReader,
        intervals_by_ref: &[(usize, Vec<(u64, u64)>)],
        place: &(impl Fn(usize, &BamRecord) -> Vec<(usize, HeldRead)> + Sync),
        locus_count: usize,
    ) -> Result<Vec<ReadBag>, IoError> {
        if reader.has_span_zero() {
            let limits: Vec<(usize, u64)> = intervals_by_ref
                .iter()
                .filter_map(|(rid, ivs)| ivs.iter().map(|&(_, e)| e).max().map(|m| (*rid, m)))
                .collect();
            reader.resolve_span_zero(&limits);
        }
        let mut locus_reads = vec![ReadBag::default(); locus_count];
        let wave_size = rayon::current_num_threads().clamp(1, MAX_CONTAINERS_IN_FLIGHT);
        for (ref_id, raw_ivs) in intervals_by_ref {
            fetch_contig_containers(
                reader,
                (*ref_id, raw_ivs),
                place,
                wave_size,
                &mut locus_reads,
            )?;
        }
        Ok(locus_reads)
    }

    fn merge_wave(
        results: Vec<(bool, PlacedBatch)>,
        seen: &mut FxHashSet<VirtualOffset>,
        locus_reads: &mut [ReadBag],
    ) -> (usize, usize) {
        let (mut decoded, mut kept) = (0_usize, 0_usize);
        for (fresh, batch) in results {
            decoded += usize::from(fresh);
            for (voff, copies) in batch {
                if !seen.insert(voff) {
                    continue;
                }
                kept += 1;
                for (idx, held) in copies {
                    locus_reads[idx].push_held(held);
                }
            }
        }
        (decoded, kept)
    }

    fn fetch_contig_containers(
        reader: &CramIndexedReader,
        (ref_id, raw_ivs): (usize, &[(u64, u64)]),
        place: &(impl Fn(usize, &BamRecord) -> Vec<(usize, HeldRead)> + Sync),
        max_workers: usize,
        locus_reads: &mut [ReadBag],
    ) -> Result<(), IoError> {
        let exact = coalesce_genomic_intervals(raw_ivs, 0);
        let offsets = reader.planned_offsets(ref_id, &exact);
        if offsets.is_empty() {
            return Ok(());
        }
        let ends = run_ends(reader.index_starts(), &offsets);
        let n = offsets.len();
        let plan: Vec<(u64, Option<u64>)> = offsets.into_iter().zip(ends).collect();
        let next = AtomicUsize::new(0);
        let workers = max_workers.min(n).max(1);
        let per_worker: Vec<Vec<(usize, bool, PlacedBatch)>> = (0..workers)
            .into_par_iter()
            .map(|_| {
                let mut local = Vec::new();
                loop {
                    let ci = next.fetch_add(1, Ordering::Relaxed);
                    let Some(&(offset, end)) = plan.get(ci) else {
                        break;
                    };
                    let (fresh, placed) = process_one_container(
                        reader,
                        (ci, n, offset, end),
                        (ref_id, &exact),
                        place,
                    )?;
                    local.push((ci, fresh, placed));
                }
                Ok(local)
            })
            .collect::<Result<_, IoError>>()?;
        let mut all: Vec<(usize, bool, PlacedBatch)> = per_worker.into_iter().flatten().collect();
        all.sort_unstable_by_key(|(ci, _, _)| *ci);
        let mut seen = FxHashSet::default();
        let results: Vec<(bool, PlacedBatch)> = all.into_iter().map(|(_, f, b)| (f, b)).collect();
        let (decoded, kept_recs) = merge_wave(results, &mut seen, locus_reads);
        crate::io_stats::add_fetch(decoded);
        crate::io_stats::add_records(None, kept_recs);
        Ok(())
    }

    fn process_one_container(
        reader: &CramIndexedReader,
        (ci, total, offset, end): (usize, usize, u64, Option<u64>),
        (ref_id, exact): (usize, &[(u64, u64)]),
        place: &(impl Fn(usize, &BamRecord) -> Vec<(usize, HeldRead)> + Sync),
    ) -> Result<(bool, PlacedBatch), IoError> {
        let is_trailing = ci + 1 == total;
        let (container, fresh) = if let Some(cached) = reader.cached_container(offset) {
            (cached, false)
        } else {
            let mut guard = reader.shared.take_seek_buf()?;
            let raw = guard.read_container(offset, end)?.ok_or_else(|| {
                IoError::InvalidIndex(
                    "no container at a .crai offset; re-index the CRAM".to_owned(),
                )
            })?;
            drop(guard);
            let want = (!is_trailing).then_some(DecodeFilter::Intervals(ref_id, exact, None));
            let decoded: Arc<DecodedContainer> =
                Arc::from(reader.decode_full_filtered(&raw, want)?);
            drop(raw);
            if is_trailing {
                reader.cache_trailing(offset, &decoded);
            }
            (decoded, true)
        };
        let hit = |id: Option<usize>, span: Option<(u64, u64)>| {
            id == Some(ref_id) && span.is_some_and(|s| overlaps_any(s, exact))
        };
        let mut placed = Vec::new();
        reader.for_each_hit_ref(&container, hit, |_, rec| {
            if rec.duplex_code() != Some(-1) {
                let copies = place(ref_id, rec);
                if !copies.is_empty() {
                    placed.push((rec.virtual_offset, copies));
                }
            }
            Ok(())
        })?;
        drop(container);
        Ok((fresh, placed))
    }
}

#[cfg(feature = "cram")]
pub(crate) use cram_stream::{SeekBufGuard, fetch_loci_container_major};
