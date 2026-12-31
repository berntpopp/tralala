//! Order-preserving parallel map of decoded records in bounded batches.

use rayon::prelude::*;

use super::BamRecord;

/// Records held before a batch is mapped: bounds a reader's decoded records while the map of a
/// dense pileup still spreads over the `rayon` pool.
const MAP_BATCH_RECORDS: usize = 4_096;
/// Sequence-base budget per batch so long reads (`HiFi`/`ONT`) stay bounded in memory.
const MAP_BATCH_BASES: usize = 4 << 20;

/// Collects `map` of each pushed record, in push order, whatever the thread count; a record
/// `map` takes to `None` is dropped.
pub(crate) struct MapBatch<'m, T, F> {
    buf: Vec<BamRecord>,
    bases: usize,
    out: Vec<T>,
    map: &'m F,
    parallel: bool,
}

impl<'m, T: Send, F: Fn(&BamRecord) -> Option<T> + Sync> MapBatch<'m, T, F> {
    pub(crate) fn new(map: &'m F, nested: bool) -> Self {
        Self {
            buf: Vec::new(),
            bases: 0,
            out: Vec::new(),
            map,
            parallel: nested && rayon::current_num_threads() > 1,
        }
    }

    pub(crate) fn push(&mut self, rec: &BamRecord) {
        if !self.parallel {
            if let Some(item) = (self.map)(rec) {
                self.out.push(item);
            }
            return;
        }
        self.bases += rec.seq.len();
        self.buf.push(rec.clone());
        if self.buf.len() == MAP_BATCH_RECORDS || self.bases >= MAP_BATCH_BASES {
            self.flush();
        }
    }

    fn flush(&mut self) {
        if self.buf.is_empty() {
            return;
        }
        let map = self.map;
        self.out.par_extend(self.buf.par_iter().filter_map(map));
        self.buf.clear();
        self.bases = 0;
    }

    pub(crate) fn finish(mut self) -> Vec<T> {
        self.flush();
        self.out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mapped_batches_keep_push_order_and_drop_none_at_any_thread_count() {
        let recs: Vec<BamRecord> = (0..10_000)
            .map(|pos0| BamRecord {
                pos0,
                ..BamRecord::default()
            })
            .collect();
        let run = |threads| {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap();
            pool.install(|| {
                let pos = |r: &BamRecord| Some(r.pos0).filter(|p| p % 7 != 0);
                let mut b = MapBatch::new(&pos, true);
                for r in &recs {
                    b.push(r);
                }
                b.finish()
            })
        };
        let want: Vec<i32> = (0..10_000).filter(|p| p % 7 != 0).collect();
        assert_eq!(run(1), want);
        assert_eq!(run(8), want);
    }
}
