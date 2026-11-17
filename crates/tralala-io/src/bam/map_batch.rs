//! Order-preserving parallel map of decoded records in bounded batches.

use rayon::prelude::*;

use super::BamRecord;

/// Records held before a batch is mapped: bounds a reader's decoded records while the map of a
/// dense pileup still spreads over the `rayon` pool.
const MAP_BATCH_RECORDS: usize = 4_096;

/// Collects `map` of each pushed record, in push order, whatever the thread count.
pub(crate) struct MapBatch<'m, T, F> {
    buf: Vec<BamRecord>,
    out: Vec<T>,
    map: &'m F,
}

impl<'m, T: Send, F: Fn(&BamRecord) -> T + Sync> MapBatch<'m, T, F> {
    pub(crate) const fn new(map: &'m F) -> Self {
        Self {
            buf: Vec::new(),
            out: Vec::new(),
            map,
        }
    }

    pub(crate) fn push(&mut self, rec: &BamRecord) {
        self.buf.push(rec.clone());
        if self.buf.len() == MAP_BATCH_RECORDS {
            self.flush();
        }
    }

    fn flush(&mut self) {
        let map = self.map;
        self.out.par_extend(self.buf.par_iter().map(map));
        self.buf.clear();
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
    fn mapped_batches_keep_push_order_at_any_thread_count() {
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
                let pos = |r: &BamRecord| r.pos0;
                let mut b = MapBatch::new(&pos);
                for r in &recs {
                    b.push(r);
                }
                b.finish()
            })
        };
        let want: Vec<i32> = (0..10_000).collect();
        assert_eq!(run(1), want);
        assert_eq!(run(8), want);
    }
}
