//! Single-pass inputs (`FASTQ`, unindexed `BAM`) scored on every thread: one batch is read while
//! the one before is scored, and scores are used strictly in input order, so the output does
//! not depend on the thread count. At most two batches are held.

use crate::error::IoError;

/// Reads per batch: a memory bound only; the output does not depend on it.
pub(crate) const BATCH_READS: usize = 16_384;
/// Bases per batch, so long reads stay bounded in memory.
pub(crate) const BATCH_BASES: usize = 32 << 20;

/// `read` fills a cleared batch, returning whether more may follow; `score` maps a batch to its
/// scores (in parallel); `consume` takes each batch with its scores, in input order.
///
/// # Errors
/// The first error of `read`, once every batch before it was consumed.
pub(crate) fn for_each_batch<B: Default + Send + Sync, S: Send>(
    mut read: impl FnMut(&mut B) -> Result<bool, IoError> + Send,
    score: impl Fn(&B) -> S + Sync,
    mut consume: impl FnMut(&B, S),
) -> Result<(), IoError> {
    let (mut current, mut next) = (B::default(), B::default());
    let mut more = read(&mut current)?;
    loop {
        let read_next = || if more { read(&mut next) } else { Ok(false) };
        let (scores, read_more) = rayon::join(|| score(&current), read_next);
        consume(&current, scores);
        if !more {
            return Ok(());
        }
        more = read_more?;
        std::mem::swap(&mut current, &mut next);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Batches of three numbers below `n`; an error on reaching `fail`.
    fn run(threads: usize, n: u32, fail: Option<u32>) -> (Vec<u32>, bool) {
        let (mut at, mut out) = (0, Vec::new());
        let read = |b: &mut Vec<u32>| {
            b.clear();
            while b.len() < 3 && at < n {
                if Some(at) == fail {
                    return Err(IoError::InvalidFastq("bad".to_owned()));
                }
                b.push(at);
                at += 1;
            }
            Ok(at < n)
        };
        let score = |b: &Vec<u32>| b.iter().map(|x| x * 2).collect::<Vec<_>>();
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        let done = pool.install(|| for_each_batch(read, score, |_, s| out.extend(s)));
        (out, done.is_ok())
    }

    #[test]
    fn every_batch_is_used_once_in_input_order_at_any_thread_count() {
        for threads in [1, 4] {
            for n in [0, 1, 3, 4, 100] {
                let want: Vec<u32> = (0..n).map(|x| x * 2).collect();
                assert_eq!(run(threads, n, None), (want, true), "{threads} {n}");
            }
            let (out, ok) = run(threads, 100, Some(7));
            assert_eq!((out, ok), (vec![0, 2, 4, 6, 8, 10], false));
        }
    }
}
