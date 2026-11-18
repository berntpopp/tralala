//! `TRL_DBG` per-locus genotyping wall time: one `slowest_loci` line. Never changes calls; with
//! no diagnostic hook installed nothing is timed or allocated.

use std::collections::BTreeSet;
use std::fmt::Write as _;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::{Duration, Instant};

use super::{LocusHarvestInput, LocusSource};

/// Loci listed on the `slowest_loci` line.
const TOP: usize = 10;

/// Summed wall microseconds per locus index; empty (every call untimed) unless `TRL_DBG` is on.
pub(super) struct LocusClock(Vec<AtomicU64>);

impl LocusClock {
    pub(super) fn new(n: usize) -> Self {
        let on = crate::phase::dbg_enabled();
        Self(
            (0..if on { n } else { 0 })
                .map(|_| AtomicU64::new(0))
                .collect(),
        )
    }

    /// Runs `f`, adding its wall time to locus `i` when timing is on.
    pub(super) fn time<T>(&self, i: usize, f: impl FnOnce() -> T) -> T {
        let Some(slot) = self.0.get(i) else {
            return f();
        };
        let t0 = Instant::now();
        let out = f();
        let us = u64::try_from(t0.elapsed().as_micros()).unwrap_or(u64::MAX);
        slot.fetch_add(us, Ordering::Relaxed);
        out
    }

    /// Emits `slowest_loci loci=N (id:ms:templates) id:ms:templates ...`, slowest first.
    pub(super) fn report<S: LocusSource>(&self, inputs: &[S]) {
        if self.0.is_empty() {
            return;
        }
        let us: Vec<u64> = self.0.iter().map(|a| a.load(Ordering::Relaxed)).collect();
        crate::phase::dbg(|| slowest_line(inputs, &us));
    }
}

/// Distinct primary `qname`s: the templates `max_short_templates` caps.
fn templates(inp: &LocusHarvestInput<'_>) -> usize {
    let primary = inp
        .reads
        .iter()
        .filter(|r| !r.is_secondary() && !r.is_supplementary());
    primary
        .map(|r| r.qname.as_slice())
        .collect::<BTreeSet<_>>()
        .len()
}

/// Sorted by microseconds (descending), ties by locus id, so equal times list deterministically.
fn slowest_line<S: LocusSource>(inputs: &[S], us: &[u64]) -> String {
    let mut rows: Vec<(u64, &S)> = us.iter().copied().zip(inputs).collect();
    rows.sort_by(|a, b| {
        b.0.cmp(&a.0)
            .then_with(|| a.1.locus().id.cmp(&b.1.locus().id))
    });
    let mut line = format!("slowest_loci loci={} (id:ms:templates)", inputs.len());
    for (t, inp) in rows.into_iter().take(TOP) {
        let (id, n) = (&inp.locus().id, inp.with_input(|i| templates(&i)));
        let ms = Duration::from_micros(t).as_secs_f64() * 1e3;
        let _ = write!(line, " {id}:{ms:.3}:{n}");
    }
    line
}

#[cfg(test)]
mod tests {
    use super::{LocusHarvestInput, slowest_line};
    use crate::catalog::parse_trgt_catalog;
    use crate::genotype::types::{LocusRefContext, RawReadRecord};

    #[test]
    fn slowest_first_equal_times_by_id_templates_by_qname() -> Result<(), crate::error::CoreError> {
        let bed = "c\t10\t13\tID=B;MOTIFS=A;STRUC=(A)n\nc\t10\t13\tID=A;MOTIFS=A;STRUC=(A)n\n\
                   c\t10\t13\tID=C;MOTIFS=A;STRUC=(A)n\n";
        let loci = parse_trgt_catalog(bed)?;
        let ctx = LocusRefContext::from_window(&loci[0], 0, &[b'A'; 30])?;
        let read = |q: &[u8], flag| RawReadRecord {
            qname: q.to_vec(),
            flag,
            ..RawReadRecord::default()
        };
        let reads = [
            read(b"t1", 0x41),
            read(b"t1", 0x81),
            read(b"t2", 0),
            read(b"t3", 0x100),
        ];
        let inputs: Vec<_> = loci
            .iter()
            .map(|locus| LocusHarvestInput {
                locus,
                ref_ctx: &ctx,
                reads: &reads,
            })
            .collect();
        let line = slowest_line(&inputs, &[1_500, 1_500, 2_000_250]);
        assert_eq!(
            line,
            "slowest_loci loci=3 (id:ms:templates) C:2000.250:2 A:1.500:2 B:1.500:2"
        );
        Ok(())
    }
}
