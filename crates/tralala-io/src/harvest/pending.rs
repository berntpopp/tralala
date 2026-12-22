//! Reads waiting for their mate, bounded in memory: what cannot pair any more goes first, then
//! the oldest, whatever the hash order or thread count.

use rustc_hash::FxHashMap;

use crate::bam::{BamHeader, BamRecord};

/// Reads kept waiting at once (per map).
pub(crate) const MAX_PENDING_MATES: usize = 262_144;

/// Position of a read in a coordinate-sorted file: contig, then start, unplaced reads last.
fn file_order(ref_id: i32, pos0: i32) -> u64 {
    match (u32::try_from(ref_id), u32::try_from(pos0)) {
        (Ok(id), Ok(pos)) => (u64::from(id) << 32) | u64::from(pos),
        (Ok(id), Err(_)) => u64::from(id) << 32,
        _ => u64::MAX,
    }
}

/// Where a coordinate-sorted pass stands, and where it meets the mate of the read it is at.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct PassAt {
    now: u64,
    mate: u64,
}

/// A single pass over a file: its place is known only while it keeps to the coordinate order
/// its header states. In name-grouped, unsorted or mislabelled input a mate at an earlier
/// position may still come.
#[derive(Debug, Clone, Copy)]
pub(crate) struct SortedPass {
    sorted: bool,
    at: u64,
}

impl SortedPass {
    pub(crate) fn new(header: &BamHeader) -> Self {
        let hd = header.sam_text().lines().find(|l| l.starts_with("@HD\t"));
        let sorted = hd.is_some_and(|l| l.split('\t').any(|f| f == "SO:coordinate"));
        Self { sorted, at: 0 }
    }

    /// Moves on to `rec`; `None` once the order is not known to hold.
    pub(crate) fn advance(&mut self, rec: &BamRecord) -> Option<PassAt> {
        let now = file_order(rec.ref_id, rec.pos0);
        self.sorted &= now >= self.at;
        self.at = now;
        let mate = file_order(rec.next_ref_id, rec.next_pos0);
        self.sorted.then_some(PassAt { now, mate })
    }
}

struct Waiting<V> {
    /// Insertion number: the smallest is the oldest.
    seq: u64,
    /// Where a sorted file holds the mate.
    mate_at: u64,
    value: V,
}

/// At most `cap` reads by name. At the bound, reads whose mate lies behind the pass go; if that
/// frees less than an eighth, the oldest go too, and are counted as evicted.
pub(crate) struct PendingMates<V> {
    waiting: FxHashMap<Vec<u8>, Waiting<V>>,
    cap: usize,
    next_seq: u64,
    evicted: u64,
}

impl<V> Default for PendingMates<V> {
    fn default() -> Self {
        Self::with_cap(MAX_PENDING_MATES)
    }
}

impl<V> PendingMates<V> {
    pub(crate) fn with_cap(cap: usize) -> Self {
        Self {
            waiting: FxHashMap::default(),
            cap,
            next_seq: 0,
            evicted: 0,
        }
    }

    /// Keeps `value` for the mate of the read `qname`, met at `at` if the pass is sorted.
    pub(crate) fn insert(&mut self, qname: &[u8], at: Option<PassAt>, value: V) {
        if self.waiting.len() >= self.cap && !self.waiting.contains_key(qname) {
            if at.is_some_and(|p| p.mate < p.now) {
                return;
            }
            self.make_room(at.map(|p| p.now));
        }
        let read = Waiting {
            seq: self.next_seq,
            mate_at: at.map_or(u64::MAX, |p| p.mate),
            value,
        };
        self.next_seq += 1;
        self.waiting.insert(qname.to_vec(), read);
    }

    fn make_room(&mut self, now: Option<u64>) {
        if let Some(at) = now {
            self.waiting.retain(|_, w| w.mate_at >= at);
        }
        let excess = (self.waiting.len() + (self.cap >> 3).max(1)).saturating_sub(self.cap);
        if excess == 0 {
            return;
        }
        let mut seqs: Vec<u64> = self.waiting.values().map(|w| w.seq).collect();
        let (_, &mut newest_out, _) = seqs.select_nth_unstable(excess - 1);
        self.waiting.retain(|_, w| w.seq > newest_out);
        self.evicted += excess as u64;
    }

    pub(crate) fn get(&self, qname: &[u8]) -> Option<&V> {
        self.waiting.get(qname).map(|w| &w.value)
    }

    pub(crate) fn remove(&mut self, qname: &[u8]) -> Option<V> {
        self.waiting.remove(qname).map(|w| w.value)
    }

    /// Reads given up at the bound while their mate could still come.
    pub(crate) const fn evicted(&self) -> u64 {
        self.evicted
    }

    #[cfg(test)]
    pub(crate) fn len(&self) -> usize {
        self.waiting.len()
    }
}

/// The run note on `evicted` reads, if there were any.
pub(crate) fn eviction_note(evicted: u64) -> Option<String> {
    (evicted > 0).then(|| {
        format!(
            "{evicted} reads waiting for their mate were given up, oldest first (at most \
             {MAX_PENDING_MATES} wait at once): in-repeat pairs may be undercounted"
        )
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    const fn at(now: u64, mate: u64) -> PassAt {
        PassAt { now, mate }
    }

    #[test]
    fn the_oldest_reads_go_first_and_are_counted() {
        let mut p = PendingMates::with_cap(80);
        for i in 0..200_u32 {
            p.insert(&i.to_le_bytes(), None, i);
            assert!(p.len() <= 80);
        }
        // A new read always waits, and only the newest reads are left.
        let left: Vec<u32> = (0..200_u32)
            .filter(|i| p.get(&i.to_le_bytes()).is_some())
            .collect();
        let n = u32::try_from(p.len()).unwrap();
        assert_eq!(left, (200 - n..200).collect::<Vec<_>>());
        assert_eq!(p.evicted(), u64::from(200 - n));
        assert!(n >= 70, "{n}");
    }

    #[test]
    fn a_read_seen_again_takes_its_place_without_evicting() {
        let mut p = PendingMates::default();
        let key = |i: usize| i.to_le_bytes();
        for i in 0..MAX_PENDING_MATES {
            p.insert(&key(i), None, i);
        }
        p.insert(&key(3), None, 99);
        assert_eq!((p.len(), p.evicted()), (MAX_PENDING_MATES, 0));
        assert_eq!(p.remove(&key(3)), Some(99));
        for i in 0..4_096 {
            p.insert(&key(MAX_PENDING_MATES + i), None, 0);
            assert!(p.len() <= MAX_PENDING_MATES);
        }
        assert!(p.get(&key(MAX_PENDING_MATES + 4_095)).is_some());
    }

    #[test]
    fn in_sorted_input_reads_whose_mate_has_passed_go_before_any_other() {
        let run = |sorted: bool| {
            let mut p = PendingMates::with_cap(80);
            // An old read whose mate comes at 9,000, then many whose mate already passed.
            for i in 0..500_u32 {
                let mate = if i == 0 { 9_000 } else { 20 };
                let at = sorted.then(|| at(100 + u64::from(i), mate));
                p.insert(&i.to_le_bytes(), at, i);
                assert!(p.len() <= 80);
            }
            (p.remove(&0_u32.to_le_bytes()), p.evicted() > 0)
        };
        assert_eq!(run(true), (Some(0), false));
        // Without a known order the same reads push it out.
        assert_eq!(run(false), (None, true));
    }

    #[test]
    fn a_pass_is_ordered_only_while_header_and_records_agree() {
        let header = |hd: &str| {
            let mut bytes = Vec::new();
            crate::bam::encode_bam_header(&mut bytes, hd, &[]).unwrap();
            BamHeader::read_from(&mut bytes.as_slice()).unwrap()
        };
        let read = |ref_id, pos0| BamRecord {
            ref_id,
            pos0,
            next_ref_id: 0,
            next_pos0: 55,
            ..BamRecord::default()
        };
        let mut pass = SortedPass::new(&header("@HD\tVN:1.6\tSO:coordinate\n"));
        assert_eq!(pass.advance(&read(0, 50)), Some(at(50, 55)));
        assert_eq!(pass.advance(&read(0, 60)), Some(at(60, 55)));
        assert_eq!(pass.advance(&read(-1, -1)), Some(at(u64::MAX, 55)));
        // Out of order: the header is wrong, for the rest of the file.
        assert_eq!(pass.advance(&read(0, 40)), None);
        assert_eq!(pass.advance(&read(0, 70)), None);
        for hd in ["@HD\tVN:1.6\tSO:queryname\n", "@HD\tVN:1.6\n", ""] {
            assert_eq!(SortedPass::new(&header(hd)).advance(&read(0, 50)), None);
        }
    }
}
