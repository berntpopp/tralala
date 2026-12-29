//! A small deterministic read simulator for the golden tests: loci on contigs of their own,
//! diploid alleles, sequencing errors from [`RngStream`], and ideal alignments (the flanks
//! where they belong, the repeat's surplus as one insertion, deletion or soft clip).
//!
//! It is a fixture, not a benchmark: random flanks, no PCR stutter, no mismapping.

pub(crate) mod bam;
pub(crate) mod reads;

use tralala_core::rng::RngStream;

/// Reference bases on each side of every locus.
pub(crate) const FLANK: usize = 3_000;

/// Reads, one allele at a time: how a locus's molecules are sampled.
#[derive(Debug, Clone, Copy)]
pub(crate) enum Sampling {
    /// 2x150 pairs, inserts 350-450 bp, at this depth per allele.
    Wgs(usize),
    /// This many 2x150 pairs, every one from 40 bp before the tract to 40 bp after it.
    Amplicon(usize),
    /// This many long reads across the tract, with this `HP` tag.
    Spanning(usize, Option<u8>),
    /// This many long reads that start in the left flank and end this many bp into the tract.
    Censored(usize, usize),
}

/// One locus, alone on `contig`: its reference tract and the reads of each allele's tract.
#[derive(Debug, Clone)]
pub(crate) struct Case {
    pub(crate) id: &'static str,
    /// The shipped pack it is called from; `None`: a catalogue line.
    pub(crate) pack: Option<&'static str>,
    /// `chr<n>`, the case's rank in its run, when `None`.
    contig: Option<&'static str>,
    pub(crate) ref_tract: Vec<u8>,
    pub(crate) reads: Vec<(Vec<u8>, Sampling)>,
}

impl Case {
    pub(crate) fn new(id: &'static str, ref_tract: &[u8], reads: Vec<(Vec<u8>, Sampling)>) -> Self {
        Self {
            id,
            pack: None,
            contig: None,
            ref_tract: ref_tract.to_vec(),
            reads,
        }
    }

    pub(crate) fn with_pack(self, pack: &'static str) -> Self {
        Self {
            pack: Some(pack),
            ..self
        }
    }

    pub(crate) fn on_chr_x(self) -> Self {
        Self {
            contig: Some("chrX"),
            ..self
        }
    }

    /// Its contig as the `rank`-th case (0-based) of a run.
    pub(crate) fn contig(&self, rank: usize) -> String {
        self.contig
            .map_or_else(|| format!("chr{}", rank + 1), ToOwned::to_owned)
    }

    /// Flanks drawn from the case's name, so adding a case never moves another one's bases.
    pub(crate) fn flanks(&self) -> (Vec<u8>, Vec<u8>) {
        let rng = RngStream::new(1, "GOLDEN_FLANK").fork(self.id);
        let draw = |side: &str| {
            let mut rng = rng.fork(side);
            (0..FLANK).map(|_| random_base(&mut rng)).collect()
        };
        (draw("left"), draw("right"))
    }

    pub(crate) fn ref_seq(&self) -> Vec<u8> {
        let (left, right) = self.flanks();
        [left, self.ref_tract.clone(), right].concat()
    }

    /// 0-based half-open reference interval of the tract.
    pub(crate) fn interval(&self) -> (usize, usize) {
        (FLANK, FLANK + self.ref_tract.len())
    }
}

pub(crate) fn random_base(rng: &mut RngStream) -> u8 {
    b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)]
}

/// `motif` repeated `n` times.
pub(crate) fn units(motif: &str, n: usize) -> Vec<u8> {
    motif.as_bytes().repeat(n)
}

pub(crate) fn revcomp(seq: &[u8]) -> Vec<u8> {
    let comp = |b: &u8| match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        _ => b'N',
    };
    seq.iter().rev().map(comp).collect()
}
