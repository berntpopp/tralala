//! Pure pairs held at a neighbouring locus: counted exactly once, by the locus whose repeat they
//! are or by the sample pool, on the indexed and on the stream path.

use std::collections::BTreeMap;
use std::io::Cursor;
use std::path::{Path, PathBuf};

use super::*;
use crate::bam::{BamContig, BamRecord, CigarKind, CigarOp, encode_bam_header, encode_bam_record};
use crate::bgzf::{BGZF_EOF_BLOCK, VirtualOffset, write_bgzf_block};
use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::genotype::{HeldRead, LocusPairRule, RawReadRecord};
use tralala_core::rng::RngStream;
use tralala_core::seq::{canonical_motif, revcomp_bytes};

type Pool = BTreeMap<Vec<u8>, u32>;

const CONTIG_LEN: usize = 60_000;

/// Every record of a coordinate-sorted file; a fetch returns the overlapping ones, in order.
#[derive(Clone)]
struct Reads {
    header: BamHeader,
    recs: Vec<BamRecord>,
}

impl IndexedAlignments for Reads {
    fn header(&self) -> &BamHeader {
        &self.header
    }
    fn fetch_intervals_by_id(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
    ) -> Result<Vec<BamRecord>, IoError> {
        let hit = |r: &&BamRecord| intervals.iter().any(|&(s, e)| r.overlaps(ref_id, s, e));
        Ok(self.recs.iter().filter(hit).cloned().collect())
    }
    fn for_each_unplaced<F>(&mut self, _: F) -> Result<u64, IoError>
    where
        F: FnMut(&BamRecord) -> Result<(), IoError>,
    {
        Ok(0)
    }
    fn index_sex_counts(&self) -> Option<SexIndexCounts> {
        None
    }
}

/// Two 60 kb contigs, `CAG` at `c0:20000` and the test motifs' own loci on `c1`.
pub(super) struct Fixture {
    pub(super) dir: PathBuf,
    pub(super) fasta: IndexedFasta,
    pub(super) header_bytes: Vec<u8>,
}

impl Drop for Fixture {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.dir);
    }
}

impl Fixture {
    pub(super) fn new(name: &str) -> Self {
        Self::with_c0(name, |_| ())
    }

    /// [`Self::new`] with `edit` applied to the sequence of `c0`.
    fn with_c0(name: &str, edit: impl Fn(&mut [u8])) -> Self {
        let dir = std::env::temp_dir().join(format!("tralala_{name}_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let mut rng = RngStream::new(5, "NEIGHBOUR_REF");
        let (mut fa, mut fai) = (Vec::new(), String::new());
        for c in ["c0", "c1"] {
            fa.extend_from_slice(format!(">{c}\n").as_bytes());
            let entry = [CONTIG_LEN, fa.len(), CONTIG_LEN, CONTIG_LEN + 1].map(|n| n.to_string());
            fai += &[c, &entry.join("\t")].join("\t");
            fai += "\n";
            let base = |_| b"ACGT"[(rng.next_u64() % 4) as usize];
            let mut seq: Vec<u8> = (0..CONTIG_LEN).map(base).collect();
            if c == "c0" {
                edit(&mut seq);
            }
            fa.extend(seq);
            fa.push(b'\n');
        }
        let path = dir.join("ref.fa");
        std::fs::write(&path, fa).unwrap();
        std::fs::write(dir.join("ref.fa.fai"), fai).unwrap();
        let contigs: Vec<_> = ["c0", "c1"]
            .map(|name| BamContig {
                name: name.to_owned(),
                len: CONTIG_LEN as u64,
            })
            .into();
        let mut header_bytes = Vec::new();
        encode_bam_header(&mut header_bytes, "@HD\tVN:1.6\tSO:coordinate\n", &contigs).unwrap();
        Self {
            fasta: IndexedFasta::open(&path).unwrap(),
            dir,
            header_bytes,
        }
    }

    /// The indexed harvest of `recs`, with a sink tract of `motif` over all of `c0`'s reads.
    fn indexed(&self, bed: &str, recs: &[BamRecord], motif: &[u8]) -> HarvestedDataset {
        let header = BamHeader::read_from(&mut self.header_bytes.as_slice()).unwrap();
        let mut reader = Reads {
            header,
            recs: recs.to_vec(),
        };
        let base = reader.clone();
        let open = || Ok(base.clone());
        let raw = parse_trgt_catalog(bed).unwrap();
        let prep = prepare_loci_and_contigs(&raw, &self.fasta, TechMode::ShortRead).unwrap();
        let sinks = [SinkTract {
            chrom: "c0".to_owned(),
            start0: 15_000,
            end: 25_000,
            motif: canonical_motif(motif),
            long_read: false,
        }];
        let model = ShortModelParams::default();
        harvest_indexed_bam(
            Path::new("t.bam"),
            (&mut reader, &open),
            prep,
            (TechMode::ShortRead, None, AssayMode::Wgs),
            &SinkSweep::new(&sinks, &model, AssayMode::Wgs),
        )
        .unwrap()
    }

    pub(super) fn bam_bytes(&self, recs: &[BamRecord]) -> Vec<u8> {
        let mut raw = Vec::new();
        write_bgzf_block(&mut raw, &self.header_bytes).unwrap();
        for r in recs {
            let mut block = Vec::new();
            encode_bam_record(&mut block, r, &[]).unwrap();
            write_bgzf_block(&mut raw, &block).unwrap();
        }
        raw.extend_from_slice(&BGZF_EOF_BLOCK);
        raw
    }

    /// The single-pass harvest of the same records.
    fn stream(&self, bed: &str, recs: &[BamRecord]) -> HarvestedDataset {
        let raw = self.bam_bytes(recs);
        stream_rescue::harvest_bam_stream(
            BamStreamReader::new(Cursor::new(raw)).unwrap(),
            "t",
            &self.fasta,
            &parse_trgt_catalog(bed).unwrap(),
            (TechMode::ShortRead, ShortModelParams::default()),
        )
        .unwrap()
    }
}

/// `n` pairs of `motif` repeat reads on `c0`: R1 from `at.0`, R2 from `at.1`.
pub(super) fn pure_pairs(motif: &[u8], n: usize, at: (i32, i32)) -> Vec<BamRecord> {
    let seq = motif.repeat(150_usize.div_ceil(motif.len()))[..150].to_vec();
    let mut recs = Vec::new();
    for i in 0..n {
        let step = i32::try_from(i).unwrap();
        for (flag, pos, mate, seq) in [
            (0x61, at.0, at.1, seq.clone()),
            (0x91, at.1, at.0, revcomp_bytes(&seq)),
        ] {
            recs.push(BamRecord {
                ref_id: 0,
                pos0: pos + step,
                next_ref_id: 0,
                next_pos0: mate + step,
                qname: format!("{}{i}", String::from_utf8_lossy(motif)).into_bytes(),
                flag,
                mapq: 0,
                cigar: vec![CigarOp::new(CigarKind::Match, 150).unwrap()],
                qual: vec![37; seq.len()],
                seq,
                ..BamRecord::default()
            });
        }
    }
    recs.sort_by_key(|r| (r.pos0, r.flag));
    for (i, r) in (1..).zip(&mut recs) {
        r.virtual_offset = VirtualOffset(i);
    }
    recs
}

pub(super) fn locus(chrom: &str, start: u64, units: &[&str]) -> String {
    let struc: Vec<String> = units.iter().map(|u| format!("({u})n")).collect();
    format!(
        "{chrom}\t{start}\t{}\tID={}{start};MOTIFS={};STRUC={}\n",
        start + 30,
        units[0],
        units.join(","),
        struc.concat()
    )
}

/// Names of the pairs that some locus holds and hands back to the pool itself.
fn kept(ds: &HarvestedDataset) -> usize {
    let model = ShortModelParams::default();
    let mut names = BTreeSet::new();
    for (l, (ctx, bag)) in ds
        .loci
        .iter()
        .zip(ds.ref_contexts.iter().zip(&ds.locus_reads))
    {
        let rule = LocusPairRule::new((l, Some(ctx)), bag, &model);
        let recs = bag.to_records();
        let held = |r: &RawReadRecord| HeldRead::new(r.clone());
        for a in recs.iter().filter(|r| r.is_first_in_pair()) {
            let mate = |b: &&RawReadRecord| b.is_second_in_pair() && b.qname == a.qname;
            if recs
                .iter()
                .find(mate)
                .is_some_and(|b| rule.keeps(&held(a), &held(b)))
            {
                names.insert(a.qname.clone());
            }
        }
    }
    names.len()
}

/// The pool counts and kept pairs of both paths, which must agree.
fn harvest(fx: &Fixture, bed: &str, recs: &[BamRecord], motif: &[u8]) -> (Pool, usize) {
    let (indexed, stream) = (fx.indexed(bed, recs, motif), fx.stream(bed, recs));
    let out = |ds: HarvestedDataset| {
        let kept = kept(&ds);
        (ds.global_irr_pool.counts_by_motif, kept)
    };
    let (indexed, stream) = (out(indexed), out(stream));
    assert_eq!(indexed, stream, "indexed vs stream");
    indexed
}

/// R1/R2 starts: both mates in the neighbour's span, or only one of them.
const PLACES: [(i32, i32); 3] = [(20_500, 20_800), (21_300, 22_700), (22_700, 21_300)];

#[test]
fn a_neighbour_of_another_motif_leaves_the_pool_unchanged() {
    let fx = Fixture::new("nb_other");
    for motif in ["GAA", "AC", "CGG", "GGCCCC", "AAAG"] {
        let own = locus("c1", 30_000, &[motif]);
        for at in PLACES {
            let recs = pure_pairs(motif.as_bytes(), 3, at);
            let alone = harvest(&fx, &own, &recs, motif.as_bytes());
            assert_eq!(alone.0.values().sum::<u32>(), 3, "{motif} {at:?}");
            for units in [&["CAG"][..], &["CAG", "CCT"]] {
                let bed = locus("c0", 20_000, units) + &own;
                let next = harvest(&fx, &bed, &recs, motif.as_bytes());
                assert_eq!(next, alone, "{motif} {at:?} next to {units:?}");
            }
        }
    }
}

#[test]
fn a_neighbour_of_the_same_motif_keeps_its_pairs() {
    let fx = Fixture::new("nb_same");
    // Its own motif, a unit of a degenerate family, and a switch motif every locus tests.
    for (units, motif) in [
        (&["GAA"][..], "GAA"),
        (&["GCA", "GCC", "GCG", "GCT"], "GCC"),
        (&["CAG"], "AAGGG"),
    ] {
        let own = locus("c1", 30_000, &[motif]);
        for at in PLACES {
            let recs = pure_pairs(motif.as_bytes(), 3, at);
            let bed = locus("c0", 20_000, units) + &own;
            let got = harvest(&fx, &bed, &recs, motif.as_bytes());
            assert_eq!(got, (Pool::new(), 3), "{motif} {at:?} at {units:?}");
        }
    }
}

#[test]
fn a_pair_between_two_loci_counts_where_its_motif_is() {
    let fx = Fixture::new("nb_two");
    let recs = pure_pairs(b"GAA", 3, (20_500, 20_800));
    // Both loci hold both mates; only the second reads GAA.
    let bed = locus("c0", 20_000, &["CAG"]) + &locus("c0", 21_500, &["GAA"]);
    assert_eq!(harvest(&fx, &bed, &recs, b"GAA"), (Pool::new(), 3));
}

/// The left flank of `FRA2A_AFF3`, whose last 40 bases read as the degenerate family `CNG`.
const CNG_FLANK: &[u8] =
    b"TGCGTAGACCGCATCAAGGTTGGCATTTGGCCCTCGGCCGTCGCCGCCGCTCCCGCCGCAGGCGCCGCCGCCGACG";

/// Three pairs of one mate at the flank of a `CCG` expansion and one inside it, both read as
/// `CNG`: the locus uses each as an anchored in-repeat read, so the pool must not count it too.
#[test]
fn a_pair_anchored_at_its_locus_stays_out_of_the_pool_of_a_family() {
    let start = 20_000 - CNG_FLANK.len();
    let fx = Fixture::with_c0("nb_anchored", |c0| {
        let tract = [CNG_FLANK, &b"CCG".repeat(10)].concat();
        c0[start..start + tract.len()].copy_from_slice(&tract);
    });
    let family = locus("c1", 30_000, &["GCN"]);
    let bed = locus("c0", 20_000, &["CCG"]) + &family;
    let mut recs = pure_pairs(b"CCG", 3, (i32::try_from(start).unwrap(), 21_000));
    let anchor = [CNG_FLANK, &b"CCG".repeat(30)].concat();
    let anchor = |i: i32| anchor[usize::try_from(i).unwrap()..][..150].to_vec();
    for r in recs.iter_mut().filter(|r| r.flag & 0x40 != 0) {
        r.seq = anchor(r.pos0 - i32::try_from(start).unwrap());
        r.mapq = 60;
    }
    // Without the locus the pool takes them, under the family's label.
    let alone = harvest(&fx, &family, &recs, b"GCC");
    assert_eq!((alone.0.values().sum::<u32>(), alone.1), (3, 0));
    assert_eq!(harvest(&fx, &bed, &recs, b"GCC"), (Pool::new(), 3));

    // A family pair parked at the same places holds no repeat of the locus: still pooled.
    let foreign = pure_pairs(
        b"GCAGCTGCGGCTGCA",
        3,
        (i32::try_from(start).unwrap(), 21_000),
    );
    let alone = harvest(&fx, &family, &foreign, b"GCC");
    assert_eq!(alone.0.values().sum::<u32>(), 3);
    assert_eq!(harvest(&fx, &bed, &foreign, b"GCC"), alone);
}
