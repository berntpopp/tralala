use super::*;
use crate::bam::{BamContig, BamHeader, CigarKind, CigarOp, encode_bam_header};
use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::rng::RngStream;
use tralala_core::seq::revcomp_bytes;

type R<T> = Result<T, Box<dyn std::error::Error>>;

struct MockReader {
    header: BamHeader,
    records: Vec<BamRecord>,
    two_pass: bool,
    fetches: usize,
}

impl IndexedAlignments for MockReader {
    fn header(&self) -> &BamHeader {
        &self.header
    }
    fn fetch_intervals_by_id(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
    ) -> Result<Vec<BamRecord>, IoError> {
        self.fetches += 1;
        Ok(self
            .records
            .iter()
            .filter(|r| intervals.iter().any(|&(s, e)| r.overlaps(ref_id, s, e)))
            .cloned()
            .collect())
    }
    fn fetch_intervals_lite<T: Send>(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
        map: &(impl Fn(&BamRecord) -> Option<T> + Sync),
        filter: LiteFilter<'_>,
    ) -> Result<Vec<T>, IoError> {
        self.fetches += 1;
        Ok(self
            .records
            .iter()
            .filter(|r| intervals.iter().any(|&(s, e)| r.overlaps(ref_id, s, e)))
            .filter_map(|r| {
                if (filter.whole)(&r.qname) {
                    map(r)
                } else {
                    let mut lite = r.clone();
                    lite.qual.clear();
                    lite.rq = None;
                    map(&lite)
                }
            })
            .collect())
    }
    fn prefers_two_pass_probe(&self) -> bool {
        self.two_pass
    }
    fn for_each_unplaced<F>(&mut self, _on_record: F) -> Result<u64, IoError>
    where
        F: FnMut(&BamRecord) -> Result<(), IoError>,
    {
        Ok(0)
    }
    fn index_sex_counts(&self) -> Option<crate::harvest::SexIndexCounts> {
        None
    }
}

fn random_seq(len: usize, rng: &mut RngStream) -> Vec<u8> {
    (0..len)
        .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
        .collect()
}

/// A read parked on the `c2` tract, haplotagged there.
fn parked(name: &str, seq: Vec<u8>, flag: u16) -> Result<BamRecord, IoError> {
    let len = u32::try_from(seq.len()).unwrap_or(0);
    Ok(BamRecord {
        ref_id: 1,
        pos0: 50_000,
        flag,
        mapq: 1,
        qname: name.as_bytes().to_vec(),
        cigar: vec![
            CigarOp::new(CigarKind::Match, 600)?,
            CigarOp::new(CigarKind::SoftClip, len - 600)?,
        ],
        qual: vec![30; seq.len()],
        seq,
        hp: Some(1),
        ..BamRecord::default()
    })
}

/// An expanded `(CAGG)1000` amplicon with 35 bp of each flank.
fn amplicon(l: &[u8], r: &[u8]) -> Vec<u8> {
    [&l[l.len() - 35..], &b"CAGG".repeat(1_000), &r[..35]].concat()
}

fn on_locus(name: &str, flag: u16) -> RawReadRecord {
    RawReadRecord {
        qname: name.as_bytes().to_vec(),
        flag,
        ..RawReadRecord::default()
    }
}

/// Recruits `records` (parked on a `c2` tract, `long_read` or a short-read sink) for a
/// `(CAGG)23` locus on `c1` between `left` and `right`; returns the locus's reads.
fn recruit(
    (left, right): (&[u8], &[u8]),
    records: Vec<BamRecord>,
    locus_reads: Vec<RawReadRecord>,
    long_read: bool,
) -> R<Vec<RawReadRecord>> {
    Ok(recruit_mode(
        (left, right),
        records,
        locus_reads,
        (long_read, false, AssayMode::Amplicon),
    )?
    .0)
}

fn recruit_mode(
    (left, right): (&[u8], &[u8]),
    records: Vec<BamRecord>,
    locus_reads: Vec<RawReadRecord>,
    (long_read, two_pass, assay): (bool, bool, AssayMode),
) -> R<(Vec<RawReadRecord>, usize)> {
    let window = [left, &b"CAGG".repeat(23), right].concat();
    let start = left.len();
    let bed = format!(
        "c1\t{start}\t{}\tID=DM2_SYN;MOTIFS=CAGG;STRUC=(CAGG)n\n",
        start + 92
    );
    let locus = parse_trgt_catalog(&bed)?.remove(0);
    let ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    let contigs = [("c1", 10_000), ("c2", 100_000)].map(|(n, len)| BamContig {
        name: n.to_owned(),
        len,
    });
    let mut hdr = Vec::new();
    encode_bam_header(&mut hdr, "@HD\tVN:1.6\n", &contigs)?;
    let mut reader = MockReader {
        header: BamHeader::read_from(&mut hdr.as_slice())?,
        records,
        two_pass,
        fetches: 0,
    };
    let tract = SinkTract {
        chrom: "c2".to_owned(),
        start0: 50_100,
        end: 50_700,
        motif: b"AGGC".to_vec(),
        long_read,
    };
    let mut reads = vec![ReadBag::from(locus_reads)];
    let no_sibling = || Err(IoError::InvalidBam("the mock has no sibling".to_owned()));
    let readers = (&mut reader, &no_sibling);
    let cfg = (&[tract][..], 1 << 20, assay, 15);
    recruit_off_target_reads(readers, (&[locus], &[ctx]), &mut reads, cfg)?;
    Ok((reads.remove(0).to_records(), reader.fetches))
}

fn names(reads: &[RawReadRecord]) -> Vec<&str> {
    reads
        .iter()
        .map(|r| std::str::from_utf8(&r.qname).unwrap_or("?"))
        .collect()
}

/// DM2-like: expanded amplicons of a `c1` locus parked on a `c2` tract.
#[test]
fn recruits_parked_reads_carrying_both_locus_flanks_only() -> R<()> {
    let mut rng = RngStream::new(5, "OFF_TARGET_HARVEST");
    let (left, right) = (random_seq(3_000, &mut rng), random_seq(3_000, &mut rng));
    let hit = amplicon(&left, &right);
    let other = random_seq(3_000, &mut rng);
    let records = || -> R<Vec<BamRecord>> {
        Ok(vec![
            parked("hit_fwd", hit.clone(), 0)?,
            parked("hit_rev", revcomp_bytes(&hit), 0x10)?,
            parked("hit_fwd", hit.clone(), 0x800)?,
            parked("one_flank", amplicon(&left, &other), 0)?,
            parked("chr17_native", amplicon(&other, &other), 0)?,
            parked("on_locus", hit.clone(), 0)?,
            // Its on-locus supplementary does not stand in for this parked primary.
            parked("supp_on_locus", hit.clone(), 0)?,
            // ONT simplex parent of a duplex read: the duplex consensus is the molecule.
            BamRecord {
                dx: Some(-1),
                ..parked("duplex_parent", hit.clone(), 0)?
            },
        ])
    };
    let locus_reads = vec![on_locus("on_locus", 0), on_locus("supp_on_locus", 0x800)];
    let flanks = (left.as_slice(), right.as_slice());
    let short_sink = recruit(flanks, records()?, locus_reads.clone(), false)?;
    assert_eq!(names(&short_sink), ["on_locus", "supp_on_locus"]);
    let got = recruit(flanks, records()?, locus_reads, true)?;
    let expect = [
        "on_locus",
        "supp_on_locus",
        "hit_fwd",
        "hit_rev",
        "supp_on_locus",
    ];
    assert_eq!(names(&got), expect);
    for r in &got[2..] {
        assert!(r.off_target && r.is_unmapped() && r.pos0 == -1 && r.cigar_ops.is_empty());
        assert_eq!((r.flag & 0x10, r.hp), (0, None));
    }
    Ok(())
}

/// Flanks that run into partial repeat units share 12-mers with the repeat; those must not
/// count, or a pure in-repeat read of another locus would pass as carrying both flanks.
#[test]
fn flank_kmers_shared_with_the_repeat_do_not_count() -> R<()> {
    let mut rng = RngStream::new(6, "OFF_TARGET_PARTIAL_UNITS");
    let left = [random_seq(3_000, &mut rng), b"CAGGCAGGCAGGCA".to_vec()].concat();
    let right = [b"GGCAGGCAGGCAGG".to_vec(), random_seq(3_000, &mut rng)].concat();
    let records = vec![
        parked("pure_repeat", b"CAGG".repeat(1_500), 0)?,
        parked("hit", amplicon(&left, &right), 0)?,
    ];
    let got = recruit((&left, &right), records, Vec::new(), true)?;
    assert_eq!(names(&got), ["hit"]);
    Ok(())
}

/// Two-pass CRAM probe matches single-pass output (preserving qualities) and skips pass 2 when
/// every flank-matching read is already held at the locus.
#[test]
fn two_pass_probe_matches_full_and_skips_pass2_when_already_seen() -> R<()> {
    let mut rng = RngStream::new(7, "OFF_TARGET_TWO_PASS");
    let (left, right) = (random_seq(3_000, &mut rng), random_seq(3_000, &mut rng));
    let hit = amplicon(&left, &right);
    let mut rec = parked("hit_cram", hit.clone(), 0)?;
    rec.rq = Some(0.999);
    let (single, s_fetches) = recruit_mode(
        (&left, &right),
        vec![rec.clone()],
        Vec::new(),
        (true, false, AssayMode::Amplicon),
    )?;
    let (two, t_fetches) = recruit_mode(
        (&left, &right),
        vec![rec.clone()],
        Vec::new(),
        (true, true, AssayMode::Amplicon),
    )?;
    assert_eq!(single, two);
    assert_eq!(single[0].qual, vec![30; hit.len()]);
    assert_eq!((s_fetches, t_fetches), (1, 2));
    // Already present as primary on locus -> probe skips pass 2 completely.
    let (_, skip_fetches) = recruit_mode(
        (&left, &right),
        vec![rec],
        vec![on_locus("hit_cram", 0)],
        (true, true, AssayMode::Amplicon),
    )?;
    assert_eq!(skip_fetches, 1);
    Ok(())
}

#[test]
fn auto_assay_skips_wgs_and_recruits_for_clustered_amplicon() -> R<()> {
    let mut rng = RngStream::new(9, "OFF_TARGET_AUTO_WGS");
    let (left, right) = (random_seq(3_000, &mut rng), random_seq(3_000, &mut rng));
    let hit = amplicon(&left, &right);
    let rec = parked("hit_auto", hit, 0)?;
    let mk = |name: String, pos0: i64, end0: i64| RawReadRecord {
        qname: name.into_bytes(),
        pos0,
        end0,
        mapq: 60,
        ..RawReadRecord::default()
    };
    // Dispersed WGS starts/ends -> Auto skips off-target fetch entirely (0 fetches).
    let wgs: Vec<_> = (0..12)
        .map(|i| mk(format!("w{i}"), 1_000 + i * 170, 3_500 + i * 190))
        .collect();
    let (out_wgs, f_wgs) = recruit_mode(
        (&left, &right),
        vec![rec.clone()],
        wgs,
        (true, false, AssayMode::Auto),
    )?;
    assert_eq!(f_wgs, 0);
    assert!(!names(&out_wgs).contains(&"hit_auto"));
    // Clustered amplicon/Cas9 cut sites -> Auto still recruits off-target hits.
    let amp: Vec<_> = (0..12)
        .map(|i| mk(format!("a{i}"), 2_500 + (i % 3), 3_600 + (i % 3)))
        .collect();
    let (out_amp, f_amp) = recruit_mode(
        (&left, &right),
        vec![rec],
        amp,
        (true, false, AssayMode::Auto),
    )?;
    assert_eq!(f_amp, 1);
    assert!(names(&out_amp).contains(&"hit_auto"));
    Ok(())
}
