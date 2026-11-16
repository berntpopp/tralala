use super::*;
use crate::bam::{BamContig, BamHeader, CigarKind, CigarOp, encode_bam_header};
use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::rng::RngStream;
use tralala_core::seq::revcomp_bytes;

struct MockReader {
    header: BamHeader,
    records: Vec<BamRecord>,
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
        Ok(self
            .records
            .iter()
            .filter(|r| intervals.iter().any(|&(s, e)| r.overlaps(ref_id, s, e)))
            .cloned()
            .collect())
    }
    fn for_each_unplaced<F>(&mut self, _on_record: F) -> Result<u64, IoError>
    where
        F: FnMut(&BamRecord) -> Result<(), IoError>,
    {
        Ok(0)
    }
    fn index_sex(&self) -> (tralala_core::catalog::Karyotype, bool) {
        (tralala_core::catalog::Karyotype::Xx, true)
    }
}

fn random_seq(len: usize, rng: &mut RngStream) -> Vec<u8> {
    (0..len)
        .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
        .collect()
}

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
        ..BamRecord::default()
    })
}

/// DM2-like: a `CAGG` locus on `c1`; its expanded amplicons (35 bp flanks) parked on a `c2` tract.
#[test]
fn recruits_parked_reads_carrying_both_locus_flanks_only() -> Result<(), Box<dyn std::error::Error>>
{
    let mut rng = RngStream::new(5, "OFF_TARGET_HARVEST");
    let (left, right) = (random_seq(3_000, &mut rng), random_seq(3_000, &mut rng));
    let window = [left.as_slice(), &b"CAGG".repeat(23), right.as_slice()].concat();
    let locus =
        parse_trgt_catalog("c1\t3000\t3092\tID=DM2_SYN;MOTIFS=CAGG;STRUC=(CAGG)n\n")?.remove(0);
    let ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    let amplicon =
        |l: &[u8], r: &[u8]| [&l[l.len() - 35..], &b"CAGG".repeat(1_000), &r[..35]].concat();
    let other = random_seq(3_000, &mut rng);
    let records = vec![
        parked("hit_fwd", amplicon(&left, &right), 0)?,
        parked("hit_rev", revcomp_bytes(&amplicon(&left, &right)), 0x10)?,
        parked("hit_fwd", amplicon(&left, &right), 0x800)?,
        parked("one_flank", amplicon(&left, &other), 0)?,
        parked("chr17_native", amplicon(&other, &other), 0)?,
        parked("on_locus", amplicon(&left, &right), 0)?,
    ];
    let contigs = [("c1", 10_000), ("c2", 100_000)].map(|(n, len)| BamContig {
        name: n.to_owned(),
        len,
    });
    let mut hdr = Vec::new();
    encode_bam_header(&mut hdr, "@HD\tVN:1.6\n", &contigs)?;
    let mut reader = MockReader {
        header: BamHeader::read_from(&mut hdr.as_slice())?,
        records,
    };
    let tract = |long_read| SinkTract {
        chrom: "c2".to_owned(),
        start0: 50_100,
        end: 50_700,
        motif: b"AGGC".to_vec(),
        long_read,
    };
    let on_locus = RawReadRecord {
        qname: b"on_locus".to_vec(),
        ..RawReadRecord::default()
    };
    let mut reads = vec![vec![on_locus.clone()]];
    let loci = [locus];
    let ctxs = [ctx];
    recruit_off_target_reads(&mut reader, (&loci, &ctxs), &mut reads, &[tract(false)])?;
    assert_eq!(reads[0].len(), 1, "a short-read sink is not fetched");
    recruit_off_target_reads(&mut reader, (&loci, &ctxs), &mut reads, &[tract(true)])?;
    let names: Vec<&[u8]> = reads[0].iter().map(|r| r.qname.as_slice()).collect();
    assert_eq!(names, [&b"on_locus"[..], b"hit_fwd", b"hit_rev"]);
    for r in &reads[0][1..] {
        assert!(r.off_target && r.is_unmapped() && r.pos0 == -1 && r.cigar_ops.is_empty());
        assert_eq!(r.flag & 0x10, 0);
    }
    Ok(())
}
