//! WS-2M: a flanking STR next to the repeat stutters in real reads. `TOF_TBX1` (seed10 reseq2 s9,
//! truth 15/16) has `(CAC)5` 11 bp before its `GCN` tract; one read carrying a 12 bp deletion
//! there lost its left anchor and became a right-anchored partial whose far flank, compared
//! base for base, fitted a 3-unit-shorter allele (+47 nats) and dragged the call to 12/16.

use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::genotype::{GenotypeConfig, LocusRefContext, RawReadRecord, genotype_locus};
use tralala_core::rng::RngStream;

type TestResult = Result<(), Box<dyn std::error::Error>>;

const FLANK: usize = 2_000;
const READ_LEN: usize = 150;
/// hg38 chr22:19766463-19766762 and 19766808-19767107: 300 bp either side of TBX1's tract;
/// `(CAC)5` sits 11 bp before it.
const REAL_LEFT: &[u8] = b"CCGCAGCTGCTGGCCCGGGTGCTAAGCCCCTCGCTGCCCGGGGCCGGCGGCGCCGGCGGCTTAGTCCCGCTGCCCGGCGCGCCCGG\
AGGCCGGCCCAGTCCCCCGAACCCCGAGCTGCGCCTGGAGGCGCCCGGCGCATCGGAGCCGCTGCACCACCACCCCTACAAATATCCGGCCGCCGCCTACGACCACTATCTCG\
GGGCCAAGAGCCGGCCGGCGCCCTACCCGCTGCCCGGCCTGCGTGGCCACGGCTACCACCCGCACGCGCATCCGCACCACCACCACCACCCCGTGAGTCCA";
const REAL_RIGHT: &[u8] = b"AACATGTACTCGTCGGCCGGAGCCGCGCCGCCCGGCTCCTACGACTATTGCCCCAGATAACACGGGCCCTGTCGCGCTCCCG\
CCCCGGTCCTGCACAGCCCCGAAGTTCGCCGGGCCCGGCCACCCTGCCCCAAGGGCAAGCAAGGAATACGTTCCCCCAGCCCCAGGGGCCACCGCGGCTCTCCCCTTCCCCAG\
CCTCGAAGCCATGGGGGCCCCCTCGCCACCCCCAGCCCCTTGGGCTATCGAAGTATCCGGTTCCCCAGTCCCTGGAGCCACCGCGGGTCCTTCCCCGGCCCCGAG";
/// The TBX1 read (`4S79M12D13M6I36M3D13M` at chr22:19766662, reverse, mate unmapped): its
/// 16-unit allele behind a `(CAC)5` that lost 12 bp, ending 10 bp into the right flank.
const DEL_READ: &[u8] =
    b"CTATGGGCCAAGAGCCGGCCGGCGCCCTACCCGCTGCCCGGCCTGCGTGGCCACGGCTACCACCCGCACGCGCATCCGCACC\
ACGTGAGTCCAGCCGCAGCTGCCGCGGCCGCCGCGGCCGCCGCCGCAGCTGCCGCGGCCAACATGTACT";
/// [`DEL_READ`] base qualities (Q11/Q25/Q37 bins).
const DEL_QUAL: &str = "::,:FFF,F:,,F,FF:FF:FF:FFF:,FFFF:FFFFFFFF:FFFFFFFFFF:F:FF,FFF::FFFFFFF:FFFFFFFFFFF,FFFF:FF:\
FFFFFFFFFFFFFFFFFFFFFFFFF:FFFFFFFFFFFFF:FFFFFFFFFF:FFFFFF,FF";
/// [`DEL_READ`]'s `CIGAR` as `(len, op)`; its first aligned base is 99 bp before the tract.
const DEL_CIGAR: [(u32, u32); 8] = [
    (4, 4),
    (79, 0),
    (12, 2),
    (13, 0),
    (6, 1),
    (36, 0),
    (3, 2),
    (13, 0),
];
/// TBX1 truth haplotypes (15 and 16 `GCN` units).
const H1: &[u8] = b"GCCGCCGCAGCTGCCGCCGCCGCAGCTGCCGCTGCCGCTGCCGCC";
const H2: &[u8] = b"GCCGCAGCTGCCGCGGCCGCCGCGGCCGCCGCCGCAGCTGCCGCGGCC";

/// GC-rich random sequence (`G`/`C` 0.35 each), like TBX1's flanks.
fn gc_rich(len: usize, rng: &mut RngStream) -> Vec<u8> {
    (0..len)
        .map(|_| match rng.below(20) {
            0..=6 => b'G',
            7..=13 => b'C',
            14..=16 => b'A',
            _ => b'T',
        })
        .collect()
}

fn read(seq: &[u8], pos0: i64, flag: u16, mate: (i64, i32)) -> RawReadRecord {
    let len = u32::try_from(seq.len()).unwrap_or(150);
    RawReadRecord {
        seq: seq.to_vec(),
        qual: vec![30; seq.len()],
        pos0,
        end0: pos0 + i64::from(len),
        mapq: 60,
        flag,
        next_pos0: mate.0,
        tlen: mate.1,
        cigar_ops: vec![len << 4],
        ..RawReadRecord::default()
    }
}

/// FR pairs (1-40 bp steps, about 15x per haplotype, insert 340-459 bp) over one haplotype.
fn tile(hap: &[u8], tag: &str, rng: &mut RngStream) -> Vec<RawReadRecord> {
    let mut out = Vec::new();
    let mut h = 200_usize;
    while h + 460 < hap.len() - 200 {
        let ins = 340 + usize::try_from(rng.below(120)).unwrap_or(0);
        let r2s = h + ins - READ_LEN;
        let (p1, p2) = (
            i64::try_from(h).unwrap_or(0),
            i64::try_from(r2s).unwrap_or(0),
        );
        let tlen = i32::try_from(ins).unwrap_or(400);
        let mut a = read(&hap[h..h + READ_LEN], p1, 0x63, (p2, tlen));
        let mut b = read(&hap[r2s..r2s + READ_LEN], p2, 0x93, (p1, -tlen));
        a.qname = format!("{tag}_{h}").into_bytes();
        b.qname.clone_from(&a.qname);
        out.extend([a, b]);
        h += 1 + usize::try_from(rng.below(40)).unwrap_or(0);
    }
    out
}

/// Sorted repeat counts at TBX1 between random flanks, with or without [`DEL_READ`].
fn call(seed: u64, with_del: bool) -> Result<Vec<u32>, Box<dyn std::error::Error>> {
    let end = FLANK + H1.len();
    let bed = format!("chr22\t{FLANK}\t{end}\tID=TBX1_LIKE;MOTIFS=GCN;STRUC=(GCN)n\n");
    let mut locus = parse_trgt_catalog(&bed)?.remove(0);
    locus.start0 = FLANK as u64;
    locus.end = end as u64;
    let mut rng = RngStream::new(seed, "WS2M_FLANK_INDEL");
    let left = [
        gc_rich(FLANK - REAL_LEFT.len(), &mut rng),
        REAL_LEFT.to_vec(),
    ]
    .concat();
    let right = [
        REAL_RIGHT.to_vec(),
        gc_rich(FLANK - REAL_RIGHT.len(), &mut rng),
    ]
    .concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &[&left[..], H1, &right].concat())?;
    let mut reads = tile(&[&left[..], H1, &right].concat(), "h1", &mut rng);
    reads.extend(tile(&[&left[..], H2, &right].concat(), "h2", &mut rng));
    if with_del {
        let pos0 = i64::try_from(FLANK - 99)?;
        let mut r = read(DEL_READ, pos0, 0xb9, (pos0, 0));
        r.qual = DEL_QUAL.bytes().map(|q| q - 33).collect();
        r.cigar_ops = DEL_CIGAR.iter().map(|&(n, op)| (n << 4) | op).collect();
        r.end0 = pos0 + 79 + 12 + 13 + 36 + 3 + 13;
        r.lead_soft_clip = 4;
        r.qname = b"del".to_vec();
        reads.push(r);
    }
    let got = genotype_locus(&locus, &ref_ctx, &reads, &GenotypeConfig::default(), None);
    let mut units: Vec<u32> = got.alleles.iter().map(|a| a.repcn).collect();
    units.sort_unstable();
    Ok(units)
}

/// One flank-STR deletion read must not move a 15/16 call (d49418c: 7 of 12 seeds 12/16 with
/// it, every seed 15/16 without it).
#[test]
fn flank_str_deletion_in_a_partial_does_not_shift_the_call() -> TestResult {
    let mut wrong = Vec::new();
    for seed in 0..12_u64 {
        assert_eq!(
            call(seed, false)?,
            [15, 16],
            "seed {seed} without the deletion read"
        );
        let got = call(seed, true)?;
        if got != [15, 16] {
            wrong.push(format!("seed {seed}: {got:?}"));
        }
    }
    assert!(wrong.is_empty(), "with the deletion read: {wrong:?}");
    Ok(())
}
