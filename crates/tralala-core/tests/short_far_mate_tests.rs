//! Rescued mates mapped far away on the other strand (bwa places expanded GAA alleles of
//! FXN on another GAA tract) must still anchor to the locus flanks: their stored sequence is
//! the reverse complement of the locus orientation (gate4-clean FRDA 8/27 → 7/8).

use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::genotype::{GenotypeConfig, LocusRefContext, RawReadRecord, genotype_locus};
use tralala_core::rng::RngStream;
use tralala_core::seq::revcomp_bytes;

type TestResult = Result<(), Box<dyn std::error::Error>>;

const FLANK: usize = 2_000;
const READ_LEN: usize = 150;
const REF_UNITS: usize = 10;
const FAR_POS: i64 = 40_000_000;

fn random_seq(len: usize, rng: &mut RngStream) -> Vec<u8> {
    (0..len)
        .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
        .collect()
}

fn read(seq: &[u8], pos0: i64, flag: u16, mate: (i64, i32)) -> RawReadRecord {
    let len = u32::try_from(seq.len()).unwrap_or(150);
    RawReadRecord {
        seq: seq.to_vec(),
        qual: vec![37; seq.len()],
        ref_id: 0,
        pos0,
        end0: pos0 + i64::from(len),
        mapq: 60,
        flag,
        next_ref_id: 0,
        next_pos0: mate.0,
        tlen: mate.1,
        cigar_ops: vec![len << 4],
        ..RawReadRecord::default()
    }
}

/// Moves a read to `FAR_POS` on the opposite strand, as a mismapped primary is stored.
fn mismap(r: &mut RawReadRecord) {
    r.seq = revcomp_bytes(&r.seq);
    r.qual.reverse();
    r.flag ^= 0x10;
    r.pos0 = FAR_POS;
    r.end0 = FAR_POS + 150;
    r.mapq = 0;
    r.tlen = 0;
}

/// Read pairs over one haplotype; with `far`, reads that enclose the repeat are mismapped.
fn tile(
    flanks: (&[u8], &[u8]),
    units: usize,
    far: bool,
    rng: &mut RngStream,
) -> Vec<RawReadRecord> {
    let hap = [flanks.0, &b"GAA".repeat(units), flanks.1].concat();
    let rep = (FLANK, FLANK + 3 * units);
    let to_ref = |h: usize| {
        let r = if h < rep.0 {
            h
        } else if h >= rep.1 {
            h - rep.1 + FLANK + 3 * REF_UNITS
        } else {
            rep.0
        };
        i64::try_from(r).unwrap_or(0)
    };
    let encloses = |s: usize| s + 12 <= rep.0 && s + READ_LEN >= rep.1 + 12;
    let mut out = Vec::new();
    let mut h = 200_usize;
    while h + 460 < hap.len() - 200 {
        let ins = 380 + usize::try_from(rng.below(80)).unwrap_or(0);
        let r2s = h + ins - READ_LEN;
        let (p1, p2) = (to_ref(h), to_ref(r2s));
        let tlen = i32::try_from(p2 + 150 - p1).unwrap_or(400);
        let mut a = read(
            &hap[h..h + READ_LEN],
            p1,
            0x1 | 0x2 | 0x20 | 0x40,
            (p2, tlen),
        );
        let mut b = read(
            &hap[r2s..r2s + READ_LEN],
            p2,
            0x1 | 0x2 | 0x10 | 0x80,
            (p1, -tlen),
        );
        if far && encloses(h) {
            mismap(&mut a);
            b.next_pos0 = FAR_POS;
        }
        if far && encloses(r2s) {
            mismap(&mut b);
            a.next_pos0 = FAR_POS;
        }
        a.qname = format!("h{units}_{h}").into_bytes();
        b.qname.clone_from(&a.qname);
        out.extend([a, b]);
        h += 1 + usize::try_from(rng.below(40)).unwrap_or(0);
    }
    out
}

fn call(far: bool, seed: u64) -> Result<(Vec<u32>, u32), Box<dyn std::error::Error>> {
    let end = FLANK + 3 * REF_UNITS;
    let bed = format!("chr9\t{FLANK}\t{end}\tID=GAA;MOTIFS=GAA;STRUC=(GAA)n\n");
    let mut locus = parse_trgt_catalog(&bed)?.remove(0);
    let mut rng = RngStream::new(seed, "FAR_FLANK");
    let (left, right) = (random_seq(FLANK, &mut rng), random_seq(FLANK, &mut rng));
    locus.start0 = FLANK as u64;
    locus.end = end as u64;
    let window = [left.as_slice(), &b"GAA".repeat(REF_UNITS), &right].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    let mut rr = RngStream::new(seed, "FAR_READS");
    let mut reads = tile((&left, &right), 8, false, &mut rr);
    reads.extend(tile((&left, &right), 27, far, &mut rr));
    let c = genotype_locus(&locus, &ref_ctx, &reads, &GenotypeConfig::default(), None);
    let mut got: Vec<u32> = c.alleles.iter().map(|a| a.repcn).collect();
    got.sort_unstable();
    Ok((got, c.read_counts.enclosing))
}

#[test]
fn far_opposite_strand_mates_still_enclose_the_repeat() -> TestResult {
    for seed in [5_u64, 23] {
        let (near_call, near_encl) = call(false, seed)?;
        let (far_call, far_encl) = call(true, seed)?;
        assert_eq!(
            far_encl, near_encl,
            "seed {seed}: enclosing near {near_encl} far {far_encl}"
        );
        assert_eq!(
            far_call,
            vec![8, 27],
            "seed {seed}: far {far_call:?} near {near_call:?}"
        );
    }
    Ok(())
}
