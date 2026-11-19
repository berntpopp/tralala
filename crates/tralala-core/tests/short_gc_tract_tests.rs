//! In-repeat efficiency of a `GC`-rich expansion (`gc_dropout.tract_efficiency`).
//!
//! The fixture is the sim's v5.2 `TOF_TBX1` 15/500 sweep (hg38 window, both haplotypes, every
//! sequenced fragment after gcthin): its 1500 bp `GCN` tract (`GC` 0.93) keeps ~0.7 of the
//! fragment starts the flanks predict, so the pure pairs and anchored `IRR`s a flank-calibrated
//! model expects there were never sequenced. The catalog lists `GCN` (`GCA` first, `GC` 0.67);
//! the tract the fragments read is what sets their efficiency.

use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::genotype::{
    GenotypeConfig, LocusCall, LocusRefContext, RawReadRecord, genotype_locus,
};

type TestResult = Result<(), Box<dyn std::error::Error>>;

const READ_LEN: usize = 151;
const REF_TRACT: (usize, usize) = (2_000, 2_045);

struct Hap {
    tract: (usize, usize),
    seq: Vec<u8>,
}

fn read(seq: &[u8], pos0: usize, flag: u16, mate: (usize, i32)) -> RawReadRecord {
    let len = u32::try_from(seq.len()).unwrap_or(151);
    let pos0 = i64::try_from(pos0).unwrap_or(0);
    RawReadRecord {
        seq: seq.to_vec(),
        qual: vec![37; seq.len()],
        ref_id: 0,
        pos0,
        end0: pos0 + i64::from(len),
        mapq: 60,
        flag,
        next_ref_id: 0,
        next_pos0: i64::try_from(mate.0).unwrap_or(0),
        tlen: mate.1,
        cigar_ops: vec![len << 4],
        ..RawReadRecord::default()
    }
}

/// Window offset of haplotype position `h`; a read starting in the tract is placed at its start.
fn to_ref(hap: &Hap, h: usize) -> usize {
    if h < hap.tract.0 {
        h
    } else if h >= hap.tract.1 {
        h - hap.tract.1 + REF_TRACT.1
    } else {
        REF_TRACT.0
    }
}

/// Error-free pair of one fixture fragment (window offsets), `None` when shorter than a read.
fn pair(hap: &Hap, (s, e): (usize, usize), id: usize) -> Option<[RawReadRecord; 2]> {
    let r2s = e.checked_sub(READ_LEN).filter(|&x| x >= s)?;
    let (p1, p2) = (to_ref(hap, s), to_ref(hap, r2s));
    let tlen = i32::try_from(p2 + READ_LEN - p1).unwrap_or(400);
    let mut a = read(
        &hap.seq[s..s + READ_LEN],
        p1,
        0x1 | 0x2 | 0x20 | 0x40,
        (p2, tlen),
    );
    let mut b = read(&hap.seq[r2s..e], p2, 0x1 | 0x2 | 0x10 | 0x80, (p1, -tlen));
    a.qname = format!("f{id}").into_bytes();
    b.qname.clone_from(&a.qname);
    Some([a, b])
}

fn call_tbx1(cfg: &GenotypeConfig) -> Result<LocusCall, Box<dyn std::error::Error>> {
    let fixture = include_str!("fixtures/sim/tbx1_15_500_v52.tsv");
    let rows: Vec<Vec<&str>> = (fixture.lines())
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').collect())
        .collect();
    let win = rows.iter().find(|r| r[0] == "window").ok_or("no window")?;
    let start0: u64 = win[1].parse()?;
    let end0 = start0 + u64::try_from(REF_TRACT.1)?;
    let tract0 = start0 + u64::try_from(REF_TRACT.0)?;
    let bed = format!("chr22\t{tract0}\t{end0}\tID=TOF_TBX1;MOTIFS=GCN;STRUC=(GCN)n\n");
    let mut locus = parse_trgt_catalog(&bed)?.remove(0);
    (locus.start0, locus.end) = (u64::try_from(REF_TRACT.0)?, u64::try_from(REF_TRACT.1)?);
    let ref_ctx = LocusRefContext::from_window(&locus, 0, win[2].as_bytes())?;
    let haps: Vec<Hap> = (rows.iter().filter(|r| r[0] == "hap"))
        .map(|r| -> Result<Hap, Box<dyn std::error::Error>> {
            let tract = (r[2].parse()?, r[3].parse()?);
            Ok(Hap {
                tract,
                seq: r[4].as_bytes().to_vec(),
            })
        })
        .collect::<Result<_, _>>()?;
    let mut reads = Vec::new();
    for (id, r) in rows.iter().filter(|r| r[0] == "frag").enumerate() {
        let hap = haps.get(r[1].parse::<usize>()? - 1).ok_or("hap id")?;
        reads.extend(
            pair(hap, (r[2].parse()?, r[3].parse()?), id)
                .into_iter()
                .flatten(),
        );
    }
    Ok(genotype_locus(&locus, &ref_ctx, &reads, cfg, None))
}

fn long_units(c: &LocusCall) -> u32 {
    c.alleles.iter().map(|a| a.repcn).max().unwrap_or(0)
}

#[test]
fn gc_rich_tract_efficiency_sizes_a_gcn_expansion() -> TestResult {
    let on = call_tbx1(&GenotypeConfig::default())?;
    let mut flat = GenotypeConfig::default();
    flat.short_model.gc_dropout.tract_efficiency = [[0.8, 1.0], [0.9, 1.0], [1.0, 1.0]];
    let off = call_tbx1(&flat)?;
    let (on_u, off_u) = (long_units(&on), long_units(&off));
    assert!(off_u < 400, "flat efficiency undersizes the 500: {off_u}");
    assert!((450..=550).contains(&on_u), "500-unit allele called {on_u}");
    Ok(())
}
