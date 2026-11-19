//! ws-12a: real capture-exome `C9orf72` shape. One allele (8 units) has many enclosing pairs; the
//! expanded allele lost every fragment with much repeat (`GC`-rich capture), so only a few reads
//! anchored in the right flank show it, ending 11-13 units into the repeat. The call keeps it as
//! an open lower bound (`REPCI lo-.`), never `8/8` and never a closed normal allele.

use tralala_core::catalog::parse_trgt_catalog;
use tralala_core::genotype::{
    AssayMode, GenotypeConfig, LocusCall, LocusRefContext, RawReadRecord, genotype_locus,
};
use tralala_core::rng::RngStream;
use tralala_core::vcf::write_tsv_report;

type TestResult = Result<(), Box<dyn std::error::Error>>;

const FLANK: usize = 2_000;
const READ_LEN: usize = 150;
const REF_UNITS: usize = 3;
const UNIT: &[u8] = b"GGGGCC";

fn random_seq(len: usize, rng: &mut RngStream) -> Vec<u8> {
    (0..len)
        .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
        .collect()
}

fn read(seq: &[u8], pos0: usize, flag: u16, mate: usize) -> RawReadRecord {
    let len = u32::try_from(seq.len()).unwrap_or(150);
    let p = |x: usize| i64::try_from(x).unwrap_or(0);
    RawReadRecord {
        seq: seq.to_vec(),
        qual: vec![37; seq.len()],
        pos0: p(pos0),
        end0: p(pos0) + i64::from(len),
        mapq: 60,
        flag,
        next_pos0: p(mate),
        cigar_ops: vec![len << 4],
        ..RawReadRecord::default()
    }
}

/// Error-free pairs (insert 400 bp, `step` bp apart) over the 8-unit haplotype.
fn short_haplotype(left: &[u8], right: &[u8], step: usize) -> Vec<RawReadRecord> {
    let hap = [left, &UNIT.repeat(8), right].concat();
    let shift = UNIT.len() * (8 - REF_UNITS);
    let to_ref = |h: usize| {
        if h < FLANK {
            h
        } else {
            h - shift.min(h - FLANK)
        }
    };
    let mut out = Vec::new();
    for (i, h) in (FLANK - 125..FLANK - 25).step_by(step).enumerate() {
        let r2 = h + 400 - READ_LEN;
        let mut a = read(&hap[h..h + READ_LEN], to_ref(h), 0x63, to_ref(r2));
        let mut b = read(&hap[r2..r2 + READ_LEN], to_ref(r2), 0x93, to_ref(h));
        a.qname = format!("s{i}").into_bytes();
        b.qname.clone_from(&a.qname);
        out.extend([a, b]);
    }
    out
}

/// Reads of the expanded haplotype: `units` of repeat, then the right flank, placed at the
/// reference repeat start (the aligner's placement); the pure-repeat mate is unmapped.
fn right_partial(right: &[u8], units: usize, i: usize) -> RawReadRecord {
    let seq = [
        &UNIT.repeat(units)[..],
        &right[..READ_LEN - UNIT.len() * units],
    ]
    .concat();
    let mut r = read(&seq, FLANK, 0x1 | 0x8 | 0x10 | 0x80, FLANK);
    r.qname = format!("p{i}").into_bytes();
    r
}

fn call(partials: &[usize]) -> Result<LocusCall, Box<dyn std::error::Error>> {
    call_cfg(partials, &capture())
}

/// Capture data (`--assay capture`): the only assay the keep rule applies to.
fn capture() -> GenotypeConfig {
    GenotypeConfig {
        assay: AssayMode::Capture,
        ..GenotypeConfig::default()
    }
}

fn call_cfg(
    partials: &[usize],
    cfg: &GenotypeConfig,
) -> Result<LocusCall, Box<dyn std::error::Error>> {
    let end = FLANK + UNIT.len() * REF_UNITS;
    let bed = format!("chr9\t{FLANK}\t{end}\tID=C9;MOTIFS=GGGGCC;STRUC=(GGGGCC)n\n");
    let locus = parse_trgt_catalog(&bed)?.remove(0);
    let mut rng = RngStream::new(12, "WS12A_FLANK");
    let (left, right) = (random_seq(FLANK, &mut rng), random_seq(FLANK, &mut rng));
    let window = [left.as_slice(), &UNIT.repeat(REF_UNITS), &right].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    let mut reads = short_haplotype(&left, &right, 8);
    let extra = partials.iter().enumerate();
    reads.extend(extra.map(|(i, &u)| right_partial(&right, u, i)));
    Ok(genotype_locus(&locus, &ref_ctx, &reads, cfg, None))
}

fn tsv_repci(c: LocusCall) -> Result<String, Box<dyn std::error::Error>> {
    let mut out = Vec::new();
    write_tsv_report(&mut out, "s", &[("chr9".to_owned(), 10_000)], &[c])?;
    let text = String::from_utf8(out)?;
    let row = text.lines().nth(1).ok_or("no row")?;
    Ok(row.split('\t').nth(9).ok_or("no repci")?.to_owned())
}

#[test]
fn partials_past_the_enclosed_allele_print_an_open_lower_bound() -> TestResult {
    let c = call(&[11, 12, 12, 12, 13])?;
    let units: Vec<u32> = c.alleles.iter().map(|a| a.repcn).collect();
    assert_eq!(units[0], 8, "{units:?}");
    assert!(units[1] >= 11, "{units:?}");
    let repci = tsv_repci(c)?;
    assert!(
        repci.starts_with("8-8/") && repci.ends_with("-."),
        "{repci}"
    );
    Ok(())
}

#[test]
fn two_partials_do_not_keep_an_unenclosed_allele() -> TestResult {
    let c = call(&[12, 13])?;
    let units: Vec<u32> = c.alleles.iter().map(|a| a.repcn).collect();
    assert_eq!(units, vec![8, 8], "{:?}", tsv_repci(c)?);
    Ok(())
}

/// With `unenclosed_keep_min_partials = 0` the pre-ws-12a rule drops the long allele: `8/8`.
#[test]
fn keep_rule_off_restores_the_old_drop() -> TestResult {
    let mut cfg = capture();
    cfg.short_model
        .sink_gate
        .no_reads
        .unenclosed_keep_min_partials = 0;
    let c = call_cfg(&[11, 12, 12, 12, 13], &cfg)?;
    let units: Vec<u32> = c.alleles.iter().map(|a| a.repcn).collect();
    assert_eq!(units, vec![8, 8]);
    Ok(())
}

/// WGS keeps the pre-ws-12a drop: there such partials were phantoms (HG002/CHM TATC 5/5 -> 5/18).
#[test]
fn wgs_drops_the_partial_backed_allele() -> TestResult {
    let c = call_cfg(&[11, 12, 12, 12, 13], &GenotypeConfig::default())?;
    let units: Vec<u32> = c.alleles.iter().map(|a| a.repcn).collect();
    assert_eq!(units, vec![8, 8]);
    Ok(())
}
