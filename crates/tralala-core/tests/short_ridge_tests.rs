//! Short-read supra-read ridge (`#60`), mixed-unit homopolymer stability (`#104`), and clinical
//! compound-het / close-bp-het safety regression tests (`W2-2`).

use std::error::Error;
use std::fs;
use std::path::PathBuf;

use tralala_core::catalog::{LocusSpec, load_pack_json};
use tralala_core::genotype::{
    GenotypeConfig, LocusCall, LocusRefContext, RawReadRecord, genotype_locus,
};
use tralala_core::rng::RngStream;

type TestResult = Result<(), Box<dyn Error>>;

const FLANK: usize = 2_000;
const READ_LEN: usize = 150;

fn packs_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../packs")
}

fn load_pack(id: &str) -> Result<LocusSpec, Box<dyn Error>> {
    let p = packs_dir().join(id).join("pack.json");
    Ok(load_pack_json(&fs::read_to_string(p)?, "hg38")?)
}

fn random_seq(len: usize, rng: &mut RngStream) -> Vec<u8> {
    (0..len)
        .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
        .collect()
}

fn make_read(seq: &[u8], pos0: i64, flag: u16, mate: (i64, i32)) -> RawReadRecord {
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

/// Tiles paired-end 150 bp reads (insert 380..460 bp) over one haplotype.
fn tile_hap(
    flanks: (&[u8], &[u8]),
    body: &[u8],
    (ref_len, err, step_max): (usize, u64, u64),
    tag: &str,
    rng: &mut RngStream,
) -> Vec<RawReadRecord> {
    let hap = [flanks.0, body, flanks.1].concat();
    let rep = (FLANK, FLANK + body.len());
    let to_ref = |h: usize| {
        let r = if h < rep.0 {
            h
        } else if h >= rep.1 {
            h - rep.1 + FLANK + ref_len
        } else {
            rep.0
        };
        i64::try_from(r).unwrap_or(0)
    };
    let mut out = Vec::new();
    let mut h = 200_usize;
    while h + 460 < hap.len() - 200 {
        let ins = 380 + usize::try_from(rng.below(80)).unwrap_or(0);
        let r2s = h + ins - READ_LEN;
        let (p1, p2) = (to_ref(h), to_ref(r2s));
        let tlen = i32::try_from(p2 + 150 - p1).unwrap_or(400);
        let (mut s1, mut s2) = (
            hap[h..h + READ_LEN].to_vec(),
            hap[r2s..r2s + READ_LEN].to_vec(),
        );
        for x in s1.iter_mut().chain(s2.iter_mut()) {
            if rng.below(1000) < err {
                *x = if *x == b'A' { b'C' } else { b'A' };
            }
        }
        let mut a = make_read(&s1, p1, 0x1 | 0x2 | 0x20 | 0x40, (p2, tlen));
        let mut b = make_read(&s2, p2, 0x1 | 0x2 | 0x10 | 0x80, (p1, -tlen));
        a.qname = format!("{tag}_{h}").into_bytes();
        b.qname.clone_from(&a.qname);
        out.extend([a, b]);
        h += 1 + usize::try_from(rng.below(step_max)).unwrap_or(0);
    }
    out
}

fn call_pack_haps(
    pack_id: &str,
    ref_body: &[u8],
    haps: &[(String, &[u8])],
    (err, step_max, seed): (u64, u64, u64),
) -> Result<LocusCall, Box<dyn Error>> {
    let mut locus = load_pack(pack_id)?;
    let mut rng = RngStream::new(seed, "SR_RIDGE_FLANK");
    let (left, right) = (random_seq(FLANK, &mut rng), random_seq(FLANK, &mut rng));
    locus.start0 = FLANK as u64;
    locus.end = (FLANK + ref_body.len()) as u64;
    let window = [left.as_slice(), ref_body, &right].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    let mut rr = RngStream::new(seed, "SR_RIDGE_READS");
    let mut reads = Vec::new();
    for (tag, body) in haps {
        let flanks = (left.as_slice(), right.as_slice());
        reads.extend(tile_hap(
            flanks,
            body,
            (ref_body.len(), err, step_max),
            tag,
            &mut rr,
        ));
    }
    Ok(genotype_locus(
        &locus,
        &ref_ctx,
        &reads,
        &GenotypeConfig::default(),
        None,
    ))
}

/// `#60` characterization: biallelic supra-insert `FRDA_FXN` (`180/180` = `540/540 bp` > 460 bp
/// max insert) triggers the biallelic ridge with `sum_repcn_ci` and `both_alleles_ge` populated.
#[test]
fn frda_biallelic_supra_ridge_characterization() -> TestResult {
    let ref_body = b"GAA".repeat(6);
    let expanded = b"GAA".repeat(180);
    let haps = vec![
        ("h1".to_owned(), expanded.as_slice()),
        ("h2".to_owned(), expanded.as_slice()),
    ];
    let call = call_pack_haps("FRDA_FXN", &ref_body, &haps, (2, 18, 60_180))?;
    assert!(
        call.biallelic_ridge,
        "expected biallelic_ridge on FRDA 180/180, got alleles {:?}",
        call.alleles
    );
    let (sum_est, s_lo, s_hi) = call.sum_repcn_ci.ok_or("expected sum_repcn_ci")?;
    assert!(
        s_lo <= 360 && s_hi >= 360,
        "sum CI ({s_lo}..={s_hi}, est={sum_est}) missed 360"
    );
    assert!(
        call.both_alleles_ge.is_some(),
        "expected both_alleles_ge on FRDA 180/180 ridge"
    );
    Ok(())
}

/// Clinical safety (`A3` / `#60`): `FXS_FMR1` `70/230` compound het (premutation `70u` + full
/// mutation `230u`) MUST NEVER collapse to a homozygote or erase the pathogenic `>= 201` allele.
#[test]
fn fxs_fmr1_70_230_compound_het_never_collapses_to_hom() -> TestResult {
    let ref_body = [b"CGG".repeat(10), b"AGG".to_vec(), b"CGG".repeat(9)].concat();
    let premut = b"CGG".repeat(70);
    let full = b"CGG".repeat(230);
    let haps = vec![
        ("h1".to_owned(), premut.as_slice()),
        ("h2".to_owned(), full.as_slice()),
    ];
    for seed in [7_u64, 23, 41] {
        let call = call_pack_haps("FXS_FMR1", &ref_body, &haps, (2, 18, seed))?;
        assert_eq!(call.alleles.len(), 2, "seed {seed}");
        let (a0, a1) = (&call.alleles[0], &call.alleles[1]);
        assert!(
            a0.repcn < a1.repcn && a1.repcn.saturating_sub(a0.repcn) >= 40,
            "seed {seed}: FXS 70/230 collapsed or narrowed: {a0:?} / {a1:?}"
        );
        assert!(
            a0.repcn < 120 && a1.ci_hi >= 201,
            "seed {seed}: FXS 70/230 lost band separation: {a0:?} / {a1:?}"
        );
    }
    Ok(())
}

/// Clinical safety (`A3` / `#60`): `FRDA_FXN` `100/250` compound het (`300/750 bp`) MUST NEVER
/// collapse to a homozygote.
#[test]
fn frda_100_250_compound_het_never_collapses_to_hom() -> TestResult {
    let ref_body = b"GAA".repeat(6);
    let short_exp = b"GAA".repeat(100);
    let long_exp = b"GAA".repeat(250);
    let haps = vec![
        ("h1".to_owned(), short_exp.as_slice()),
        ("h2".to_owned(), long_exp.as_slice()),
    ];
    for seed in [11_u64, 29, 53] {
        let call = call_pack_haps("FRDA_FXN", &ref_body, &haps, (2, 18, seed))?;
        assert_eq!(call.alleles.len(), 2, "seed {seed}");
        let (a0, a1) = (&call.alleles[0], &call.alleles[1]);
        assert!(
            a0.repcn < a1.repcn && a1.repcn.saturating_sub(a0.repcn) >= 40,
            "seed {seed}: FRDA 100/250 collapsed: {a0:?} / {a1:?}"
        );
        assert!(
            a0.ci_lo <= 100 && a1.ci_hi >= 200,
            "seed {seed}: FRDA 100/250 CIs too narrow: {a0:?} / {a1:?}"
        );
    }
    Ok(())
}

/// `#104` characterization: `FAME1_SAMD12` (`(TAAAA)13 TAA (TAAAA)7`, 21u / 103 bp) homozygote
/// with 1-bp homopolymer indel noise stays homozygous at 21/21.
#[test]
fn fame1_samd12_hom_with_homopolymer_indel_noise_characterization() -> TestResult {
    let ref_body = [b"TAAAA".repeat(13), b"TAA".to_vec(), b"TAAAA".repeat(7)].concat();
    let del1 = [&ref_body[..22], &ref_body[23..]].concat();
    let ins1 = [&ref_body[..22], b"A", &ref_body[22..]].concat();
    let mut haps: Vec<(String, &[u8])> = (0..18)
        .map(|i| (format!("m{i}"), ref_body.as_slice()))
        .collect();
    haps.push(("del".to_owned(), del1.as_slice()));
    haps.push(("ins".to_owned(), ins1.as_slice()));
    for seed in [3_u64, 17, 41, 77] {
        let call = call_pack_haps("FAME1_SAMD12", &ref_body, &haps, (8, 40, seed))?;
        let got: Vec<(u32, u32)> = call
            .alleles
            .iter()
            .map(|a| (a.repcn, a.allele_bp))
            .collect();
        assert_eq!(got, vec![(21, 103), (21, 103)], "seed {seed}: {got:?}");
    }
    Ok(())
}

/// Clinical safety (`A3` / `#104`): `FAME8_RAI1` `95/96 bp` (`19/20u`) het MUST stay heterozygous
/// (never collapsed by `abs_diff <= joint_bp_merge`).
#[test]
fn fame8_rai1_95_96_bp_19_20u_het_stays_heterozygous() -> TestResult {
    let ref_body: &[u8] = b"TTTTATTTTATTTTATATTTTATTTTATTATTTTATTTTATTTTATTTTATTTTATTATTTTATTTTATTTTATTTTATTTTATTTTATTTTATTTTA";
    let h19 = b"TTTTA".repeat(19);
    let h20 = [
        b"TTTTA".repeat(6),
        b"TTA".to_vec(),
        b"TTTTA".repeat(6),
        b"TTA".to_vec(),
        b"TTTTA".repeat(6),
    ]
    .concat();
    assert_eq!((h19.len(), h20.len()), (95, 96));
    let haps = vec![
        ("a0".to_owned(), h19.as_slice()),
        ("b0".to_owned(), h20.as_slice()),
        ("a1".to_owned(), h19.as_slice()),
        ("b1".to_owned(), h20.as_slice()),
    ];
    for seed in [3_u64, 17, 41, 77] {
        let call = call_pack_haps("FAME8_RAI1", ref_body, &haps, (2, 30, seed))?;
        let mut cn: Vec<u32> = call.alleles.iter().map(|a| a.repcn).collect();
        cn.sort_unstable();
        assert_eq!(
            cn,
            vec![19, 20],
            "seed {seed}: collapsed {:?}",
            call.alleles
        );
    }
    Ok(())
}
