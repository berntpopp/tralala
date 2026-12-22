use crate::catalog::{ChromClass, Karyotype, load_pack_json};
use crate::genotype::{GenotypeConfig, LocusRefContext, RawReadRecord, genotype_locus};
use crate::rng::RngStream;
use crate::vcf::write_vcf;

type TestResult = Result<(), Box<dyn std::error::Error>>;

/// `CTG`, up to 18 units normal and from 20 pathogenic; 13 in the reference.
const PACK: &str = include_str!("../../../../packs/SCA6_CACNA1A/pack.json");
const FLANK: usize = 1_500;

/// `FILTER`, `STR_ZYG` and `REPCN`.
type Called = (String, Option<String>, Vec<u32>);

/// The call of a sample of `sex` from long reads of `units` on the record of `class`.
fn called(
    class: ChromClass,
    sex: Karyotype,
    units: &[usize],
) -> Result<Called, Box<dyn std::error::Error>> {
    let mut rng = RngStream::new(5, "PAR_SPLIT");
    let mut random = |n: usize| -> Vec<u8> {
        (0..n)
            .map(|_| b"ACGT"[usize::try_from(rng.next_u64() % 4).unwrap_or(0)])
            .collect()
    };
    let (left, right) = (random(FLANK), random(FLANK));
    let mut locus = load_pack_json(PACK, "hg38")?;
    locus.chrom_class = class;
    let read = |n: usize| [&left[..], &b"CTG".repeat(n), &right].concat();
    let window = read(13);
    let win0 = locus.start0 - 1_500;
    let pos0 = i64::try_from(win0)?;
    let ctx = LocusRefContext::from_window(&locus, win0, &window)?;
    let reads: Vec<RawReadRecord> = (units.iter().flat_map(|&n| std::iter::repeat_n(n, 12)))
        .enumerate()
        .map(|(i, n)| {
            let seq = read(n);
            RawReadRecord {
                qname: format!("r{i}").into_bytes(),
                qual: vec![40; seq.len()],
                pos0,
                end0: pos0 + 3_039,
                mapq: 60,
                flag: if i % 2 == 0 { 0 } else { 16 },
                seq,
                ..RawReadRecord::default()
            }
        })
        .collect();
    let cfg = GenotypeConfig {
        tech: crate::genotype::TechMode::HiFi,
        assay: crate::genotype::AssayMode::Wgs,
        sex,
        ..GenotypeConfig::default()
    };
    let call = genotype_locus(&locus, &ctx, &reads, &cfg, None);
    let mut out = Vec::new();
    write_vcf(&mut out, "S", &[], std::slice::from_ref(&call))?;
    let text = String::from_utf8(out)?;
    let filter = (text.lines().last().and_then(|l| l.split('\t').nth(6))).ok_or("row")?;
    let declared = text.contains("##FILTER=<ID=ParUnresolved,");
    assert_eq!(declared, filter.contains("ParUnresolved"), "{filter}");
    assert!(!declared || call.ploidy > 0 || call.gq == 0, "{}", call.gq);
    let units = call.alleles.iter().map(|a| a.repcn).collect();
    Ok((filter.to_owned(), call.str_zyg, units))
}

#[test]
fn a_call_on_a_split_copy_never_passes_as_normal() -> TestResult {
    use ChromClass::{Par, ParY, SplitParX, SplitParY, X, Y};
    use Karyotype::{Xx, Xy};
    let some = |z: &str| Some(z.to_owned());
    // The male's two alleles, one read group per chromosome: each record shows its own.
    let (filter, zyg, units) = called(SplitParX, Xy, &[12])?;
    assert!(filter.contains("ParUnresolved"), "{filter}");
    assert_eq!((zyg, units), (some("inconclusive"), vec![12]));
    let (filter, zyg, units) = called(SplitParY, Xy, &[30])?;
    assert!(filter.contains("ParUnresolved"), "{filter}");
    assert_eq!((zyg, units), (some("affected"), vec![30]));
    // Both alleles on one record, which has room for one; and a female, whose other allele may
    // lie on chrY.
    let (filter, zyg, _) = called(SplitParX, Xy, &[12, 30])?;
    assert!(filter.contains("ParUnresolved"), "{filter}");
    assert_ne!(zyg, some("unaffected"));
    let (filter, zyg, units) = called(SplitParX, Xx, &[12])?;
    assert!(filter.contains("ParUnresolved"), "{filter}");
    assert_eq!((zyg, units), (some("inconclusive"), vec![12, 12]));
    // Without a chrY copy, and off the regions, nothing is unresolved.
    let pass = |z, n: &[u32]| ("PASS".to_owned(), some(z), n.to_vec());
    assert_eq!(called(Par, Xy, &[12, 30])?, pass("affected", &[12, 30]));
    assert_eq!(called(X, Xy, &[12])?, pass("unaffected", &[12]));
    // No copy of chrY expected, but reads can lie there: `PASS` would read as "nothing here".
    let (filter, _, units) = called(SplitParY, Xx, &[12])?;
    assert_eq!((filter.as_str(), units), ("ParUnresolved", Vec::new()));
    for class in [ParY, Y] {
        let (filter, _, units) = called(class, Xx, &[12])?;
        assert_eq!((filter.as_str(), units), ("PASS", Vec::new()));
    }
    Ok(())
}
