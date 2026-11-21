//! [`super::report`]: TRGT-catalogue `MC` and `REPCN` conventions (ws-38).

use super::{CatalogMcConvention, CatalogMcParams, CatalogRepcn, report};
use crate::catalog::parse_trgt_catalog;
use crate::genotype::GenotypeConfig;
use crate::genotype::types::{CalledAllele, EvidenceCounts, LocusCall, LocusJob, LocusRefContext};
use crate::repeat_mut::RepeatMutReport;

type TestResult = Result<(), Box<dyn std::error::Error>>;

fn allele(repcn: u32, ci: (u32, u32), mc: &[u32]) -> CalledAllele {
    CalledAllele {
        repcn,
        ci_lo: ci.0,
        ci_hi: ci.1,
        allele_bp: 0,
        motif_counts: mc.to_vec(),
        branch_id: "default".to_owned(),
        alt_seq: None,
        class_resolved: true,
        purity: None,
        somatic_sd: None,
        cpg_meth: None,
        spread: None,
    }
}

/// TRGT-catalogue HTT `13/40` CAG (tune v5.3 truth `MC` `15_9,42_9`), called in pure units.
fn htt(pack: Option<&str>) -> Result<LocusCall, Box<dyn std::error::Error>> {
    let body = "CAG".repeat(19) + "CAACAGCCGCCA" + &"CCG".repeat(7);
    let end = 100 + body.len();
    let bed = format!("chr4\t100\t{end}\tID=HTT;MOTIFS=CAG,CCG;STRUC=(CAG)nCAACAGCCGCCA(CCG)n\n");
    let locus = parse_trgt_catalog(&bed)?.remove(0);
    let window = ["A".repeat(100), body, "A".repeat(100)].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, window.as_bytes())?;
    let job = LocusJob {
        locus: &locus,
        ref_ctx: &ref_ctx,
        reads: &[],
        ploidy: 2,
        sex: GenotypeConfig::default().sex,
        max_long_reads: 0,
        depth: crate::genotype::class_motif::MotifDepth::default(),
        class_motif: crate::genotype::class_motif::ClassMotifParams::DEFAULT,
    };
    let alleles = vec![
        allele(20, (20, 20), &[13, 7]),
        allele(47, (45, 52), &[40, 7]),
    ];
    let counts = EvidenceCounts {
        enclosing: 1,
        ..EvidenceCounts::default()
    };
    let mut call = job.finish_call(alleles, (0, false), RepeatMutReport::default(), counts);
    call.pack_gene = pack.map(str::to_owned);
    Ok(call)
}

fn shown(c: &LocusCall) -> Vec<(u32, u32, u32, Vec<u32>)> {
    (c.alleles.iter())
        .map(|a| (a.repcn, a.ci_lo, a.ci_hi, a.motif_counts.clone()))
        .collect()
}

#[test]
fn nearest_motif_gives_the_interruption_units_to_their_nearest_motif() -> TestResult {
    let out = report(vec![htt(None)?], CatalogMcParams::DEFAULT);
    let want = [(24, 24, 24, vec![15, 9]), (51, 49, 56, vec![42, 9])];
    assert_eq!(shown(&out[0]), want);
    Ok(())
}

#[test]
fn pure_total_is_the_previous_output_and_first_motif_reports_its_count() -> TestResult {
    let pure = CatalogMcParams {
        convention: CatalogMcConvention::Pure,
        ..CatalogMcParams::DEFAULT
    };
    assert_eq!(report(vec![htt(None)?], pure), vec![htt(None)?]);
    let first = CatalogMcParams {
        repcn: CatalogRepcn::FirstMotif,
        ..CatalogMcParams::DEFAULT
    };
    let want = [(15, 15, 15, vec![15, 9]), (42, 40, 47, vec![42, 9])];
    assert_eq!(shown(&report(vec![htt(None)?], first)[0]), want);
    Ok(())
}

#[test]
fn pack_and_eh_calls_are_left_alone() -> TestResult {
    let pack = htt(Some("HTT"))?;
    assert_eq!(
        report(vec![pack.clone()], CatalogMcParams::DEFAULT),
        vec![pack]
    );
    let mut eh = htt(None)?;
    eh.struc = "(CAG)*CAACAGCCGCCA(CCG)*".to_owned();
    assert_eq!(report(vec![eh.clone()], CatalogMcParams::DEFAULT), vec![eh]);
    Ok(())
}

#[test]
fn a_spacer_literal_adds_no_unit() -> TestResult {
    let mut arx = htt(None)?;
    arx.struc = "(CAG)nGATTACAGATTA(CCG)n".to_owned();
    assert_eq!(
        report(vec![arx.clone()], CatalogMcParams::DEFAULT),
        vec![arx]
    );
    Ok(())
}
