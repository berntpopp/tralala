//! [`super::report`]: TRGT-catalogue `MC` and `REPCN` conventions (ws-38).

use super::{CatalogMcConvention, CatalogMcParams, CatalogRepcn, report};
use crate::catalog::parse_trgt_catalog;
use crate::genotype::GenotypeConfig;
use crate::genotype::types::{
    CalledAllele, EvidenceCounts, LocusCall, LocusJob, LocusRefContext, UnitSpread,
};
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
        km_sized: false,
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

/// ws-38 r2: a one-mismatch 1 or 2 bp "unit" is half its motif or more, so it is no
/// interruption: `GGGTCCC` between `A` and `T` and `GGTT` between `CA` and `TG` are spacers.
#[test]
fn short_motif_spacers_add_no_unit() -> TestResult {
    for (struc, motifs) in [
        ("(A)nGGGTCCC(T)n", [b"A".to_vec(), b"T".to_vec()]),
        ("(CA)nGGTT(TG)n", [b"CA".to_vec(), b"TG".to_vec()]),
    ] {
        let mut c = htt(None)?;
        c.struc = struc.to_owned();
        c.motifs_ref = motifs.to_vec();
        assert_eq!(
            report(vec![c.clone()], CatalogMcParams::DEFAULT),
            vec![c],
            "{struc}"
        );
    }
    Ok(())
}

/// ws-38 r2: the call's other unit fields move with `REPCN` (a long-read compound call is
/// reported the same way): `SUMCI` by both alleles' shift, `BOTH_GE` and `MOSAIC_REPCN` by one;
/// a spanning read's units by its allele's shift, a partial's lower bound stays.
#[test]
fn unit_fields_and_spanning_reads_move_with_repcn() -> TestResult {
    use crate::genotype::read_evidence::{EvidenceKind, ReadEvidence, Strand};
    let mut c = htt(None)?;
    c.read_tech = crate::genotype::TechMode::HiFi;
    (c.sum_repcn_ci, c.both_alleles_ge, c.mosaic_repcn) = (Some((67, 65, 72)), Some(20), vec![60]);
    let read = |kind, units| ReadEvidence {
        kind,
        allele: Some(1),
        units,
        flank_l: 10,
        flank_r: 10,
        strand: Strand::Forward,
        segs: Vec::new(),
    };
    c.read_evidence = Some(vec![
        read(EvidenceKind::Spanning, 47),
        read(EvidenceKind::InRepeat, 30),
    ]);
    let out = report(vec![c], CatalogMcParams::DEFAULT).remove(0);
    assert_eq!(
        (out.sum_repcn_ci, out.both_alleles_ge, out.mosaic_repcn),
        (Some((75, 73, 80)), Some(24), vec![64])
    );
    let units: Vec<u32> = (out.read_evidence.iter().flatten())
        .map(|e| e.units)
        .collect();
    assert_eq!(units, [51, 30]);
    Ok(())
}

/// The supporting reads' spread (`ALLR`, `ALIQR`) is in the reported `REPCN`'s units: a clean
/// hom read as 20-20 and called 24 shows 24-24.
#[test]
fn read_spread_moves_with_repcn() -> TestResult {
    let mut c = htt(None)?;
    c.alleles[0].spread = UnitSpread::from_sorted(&[20; 8]);
    c.alleles[1].spread = UnitSpread::from_sorted(&[45, 46, 47, 48, 60]);
    let out = report(vec![c], CatalogMcParams::DEFAULT).remove(0);
    let spreads: Vec<_> = out.alleles.iter().map(|a| a.spread).collect();
    let want = [
        UnitSpread::from_sorted(&[24; 8]),
        UnitSpread::from_sorted(&[49, 50, 51, 52, 64]),
    ];
    assert_eq!(spreads, want);
    Ok(())
}

/// ws-38 r2: `first_motif` needs one listed motif per tract: an IUPAC `(GCN)n` (four expanded
/// motifs) or a one-tract `STRUC` keeps the total, as does an allele with an unknown `MC`.
#[test]
fn first_motif_falls_back_to_the_total() -> TestResult {
    let first = CatalogMcParams {
        repcn: CatalogRepcn::FirstMotif,
        ..CatalogMcParams::DEFAULT
    };
    let mut gcn = htt(None)?;
    gcn.struc = "(GCN)n".to_owned();
    gcn.motifs_ref = [b"GCA", b"GCC", b"GCG", b"GCT"]
        .map(|m| m.to_vec())
        .to_vec();
    for a in &mut gcn.alleles {
        a.motif_counts = vec![3, 4, 2, 1];
        (a.repcn, a.ci_lo, a.ci_hi) = (10, 10, 10);
    }
    assert_eq!(report(vec![gcn.clone()], first), vec![gcn]);
    let mut unknown = htt(None)?;
    unknown.alleles[0].motif_counts.clear();
    let out = report(vec![unknown], first).remove(0);
    assert_eq!(shown(&out)[0], (24, 24, 24, vec![]));
    Ok(())
}

/// `FirstMotif` negative shifts must preserve `OPEN_CI_HI` (`u32::MAX`) and re-sort alleles
/// (with their `read_evidence` indices) when the first-motif count inverts the total order.
#[test]
fn first_motif_preserves_open_ci_and_resorts_alleles() -> TestResult {
    use crate::genotype::read_evidence::{EvidenceKind, ReadEvidence, Strand};
    let first = CatalogMcParams {
        repcn: CatalogRepcn::FirstMotif,
        ..CatalogMcParams::DEFAULT
    };
    let mut c = htt(None)?;
    // Total counts 30 (20+10) < 32 (18+14), but FirstMotif counts 22 > 20 -> order inverts!
    c.alleles[0] = allele(30, (28, CalledAllele::OPEN_CI_HI), &[20, 10]);
    c.alleles[1] = allele(32, (30, 34), &[18, 14]);
    c.read_evidence = Some(vec![ReadEvidence {
        kind: EvidenceKind::Spanning,
        allele: Some(0),
        units: 30,
        flank_l: 10,
        flank_r: 10,
        strand: Strand::Forward,
        segs: Vec::new(),
    }]);
    let out = report(vec![c], first).remove(0);
    assert_eq!(out.alleles[0].repcn, 20);
    assert_eq!(out.alleles[1].repcn, 22);
    assert!(
        out.alleles[1].ci_open(),
        "OPEN_CI_HI corrupted: {}",
        out.alleles[1].ci_hi
    );
    // Evidence for old allele 0 (now at index 1) followed its allele and shifted by -8.
    let ev = &out.read_evidence.as_ref().ok_or("ev")?[0];
    assert_eq!((ev.allele, ev.units), (Some(1), 22));
    Ok(())
}
