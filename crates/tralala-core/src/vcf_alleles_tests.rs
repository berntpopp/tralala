use std::error::Error;

use super::*;
use crate::automaton::FrameshiftCall;
use crate::genotype::read_evidence::{EvidenceKind, ReadEvidence, Strand};
use crate::genotype::{EvidenceCounts, TechMode};
use crate::repeat_mut::RepeatMutReport;
use crate::vcf::{write_json_report, write_tsv_report, write_vcf};

type TestResult = Result<(), Box<dyn Error>>;

/// An allele without a sequence, its class seen.
fn allele(repcn: u32, bp: u32, class: &str) -> CalledAllele {
    CalledAllele {
        repcn,
        ci_lo: repcn,
        ci_hi: repcn,
        allele_bp: bp,
        motif_counts: vec![repcn],
        branch_id: class.to_owned(),
        alt_seq: None,
        class_resolved: true,
        purity: None,
        somatic_sd: None,
        cpg_meth: None,
        spread: None,
        km_sized: false,
    }
}

fn with_seq(mut a: CalledAllele, seq: &[u8]) -> CalledAllele {
    a.alt_seq = Some(seq.to_vec());
    a
}

fn call(alleles: Vec<CalledAllele>, bands: &[&str]) -> LocusCall {
    LocusCall {
        locus_id: "L".to_owned(),
        read_tech: TechMode::ShortRead,
        chrom: "chr1".to_owned(),
        pos_1based: 100,
        end_1based: 130,
        ref_bases: b"TCAGCAG".to_vec(),
        has_pad_base: true,
        motifs_ref: vec![b"CAG".to_vec()],
        struc: "(CAG)n".to_owned(),
        ploidy: alleles.len(),
        alleles,
        gq: 60,
        biallelic_ridge: false,
        sum_repcn_ci: None,
        both_alleles_ge: None,
        capture_lower_bound: false,
        lower_bound_bp: None,
        frameshift: None,
        repeat_mut: RepeatMutReport::default(),
        read_counts: EvidenceCounts {
            enclosing: 24,
            ..EvidenceCounts::default()
        },
        pack_gene: Some("G".to_owned()),
        str_band: bands.iter().map(|b| Some((*b).to_owned())).collect(),
        str_zyg: None,
        str_flags: Vec::new(),
        low_support: false,
        mosaic_repcn: Vec::new(),
        mosaic_frac: Vec::new(),
        mosaic_switch: false,
        read_evidence: None,
        pool_evidence: None,
        hemi_test: None,
    }
}

/// The `##ALT` lines but `VNTRMUT`'s, and the record's columns.
fn vcf(c: &LocusCall) -> Result<(Vec<String>, Vec<String>), Box<dyn Error>> {
    let mut out = Vec::new();
    write_vcf(&mut out, "S", &[], std::slice::from_ref(c))?;
    let text = String::from_utf8(out)?;
    let alts = (text.lines())
        .filter(|l| l.starts_with("##ALT=") && !l.contains("VNTRMUT"))
        .map(str::to_owned);
    let row = text.lines().last().ok_or("no record")?;
    Ok((alts.collect(), row.split('\t').map(str::to_owned).collect()))
}

fn tsv(c: &LocusCall) -> Result<BTreeMap<String, String>, Box<dyn Error>> {
    let mut out = Vec::new();
    write_tsv_report(&mut out, "S", &[], std::slice::from_ref(c))?;
    let text = String::from_utf8(out)?;
    let mut lines = text.lines().map(|l| l.split('\t').map(str::to_owned));
    let (head, row) = (lines.next().ok_or("head")?, lines.next().ok_or("row")?);
    Ok(head.zip(row).collect())
}

fn json(c: &LocusCall) -> Result<serde_json::Value, Box<dyn Error>> {
    let mut out = Vec::new();
    write_json_report(&mut out, "S", std::slice::from_ref(c))?;
    Ok(serde_json::from_slice::<serde_json::Value>(&out)?["loci"][0].take())
}

fn info<'a>(row: &'a [String], key: &str) -> Option<&'a str> {
    (row[7].split(';')).find_map(|f| f.strip_prefix(key)?.strip_prefix('='))
}

/// `AAGGG_exp` sorts after `AAAGG_exp`: the bands, and each read's allele, have to move with
/// the alleles in every output (two equal 800-unit `RFC1` alleles).
#[test]
fn bands_and_reads_follow_their_alleles_in_every_output() -> TestResult {
    let mut c = call(
        vec![
            allele(800, 4_000, "AAGGG_exp"),
            allele(800, 4_000, "AAAGG_exp"),
        ],
        &["pathogenic", "reduced_penetrance"],
    );
    let read = |allele, units| ReadEvidence {
        kind: EvidenceKind::Spanning,
        allele,
        units,
        flank_l: 1,
        flank_r: 1,
        strand: Strand::Forward,
        segs: Vec::new(),
    };
    c.read_evidence = Some(vec![read(Some(0), 7), read(Some(1), 8), read(None, 9)]);
    let (_, row) = vcf(&c)?;
    assert_eq!(info(&row, "CLASS"), Some("AAAGG_exp,AAGGG_exp"));
    assert_eq!(
        info(&row, "STR_BAND"),
        Some("reduced_penetrance,pathogenic")
    );
    let t = tsv(&c)?;
    assert_eq!(t["class"], "AAAGG_exp,AAGGG_exp");
    assert_eq!(t["str_band"], "reduced_penetrance,pathogenic");
    let j = json(&c)?;
    assert_eq!(j["alleles"][0]["branch_id"], "AAAGG_exp");
    assert_eq!(j["str_band"][0], "reduced_penetrance");
    let reads: Vec<_> = (j["read_evidence"].as_array().ok_or("reads")?.iter())
        .map(|r| (r["units"].as_u64(), r["allele"].as_u64()))
        .collect();
    let want = [(Some(7), Some(1)), (Some(8), Some(0)), (Some(9), None)];
    assert_eq!(reads, want);
    Ok(())
}

#[test]
fn dropped_alleles_take_their_band_and_reads_with_them() {
    let mut c = call(vec![allele(5, 15, "a"), allele(9, 27, "b")], &["x", "y"]);
    c.keep_first_alleles(1);
    assert_eq!(
        (c.alleles.len(), c.str_band),
        (1, vec![Some("x".to_owned())])
    );
}

/// `call`'s `ALT` and `GT`; every symbolic `ALT` it uses, and no other, is declared.
fn alt_and_gt(alleles: Vec<CalledAllele>) -> Result<(String, String), Box<dyn Error>> {
    let (header, row) = vcf(&call(alleles, &[]))?;
    let mut ids: Vec<String> = (row[4].split(','))
        .filter_map(|a| Some(a.strip_prefix('<')?.strip_suffix('>')?.to_owned()))
        .collect();
    ids.sort();
    let mut declared: Vec<String> = (header.iter())
        .filter_map(|h| Some(h.strip_prefix("##ALT=<ID=")?.split_once(',')?.0.to_owned()))
        .collect();
    declared.sort();
    assert_eq!(declared, ids, "{header:?}");
    let gt = row[9].split(':').next().unwrap_or_default();
    Ok((row[4].clone(), gt.to_owned()))
}

#[test]
fn different_alleles_of_equal_units_are_different_alts() -> TestResult {
    let d = |bp| allele(14, bp, "d");
    let (a, b) = (allele(14, 250, "a"), allele(14, 250, "b"));
    // A class no read showed is no evidence of a second allele.
    let mut unseen = b.clone();
    unseen.class_resolved = false;
    for (alleles, alt, gt) in [
        (vec![d(250), d(250)], "<STR14>", "1/1"),
        (vec![d(250), allele(15, 253, "d")], "<STR14>,<STR15>", "1/2"),
        // DBQD2_XYLT1: the uncounted part differs.
        (vec![d(250), d(265)], "<STR14>,<STR14:265bp>", "1/2"),
        (vec![a.clone(), b.clone()], "<STR14>,<STR14:b>", "1/2"),
        (vec![a.clone(), unseen], "<STR14>", "1/1"),
        (
            vec![a, b, allele(14, 265, "b")],
            "<STR14>,<STR14:b>,<STR14:265bp>",
            "1/2/3",
        ),
    ] {
        assert_eq!(alt_and_gt(alleles)?, (alt.to_owned(), gt.to_owned()));
    }
    let header = vcf(&call(vec![d(250), d(265)], &[]))?.0;
    let want = [
        "##ALT=<ID=STR14,Description=\"Tandem repeat of 14 units\">",
        "##ALT=<ID=STR14:265bp,Description=\"Tandem repeat of 14 units, 265 bp\">",
    ];
    assert_eq!(header, want);
    Ok(())
}

#[test]
fn alleles_with_a_sequence_keep_their_alt() -> TestResult {
    let seq = |s: &[u8]| with_seq(allele(1, 3, "d"), s);
    let long = allele(14, 42, "d");
    for (alleles, alt, gt) in [
        (vec![seq(b"CAG"), long.clone()], "TCAG,<STR14>", "1/2"),
        (vec![seq(b"CAG"), seq(b"CAA")], "TCAG,TCAA", "1/2"),
        (vec![seq(b"CAG"), seq(b"CAG")], "TCAG", "1/1"),
        (vec![seq(b"CAGCAG"), long], "<STR14>", "0/1"),
    ] {
        assert_eq!(alt_and_gt(alleles)?, (alt.to_owned(), gt.to_owned()));
    }
    Ok(())
}

/// #89 `./1`: every per-allele list has an entry for the unresolved slot, as `GT` does.
#[test]
fn an_unresolved_slot_is_a_dot_in_every_list() -> TestResult {
    let mut long = allele(900, 2_700, "exp");
    long.purity = Some(0.5);
    let mut c = call(vec![long], &["pathogenic"]);
    c.ploidy = 2;
    let (_, row) = vcf(&c)?;
    let want = "./1:.,2700:.,900:./900:./900-900:60:.,0.500:.:.:.:.:.:.";
    assert_eq!(row[9], want);
    assert_eq!(info(&row, "CLASS"), Some(".,exp"));
    assert_eq!(info(&row, "STR_BAND"), Some(".,pathogenic"));
    let t = tsv(&c)?;
    let lists = ["gt", "repcn", "al_bp", "mc", "class", "str_band"].map(|k| t[k].as_str());
    assert_eq!(
        lists,
        ["./1", "./900", ".,2700", ".,900", ".,exp", ".,pathogenic"]
    );
    // The JSON lists the resolved alleles only.
    let j = json(&c)?;
    assert_eq!(j["alleles"].as_array().map(Vec::len), Some(1));
    assert_eq!(j["str_band"].as_array().map(Vec::len), Some(1));
    Ok(())
}

#[test]
fn json_interval_is_the_one_repci_prints() -> TestResult {
    let mut a = allele(20, 60, "d");
    (a.ci_lo, a.ci_hi) = (22, 18);
    let mut open = allele(30, 90, "d");
    (open.ci_lo, open.ci_hi) = (33, CalledAllele::OPEN_CI_HI);
    let c = call(vec![a, open], &[]);
    assert_eq!(vcf(&c)?.1[9].split(':').nth(4), Some("20-20/30-."));
    let j = json(&c)?;
    let ci = |i: usize| {
        let a = &j["alleles"][i];
        (a["ci_lo"].as_u64(), a["ci_hi"].as_u64())
    };
    assert_eq!([ci(0), ci(1)], [(Some(20), Some(20)), (Some(30), None)]);
    Ok(())
}

/// `FS_VAR` and `FORMAT/FS` are single values: no separator of either column survives.
#[test]
fn a_frameshift_name_holds_no_separator() -> TestResult {
    let mut c = call(vec![allele(20, 60, "d"), allele(20, 60, "d")], &[]);
    c.frameshift = Some(FrameshiftCall {
        variant_name: "ins=C,8:a|b;c d".to_owned(),
        copy_state: 1,
        mut_count: 4,
        wt_count: 5,
        d_hat_per_hap: 1.0,
        eps_plus: 0.0,
        ln_bayes_factor: 1.0,
        phred_qual: 9,
        is_frameshift_pathogenic: true,
    });
    let (_, row) = vcf(&c)?;
    assert_eq!(info(&row, "FS_VAR"), Some("ins_C_8_a_b_c_d"));
    assert_eq!(row[9].split(':').nth(9), Some("ins_C_8_a_b_c_d|4|5"));
    Ok(())
}
