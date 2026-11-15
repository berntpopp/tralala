//! Integration tests for `tralala_core::catalog` across all 4 formats and all 71 real packs.

use std::error::Error;
use std::fs::{self, DirEntry};
use std::path::Path;

use tralala_core::catalog::{
    ChromClass, CompiledSegment, Karyotype, load_pack_json, load_pack_json_with_ref,
    load_packs_from_strs, parse_bed_catalog, parse_eh_catalog, parse_trgt_catalog,
};

type TestResult = Result<(), Box<dyn Error>>;

const PACKS_DIR: &str = "/home/bernt-popp/development/tralala-sim/packs";

#[test]
fn load_every_real_pack_on_hg38() -> TestResult {
    let dir = Path::new(PACKS_DIR);
    if !dir.exists() {
        return Ok(());
    }
    let mut entries: Vec<DirEntry> = fs::read_dir(dir)?.filter_map(Result::ok).collect();
    entries.sort_by_key(DirEntry::file_name);
    assert!(entries.len() >= 70);

    let mut raw_jsons = Vec::with_capacity(entries.len());
    for entry in entries {
        let pack_path = entry.path().join("pack.json");
        if !pack_path.exists() {
            continue;
        }
        let json_str = fs::read_to_string(&pack_path)?;
        let spec = load_pack_json(&json_str, "hg38")?;
        assert!(!spec.branches.is_empty(), "empty branches on {}", spec.id);
        assert_eq!(spec.branches[0].id, "default");
        assert!(
            !spec.motifs_ref_oriented.is_empty(),
            "empty motifs on {}",
            spec.id
        );
        assert!(spec.start0 < spec.end);

        let prob_sum: f64 = spec.branches.iter().map(|b| b.ln_prior.exp()).sum();
        assert!((prob_sum - 1.0).abs() < 1e-9);
        raw_jsons.push(json_str);
    }
    let batch = load_packs_from_strs(&raw_jsons, "hg38")?;
    assert!(batch.len() >= 70);
    Ok(())
}

#[test]
fn curated_xylt1_muc1_and_nipa1_invariants() -> TestResult {
    let dir = Path::new(PACKS_DIR);
    if !dir.exists() {
        return Ok(());
    }
    // 1. DBQD2_XYLT1: unpatched reference coordinates preserved (15 bp) + 256 bp build patch
    let xylt1 = load_pack_json(
        &fs::read_to_string(dir.join("DBQD2_XYLT1/pack.json"))?,
        "hg38",
    )?;
    assert_eq!(xylt1.ref_len_bp(), 15);
    assert_eq!(xylt1.patches.len(), 1);
    assert_eq!(xylt1.patches[0].sequence.len(), 256);

    // 2. ADTKD_MUC1: gene orientation on '-' strand => orientation_flip == true, 36 units, dupC
    let muc1 = load_pack_json(
        &fs::read_to_string(dir.join("ADTKD_MUC1/pack.json"))?,
        "hg38",
    )?;
    assert!(muc1.orientation_flip);
    assert_eq!(muc1.primary_motif_len, 60);
    let unit_count = match &muc1.branches[0].segments[0] {
        CompiledSegment::Repeat { units, .. } => units.len(),
        _ => 0,
    };
    assert_eq!(unit_count, 36);
    let dup_c = muc1
        .variants
        .iter()
        .find(|v| v.id == "dupC")
        .ok_or("missing dupC variant")?;
    assert_eq!(dup_c.net_len, 1);
    assert!(dup_c.is_frameshift);
    assert!(muc1.is_pathogenic_variant(dup_c, 5));

    // 3. ALS_NIPA1 on hg19: build.reverse == true => orientation_flip == true, ref motif == CGC
    let nipa1 = load_pack_json(
        &fs::read_to_string(dir.join("ALS_NIPA1/pack.json"))?,
        "hg19",
    )?;
    assert!(nipa1.orientation_flip);
    assert_eq!(nipa1.motifs_ref_oriented, vec![b"CGC".to_vec()]);
    Ok(())
}

#[test]
fn dm2_primary_motif_variant_frameshift_flag_and_bed_gene_ids() -> TestResult {
    let dir = Path::new(PACKS_DIR);
    if dir.exists() {
        let muc1 = load_pack_json(
            &fs::read_to_string(dir.join("ADTKD_MUC1/pack.json"))?,
            "hg38",
        )?;
        let benign_ins = muc1
            .variants
            .iter()
            .find(|v| v.id == "insCCC_benign")
            .ok_or("missing insCCC_benign")?;
        assert!(!benign_ins.is_frameshift);
        let snp_test = muc1
            .variants
            .iter()
            .find(|v| v.id == "snpA_testing")
            .ok_or("missing snpA_testing")?;
        assert!(!snp_test.is_frameshift);

        let dm2 = load_pack_json(&fs::read_to_string(dir.join("DM2_CNBP/pack.json"))?, "hg38")?;
        assert_eq!(dm2.motifs_ref_oriented[0], b"CAGG");
        assert_eq!(dm2.primary_motif_len, 4);
    }

    let bed_genes = "\
chr4\t3074876\t3074933\tHTT
chr4\t3074876\t3074933\tHTT\t0\t+
chr21\t43776443\t43776479\tCSTB
";
    let parsed = parse_bed_catalog(bed_genes)?;
    assert_eq!(parsed.len(), 3);
    assert_eq!(parsed[0].id, "HTT");
    assert_eq!(parsed[0].struc_summary, "<TR>");
    assert_eq!(parsed[1].id, "HTT");
    assert_eq!(parsed[1].struc_summary, "<TR>");
    assert_eq!(parsed[2].id, "CSTB");
    Ok(())
}

#[test]
fn curated_tbp_htt_and_arx_invariants() -> TestResult {
    let dir = Path::new(PACKS_DIR);
    if !dir.exists() {
        return Ok(());
    }
    // 4. SCA17_TBP: counted fixed spacers contribute counted_units
    let tbp = load_pack_json(
        &fs::read_to_string(dir.join("SCA17_TBP/pack.json"))?,
        "hg38",
    )?;
    let fixed_counted: u32 = tbp.branches[0]
        .segments
        .iter()
        .filter_map(|s| match s {
            CompiledSegment::Fixed { counted_units, .. } => Some(*counted_units),
            _ => None,
        })
        .sum();
    assert!(fixed_counted >= 4);

    // 5. HD_HTT: zero-weight loss_of_interruption floored >= 1e-4 so ln_prior is finite
    let htt = load_pack_json(&fs::read_to_string(dir.join("HD_HTT/pack.json"))?, "hg38")?;
    let loi = htt
        .branches
        .iter()
        .find(|b| b.id == "loss_of_interruption")
        .ok_or("missing loss_of_interruption")?;
    assert!(loi.ln_prior.is_finite());

    // 6. REGION_ARX: ReferenceGap resolves cleanly without reverse-complementing
    let arx_str = fs::read_to_string(dir.join("REGION_ARX/pack.json"))?;
    let mut arx = load_pack_json_with_ref(&arx_str, "hg38", None)?;
    assert_eq!(arx.chrom_class, ChromClass::X);
    let gap_end = arx.branches[0]
        .segments
        .iter()
        .filter_map(|s| match s {
            CompiledSegment::ReferenceGap { end, .. } => Some(*end),
            _ => None,
        })
        .max()
        .ok_or("missing ReferenceGap on ARX")?;
    let end_usize = usize::try_from(gap_end)?;
    let mut fake_chrx = vec![b'A'; end_usize + 64];
    fake_chrx[(end_usize - 4)..end_usize].copy_from_slice(b"TGCA");
    arx.resolve_reference_gaps(&fake_chrx)?;
    Ok(())
}

#[test]
fn karyotype_ploidy_all_six_sexes() {
    assert_eq!(ChromClass::Autosome.ploidy_for_sex(Karyotype::X0), 2);
    assert_eq!(ChromClass::X.ploidy_for_sex(Karyotype::Xy), 1);
    assert_eq!(ChromClass::X.ploidy_for_sex(Karyotype::Xx), 2);
    assert_eq!(ChromClass::X.ploidy_for_sex(Karyotype::Xxx), 3);
    assert_eq!(ChromClass::Y.ploidy_for_sex(Karyotype::Xx), 0);
    assert_eq!(ChromClass::Y.ploidy_for_sex(Karyotype::Xxy), 1);
    assert_eq!(ChromClass::Y.ploidy_for_sex(Karyotype::Xyy), 2);
    assert_eq!(ChromClass::Mt.ploidy_for_sex(Karyotype::Xx), 1);
}

#[test]
fn trgt_eh_and_bed_catalog_parsers() -> TestResult {
    let trgt_txt = "\
chr4\t3074876\t3074933\tID=HTT;MOTIFS=CAG,CCG;STRUC=(CAG)nCAACAGCCGCCA(CCG)n
chr9\t27573528\t27573546\tID=C9ORF72;MOTIFS=GGCCCC;STRUC=<TR>
";
    let trgt = parse_trgt_catalog(trgt_txt)?;
    assert_eq!(trgt.len(), 2);
    assert_eq!(trgt[0].branches.len(), 2);
    assert_eq!(trgt[0].branches[1].id, "spacer_lost");

    let eh_json = r#"[
      {
        "LocusId": "ARX",
        "LocusStructure": "(GCN)*",
        "ReferenceRegion": "chrX:25013649-25013697",
        "OfftargetRegions": ["chr2:1000-1100"]
      },
      {
        "LocusId": "HTT",
        "LocusStructure": "(CAG)*CAACAG(CCG)*",
        "ReferenceRegion": ["chr4:3074876-3074933", "chr4:3074939-3074966"],
        "VariantId": ["HTT_CAG", "HTT_CCG"]
      }
    ]"#;
    let eh = parse_eh_catalog(eh_json)?;
    assert_eq!(eh.len(), 2);
    assert_eq!(eh[0].motifs_ref_oriented.len(), 4);
    assert_eq!(eh[0].paralogs.len(), 1);
    assert_eq!(eh[1].start0, 3_074_876);
    assert_eq!(eh[1].end, 3_074_966);

    let bed_txt = "\
chr1\t100\t130
chr2\t200\t260\tCAG
chr3\t300\t350\tATXN\tCTG
chrX\t400\t460\tFMR1\tCGG\t+
";
    let bed = parse_bed_catalog(bed_txt)?;
    assert_eq!(bed.len(), 4);
    assert_eq!(bed[1].motifs_ref_oriented, vec![b"CAG".to_vec()]);
    assert_eq!(bed[2].id, "ATXN");
    assert_eq!(bed[3].chrom_class, ChromClass::X);
    Ok(())
}

#[test]
fn malformed_catalog_inputs_return_errors() {
    assert!(load_pack_json("{not json", "hg38").is_err());
    let missing_build = r#"{
      "schema": "tralala-locus-pack/1",
      "id": "X",
      "chrom_class": "autosome",
      "unit_orientation": "reference",
      "identity": {},
      "builds": { "hg38": { "chrom": "chr1", "start0": 10, "end": 20 } },
      "units": { "U": "CAG" },
      "segments": [{ "id": "b", "kind": "fixed", "sequence": "CAG" }]
    }"#;
    assert!(load_pack_json(missing_build, "t2t").is_err());
    assert!(parse_trgt_catalog("chr1\t200\t100\tID=BAD;MOTIFS=CAG;STRUC=(CAG)n").is_err());
    assert!(
        parse_eh_catalog(r#"[{"LocusId":"X","LocusStructure":"()","ReferenceRegion":"chr1:1-9"}]"#)
            .is_err()
    );
    assert!(parse_bed_catalog("chr1\t50\n").is_err());
}

#[test]
fn bundled_muc1_pack_parses_across_all_three_genome_builds() -> TestResult {
    let bundled = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../packs/ADTKD_MUC1/pack.json");
    assert!(bundled.is_file());
    let raw_json = fs::read_to_string(&bundled)?;
    for build in ["hg19", "hg38", "t2t"] {
        let muc1 = load_pack_json(&raw_json, build)?;
        assert!(muc1.has_repeat_mut_rules());
        assert_eq!(muc1.variants.len(), 20);
        let fs_cnt = muc1.variants.iter().filter(|v| v.is_frameshift).count();
        assert_eq!(fs_cnt, 15, "expected 15 +1 mod 3 frameshifts on {build}");
    }
    Ok(())
}

const CUSTOM_RULE_PACK_JSON: &str = r#"{
  "schema": "tralala-locus-pack/1",
  "id": "SYNTH_VNTR",
  "chrom_class": "autosome",
  "unit_orientation": "gene",
  "identity": { "strand": "+" },
  "decoy_sequences": ["GCCCACGGTGTCACCTCGGCCCCGGACACCAGGCCGGCCCCGGGCTCCACCGCCCCCCCAT"],
  "builds": { "hg38": { "chrom": "chr1", "start0": 1000, "end": 1120 } },
  "units": { "X": "GCCCACGGTGTCACCTCGGCCCCGGACACCAGGCCGGCCCCGGGCTCCACCGCCCCCCCA" },
  "segments": [{
    "id": "vntr",
    "kind": "repeat",
    "chain": { "start": { "X": 1.0 }, "end_states": ["X"], "transitions": { "X": { "X": 1.0 } } },
    "length": { "kind": "uniform", "min": 2, "max": 10 }
  }],
  "variant_rules": [{ "id": "plus1_only", "segment": "vntr", "net_len_mod3": 1, "class": "pathogenic" }],
  "variants": {
    "del1bp_neutral": {
      "segment": "vntr",
      "allowed_units": ["X"],
      "edits": [{ "start": 10, "del_len": 1, "ins": "" }],
      "kind": "synthetic",
      "strict": false
    },
    "annotated_safe_ins1": {
      "segment": "vntr",
      "allowed_units": ["X"],
      "edits": [{ "start": 10, "del_len": 0, "ins": "A" }],
      "kind": "synthetic",
      "class": "benign",
      "strict": false
    },
    "true_plus1": {
      "segment": "vntr",
      "allowed_units": ["X"],
      "edits": [{ "start": 60, "del_len": 0, "ins": "C" }],
      "kind": "real",
      "strict": false
    }
  }
}"#;

#[test]
fn rule_driven_frameshift_classification_and_decoys() -> TestResult {
    let spec = load_pack_json(CUSTOM_RULE_PACK_JSON, "hg38")?;
    assert_eq!(spec.decoy_sequences.len(), 1);
    assert!(spec.has_repeat_mut_rules());
    assert!(spec.matches_pathogenic_rule("vntr", 5, 1));
    assert!(!spec.matches_pathogenic_rule("vntr", 5, -1));

    let find_fs = |id: &str| {
        spec.variants
            .iter()
            .find(|v| v.id == id)
            .map(|v| v.is_frameshift)
    };
    assert_eq!(find_fs("del1bp_neutral"), Some(false));
    assert_eq!(find_fs("annotated_safe_ins1"), Some(false));
    assert_eq!(find_fs("true_plus1"), Some(true));
    Ok(())
}
