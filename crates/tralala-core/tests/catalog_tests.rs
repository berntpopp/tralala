//! Integration tests for `tralala_core::catalog` across all 4 formats and all 71 real packs.

use std::error::Error;
use std::fs::{self, DirEntry};
use std::path::{Path, PathBuf};

use tralala_core::catalog::{
    ChromClass, CompiledSegment, Karyotype, SegmentLengthPrior, load_pack_json,
    load_pack_json_with_ref, load_packs_from_strs, merge_pack_overrides, parse_bed_catalog,
    parse_eh_catalog, parse_trgt_catalog,
};

fn eh_record(structure: &str, regions: &str) -> String {
    format!(r#"{{"LocusId": "L", "LocusStructure": "{structure}", "ReferenceRegion": {regions}}}"#)
}

#[test]
fn struc_rejects_unquantified_groups_keeps_min_max_and_rejects_reversed_regions() -> TestResult {
    let trgt = |struc: &str| {
        parse_trgt_catalog(&format!("chr1\t100\t160\tID=L;MOTIFS=CAG;STRUC={struc}\n"))
    };
    // Unquantified groups are not counted repeats (EH small-variant groups, catalog typos).
    for struc in ["(A|T)(CAG)n", "(CAG)CAA(CAG)n", "(CAG)"] {
        assert!(trgt(struc).is_err(), "{struc} accepted");
    }
    assert!(parse_eh_catalog(&eh_record("(A|T)(CAG)*", r#""chr1:100-160""#)).is_err());

    // {min,max} keeps its bounds instead of silently becoming unbounded.
    let loc = trgt("(CAG){2,5}")?.remove(0);
    let CompiledSegment::Repeat { length_prior, .. } = &loc.branches[0].segments[0] else {
        return Err("expected a repeat segment".into());
    };
    assert_eq!(
        *length_prior,
        SegmentLengthPrior::Uniform { min: 2, max: 5 }
    );
    assert!(trgt("(CAG){5,2}").is_err());

    let two = r#"["chr1:100-130", "chr1:140-160"]"#;
    assert!(parse_eh_catalog(&eh_record("(CAG)*(CCG)*", two)).is_ok());
    let reversed = r#"["chr1:140-160", "chr1:100-130"]"#;
    assert!(parse_eh_catalog(&eh_record("(CAG)*(CCG)*", reversed)).is_err());
    Ok(())
}

#[test]
fn eh_small_variant_entries_are_skipped_but_mixed_structures_still_error() -> TestResult {
    let eh = r#"[
      {"LocusId": "SMN1", "LocusStructure": "(A|T)", "ReferenceRegion": "chr5:70951940-70951941",
       "VariantType": "SmallVariant"},
      {"LocusId": "SMN2", "LocusStructure": "(A|T)(C|G)",
       "ReferenceRegion": ["chr5:70076520-70076521", "chr5:70076600-70076601"],
       "VariantType": ["SmallVariant", "SmallVariant"]},
      {"LocusId": "HTT", "LocusStructure": "(CAG)*", "ReferenceRegion": "chr4:3074876-3074933",
       "VariantType": "Repeat"}
    ]"#;
    let loci = parse_eh_catalog(eh)?;
    let ids: Vec<&str> = loci.iter().map(|l| l.id.as_str()).collect();
    assert_eq!(ids, ["HTT"]);

    let mixed = r#"[{"LocusId": "M", "LocusStructure": "(CAG)*(A|T)",
      "ReferenceRegion": ["chr1:100-130", "chr1:130-131"], "VariantType": ["Repeat", "SmallVariant"]}]"#;
    let err = parse_eh_catalog(mixed)
        .err()
        .ok_or("mixed structure accepted")?;
    assert!(err.to_string().contains("quantifier"), "{err}");
    Ok(())
}

type TestResult = Result<(), Box<dyn Error>>;

fn packs_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../packs")
}

#[test]
fn load_every_real_pack_on_hg38() -> TestResult {
    let dir = packs_dir();
    let mut entries: Vec<DirEntry> = fs::read_dir(&dir)?.filter_map(Result::ok).collect();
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
    let dir = packs_dir();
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
fn dm2_primary_motif_and_muc1_variant_frameshift_flags() -> TestResult {
    let dir = packs_dir();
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
    Ok(())
}

#[test]
fn bed_gene_ids_require_motif() -> TestResult {
    // Gene-name-only lines carry no motif: reject rather than guess A/C/G/T homopolymers.
    for line in [
        "chr4\t3074876\t3074933\tHTT\n",
        "chr4\t3074876\t3074933\tHTT\t0\t+\n",
        "chr21\t43776443\t43776479\tCSTB\n",
        "chr1\t100\t130\n",
        "chr1\t100\t130\tID=X;STRUC=<TR>\n",
    ] {
        assert!(
            parse_bed_catalog(line).is_err(),
            "accepted motif-less line {line:?}"
        );
    }
    let parsed = parse_bed_catalog("chr4\t3074876\t3074933\tHTT\tCAG\n")?;
    assert_eq!(parsed[0].id, "HTT");
    assert_eq!(parsed[0].motifs_ref_oriented, vec![b"CAG".to_vec()]);
    Ok(())
}

#[test]
fn curated_tbp_htt_and_arx_invariants() -> TestResult {
    let dir = packs_dir();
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
    // Not a default pack since #33 (it overlaps PRTS/EIEE1_ARX); vendored from tralala-sim packs-region/.
    let arx_path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/packs-region/REGION_ARX/pack.json"
    );
    let arx_str = fs::read_to_string(arx_path)?;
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
fn refseq_accessions_map_to_chrom_classes() {
    // #39: RefSeq `NC_` names used to default to `Autosome`.
    assert_eq!(ChromClass::from_chrom_name("NC_000023.11"), ChromClass::X);
    assert_eq!(ChromClass::from_chrom_name("NC_000024.10"), ChromClass::Y);
    assert_eq!(ChromClass::from_chrom_name("NC_012920.1"), ChromClass::Mt);
    assert_eq!(
        ChromClass::from_chrom_name("NC_000001.11"),
        ChromClass::Autosome
    );
    assert_eq!(ChromClass::from_chrom_name("chrX"), ChromClass::X);
    assert_eq!(ChromClass::from_chrom_name("MT"), ChromClass::Mt);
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
chr2\t200\t260\tCAG
chr3\t300\t350\tATXN\tCTG
chrX\t400\t460\tFMR1\tCGG\t+
";
    let bed = parse_bed_catalog(bed_txt)?;
    assert_eq!(bed.len(), 3);
    assert_eq!(bed[0].motifs_ref_oriented, vec![b"CAG".to_vec()]);
    assert_eq!(bed[1].id, "ATXN");
    assert_eq!(bed[2].chrom_class, ChromClass::X);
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
fn pack_variants_that_cannot_apply_are_rejected_at_load() -> TestResult {
    let bundled = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../packs/ADTKD_MUC1/pack.json");
    let raw = fs::read_to_string(&bundled)?;
    let big_del = "\"del_len\": 26,\n     \"ins\": \"\",\n     \"start\": 1\n";
    assert!(raw.contains(big_del) && raw.contains("\"net_len\": -26,"));
    let broken = [
        // Edit starts beyond the 60 bp unit.
        raw.replace(big_del, &big_del.replace("\"start\": 1", "\"start\": 70")),
        // net_len contradicts the edit (drives is_frameshift).
        raw.replace("\"net_len\": -26,", "\"net_len\": -25,"),
        // Unknown segment id.
        raw.replacen(
            "\"segment\": \"vntr\",\n   \"strict\"",
            "\"segment\": \"vntrr\",\n   \"strict\"",
            1,
        ),
    ];
    for (i, json) in broken.iter().enumerate() {
        assert_ne!(json, &raw, "case {i} did not mutate the pack");
        assert!(load_pack_json(json, "hg38").is_err(), "case {i} loaded");
    }
    Ok(())
}

#[test]
fn bundled_muc1_pack_parses_across_all_three_genome_builds() -> TestResult {
    let bundled = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../packs/ADTKD_MUC1/pack.json");
    assert!(bundled.is_file());
    let raw_json = fs::read_to_string(&bundled)?;
    for build in ["hg19", "hg38", "t2t"] {
        let muc1 = load_pack_json(&raw_json, build)?;
        assert!(muc1.has_repeat_mut_rules());
        // sim 9c86ad9 dropped the caller-fork ins25bp_saei (orientation off-by-one of ins25bp).
        assert_eq!(muc1.variants.len(), 19);
        let fs_cnt = muc1.variants.iter().filter(|v| v.is_frameshift).count();
        assert_eq!(fs_cnt, 14, "expected 14 +1 mod 3 frameshifts on {build}");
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

#[test]
fn packs_override_catalog_lines_with_same_id_or_overlapping_interval() -> TestResult {
    // #7 / #33 / design §4.4: a pack replaces the catalog line with its ID, or any line on the
    // same (alias-insensitive) contig overlapping its interval; other lines stay.
    let pack = |id: &str| -> Result<_, Box<dyn Error>> {
        let json = fs::read_to_string(packs_dir().join(id).join("pack.json"))?;
        Ok(load_pack_json(&json, "hg38")?)
    };
    let (htt, c9) = (pack("HD_HTT")?, pack("FTDALS1_C9orf72")?);
    let (chrom, s, e) = (htt.chrom.clone(), htt.start0, htt.end);
    let bare = chrom.trim_start_matches("chr");
    let (c9_chrom, c9_s, c9_e) = (c9.chrom.clone(), c9.start0, c9.end);
    let bed = format!(
        "{chrom}\t{s}\t{e}\tID=HD_HTT;MOTIFS=CAG,CCG;STRUC=(CAG)n(CCG)n\n\
         {chrom}\t{}\t{}\tID=HTT;MOTIFS=CAG;STRUC=(CAG)n\n\
         {bare}\t{s}\t{e}\tID={chrom}_{s}_{e};MOTIFS=CAG;STRUC=(CAG)n\n\
         {chrom}\t{}\t{}\tID=HTT;MOTIFS=CAG;STRUC=(CAG)n\n\
         {c9_chrom}\t{c9_s}\t{c9_e}\tID=C9ORF72;MOTIFS=GGCCCC;STRUC=(GGCCCC)n\n\
         chr1\t1000\t1030\tID=OTHER;MOTIFS=CA,TG;STRUC=(CA)n(TG)n\n",
        s + 3,
        e - 3,
        e + 5_000,
        e + 5_030,
    );
    let catalog = parse_trgt_catalog(&bed)?;
    let merged = merge_pack_overrides(vec![htt, c9], catalog)?;
    let ids: Vec<(&str, u64)> = merged.iter().map(|l| (l.id.as_str(), l.start0)).collect();
    assert_eq!(
        ids,
        vec![
            ("HD_HTT", s),
            ("FTDALS1_C9orf72", c9_s),
            ("HTT", e + 5_000),
            ("OTHER", 1_000)
        ]
    );
    Ok(())
}

#[test]
fn overlapping_packs_are_rejected_but_every_default_pack_set_merges() -> TestResult {
    let region = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/packs-region");
    let load = |path: PathBuf, build: &str| -> Result<_, Box<dyn Error>> {
        Ok(load_pack_json(&fs::read_to_string(path)?, build)?)
    };
    let arx = load(region.join("REGION_ARX/pack.json"), "hg38")?;
    let prts = load(packs_dir().join("PRTS_ARX/pack.json"), "hg38")?;
    let err = merge_pack_overrides(vec![arx, prts], Vec::new())
        .err()
        .ok_or("REGION_ARX + PRTS_ARX overlap accepted")?
        .to_string();
    assert!(
        err.contains("REGION_ARX") && err.contains("PRTS_ARX"),
        "{err}"
    );

    // HFG_HOXA13-I/II/III sit 63/93 bp apart: adjacent, not overlapping.
    for build in ["hg38", "hg19", "t2t"] {
        let mut packs = Vec::new();
        for entry in fs::read_dir(packs_dir())? {
            let path = entry?.path().join("pack.json");
            if !path.exists() {
                continue;
            }
            // Every pack either loads or only lacks this build (the CLI skips those in a pack dir).
            match load(path.clone(), build) {
                Ok(spec) => packs.push(spec),
                Err(e) => assert!(
                    e.to_string().ends_with(&format!("lacks build '{build}'")),
                    "{}: {e}",
                    path.display()
                ),
            }
        }
        assert!(packs.len() >= 60, "{build}: {}", packs.len());
        merge_pack_overrides(packs, Vec::new())?;
    }
    Ok(())
}

#[test]
fn branches_with_different_labels_are_not_merged() -> TestResult {
    // SCA1 `pure` (pathogenic) and `pure_mutable_normal` (unlabelled) share a topology; merging
    // them gave 36-38-unit pure alleles the pathogenic class (design §4.9).
    let sca1 = load_pack_json(
        &fs::read_to_string(packs_dir().join("SCA1_ATXN1/pack.json"))?,
        "hg38",
    )?;
    let pure = sca1
        .branches
        .iter()
        .find(|b| b.id == "pure")
        .ok_or("no pure branch")?;
    assert!(!pure.merged_ids.iter().any(|m| m == "pure_mutable_normal"));
    assert!(sca1.branches.iter().any(|b| b.id == "pure_mutable_normal"));
    Ok(())
}

/// Regenerate from the synced sim SHA: `cargo run -p tralala-core --example pack_motifs -- packs`
/// in `../tralala-sim` (header `pack_id\tbuild\tmotifs`).
const SIM_PACK_MOTIFS: &str = include_str!("fixtures/sim_pack_motifs.tsv");

#[test]
fn pack_motif_order_matches_the_simulator() -> TestResult {
    // Design §4.4: MOTIFS/MC order (primary first) must start with the sim's emit::motifs so
    // multi-motif MC compares with truth.
    let mut diffs = Vec::new();
    for row in SIM_PACK_MOTIFS.lines().skip(1) {
        let mut cols = row.split('\t');
        let (Some(id), Some(build), Some(want)) = (cols.next(), cols.next(), cols.next()) else {
            return Err(format!("bad fixture row {row}").into());
        };
        let region = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/packs-region");
        let dir = if id == "REGION_ARX" {
            region
        } else {
            packs_dir()
        };
        let json = fs::read_to_string(dir.join(id).join("pack.json"))?;
        let got: Vec<String> = load_pack_json(&json, build)?
            .motifs_ref_oriented
            .iter()
            .map(|m| String::from_utf8_lossy(m).into_owned())
            .collect();
        // ponytail: units in no chain (MUC1 rare repeat units) stay as a tail after the sim's
        // list because decomposition and variant rules index them; the sim omits them.
        let want_n = want.split(',').count();
        if got.len() < want_n || got[..want_n].join(",") != want {
            diffs.push(format!("{id} {build}: got {} want {want}", got.join(",")));
        }
    }
    assert!(
        diffs.is_empty(),
        "{} mismatches:\n{}",
        diffs.len(),
        diffs.join("\n")
    );
    Ok(())
}

#[test]
fn pack_clinical_spec_is_parsed_and_catalog_lines_have_none() -> TestResult {
    let sca1 = load_pack_json(
        &fs::read_to_string(packs_dir().join("SCA1_ATXN1/pack.json"))?,
        "hg38",
    )?;
    let spec = sca1.clinical.ok_or("SCA1 pack has no clinical spec")?;
    assert_eq!(spec.zygosity_rule.as_deref(), Some("monoallelic"));
    assert_eq!(
        spec.allele_band("pure", true, 37, (37, 37)).0.as_deref(),
        Some("intermediate")
    );
    assert_eq!(
        spec.allele_band("default", false, 50, (50, 50)),
        (Some("pathogenic".to_owned()), true)
    );
    let line = parse_trgt_catalog("chr6\t100\t130\tID=X;MOTIFS=CAG;STRUC=(CAG)n\n")?;
    assert!(line[0].clinical.is_none());
    Ok(())
}

/// The cut band masses of an `empirical` length (sim 9b1ee7f) parse into the prior; unknown
/// length fields, a partial mass set and an artefact flag without masses are rejected.
#[test]
fn empirical_band_masses_parse_strictly() -> TestResult {
    let masses = |json: &str| -> Result<Vec<_>, Box<dyn Error>> {
        let spec = load_pack_json(json, "hg38")?;
        Ok((spec.branches[0].segments.iter())
            .filter_map(|s| match s {
                CompiledSegment::Repeat {
                    length_prior: SegmentLengthPrior::Empirical { masses, .. },
                    ..
                } => *masses,
                _ => None,
            })
            .collect())
    };
    let c9 = fs::read_to_string(packs_dir().join("FTDALS1_C9orf72/pack.json"))?;
    let m = masses(&c9)?;
    assert_eq!(m.len(), 1);
    assert!((m[0].below - 0.000_827).abs() < 1e-12 && (m[0].above - 0.001_623).abs() < 1e-12);
    assert!(m[0].dropped.abs() < 1e-12 && !m[0].above_artefact);
    let prts = fs::read_to_string(packs_dir().join("PRTS_ARX/pack.json"))?;
    assert!(masses(&prts)?.iter().all(|m| m.above_artefact));
    let dropped = "\"dropped_mass\": 0.0,";
    assert!(c9.contains(dropped));
    for bad in [
        "\"bogus\": 1, \"dropped_mass\": 0.0,",
        "",
        "\"above_band_artefact\": false, \"dropped_mass\": 0.0,",
    ] {
        let json = c9.replace(dropped, bad);
        assert!(load_pack_json(&json, "hg38").is_err(), "{bad:?} loaded");
    }
    Ok(())
}

#[test]
fn trgt_symbolic_struc_id_is_a_motif_mixture_and_malformed_angle_errors() -> TestResult {
    // TRGT writes `STRUC=<ID>` for "any mix of MOTIFS"; it must compile like `<TR>`, not loop.
    let named = parse_trgt_catalog(
        "chr3\t183712187\t183712226\tID=Y;MOTIFS=ATGTT,TTTCA,TTTTA,TTTTT;STRUC=<FAME4_YEATS2.2>\n",
    )?;
    let tr = parse_trgt_catalog(
        "chr3\t183712187\t183712226\tID=Y;MOTIFS=ATGTT,TTTCA,TTTTA,TTTTT;STRUC=<TR>\n",
    )?;
    assert_eq!(named[0].motifs_ref_oriented, tr[0].motifs_ref_oriented);
    assert_eq!(named[0].branches.len(), tr[0].branches.len());
    for struc in ["<Y", "(CAG)n<", "<>", "CAG<X"] {
        let line = format!("chr1\t100\t160\tID=L;MOTIFS=CAG;STRUC={struc}\n");
        assert!(parse_trgt_catalog(&line).is_err(), "accepted {struc:?}");
    }
    Ok(())
}
