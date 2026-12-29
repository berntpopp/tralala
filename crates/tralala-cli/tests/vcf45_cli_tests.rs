//! End-to-end CLI tests for `--vcf-format` (`4.2` default vs `4.5` / `ga4gh`) across both
//! short-read (`CallOutputs::write`) and long-read streamed (`StreamedOutputs`) execution paths.

use std::path::{Path, PathBuf};
use std::process::Command;

mod common;
use common::{
    TestResult, build_synthetic_chr4_and_reads, make_flank, write_ref_fasta,
    write_single_contig_indexed_bam,
};
use tralala_io::bam::{
    BamContig, BamRecord, CigarKind, CigarOp, encode_bam_header, encode_bam_record,
};
use tralala_io::bgzf::{BGZF_EOF_BLOCK, write_bgzf_block};

fn temp_dir(tag: &str) -> Result<PathBuf, std::io::Error> {
    let dir = std::env::temp_dir().join(format!("tralala_vcf45_{tag}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir)?;
    Ok(dir)
}

fn write_trgt_catalog(dir: &Path) -> Result<PathBuf, std::io::Error> {
    let cat = dir.join("cat.bed");
    std::fs::write(
        &cat,
        "chr4\t2500\t2545\tID=LOC_CAG;MOTIFS=CAG;STRUC=(CAG)n\n\
         chr4\t6545\t6581\tID=LOC_CTG;MOTIFS=CTG;STRUC=(CTG)n\n",
    )?;
    Ok(cat)
}

fn write_pack_cag(dir: &Path) -> Result<PathBuf, std::io::Error> {
    let pdir = dir.join("packs").join("PK_CAG");
    std::fs::create_dir_all(&pdir)?;
    std::fs::write(
        pdir.join("pack.json"),
        r#"{
          "schema": "tralala-locus-pack/1",
          "id": "PK_CAG",
          "chrom_class": "autosome",
          "identity": { "gene": "PK_CAG", "strand": "+" },
          "unit_orientation": "reference",
          "flank_bp": 1000,
          "builds": { "hg38": { "chrom": "chr4", "start0": 2500, "end": 2545 } },
          "units": { "CAG": "CAG" },
          "segments": [{
            "id": "body",
            "kind": "repeat",
            "chain": { "start": { "CAG": 1.0 }, "transitions": { "CAG": { "CAG": 1.0 } } },
            "length": { "kind": "uniform", "min": 5, "max": 60 }
          }]
        }"#,
    )?;
    Ok(dir.join("packs"))
}

fn run_call_vcf(
    inputs: (&Path, &Path),
    extra: &[&str],
    envs: &[(&str, &str)],
) -> Result<String, Box<dyn std::error::Error>> {
    let (bam, fa) = inputs;
    let out = Command::new(env!("CARGO_BIN_EXE_tralala"))
        .args(["call", "-r"])
        .arg(bam)
        .arg("-f")
        .arg(fa)
        .args(extra)
        .envs(envs.iter().copied())
        .output()?;
    assert!(
        out.status.success(),
        "tralala call failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    Ok(String::from_utf8(out.stdout)?)
}

fn assert_v45_row(row: &str, want_id: &str) {
    let cols: Vec<&str> = row.split('\t').collect();
    assert_eq!(cols.len(), 10, "row: {row}");
    assert_eq!(cols[2], want_id, "row: {row}");
    assert_eq!(cols[3].len(), 1, "v4.5 REF must be 1bp: {row}");
    assert!(cols[4].contains("<CNV:TR>"), "missing <CNV:TR>: {row}");
    for key in [
        "SVLEN=", "RN=", "RUS=", "RUC=", "RB=", "CIRUC=", "CIRB=", "TRID=",
    ] {
        assert!(cols[7].contains(key), "missing {key} in INFO: {row}");
    }
    let fmt_keys: Vec<&str> = cols[8].split(':').collect();
    let fmt_vals: Vec<&str> = cols[9].split(':').collect();
    assert_eq!(fmt_keys.len(), fmt_vals.len(), "FORMAT mismatch: {row}");
    assert_eq!((fmt_keys[0], fmt_keys[1]), ("GT", "CN"));
    assert!(
        fmt_vals[1].parse::<f64>().is_ok(),
        "expected numeric FORMAT/CN, got {:?} in {row}",
        fmt_vals[1]
    );
}

fn assert_v45_tr_records(vcf: &str, expected_ids: &[&str]) {
    assert!(
        vcf.starts_with("##fileformat=VCFv4.5\n"),
        "expected VCFv4.5 header, got:\n{}",
        vcf.lines().take(5).collect::<Vec<_>>().join("\n")
    );
    assert!(vcf.contains("##ALT=<ID=CNV:TR,"));
    assert!(vcf.contains("##FORMAT=<ID=CN,Number=1,Type=Float,"));
    let rows: Vec<&str> = vcf.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(rows.len(), expected_ids.len(), "rows:\n{vcf}");
    for (row, &want_id) in rows.iter().zip(expected_ids) {
        assert_v45_row(row, want_id);
    }
}

fn assert_v42_tr_records(vcf: &str, expected_ids: &[&str]) {
    assert!(vcf.starts_with("##fileformat=VCFv4.2\n"));
    assert!(!vcf.contains("##ALT=<ID=CNV:TR,"));
    let rows: Vec<&str> = vcf.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(rows.len(), expected_ids.len());
    for (row, &want_id) in rows.iter().zip(expected_ids) {
        let cols: Vec<&str> = row.split('\t').collect();
        assert_eq!(cols[2], want_id);
        assert!(!cols[4].contains("<CNV:TR>"), "unexpected <CNV:TR>: {row}");
        assert_ne!(cols[4], ".", "expected non-ref ALT: {row}");
        assert!(
            !cols[7].contains("SVLEN="),
            "unexpected SVLEN in v4.2: {row}"
        );
        assert!(cols[8].starts_with("GT:AL:MC:"));
    }
}

fn write_lr_pacbio_bam(bam: &Path, chr4: &[u8]) -> Result<(), Box<dyn std::error::Error>> {
    let f1 = &chr4[..2_500];
    let f2 = &chr4[2_545..6_545];
    let f3 = &chr4[6_581..];
    let mut recs = Vec::new();
    for (tag, units, n) in [("cag_ref", 15_usize, 10), ("cag_alt", 26_usize, 10)] {
        let seq = [&f1[1_500..], b"CAG".repeat(units).as_slice(), &f2[..1_000]].concat();
        let cigar = vec![CigarOp::new(CigarKind::Match, u32::try_from(seq.len())?)?];
        for i in 0..n {
            recs.push(BamRecord {
                ref_id: 0,
                pos0: 1_500,
                mapq: 60,
                qname: format!("{tag}_{i}").into_bytes(),
                cigar: cigar.clone(),
                seq: seq.clone(),
                qual: vec![40; seq.len()],
                next_ref_id: -1,
                next_pos0: -1,
                rq: Some(0.999),
                ..BamRecord::default()
            });
        }
    }
    let ctg_seq = [&f2[3_000..], b"CTG".repeat(20).as_slice(), &f3[..1_000]].concat();
    let cigar = vec![CigarOp::new(
        CigarKind::Match,
        u32::try_from(ctg_seq.len())?,
    )?];
    for i in 0..16 {
        recs.push(BamRecord {
            ref_id: 0,
            pos0: 5_545,
            mapq: 60,
            qname: format!("ctg_alt_{i}").into_bytes(),
            cigar: cigar.clone(),
            seq: ctg_seq.clone(),
            qual: vec![40; ctg_seq.len()],
            next_ref_id: -1,
            next_pos0: -1,
            rq: Some(0.999),
            ..BamRecord::default()
        });
    }
    write_pacbio_single_contig_bam(bam, "chr4", chr4.len() as u64, &recs)?;
    Ok(())
}

fn write_pacbio_single_contig_bam(
    bam: &Path,
    contig: &str,
    len: u64,
    recs: &[BamRecord],
) -> Result<(), tralala_io::IoError> {
    let contigs = vec![BamContig {
        name: contig.to_owned(),
        len,
    }];
    let sam_hdr = format!(
        "@HD\tVN:1.6\tSO:coordinate\n@RG\tID:1\tSM:LR_S\tPL:PACBIO\n@SQ\tSN:{contig}\tLN:{len}\n"
    );
    let mut hdr_bytes = Vec::new();
    encode_bam_header(&mut hdr_bytes, &sam_hdr, &contigs)?;
    let mut sorted = recs.to_vec();
    sorted.sort_by_key(|r| r.pos0);
    let mut rec_bytes = Vec::new();
    for r in &sorted {
        encode_bam_record(&mut rec_bytes, r, &[])?;
    }
    let mut raw = Vec::new();
    let c0 = write_bgzf_block(&mut raw, &hdr_bytes)? as u64;
    let mut c_recs = 0_u64;
    for chunk in rec_bytes.chunks(40_000) {
        c_recs += write_bgzf_block(&mut raw, chunk)? as u64;
    }
    raw.extend_from_slice(&BGZF_EOF_BLOCK);
    std::fs::write(bam, &raw)?;
    common::write_single_contig_bai(bam, &sorted, c0, c0 + c_recs)
}

#[test]
fn short_read_cli_dispatches_vcf_v45_and_preserves_default_v42() -> TestResult {
    let dir = temp_dir("sr")?;
    let (chr4, recs) = build_synthetic_chr4_and_reads("sr45")?;
    let fa = write_ref_fasta(&dir, &[("chr4", &chr4)])?;
    let bam = dir.join("sr.bam");
    write_single_contig_indexed_bam(&bam, "chr4", chr4.len() as u64, &recs)?;
    let cat = write_trgt_catalog(&dir)?;
    let cat_s = cat.to_str().ok_or("non-utf8 path")?;

    let def_v42 = run_call_vcf((&bam, &fa), &["-c", cat_s, "--no-irr-sinks"], &[])?;
    let exp_v42 = run_call_vcf(
        (&bam, &fa),
        &["-c", cat_s, "--no-irr-sinks", "--vcf-format", "4.2"],
        &[],
    )?;
    assert_eq!(def_v42, exp_v42);
    assert_v42_tr_records(&def_v42, &["LOC_CAG", "LOC_CTG"]);

    let v45 = run_call_vcf(
        (&bam, &fa),
        &["-c", cat_s, "--no-irr-sinks", "--vcf-format", "4.5"],
        &[],
    )?;
    let ga4gh = run_call_vcf(
        (&bam, &fa),
        &["-c", cat_s, "--no-irr-sinks", "--vcf-format", "ga4gh"],
        &[],
    )?;
    assert_eq!(v45, ga4gh);
    assert_v45_tr_records(&v45, &["LOC_CAG", "LOC_CTG"]);

    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

fn build_lr_fixture(dir: &Path) -> Result<(PathBuf, PathBuf, PathBuf), Box<dyn std::error::Error>> {
    let chr4 = [
        make_flank(2_500, 10),
        b"CAG".repeat(15),
        make_flank(4_000, 20),
        b"CTG".repeat(12),
        make_flank(2_500, 30),
    ]
    .concat();
    let fa = write_ref_fasta(dir, &[("chr4", &chr4)])?;
    let bam = dir.join("lr.bam");
    write_lr_pacbio_bam(&bam, &chr4)?;
    let cat = write_trgt_catalog(dir)?;
    Ok((bam, fa, cat))
}

#[test]
fn long_read_streamed_bed_dispatches_vcf_v45_and_is_batch_invariant() -> TestResult {
    let dir = temp_dir("lr_bed")?;
    let (bam, fa, cat) = build_lr_fixture(&dir)?;
    let cat_s = cat.to_str().ok_or("non-utf8 path")?;

    let def_v42 = run_call_vcf((&bam, &fa), &["-c", cat_s, "--tech", "hifi"], &[])?;
    let exp_v42 = run_call_vcf(
        (&bam, &fa),
        &["-c", cat_s, "--tech", "hifi", "--vcf-format", "4.2"],
        &[],
    )?;
    assert_eq!(def_v42, exp_v42);
    assert_v42_tr_records(&def_v42, &["LOC_CAG", "LOC_CTG"]);

    let v45_b1 = run_call_vcf(
        (&bam, &fa),
        &["-c", cat_s, "--tech", "hifi", "--vcf-format", "4.5"],
        &[("TRL_LR_BATCH_SIZE", "1")],
    )?;
    let ga4gh_b100 = run_call_vcf(
        (&bam, &fa),
        &["-c", cat_s, "--tech", "hifi", "--vcf-format", "ga4gh"],
        &[("TRL_LR_BATCH_SIZE", "100")],
    )?;
    assert_eq!(v45_b1, ga4gh_b100);
    assert_v45_tr_records(&v45_b1, &["LOC_CAG", "LOC_CTG"]);

    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

#[test]
fn long_read_batched_pack_dispatches_vcf_v45_and_is_batch_invariant() -> TestResult {
    let dir = temp_dir("lr_pack")?;
    let (bam, fa, _) = build_lr_fixture(&dir)?;
    let packs = write_pack_cag(&dir)?;
    let packs_s = packs.to_str().ok_or("non-utf8 path")?;
    let cat2 = dir.join("cat_ctg.bed");
    std::fs::write(
        &cat2,
        "chr4\t6545\t6581\tID=LOC_CTG;MOTIFS=CTG;STRUC=(CTG)n\n",
    )?;
    let cat2_s = cat2.to_str().ok_or("non-utf8 path")?;

    let pack_b1 = run_call_vcf(
        (&bam, &fa),
        &[
            "-p",
            packs_s,
            "-c",
            cat2_s,
            "--tech",
            "hifi",
            "--vcf-format",
            "4.5",
        ],
        &[("TRL_LR_BATCH_SIZE", "1")],
    )?;
    let pack_b100 = run_call_vcf(
        (&bam, &fa),
        &[
            "-p",
            packs_s,
            "-c",
            cat2_s,
            "--tech",
            "hifi",
            "--vcf-format",
            "ga4gh",
        ],
        &[("TRL_LR_BATCH_SIZE", "100")],
    )?;
    assert_eq!(pack_b1, pack_b100);
    assert_v45_tr_records(&pack_b1, &["PK_CAG", "LOC_CTG"]);

    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}
