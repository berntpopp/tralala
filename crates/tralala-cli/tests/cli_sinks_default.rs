//! `call` picks the bundled reference sinks from the FASTA index's chr1 length.

use std::path::Path;
use std::process::Command;

use crate::common;
use common::*;

type R<T> = Result<T, Box<dyn std::error::Error>>;

/// `ref.fa` with a real chr4 plus a 1 kb `chr1_name` whose `.fai` claims hg38's chr1 length.
fn write_hg38_like_fasta(dir: &Path, chr1_name: &str, chr4: &[u8]) -> R<std::path::PathBuf> {
    let chr1 = b"ACGT".repeat(250);
    let fa = write_ref_fasta(dir, &[(chr1_name, &chr1), ("chr4", chr4)])?;
    let fai = fa.with_extension("fa.fai");
    let text = std::fs::read_to_string(&fai)?.replacen("\t1000\t", "\t248956422\t", 1);
    std::fs::write(&fai, text)?;
    Ok(fa)
}

fn call_vcf_and_json(bin: &str, dir: &Path, fa: &Path, extra: &[&str]) -> R<(String, String)> {
    let out = Command::new(bin)
        .args(["call", "-r"])
        .arg(dir.join("r.bam"))
        .arg("-f")
        .arg(fa)
        .arg("-c")
        .arg(dir.join("loci.trgt.bed"))
        .arg("-o")
        .arg(dir.join("c.vcf"))
        .arg("--json")
        .arg(dir.join("c.json"))
        .args(extra)
        .output()?;
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    Ok((
        std::fs::read_to_string(dir.join("c.vcf"))?,
        std::fs::read_to_string(dir.join("c.json"))?,
    ))
}

#[test]
fn hg38_chr1_length_selects_bundled_sinks_and_flags_override() -> TestResult {
    let bin = env!("CARGO_BIN_EXE_tralala");
    let dir = std::env::temp_dir().join(format!("tralala_sinks_it_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let (chr4, recs) = build_synthetic_chr4_and_reads("read_alpha")?;
    std::fs::create_dir_all(&dir)?;
    write_single_contig_indexed_bam(&dir.join("r.bam"), "chr4", chr4.len() as u64, &recs)?;
    std::fs::write(
        dir.join("loci.trgt.bed"),
        "chr4\t2500\t2545\tID=HTT_SYN;MOTIFS=CAG;STRUC=(CAG)n\n",
    )?;
    std::fs::write(dir.join("my.bed"), "chr1\t10\t100\tCAG\n")?;

    for name in ["chr1", "1"] {
        let fa = write_hg38_like_fasta(&dir.join(name), name, &chr4)?;
        let (vcf, json) = call_vcf_and_json(bin, &dir, &fa, &[])?;
        assert!(
            vcf.contains("\n##tralala_sinks=bundled:hg38\n"),
            "{name}: {vcf}"
        );
        assert!(
            json.contains("\"irr_sinks\": \"bundled:hg38\""),
            "{name}: {json}"
        );
    }
    let fa = dir.join("chr1").join("ref.fa");
    let (vcf, _) = call_vcf_and_json(bin, &dir, &fa, &["--no-irr-sinks"])?;
    assert!(vcf.contains("\n##tralala_sinks=off\n"));
    assert!(!vcf.contains("##tralala_model_params"));
    // `--model-params` provenance: the override file, compact with sorted keys.
    let mp = dir.join("mp.json");
    let raw =
        "{ \"sink_gate\": {\"rescue_guard\": {\"mode\": \"off\"}},\n  \"mosaic_min_reads\": 2 }\n";
    std::fs::write(&mp, raw)?;
    let mp = mp.to_str().ok_or("non-UTF-8 temp dir")?;
    let (vcf, _) = call_vcf_and_json(bin, &dir, &fa, &["--model-params", mp])?;
    let line = r#"##tralala_model_params={"mosaic_min_reads":2,"sink_gate":{"rescue_guard":{"mode":"off"}}}"#;
    assert!(vcf.contains(&format!("\n{line}\n")), "{vcf}");
    // The per-sample tract GC survival runs by default (ws-36b): no reads at the GC-rich
    // sinks here, so the constant stays and the header says so.
    let tract = "\n##tralala_tract_survival=<Top=0.7000,Source=default,";
    assert!(vcf.contains(tract), "{vcf}");
    let my = dir.join("my.bed");
    let my = my.to_str().ok_or("non-UTF-8 temp dir")?;
    let (vcf, _) = call_vcf_and_json(bin, &dir, &fa, &["--irr-sinks", my])?;
    assert!(vcf.contains("\n##tralala_sinks=file:my.bed\n"));
    let (vcf, _) = call_vcf_and_json(bin, &dir, &fa, &["--tech", "hifi"])?;
    assert!(vcf.contains("\n##tralala_sinks=off:long-read\n"));

    let streamed = Command::new(bin)
        .args(["call", "-r", "-", "-f"])
        .arg(&fa)
        .arg("-c")
        .arg(dir.join("loci.trgt.bed"))
        .stdin(std::fs::File::open(dir.join("r.bam"))?)
        .output()?;
    assert!(streamed.status.success());
    assert!(String::from_utf8_lossy(&streamed.stdout).contains("\n##tralala_sinks=off:stream\n"));

    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

/// `sinks --all-motifs-up-to` needs no catalogue, lists tracts of any short motif (canonical
/// over rotations and strands) and keeps the `--max-per-motif` longest of each (or its
/// `<MOTIF>=<N>` override).
#[test]
fn sinks_all_motifs_lists_the_longest_tracts_of_any_short_motif() -> TestResult {
    let bin = env!("CARGO_BIN_EXE_tralala");
    let dir = std::env::temp_dir().join(format!("tralala_sinks_all_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let gap = b"GATCCTAGGCTTACGA".as_slice();
    let seq = [
        gap,
        &b"AATGG".repeat(20), // 100 bp
        gap,
        &b"CCATT".repeat(8), // 40 bp, same motif on the minus strand: capped away
        gap,
        &b"CTTT".repeat(10), // AAAG
        gap,
        &b"A".repeat(35),
        gap,
        &b"GT".repeat(10), // 20 bp: under --min-bp
        gap,
    ]
    .concat();
    let fa = write_ref_fasta(&dir, &[("chr1", &seq)])?;
    let bed = dir.join("all.bed");
    let run = |extra: &[&str]| {
        Command::new(bin)
            .args(["sinks", "-f"])
            .arg(&fa)
            .args(["--max-per-motif", "1", "-o"])
            .arg(&bed)
            .args(extra)
            .output()
    };
    let none = run(&[])?;
    assert!(!none.status.success());
    let out = run(&["--all-motifs-up-to", "6"])?;
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let text = std::fs::read_to_string(&bed)?;
    let motifs = text.lines().next().unwrap_or_default();
    assert_eq!(motifs.matches(',').count(), 500, "{motifs}");
    let rows: Vec<&str> = text.lines().filter(|l| !l.starts_with('#')).collect();
    // The 197 bp AATGG-dominated stretch is also a degenerate (`long`) tract.
    let want = [
        "chr1\t16\t116\tAATGG",
        "chr1\t188\t228\tAAAG",
        "chr1\t243\t279\tA",
        "chr1\t0\t197\tAATGG\tlong",
    ];
    assert_eq!(rows, want);
    // A per-motif cap, given as any rotation or strand, lifts the 1-tract cap for AATGG only.
    let out = run(&["--all-motifs-up-to", "6", "--max-per-motif", "ccatt=2"])?;
    assert!(out.status.success());
    let text = std::fs::read_to_string(&bed)?;
    let rows: Vec<&str> = text.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(rows[..3], [want[0], "chr1\t132\t172\tAATGG", want[1]]);
    for flag in ["--max-per-motif", "--mixed-max-per-motif"] {
        let bad = run(&["--all-motifs-up-to", "6", flag, "AXG=2"])?;
        assert!(!bad.status.success());
        assert!(String::from_utf8_lossy(&bad.stderr).contains(flag));
    }
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

/// Packs on another build than the reference: an error naming both builds and the option, with
/// and without `-b`, and for `validate-catalog -f` too.
#[test]
fn packs_on_another_build_than_the_reference_stop_the_run() -> TestResult {
    let bin = env!("CARGO_BIN_EXE_tralala");
    let dir = std::env::temp_dir().join(format!("tralala_build_it_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let (chr4, recs) = build_synthetic_chr4_and_reads("read_alpha")?;
    let fa = write_hg38_like_fasta(&dir, "chr1", &chr4)?;
    let bam = dir.join("r.bam");
    write_single_contig_indexed_bam(&bam, "chr4", chr4.len() as u64, &recs)?;
    let fai = fa.with_extension("fa.fai");
    let hg19 = std::fs::read_to_string(&fai)?.replacen("248956422", "249250621", 1);
    let pack = concat!(env!("CARGO_MANIFEST_DIR"), "/../../packs/HD_HTT/pack.json");
    let run = |args: &[&str]| -> R<String> {
        let mut cmd = Command::new(bin);
        let out = cmd.args(args).arg("-f").arg(&fa).args(["-p", pack]);
        let out = out.output()?;
        assert!(!out.status.success(), "accepted {args:?}");
        Ok(String::from_utf8(out.stderr)?)
    };
    let reads = bam.to_string_lossy();
    for args in [&["call", "-r", &reads][..], &["validate-catalog"]] {
        let err = run(&[args, &["-b", "hg19"]].concat())?;
        assert!(
            err.contains("is hg38") && err.contains("build hg19") && err.contains("pass -b hg38"),
            "{err}"
        );
    }
    std::fs::write(&fai, hg19)?;
    for args in [&["call", "-r", &reads][..], &["validate-catalog"]] {
        let err = run(args)?;
        assert!(
            err.contains("is hg19") && err.contains("pass -b hg19"),
            "{err}"
        );
    }
    std::fs::remove_dir_all(&dir)?;
    Ok(())
}

/// An untagged long-read BAM (unpaired >= 500 bp reads, no `@RG PL:`) under `--tech auto` skips
/// paired-end `GC` tract survival (`##tralala_tract_survival=` is omitted).
#[test]
fn untagged_long_read_bam_skips_tract_survival_under_tech_auto() -> TestResult {
    let bin = env!("CARGO_BIN_EXE_tralala");
    let dir = std::env::temp_dir().join(format!("tralala_lr_auto_gc_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let (chr4, _) = build_synthetic_chr4_and_reads("lr_auto")?;
    let fa = write_hg38_like_fasta(&dir, "chr1", &chr4)?;
    let seq = chr4[2_000..3_200].to_vec();
    let qual = vec![30_u8; seq.len()];
    let cigar = vec![tralala_io::bam::CigarOp::from_raw(
        u32::try_from(seq.len())? << 4,
    )?];
    let recs: Vec<_> = (0..10)
        .map(|i| tralala_io::bam::BamRecord {
            ref_id: 0,
            pos0: 2_000,
            mapq: 60,
            flag: 0,
            next_ref_id: -1,
            next_pos0: -1,
            qname: format!("lr_{i}").into_bytes(),
            cigar: cigar.clone(),
            seq: seq.clone(),
            qual: qual.clone(),
            ..Default::default()
        })
        .collect();
    write_single_contig_indexed_bam(&dir.join("r.bam"), "chr4", chr4.len() as u64, &recs)?;
    std::fs::write(
        dir.join("loci.trgt.bed"),
        "chr4\t2500\t2545\tID=HTT_SYN;MOTIFS=CAG;STRUC=(CAG)n\n",
    )?;
    let (vcf, _) = call_vcf_and_json(bin, &dir, &fa, &[])?;
    assert!(
        !vcf.contains("##tralala_tract_survival="),
        "untagged long-read BAM should skip GC tract survival: {vcf}"
    );
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}
