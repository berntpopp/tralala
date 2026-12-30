//! `TRL_DBG` per-locus timing: one `slowest_loci` line on `stderr`, `VCF` bytes unchanged.

use std::process::Command;

use crate::common;
use common::*;

fn call_vcf(dbg: bool, args: &[&std::ffi::OsStr]) -> Result<(Vec<u8>, String), std::io::Error> {
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_tralala"));
    cmd.arg("call").args(args).args(["-t", "2", "-o", "-"]);
    cmd.env_remove("TRL_DBG").env_remove("TRL_TIMING");
    if dbg {
        cmd.env("TRL_DBG", "1");
    }
    let out = cmd.output()?;
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    Ok((
        out.stdout,
        String::from_utf8_lossy(&out.stderr).into_owned(),
    ))
}

#[test]
fn trl_dbg_lists_slowest_loci_without_changing_vcf() -> TestResult {
    let dir = std::env::temp_dir().join(format!("tralala_dbg_timing_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let (chr4, recs) = build_synthetic_chr4_and_reads("tll:1:truth_999")?;
    let fa = write_ref_fasta(&dir, &[("chr4", &chr4)])?;
    let bam = dir.join("r.bam");
    write_single_contig_indexed_bam(&bam, "chr4", chr4.len() as u64, &recs)?;
    let cat = dir.join("loci.trgt.bed");
    std::fs::write(
        &cat,
        "chr4\t2500\t2545\tID=HTT_SYN;MOTIFS=CAG;STRUC=(CAG)n\n\
         chr4\t6545\t6581\tID=DM1_SYN;MOTIFS=CTG;STRUC=(CTG)n\n",
    )?;
    let args = [
        "-r".as_ref(),
        bam.as_os_str(),
        "-f".as_ref(),
        fa.as_os_str(),
        "-c".as_ref(),
        cat.as_os_str(),
    ];
    let (plain, plain_err) = call_vcf(false, &args)?;
    let (dbg, dbg_err) = call_vcf(true, &args)?;
    std::fs::remove_dir_all(&dir)?;
    assert_eq!(plain, dbg);
    assert!(!plain_err.contains("slowest_loci"), "{plain_err}");
    let line = dbg_err
        .lines()
        .find(|l| l.starts_with("tralala: dbg: slowest_loci "))
        .ok_or_else(|| format!("no slowest_loci line: {dbg_err}"))?;
    // `loci=2 (id:ms:templates)` then one `id:ms:templates` token per locus, slowest first.
    let toks: Vec<&str> = line.split_whitespace().skip(5).collect();
    assert!(line.contains(" loci=2 "), "{line}");
    assert_eq!(toks.len(), 2, "{line}");
    let mut ids: Vec<&str> = toks.iter().filter_map(|t| t.split(':').next()).collect();
    ids.sort_unstable();
    assert_eq!(ids, ["DM1_SYN", "HTT_SYN"], "{line}");
    assert!(toks.iter().all(|t| t.split(':').count() == 3), "{line}");
    Ok(())
}
