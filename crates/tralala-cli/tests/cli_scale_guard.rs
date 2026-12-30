//! Scale guard (design §4.10): catalogues above 50k loci warn and point to sharding.

use std::fmt::Write as _;
use std::process::Command;

use crate::common;
use common::*;

fn run_with_loci(n: usize, tag: &str) -> Result<String, Box<dyn std::error::Error>> {
    let dir = std::env::temp_dir().join(format!("tralala_scale_{tag}_{}", std::process::id()));
    let fa = write_ref_fasta(&dir, &[("chr1", &make_flank(2_000_000, 7))])?;
    let mut bed = String::new();
    for i in 0..n {
        let s = 1_000 + 30 * i;
        writeln!(
            bed,
            "chr1\t{s}\t{}\tID=L{i};MOTIFS=CAG;STRUC=(CAG)n",
            s + 15
        )?;
    }
    let bed_path = dir.join("cat.bed");
    std::fs::write(&bed_path, bed)?;
    let out = Command::new(env!("CARGO_BIN_EXE_tralala"))
        .args(["call", "--catalog-format", "trgt", "-r"])
        .arg(dir.join("missing.bam"))
        .arg("-f")
        .arg(&fa)
        .arg("-c")
        .arg(&bed_path)
        .output()?;
    std::fs::remove_dir_all(&dir)?;
    Ok(String::from_utf8_lossy(&out.stderr).into_owned())
}

#[test]
fn catalogues_above_50k_loci_warn_and_point_to_sharding() -> TestResult {
    let big = run_with_loci(50_001, "big")?;
    assert!(big.contains("50001 loci") && big.contains("shard"), "{big}");
    let small = run_with_loci(10, "small")?;
    assert!(!small.contains("shard"), "{small}");
    Ok(())
}
