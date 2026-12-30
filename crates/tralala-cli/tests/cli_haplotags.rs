//! Untagged long-read input (#106): a long-read run whose spanning reads mostly lack `HP`
//! tags logs one warning and writes `##tralala_haplotags=`; tagged and short-read runs do
//! neither, and the records stay the same.

use crate::common;

use std::path::Path;
use std::process::Command;

use common::{
    TestResult, build_synthetic_chr4_and_reads, make_flank, run_cli_call_to_files, write_ref_fasta,
    write_single_contig_indexed_bam,
};
use tralala_io::bam::{BamRecord, CigarKind, CigarOp};

/// `(VCF, stderr, JSON)` of an `--tech ont` call on `dir/r.bam`.
fn call_ont(bin: &str, dir: &Path) -> Result<(String, String, String), Box<dyn std::error::Error>> {
    let out = Command::new(bin)
        .args(["call", "--tech", "ont", "-r"])
        .arg(dir.join("r.bam"))
        .arg("-f")
        .arg(dir.join("ref.fa"))
        .arg("-c")
        .arg(dir.join("loci.trgt.bed"))
        .arg("-o")
        .arg(dir.join("c.vcf"))
        .arg("--json")
        .arg(dir.join("c.json"))
        .output()?;
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    Ok((
        std::fs::read_to_string(dir.join("c.vcf"))?,
        String::from_utf8(out.stderr)?,
        std::fs::read_to_string(dir.join("c.json"))?,
    ))
}

/// 20 long reads spanning a CAG repeat at 2500-2545, two alleles; `hp` tags them or not.
fn write_long_reads(dir: &Path, tagged: bool) -> TestResult {
    let (f1, f2) = (make_flank(2_500, 11), make_flank(2_500, 12));
    let chr = [f1.as_slice(), &b"CAG".repeat(15), f2.as_slice()].concat();
    write_ref_fasta(dir, &[("chr4", &chr)])?;
    std::fs::write(
        dir.join("loci.trgt.bed"),
        "chr4\t2500\t2545\tID=SYN;MOTIFS=CAG;STRUC=(CAG)n\n",
    )?;
    let mut recs = Vec::new();
    for k in 0..20_u8 {
        let (hap, units) = if k % 2 == 0 { (1, 15) } else { (2, 20) };
        let seq = [&f1[1_500..], b"CAG".repeat(units).as_slice(), &f2[..1_000]].concat();
        let extra = u32::try_from(seq.len())? - 2_045;
        let mut cigar = vec![CigarOp::new(CigarKind::Match, 1_000)?];
        if extra > 0 {
            cigar.push(CigarOp::new(CigarKind::Ins, extra)?);
        }
        cigar.push(CigarOp::new(CigarKind::Match, 1_045)?);
        recs.push(BamRecord {
            ref_id: 0,
            pos0: 1_500,
            mapq: 60,
            next_ref_id: -1,
            next_pos0: -1,
            qname: format!("lr{k}").into_bytes(),
            cigar,
            qual: vec![30; seq.len()],
            seq,
            hp: tagged.then_some(hap),
            ..BamRecord::default()
        });
    }
    let len = u64::try_from(chr.len())?;
    write_single_contig_indexed_bam(&dir.join("r.bam"), "chr4", len, &recs)?;
    Ok(())
}

/// Records (non-`#` lines) of a VCF.
fn records(vcf: &str) -> Vec<&str> {
    vcf.lines().filter(|l| !l.starts_with('#')).collect()
}

#[test]
fn untagged_ont_reads_get_the_header_line_and_one_warning() -> TestResult {
    let bin = env!("CARGO_BIN_EXE_tralala");
    let base = std::env::temp_dir().join(format!("tralala_hp_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&base);
    let (tagged_dir, untagged_dir) = (base.join("tagged"), base.join("untagged"));
    write_long_reads(&tagged_dir, true)?;
    write_long_reads(&untagged_dir, false)?;

    let (vcf, err, json) = call_ont(bin, &tagged_dir)?;
    assert!(!vcf.contains("##tralala_haplotags"), "{vcf}");
    assert_eq!(err, "");
    assert!(!json.contains("haplotags"));
    let tagged_records = records(&vcf).join("\n");

    let (vcf, err, json) = call_ont(bin, &untagged_dir)?;
    let line = "\n##tralala_haplotags=<TaggedShare=0.000,SpanningReads=20,Description=\"input reads are mostly not haplotagged (0.0% of 20 spanning reads carry HP 1 or 2)";
    assert!(vcf.contains(line), "{vcf}");
    assert_eq!(err.lines().count(), 1, "{err}");
    assert!(
        err.starts_with("tralala: warning: input reads are mostly not haplotagged"),
        "{err}"
    );
    assert!(json.contains("\"haplotags\": \"input reads are mostly not haplotagged"));
    // Only the header differs: this fixture's tags do not move its call.
    assert_eq!(records(&vcf).join("\n"), tagged_records);

    let _ = std::fs::remove_dir_all(&base);
    Ok(())
}

#[test]
fn short_reads_get_no_haplotag_note() -> TestResult {
    let bin = env!("CARGO_BIN_EXE_tralala");
    let dir = std::env::temp_dir().join(format!("tralala_hp_short_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let (chr4, recs) = build_synthetic_chr4_and_reads("sr")?;
    let fa = write_ref_fasta(&dir, &[("chr4", &chr4)])?;
    let bam = dir.join("r.bam");
    write_single_contig_indexed_bam(&bam, "chr4", u64::try_from(chr4.len())?, &recs)?;
    let cat = dir.join("loci.trgt.bed");
    std::fs::write(
        &cat,
        "chr4\t2500\t2545\tID=HTT_SYN;MOTIFS=CAG;STRUC=(CAG)n\n",
    )?;
    // Asserts an empty stderr.
    let (vcf, json, _) = run_cli_call_to_files(bin, (&bam, &fa, &cat), "2", &dir.join("o"))?;
    assert!(!std::fs::read_to_string(vcf)?.contains("##tralala_haplotags"));
    assert!(!std::fs::read_to_string(json)?.contains("haplotags"));
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}
