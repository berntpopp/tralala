//! TDD byte-identity tests for exact lock-`eta`-first 2-pass short-read streaming (`W2-1` / `P1`).
//!
//! Verifies exact `cmp == 0` byte-identity (VCF, TSV, JSON) across:
//! - `TRL_SR_BATCH_SIZE` in `{1, 5, 64, 4096, usize::MAX}`
//! - `-t 1`, `-t 8`, `-t 32`
//! - Both `BAM` and `CRAM` on an unsorted multi-contig catalog
//! - All critical algebraic invariants:
//!   1. `eta < 1.0` (~0.64) WITH quiescent loci having empty `alloc.extra_counts`
//!   2. `POOL_SHARED` multi-locus shared-pool refinement & widening
//!   3. Orphan family claiming (`ANC` pure pairs claimed via `AGC` anchored weights)
//!   4. Rescued `kept_pairs` (`locus_pair_names` re-fetch in `finalize_pooled_counts`)
//!   5. `--sex auto` locus-depth fallback (`XY`) & `HEMIZYGOUS_SUSPECT`

use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::process::Command;

use crate::common;
use common::*;
use tralala_io::bam::{
    BamContig, BamRecord, CigarKind, CigarOp, encode_bam_header, encode_bam_record,
};
use tralala_io::bgzf::{BGZF_EOF_BLOCK, write_bgzf_block};
use tralala_io::test_support::{samtools, samtools_ready};

type CallFiles = (Vec<u8>, Vec<u8>, Vec<u8>);

struct SrFixture {
    fa: PathBuf,
    bam: PathBuf,
    cat: PathBuf,
    params: PathBuf,
}

fn make_contig(seed: u64, len: usize, motifs: &[(usize, &[u8], usize)]) -> Vec<u8> {
    let mut seq = make_flank(len, seed);
    for &(start, unit, copies) in motifs {
        let rep = unit.repeat(copies);
        seq[start..start + rep.len()].copy_from_slice(&rep);
    }
    seq
}

fn mk_pair_span(
    seq: &[u8],
    (ref_id, pos1, pos2): (i32, usize, usize),
    qname: &str,
) -> Result<[BamRecord; 2], Box<dyn std::error::Error>> {
    let rlen = 150_usize;
    let cigar = vec![CigarOp::new(CigarKind::Match, u32::try_from(rlen)?)?];
    let tlen = i32::try_from(pos2 + rlen - pos1)?;
    let r1 = BamRecord {
        ref_id,
        pos0: i32::try_from(pos1)?,
        mapq: 60,
        flag: 0x63,
        next_ref_id: ref_id,
        next_pos0: i32::try_from(pos2)?,
        tlen,
        qname: qname.as_bytes().to_vec(),
        cigar: cigar.clone(),
        seq: seq[pos1..pos1 + rlen].to_vec(),
        qual: vec![37; rlen],
        ..BamRecord::default()
    };
    let r2 = BamRecord {
        ref_id,
        pos0: i32::try_from(pos2)?,
        mapq: 60,
        flag: 0x93,
        next_ref_id: ref_id,
        next_pos0: i32::try_from(pos1)?,
        tlen: -tlen,
        qname: qname.as_bytes().to_vec(),
        cigar,
        seq: seq[pos2..pos2 + rlen].to_vec(),
        qual: vec![37; rlen],
        ..BamRecord::default()
    };
    Ok([r1, r2])
}

fn add_normal_depth(
    recs: &mut Vec<BamRecord>,
    contig: &[u8],
    (ref_id, loc_start, depth): (i32, usize, usize),
    tag: &str,
) -> Result<(), Box<dyn std::error::Error>> {
    for i in 0..depth {
        let shift = (i * 11) % 60;
        let p1 = loc_start - 180 + shift;
        let p2 = p1 + 220;
        recs.extend(mk_pair_span(
            contig,
            (ref_id, p1, p2),
            &format!("{tag}_n{i}"),
        )?);
    }
    Ok(())
}

fn mk_anchored_irr_pair(
    contig: &[u8],
    (ref_id, anchor_pos): (i32, usize),
    irr_seq: Vec<u8>,
    qname: &str,
    include_mate: bool,
) -> Result<Vec<BamRecord>, Box<dyn std::error::Error>> {
    let rlen = 150_usize;
    let cigar = vec![CigarOp::new(CigarKind::Match, u32::try_from(rlen)?)?];
    let mut out = vec![BamRecord {
        ref_id,
        pos0: i32::try_from(anchor_pos)?,
        mapq: 60,
        flag: 0x49,
        next_ref_id: -1,
        next_pos0: -1,
        tlen: 0,
        qname: qname.as_bytes().to_vec(),
        cigar,
        seq: contig[anchor_pos..anchor_pos + rlen].to_vec(),
        qual: vec![37; rlen],
        ..BamRecord::default()
    }];
    if include_mate {
        out.push(BamRecord {
            ref_id: -1,
            pos0: -1,
            mapq: 0,
            flag: 0x85,
            next_ref_id: ref_id,
            next_pos0: i32::try_from(anchor_pos)?,
            tlen: 0,
            qname: qname.as_bytes().to_vec(),
            cigar: Vec::new(),
            seq: irr_seq,
            qual: vec![37; rlen],
            ..BamRecord::default()
        });
    }
    Ok(out)
}

fn mk_unplaced_pure_pair(seq1: Vec<u8>, seq2: Vec<u8>, qname: &str) -> [BamRecord; 2] {
    let r1 = BamRecord {
        ref_id: -1,
        pos0: -1,
        mapq: 0,
        flag: 0x4D,
        next_ref_id: -1,
        next_pos0: -1,
        qname: qname.as_bytes().to_vec(),
        qual: vec![37; seq1.len()],
        seq: seq1,
        ..BamRecord::default()
    };
    let r2 = BamRecord {
        ref_id: -1,
        pos0: -1,
        mapq: 0,
        flag: 0x8D,
        next_ref_id: -1,
        next_pos0: -1,
        qname: qname.as_bytes().to_vec(),
        qual: vec![37; seq2.len()],
        seq: seq2,
        ..BamRecord::default()
    };
    [r1, r2]
}

fn write_indexed_sr_bam(
    bam: &Path,
    contigs: &[(&str, u64)],
    records: &[BamRecord],
) -> Result<(), Box<dyn std::error::Error>> {
    let mut sam_hdr =
        String::from("@HD\tVN:1.6\tSO:coordinate\n@RG\tID:1\tSM:SR_STREAM\tPL:ILLUMINA\n");
    let mut bam_contigs = Vec::with_capacity(contigs.len());
    for &(name, len) in contigs {
        let _ = writeln!(sam_hdr, "@SQ\tSN:{name}\tLN:{len}");
        bam_contigs.push(BamContig {
            name: name.to_owned(),
            len,
        });
    }
    let mut hdr_bytes = Vec::new();
    encode_bam_header(&mut hdr_bytes, &sam_hdr, &bam_contigs)?;
    let mut placed: Vec<BamRecord> = records.iter().filter(|r| r.ref_id >= 0).cloned().collect();
    let unplaced: Vec<BamRecord> = records.iter().filter(|r| r.ref_id < 0).cloned().collect();
    placed.sort_by_key(|r| (r.ref_id, r.pos0));
    let mut rec_bytes = Vec::new();
    for r in placed.iter().chain(&unplaced) {
        encode_bam_record(&mut rec_bytes, r, &[])?;
    }
    let mut raw = Vec::new();
    write_bgzf_block(&mut raw, &hdr_bytes)?;
    for chunk in rec_bytes.chunks(40_000) {
        write_bgzf_block(&mut raw, chunk)?;
    }
    raw.extend_from_slice(&BGZF_EOF_BLOCK);
    std::fs::write(bam, &raw)?;
    samtools(&["index".as_ref(), bam.as_os_str()])?;
    Ok(())
}

fn add_kept_pair_evidence(
    recs: &mut Vec<BamRecord>,
    cag: &[u8],
) -> Result<(), Box<dyn std::error::Error>> {
    // 3) Rescued kept_pairs: pure CAG R1 mapped inside HTT_CAG with unplaced pure CAG R2 -> rescued
    //    and also seen in PendingIrrTracker as a locus_pair (kept by HTT_CAG via kept_pairs).
    let cigar = vec![CigarOp::new(CigarKind::Match, 150)?];
    for i in 0..3 {
        let qn = format!("kept_pair_{i}");
        recs.push(BamRecord {
            ref_id: 0,
            pos0: 8_950 + i * 3,
            mapq: 60,
            flag: 0x49,
            next_ref_id: -1,
            next_pos0: -1,
            qname: qn.as_bytes().to_vec(),
            cigar: cigar.clone(),
            seq: cag.to_vec(),
            qual: vec![37; 150],
            ..BamRecord::default()
        });
        recs.push(BamRecord {
            ref_id: -1,
            pos0: -1,
            mapq: 0,
            flag: 0x85,
            next_ref_id: 0,
            next_pos0: 8_950 + i * 3,
            qname: qn.as_bytes().to_vec(),
            seq: cag.to_vec(),
            qual: vec![37; 150],
            ..BamRecord::default()
        });
    }
    Ok(())
}

fn add_pool_and_eta_evidence(
    recs: &mut Vec<BamRecord>,
    seq1: &[u8],
    seq2: &[u8],
) -> Result<(), Box<dyn std::error::Error>> {
    let gaa = b"GAA".repeat(50);
    let cag = b"CAG".repeat(50);
    let anc = [b"CAG".repeat(4), b"CAA".to_vec()].concat().repeat(10);
    // 1) POOL_SHARED: GAA_A (chr1:3000) & GAA_B (chr2:3000) both get anchored GAA IRRs + shared unplaced GAA pairs.
    // Drop 3 of 8 mates on GAA_A and 2 of 6 on GAA_B -> eta ~ (9+1)/(14+1) = 0.667 < 1.0!
    for i in 0..8 {
        recs.extend(mk_anchored_irr_pair(
            seq1,
            (0, 2_820 + i * 5),
            gaa.clone(),
            &format!("gaa_a_{i}"),
            i < 5,
        )?);
    }
    for i in 0..6 {
        recs.extend(mk_anchored_irr_pair(
            seq2,
            (1, 2_820 + i * 5),
            gaa.clone(),
            &format!("gaa_b_{i}"),
            i < 4,
        )?);
    }
    for i in 0..30 {
        recs.extend(mk_unplaced_pure_pair(
            gaa.clone(),
            gaa.clone(),
            &format!("pool_gaa_{i}"),
        ));
    }
    // 2) Orphan family (ANC): HTT_CAG (chr1:9000) gets anchored CAG IRRs, while unplaced ANC pure pairs
    //    have no direct ANC claimant (ATXN1_CAR at chr2:9000 is quiescent) -> claimed by HTT_CAG!
    for i in 0..6 {
        recs.extend(mk_anchored_irr_pair(
            seq1,
            (0, 8_820 + i * 5),
            cag.clone(),
            &format!("htt_cag_{i}"),
            true,
        )?);
    }
    for i in 0..10 {
        recs.extend(mk_unplaced_pure_pair(
            anc.clone(),
            anc.clone(),
            &format!("orphan_anc_{i}"),
        ));
    }
    add_kept_pair_evidence(recs, &cag)
}

fn write_sr_catalog_and_params(
    dir: &Path,
) -> Result<(PathBuf, PathBuf), Box<dyn std::error::Error>> {
    // Unsorted multi-contig catalog (chrX, chr2, chr1 interleaved).
    let cat = dir.join("unsorted_sr.trgt.bed");
    std::fs::write(
        &cat,
        "chrX\t9000\t9036\tID=X_QUIET2;MOTIFS=CAG;STRUC=(CAG)n\n\
         chr2\t3000\t3036\tID=GAA_B;MOTIFS=GAA;STRUC=(GAA)n\n\
         chr1\t21000\t21036\tID=C1_QUIET2;MOTIFS=CGG;STRUC=(CGG)n\n\
         chr2\t9000\t9045\tID=ATXN1_CAR;MOTIFS=CAR;STRUC=(CAR)n\n\
         chr1\t3000\t3036\tID=GAA_A;MOTIFS=GAA;STRUC=(GAA)n\n\
         chrX\t3000\t3036\tID=X_QUIET1;MOTIFS=CGG;STRUC=(CGG)n\n\
         chr1\t9000\t9045\tID=HTT_CAG;MOTIFS=CAG;STRUC=(CAG)n\n\
         chr2\t15000\t15036\tID=C2_QUIET1;MOTIFS=CTG;STRUC=(CTG)n\n\
         chr1\t15000\t15036\tID=C1_HEMI_QUIET;MOTIFS=CAG;STRUC=(CAG)n\n\
         chr2\t21000\t21040\tID=C2_QUIET2;MOTIFS=AAAT;STRUC=(AAAT)n\n\
         chr1\t27000\t27050\tID=C1_QUIET3;MOTIFS=ATTCT;STRUC=(ATTCT)n\n",
    )?;
    let params = dir.join("params.json");
    std::fs::write(
        &params,
        r#"{ "sex": { "x_par1_end": 0, "x_par2_start": 1000000, "min_x_depth_loci": 2, "min_autosome_depth_loci": 6 } }"#,
    )?;
    Ok((cat, params))
}

fn build_sr_fixture(dir: &Path) -> Result<SrFixture, Box<dyn std::error::Error>> {
    let seq1 = make_contig(
        101,
        32_000,
        &[
            (3_000, b"GAA", 12),
            (9_000, b"CAG", 15),
            (15_000, b"CAG", 12),
            (21_000, b"CGG", 12),
            (27_000, b"ATTCT", 10),
        ],
    );
    let seq2 = make_contig(
        202,
        24_000,
        &[
            (3_000, b"GAA", 12),
            (9_000, b"CAG", 15),
            (15_000, b"CTG", 12),
            (21_000, b"AAAT", 10),
        ],
    );
    let x_seq = make_contig(303, 14_000, &[(3_000, b"CGG", 12), (9_000, b"CAG", 12)]);
    let fa = write_ref_fasta(dir, &[("chr1", &seq1), ("chr2", &seq2), ("chrX", &x_seq)])?;

    let mut recs = Vec::new();
    for (i, pos) in [3_000, 9_000, 15_000, 21_000, 27_000]
        .into_iter()
        .enumerate()
    {
        let depth = if i == 2 { 6 } else { 20 };
        add_normal_depth(&mut recs, &seq1, (0, pos, depth), &format!("c1_{i}"))?;
    }
    for (i, pos) in [3_000, 9_000, 15_000, 21_000].into_iter().enumerate() {
        add_normal_depth(&mut recs, &seq2, (1, pos, 20), &format!("c2_{i}"))?;
    }
    for (i, pos) in [3_000, 9_000].into_iter().enumerate() {
        add_normal_depth(&mut recs, &x_seq, (2, pos, 9), &format!("cx_{i}"))?;
    }
    add_pool_and_eta_evidence(&mut recs, &seq1, &seq2)?;

    let bam = dir.join("sr.bam");
    let lens = [
        ("chr1", seq1.len() as u64),
        ("chr2", seq2.len() as u64),
        ("chrX", x_seq.len() as u64),
    ];
    write_indexed_sr_bam(&bam, &lens, &recs)?;
    let (cat, params) = write_sr_catalog_and_params(dir)?;
    Ok(SrFixture {
        fa,
        bam,
        cat,
        params,
    })
}

fn run_sr_call(
    reads: &Path,
    fix: &SrFixture,
    batch_size: usize,
    threads: usize,
    out_dir: &Path,
) -> Result<(CallFiles, String), Box<dyn std::error::Error>> {
    std::fs::create_dir_all(out_dir)?;
    let (vcf, tsv, json) = (
        out_dir.join("out.vcf"),
        out_dir.join("out.tsv"),
        out_dir.join("out.json"),
    );
    let out = Command::new(env!("CARGO_BIN_EXE_tralala"))
        .env("TRL_SR_BATCH_SIZE", batch_size.to_string())
        .env("TRL_DBG", "1")
        .env("SOURCE_DATE_EPOCH", "1700000000")
        .args(["call", "--tech", "sr", "--assay", "wgs", "--sex", "auto"])
        .args(["--threads", &threads.to_string(), "--no-irr-sinks", "-r"])
        .arg(reads)
        .arg("-f")
        .arg(&fix.fa)
        .arg("-c")
        .arg(&fix.cat)
        .arg("--model-params")
        .arg(&fix.params)
        .arg("--vcf")
        .arg(&vcf)
        .arg("--tsv")
        .arg(&tsv)
        .arg("--json")
        .arg(&json)
        .output()?;
    let stderr = String::from_utf8_lossy(&out.stderr).into_owned();
    assert!(
        out.status.success(),
        "batch={batch_size} threads={threads} failed: {stderr}"
    );
    Ok((
        (
            std::fs::read(&vcf)?,
            std::fs::read(&tsv)?,
            std::fs::read(&json)?,
        ),
        stderr,
    ))
}

fn assert_files_equal(got: &CallFiles, want: &CallFiles, label: &str) {
    assert_eq!(got.0, want.0, "VCF diff for {label}");
    assert_eq!(got.1, want.1, "TSV diff for {label}");
    assert_eq!(got.2, want.2, "JSON diff for {label}");
}

fn strip_command_line(json: &[u8]) -> String {
    String::from_utf8_lossy(json)
        .lines()
        .filter(|l| !l.trim_start().starts_with("\"command_line\":"))
        .collect::<Vec<_>>()
        .join("\n")
}

#[cfg(feature = "cram")]
fn check_cram_parity(fix: &SrFixture, dir: &Path) -> Result<(), Box<dyn std::error::Error>> {
    let cram = dir.join("sr.cram");
    samtools(&[
        "view".as_ref(),
        "-C".as_ref(),
        "-T".as_ref(),
        fix.fa.as_os_str(),
        "-o".as_ref(),
        cram.as_os_str(),
        fix.bam.as_os_str(),
    ])?;
    samtools(&["index".as_ref(), cram.as_os_str()])?;
    let out_dir = dir.join("cram_out");
    let (cram_mono, _) = run_sr_call(&cram, fix, usize::MAX, 2, &out_dir)?;
    for b in [5_usize, 4_096] {
        let (got, _) = run_sr_call(&cram, fix, b, 2, &out_dir)?;
        assert_files_equal(&got, &cram_mono, &format!("CRAM batch={b}"));
    }
    Ok(())
}

#[cfg(not(feature = "cram"))]
fn check_cram_parity(_fix: &SrFixture, _dir: &Path) -> Result<(), Box<dyn std::error::Error>> {
    Ok(())
}

#[test]
fn sr_streaming_is_byte_identical_across_batch_sizes_threads_and_cram()
-> Result<(), Box<dyn std::error::Error>> {
    if !samtools_ready("sr_streaming_is_byte_identical_across_batch_sizes_threads_and_cram")? {
        return Ok(());
    }
    let dir = std::env::temp_dir().join(format!("tralala_sr_batch_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir)?;
    let fix = build_sr_fixture(&dir)?;
    let out_dir = dir.join("bam_out");

    let (mono, mono_err) = run_sr_call(&fix.bam, &fix, usize::MAX, 1, &out_dir)?;
    let vcf_str = String::from_utf8_lossy(&mono.0);
    let eta: f64 = mono_err
        .lines()
        .find_map(|l| l.split_once("capture_efficiency="))
        .and_then(|(_, v)| v.trim().parse().ok())
        .ok_or("missing capture_efficiency in TRL_DBG stderr")?;
    assert!(
        (0.45..0.85).contains(&eta),
        "expected eta < 1.0 (~0.65), got {eta}: {mono_err}"
    );
    assert!(
        vcf_str.contains("##tralala_sex=<Value=XY,Source=auto>"),
        "missing XY: {vcf_str}"
    );
    assert!(
        vcf_str.contains("POOL_SHARED"),
        "missing POOL_SHARED: {vcf_str}"
    );

    for b in [1_usize, 5, 64, 4_096] {
        let (got, _) = run_sr_call(&fix.bam, &fix, b, 1, &out_dir)?;
        assert_files_equal(&got, &mono, &format!("BAM batch={b}"));
    }
    for t in [8_usize, 32] {
        let (got, _) = run_sr_call(&fix.bam, &fix, 5, t, &out_dir)?;
        assert_eq!(got.0, mono.0, "BAM VCF diff at threads={t}");
        assert_eq!(got.1, mono.1, "BAM TSV diff at threads={t}");
        assert_eq!(
            strip_command_line(&got.2),
            strip_command_line(&mono.2),
            "BAM JSON diff at threads={t}"
        );
    }
    check_cram_parity(&fix, &dir)?;

    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

/// Two (GAA)12 loci on two contigs with equal evidence, and 15 unplaced GAA pairs to share.
fn equal_claims_fixture(dir: &Path) -> Result<(PathBuf, PathBuf), Box<dyn std::error::Error>> {
    let gaa_at = |seed| make_contig(seed, 12_000, &[(3_000, b"GAA", 12)]);
    let (seq1, seq2) = (gaa_at(101), gaa_at(202));
    let fa = write_ref_fasta(dir, &[("chr1", &seq1), ("chr2", &seq2)])?;
    let gaa = b"GAA".repeat(50);
    let mut recs = Vec::new();
    for (id, seq) in [(0, &seq1), (1, &seq2)] {
        add_normal_depth(&mut recs, seq, (id, 3_000, 15), &format!("n{id}"))?;
        for i in 0..6 {
            let q = format!("a{id}_{i}");
            recs.extend(mk_anchored_irr_pair(
                seq,
                (id, 2_820 + i * 5),
                gaa.clone(),
                &q,
                true,
            )?);
        }
    }
    for i in 0..15 {
        recs.extend(mk_unplaced_pure_pair(
            gaa.clone(),
            gaa.clone(),
            &format!("p{i}"),
        ));
    }
    let bam = dir.join("r.bam");
    let lens = [("chr1", seq1.len() as u64), ("chr2", seq2.len() as u64)];
    write_indexed_sr_bam(&bam, &lens, &recs)?;
    Ok((fa, bam))
}

/// Two loci with equal claims on an odd shared pool must be called alike whatever
/// the row order of the catalogue.
#[test]
fn calls_do_not_depend_on_catalogue_row_order() -> TestResult {
    if !samtools_ready("calls_do_not_depend_on_catalogue_row_order")? {
        return Ok(());
    }
    let dir = std::env::temp_dir().join(format!("tralala_roworder_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let (fa, bam) = equal_claims_fixture(&dir)?;
    let a = "chr1\t3000\t3036\tID=A;MOTIFS=GAA;STRUC=(GAA)n\n";
    let b = "chr2\t3000\t3036\tID=B;MOTIFS=GAA;STRUC=(GAA)n\n";
    let mut outs = Vec::new();
    for text in [format!("{a}{b}"), format!("{b}{a}")] {
        let (cat, tsv) = (dir.join("c.bed"), dir.join("o.tsv"));
        std::fs::write(&cat, text)?;
        let out = Command::new(env!("CARGO_BIN_EXE_tralala"))
            .args([
                "call",
                "--tech",
                "sr",
                "--sex",
                "XX",
                "--no-irr-sinks",
                "-r",
            ])
            .arg(&bam)
            .arg("-f")
            .arg(&fa)
            .arg("-c")
            .arg(&cat)
            .arg("-o")
            .arg(dir.join("o.vcf"))
            .arg("--tsv")
            .arg(&tsv)
            .output()?;
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        outs.push(std::fs::read_to_string(&tsv)?);
    }
    let _ = std::fs::remove_dir_all(&dir);
    assert_eq!(outs[0], outs[1]);
    Ok(())
}
