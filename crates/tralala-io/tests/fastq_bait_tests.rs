//! `FASTQ` bait index: pure-motif reads go to the global `IRR` pool, not every same-motif locus.

use std::fmt::Write as _;
use std::path::{Path, PathBuf};

use tralala_core::catalog::{LocusSpec, parse_trgt_catalog};
use tralala_core::genotype::TechMode;
use tralala_core::genotype::sink_gate::PureIrrParams;
use tralala_core::rng::RngStream;
use tralala_core::seq::canonical_motif;
use tralala_io::IoError;
use tralala_io::fasta::IndexedFasta;
use tralala_io::harvest::harvest_fastq_loci;

/// Short-read `FASTQ` harvest with the default pure-`IRR` tests.
const SHORT_READ: (TechMode, PureIrrParams) = (TechMode::ShortRead, PureIrrParams::DEFAULT);

type TestResult = Result<(), Box<dyn std::error::Error>>;

fn synth_flank(len: usize, seed: u64) -> Vec<u8> {
    let mut rng = RngStream::new(seed, "FQBAIT_FLANK");
    let bases = *b"ACGT";
    (0..len)
        .map(|_| bases[usize::try_from(rng.below(4)).unwrap_or(0)])
        .collect()
}

fn write_fasta_with_fai(dir: &Path, name: &str, seq: &[u8]) -> Result<PathBuf, IoError> {
    std::fs::create_dir_all(dir)?;
    let fa_path = dir.join(name);
    let mut fa = b">chr1\n".to_vec();
    let off = fa.len();
    fa.extend_from_slice(seq);
    fa.push(b'\n');
    let n = seq.len();
    let mut fai_os = fa_path.as_os_str().to_os_string();
    fai_os.push(".fai");
    std::fs::write(&fa_path, fa)?;
    std::fs::write(
        PathBuf::from(fai_os),
        format!("chr1\t{n}\t{off}\t{n}\t{}\n", n + 1),
    )?;
    Ok(fa_path)
}

fn push_read(fq: &mut String, name: &str, seq: &[u8]) {
    let _ = writeln!(
        fq,
        "@{name}\n{}\n+\n{}",
        String::from_utf8_lossy(seq),
        "I".repeat(seq.len())
    );
}

type AcFixture = (IndexedFasta, Vec<LocusSpec>, Vec<u8>);

fn two_ac_loci(dir: &Path) -> Result<AcFixture, Box<dyn std::error::Error>> {
    let ac = b"AC".repeat(15);
    let f1 = synth_flank(2_000, 11);
    let chr1 = [
        f1.as_slice(),
        &ac,
        &synth_flank(2_000, 22),
        &ac,
        &synth_flank(2_000, 33),
    ]
    .concat();
    let fasta = IndexedFasta::open(&write_fasta_with_fai(dir, "ac.fa", &chr1)?)?;
    let specs = parse_trgt_catalog(
        "chr1\t2000\t2030\tID=AC_A;MOTIFS=AC;STRUC=(AC)n\n\
         chr1\t4030\t4060\tID=AC_B;MOTIFS=AC;STRUC=(AC)n\n",
    )?;
    Ok((fasta, specs, f1))
}

#[test]
fn paired_repeat_mate_enters_locus_only_via_other_mates_flank() -> TestResult {
    let dir = std::env::temp_dir().join(format!("tralala_fqbait_pe_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let (fasta, specs, f1) = two_ac_loci(&dir)?;
    let pure = b"AC".repeat(75);
    let (mut r1, mut r2) = (String::new(), String::new());
    let mates: [(&str, &[u8]); 3] = [
        ("flank", &f1[1_700..1_850]),
        ("noise", &synth_flank(150, 999)),
        ("pure", &pure),
    ];
    for (name, mate) in mates {
        push_read(&mut r1, &format!("{name}/1"), &pure);
        push_read(&mut r2, &format!("{name}/2"), mate);
    }
    let (fq1, fq2) = (dir.join("r1.fq"), dir.join("r2.fq"));
    std::fs::write(&fq1, r1)?;
    std::fs::write(&fq2, r2)?;

    let ds = harvest_fastq_loci(&fq1, Some(&fq2), &fasta, &specs, SHORT_READ)?;
    assert_eq!(ds.locus_reads[0].len(), 2);
    assert_eq!(ds.locus_reads[1].len(), 0);
    assert_eq!(
        ds.global_irr_pool
            .counts_by_motif
            .get(&canonical_motif(b"AC")),
        Some(&1)
    );
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

#[test]
fn single_end_pure_motif_reads_go_to_global_pool_not_every_locus() -> TestResult {
    let dir = std::env::temp_dir().join(format!("tralala_fqbait_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);

    let (f1, f2, f3) = (
        synth_flank(2_000, 11),
        synth_flank(2_000, 22),
        synth_flank(2_000, 33),
    );
    let ac = b"AC".repeat(15);
    let chr1 = [f1.as_slice(), &ac, &f2, &ac, &f3].concat();
    let fa_path = write_fasta_with_fai(&dir, "ac.fa", &chr1)?;
    let fasta = IndexedFasta::open(&fa_path)?;
    let cat = "chr1\t2000\t2030\tID=AC_A;MOTIFS=AC;STRUC=(AC)n\n\
               chr1\t4030\t4060\tID=AC_B;MOTIFS=AC;STRUC=(AC)n\n";
    let specs = parse_trgt_catalog(cat)?;

    let mut fq = String::new();
    let pure = b"AC".repeat(75);
    for i in 0..5 {
        push_read(&mut fq, &format!("pure_{i}"), &pure);
    }
    // Flank read spanning into the repeat of locus A only.
    let span_a = [&f1[1_900..2_000], &b"AC".repeat(25)[..]].concat();
    push_read(&mut fq, "span_a", &span_a);
    push_read(&mut fq, "flank_b", &f3[100..250]);
    let fq_path = dir.join("se.fq");
    std::fs::write(&fq_path, fq)?;

    let ds = harvest_fastq_loci(&fq_path, None, &fasta, &specs, SHORT_READ)?;
    let names = |i: usize| -> Vec<String> {
        ds.locus_reads[i]
            .to_records()
            .iter()
            .map(|r| String::from_utf8_lossy(&r.qname).into_owned())
            .collect()
    };
    assert_eq!(names(0), vec!["span_a".to_owned()]);
    assert_eq!(names(1), vec!["flank_b".to_owned()]);
    assert_eq!(
        ds.global_irr_pool
            .counts_by_motif
            .get(&canonical_motif(b"AC")),
        Some(&5)
    );

    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

#[test]
fn six_clustered_loci_300bp_apart_share_flank_routing() -> TestResult {
    let dir = std::env::temp_dir().join(format!("tralala_fqbait_cluster6_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);

    let mut chr1 = synth_flank(2_000, 101);
    let mut cat = String::new();
    for i in 0..6_usize {
        let start = chr1.len();
        let unit = [b"AC", b"AG", b"AT", b"CG", b"CT", b"GT"][i];
        chr1.extend_from_slice(&unit.repeat(12));
        let end = chr1.len();
        let _ = writeln!(
            cat,
            "chr1\t{start}\t{end}\tID=CL_{i};MOTIFS={};STRUC=({})n",
            String::from_utf8_lossy(unit),
            String::from_utf8_lossy(unit),
        );
        chr1.extend_from_slice(&synth_flank(300 - 24, 200 + i as u64));
    }
    chr1.extend_from_slice(&synth_flank(2_000, 303));
    let fasta = IndexedFasta::open(&write_fasta_with_fai(&dir, "cl6.fa", &chr1)?)?;
    let specs = parse_trgt_catalog(&cat)?;

    // Read lying strictly inside the shared ±1 kb flank of all 6 clustered loci (2650..2800).
    let mut fq = String::new();
    push_read(&mut fq, "shared_flank", &chr1[2_650..2_800]);
    let fq_path = dir.join("cl6.fq");
    std::fs::write(&fq_path, fq)?;

    let ds = harvest_fastq_loci(&fq_path, None, &fasta, &specs, SHORT_READ)?;
    for (i, bag) in ds.locus_reads.iter().enumerate() {
        assert_eq!(bag.len(), 1, "clustered locus {i} missed shared-flank read");
    }
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

#[test]
fn flank_anchored_high_purity_pair_places_at_locus_before_global_pool() -> TestResult {
    let dir = std::env::temp_dir().join(format!("tralala_fqbait_a1b_flank_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let (fasta, specs, f1) = two_ac_loci(&dir)?;

    // 22 bp of unique left flank (2 consecutive 21-mers) + 128 bp (AC)64 -> 85.3% pure (>= 0.85).
    let anchored_r1 = [&f1[1_978..2_000], &b"AC".repeat(64)[..]].concat();
    let pure_r2 = b"AC".repeat(75);
    let (mut r1, mut r2) = (String::new(), String::new());
    push_read(&mut r1, "anchored_irr/1", &anchored_r1);
    push_read(&mut r2, "anchored_irr/2", &pure_r2);
    let (fq1, fq2) = (dir.join("r1.fq"), dir.join("r2.fq"));
    std::fs::write(&fq1, r1)?;
    std::fs::write(&fq2, r2)?;

    let ds = harvest_fastq_loci(&fq1, Some(&fq2), &fasta, &specs, SHORT_READ)?;
    assert_eq!(
        ds.locus_reads[0].len(),
        2,
        "flank-anchored pair must place at locus A"
    );
    assert_eq!(
        ds.locus_reads[1].len(),
        0,
        "bystander locus B must stay empty"
    );
    assert!(
        ds.global_irr_pool.counts_by_motif.is_empty(),
        "placed pair must not be stolen by global IRR pool: {:?}",
        ds.global_irr_pool.counts_by_motif
    );
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

#[test]
fn bystander_single_kmer_collision_does_not_steal_pure_irr_pair() -> TestResult {
    let dir = std::env::temp_dir().join(format!("tralala_fqbait_a1b_byst_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);

    let f1 = synth_flank(2_000, 11);
    // Embed exactly one 21-mer of (AC)n (`ACAC...ACA`, 21 bp) flanked by `GG`/`TT` inside locus B's flank.
    let mut f2 = synth_flank(2_000, 22);
    let collision_21 = b"ACACACACACACACACACACA";
    f2[1_498..1_500].copy_from_slice(b"GG");
    f2[1_500..1_521].copy_from_slice(collision_21);
    f2[1_521..1_523].copy_from_slice(b"TT");
    let f3 = synth_flank(2_000, 33);
    let chr1 = [
        f1.as_slice(),
        &b"AC".repeat(15),
        &f2,
        &b"GAA".repeat(10),
        &f3,
    ]
    .concat();
    let fasta = IndexedFasta::open(&write_fasta_with_fai(&dir, "byst.fa", &chr1)?)?;
    let specs = parse_trgt_catalog(
        "chr1\t2000\t2030\tID=AC_A;MOTIFS=AC;STRUC=(AC)n\n\
         chr1\t4030\t4060\tID=GAA_B;MOTIFS=GAA;STRUC=(GAA)n\n",
    )?;

    let pure = b"AC".repeat(75);
    let (mut r1, mut r2) = (String::new(), String::new());
    push_read(&mut r1, "pure_irr/1", &pure);
    push_read(&mut r2, "pure_irr/2", &pure);
    let (fq1, fq2) = (dir.join("r1.fq"), dir.join("r2.fq"));
    std::fs::write(&fq1, r1)?;
    std::fs::write(&fq2, r2)?;

    let ds = harvest_fastq_loci(&fq1, Some(&fq2), &fasta, &specs, SHORT_READ)?;
    assert_eq!(ds.locus_reads[0].len(), 0);
    assert_eq!(
        ds.locus_reads[1].len(),
        0,
        "bystander must not capture unplaced IRR pair"
    );
    assert_eq!(
        ds.global_irr_pool
            .counts_by_motif
            .get(&canonical_motif(b"AC")),
        Some(&1),
        "pure IRR pair must reach global pool"
    );
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

#[test]
fn clustered_loci_negative_control_pure_irr_stays_in_global_pool() -> TestResult {
    let dir = std::env::temp_dir().join(format!("tralala_fqbait_a1b_neg_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);

    let mut chr1 = synth_flank(2_000, 401);
    let mut cat = String::new();
    for i in 0..6_usize {
        let start = chr1.len();
        chr1.extend_from_slice(&b"AC".repeat(12));
        let end = chr1.len();
        let _ = writeln!(cat, "chr1\t{start}\t{end}\tID=AC_{i};MOTIFS=AC;STRUC=(AC)n");
        chr1.extend_from_slice(&synth_flank(300 - 24, 500 + i as u64));
    }
    chr1.extend_from_slice(&synth_flank(2_000, 603));
    let fasta = IndexedFasta::open(&write_fasta_with_fai(&dir, "neg.fa", &chr1)?)?;
    let specs = parse_trgt_catalog(&cat)?;

    let pure = b"AC".repeat(75);
    let (mut r1, mut r2) = (String::new(), String::new());
    for i in 0..5 {
        push_read(&mut r1, &format!("pure_{i}/1"), &pure);
        push_read(&mut r2, &format!("pure_{i}/2"), &pure);
    }
    push_read(&mut r1, "flank/1", &chr1[2_650..2_800]);
    push_read(&mut r2, "flank/2", &pure);
    let (fq1, fq2) = (dir.join("r1.fq"), dir.join("r2.fq"));
    std::fs::write(&fq1, r1)?;
    std::fs::write(&fq2, r2)?;

    let ds = harvest_fastq_loci(&fq1, Some(&fq2), &fasta, &specs, SHORT_READ)?;
    for (i, bag) in ds.locus_reads.iter().enumerate() {
        assert_eq!(
            bag.len(),
            2,
            "clustered locus {i} must receive only the flank-anchored pair"
        );
    }
    assert_eq!(
        ds.global_irr_pool
            .counts_by_motif
            .get(&canonical_motif(b"AC")),
        Some(&5),
        "all 5 pure IRR pairs must stay in global pool"
    );
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

#[test]
fn paired_fastq_coerces_auto_tech_to_short_read() -> TestResult {
    let dir = std::env::temp_dir().join(format!("tralala_fqbait_a1c_tech_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let (fasta, specs, f1) = two_ac_loci(&dir)?;

    let (mut r1, mut r2) = (String::new(), String::new());
    push_read(&mut r1, "p1/1", &f1[1_700..1_850]);
    push_read(&mut r2, "p1/2", &b"AC".repeat(75));
    let (fq1, fq2) = (dir.join("r1.fq"), dir.join("r2.fq"));
    std::fs::write(&fq1, r1)?;
    std::fs::write(&fq2, r2)?;

    let ds_paired = harvest_fastq_loci(
        &fq1,
        Some(&fq2),
        &fasta,
        &specs,
        (TechMode::Auto, PureIrrParams::DEFAULT),
    )?;
    assert_eq!(ds_paired.platform_hint, Some(TechMode::ShortRead));

    let ds_single = harvest_fastq_loci(
        &fq1,
        None,
        &fasta,
        &specs,
        (TechMode::Auto, PureIrrParams::DEFAULT),
    )?;
    assert_eq!(ds_single.platform_hint, None);

    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}
