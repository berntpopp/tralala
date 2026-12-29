//! Integration tests for unified `BAM` (indexed + stream), sink/mate rescue, `FASTQ` baiting, and profiler.

use std::fmt::Write as _;
use std::path::{Path, PathBuf};

use tralala_core::catalog::{Karyotype, parse_trgt_catalog};
use tralala_core::genotype::{
    AssayMode, GenotypeConfig, ShortModelParams, TechMode, genotype_locus,
};
use tralala_core::rng::RngStream;
use tralala_core::seq::canonical_motif;
use tralala_io::IoError;
use tralala_io::bai::{BAI_DEPTH, BAI_MIN_SHIFT, BAI_PSEUDO_BIN, BamIndex, reg2bin};
use tralala_io::bam::{
    BamContig, BamHeader, BamRecord, CigarKind, CigarOp, encode_bam_header, encode_bam_record,
};
use tralala_io::bgzf::{BGZF_EOF_BLOCK, VirtualOffset, write_bgzf_block};
use tralala_io::fasta::IndexedFasta;
use tralala_io::harvest::SinkSweep;
use tralala_io::harvest::{
    bam_record_to_raw, harvest_bam_loci, harvest_fastq_loci, infer_sex_from_index,
    profile_bam_file, write_profile_tsv,
};

type TestResult = Result<(), Box<dyn std::error::Error>>;

/// No reference sinks, no mate-rescue window cap.
fn no_sinks() -> SinkSweep<'static> {
    SinkSweep {
        sinks: &[],
        model: ShortModelParams {
            max_rescue_windows_per_locus: usize::MAX,
            sink_fetch_window_bp: u64::MAX,
            ..ShortModelParams::default()
        },
    }
}
use tralala_core::genotype::sink_gate::PureIrrParams;

/// Short-read `FASTQ` harvest with the default pure-`IRR` tests.
const SHORT_READ: (TechMode, PureIrrParams) = (TechMode::ShortRead, PureIrrParams::DEFAULT);

fn synth_flank(len: usize, seed: u64) -> Vec<u8> {
    let mut rng = RngStream::new(seed, "HARVEST_FLANK");
    let bases = *b"ACGT";
    (0..len)
        .map(|_| bases[usize::try_from(rng.below(4)).unwrap_or(0)])
        .collect()
}

fn write_fasta_with_fai(
    dir: &Path,
    name: &str,
    contigs: &[(&str, &[u8])],
) -> Result<PathBuf, IoError> {
    std::fs::create_dir_all(dir)?;
    let fa_path = dir.join(name);
    let mut fa = Vec::new();
    let mut fai = String::new();

    for &(cname, seq) in contigs {
        fa.extend_from_slice(format!(">{cname}\n").as_bytes());
        let offset = fa.len() as u64;
        fa.extend_from_slice(seq);
        fa.push(b'\n');
        let len = seq.len() as u64;
        let line_bases = len.max(1);
        let line_bytes = line_bases + 1;
        let _ = writeln!(fai, "{cname}\t{len}\t{offset}\t{line_bases}\t{line_bytes}");
    }

    let mut fai_os = fa_path.as_os_str().to_os_string();
    fai_os.push(".fai");
    std::fs::write(&fa_path, fa)?;
    std::fs::write(PathBuf::from(fai_os), fai)?;
    Ok(fa_path)
}

fn write_two_contig_indexed_bam(
    bam_path: &Path,
    contigs: &[BamContig],
    ref0_recs: &[(BamRecord, Vec<u8>)],
    ref1_recs: &[(BamRecord, Vec<u8>)],
    unplaced_recs: &[BamRecord],
) -> Result<(), IoError> {
    let mut sam_hdr = String::from("@HD\tVN:1.6\tSO:coordinate\n@RG\tID:rg1\tSM:TEST_SAMPLE\n");
    for c in contigs {
        let _ = writeln!(sam_hdr, "@SQ\tSN:{}\tLN:{}", c.name, c.len);
    }
    let mut hdr_bytes = Vec::new();
    encode_bam_header(&mut hdr_bytes, &sam_hdr, contigs)?;

    let mut b_ref0 = Vec::new();
    for (r, aux) in ref0_recs {
        encode_bam_record(&mut b_ref0, r, aux)?;
    }
    let mut b_ref1 = Vec::new();
    for (r, aux) in ref1_recs {
        encode_bam_record(&mut b_ref1, r, aux)?;
    }
    let mut b_unp = Vec::new();
    for r in unplaced_recs {
        encode_bam_record(&mut b_unp, r, &[])?;
    }

    let mut raw = Vec::new();
    let off0 = write_bgzf_block(&mut raw, &hdr_bytes)? as u64;
    let c1 = if b_ref0.is_empty() {
        0
    } else {
        write_bgzf_block(&mut raw, &b_ref0)? as u64
    };
    let off1 = off0 + c1;
    let c2 = if b_ref1.is_empty() {
        0
    } else {
        write_bgzf_block(&mut raw, &b_ref1)? as u64
    };
    let off_unp = off1 + c2;
    if !b_unp.is_empty() {
        let _ = write_bgzf_block(&mut raw, &b_unp)?;
    }
    raw.extend_from_slice(&BGZF_EOF_BLOCK);
    std::fs::write(bam_path, &raw)?;
    write_two_contig_bai(
        bam_path,
        (ref0_recs, off0, off1),
        (ref1_recs, off1, off_unp),
        unplaced_recs.len(),
    )
}

fn write_two_contig_bai(
    bam_path: &Path,
    ref0: (&[(BamRecord, Vec<u8>)], u64, u64),
    ref1: (&[(BamRecord, Vec<u8>)], u64, u64),
    unplaced_len: usize,
) -> Result<(), IoError> {
    let mut bai = Vec::new();
    bai.extend_from_slice(b"BAI\x01");
    bai.extend_from_slice(&2_i32.to_le_bytes());
    append_single_chunk_bai_ref(
        &mut bai,
        ref0.0,
        VirtualOffset::new(ref0.1, 0),
        VirtualOffset::new(ref0.2, 0),
    );
    append_single_chunk_bai_ref(
        &mut bai,
        ref1.0,
        VirtualOffset::new(ref1.1, 0),
        VirtualOffset::new(ref1.2, 0),
    );
    bai.extend_from_slice(&(unplaced_len as u64).to_le_bytes());

    let mut bai_os = bam_path.as_os_str().to_os_string();
    bai_os.push(".bai");
    std::fs::write(PathBuf::from(bai_os), &bai)?;
    Ok(())
}

fn append_single_chunk_bai_ref(
    bai: &mut Vec<u8>,
    recs: &[(BamRecord, Vec<u8>)],
    beg: VirtualOffset,
    end: VirtualOffset,
) {
    if recs.is_empty() {
        bai.extend_from_slice(&0_i32.to_le_bytes());
        bai.extend_from_slice(&0_i32.to_le_bytes());
        return;
    }
    let min_p = u64::try_from(recs.first().map_or(0, |(r, _)| r.pos0)).unwrap_or(0);
    let max_e = recs
        .iter()
        .map(|(r, _)| r.reference_end0())
        .max()
        .unwrap_or(min_p + 150);
    let bin = reg2bin(min_p, max_e, BAI_MIN_SHIFT, BAI_DEPTH);
    let mapped = recs.iter().filter(|(r, _)| (r.flag & 0x4) == 0).count() as u64;
    let unmapped = (recs.len() as u64).saturating_sub(mapped);

    bai.extend_from_slice(&2_i32.to_le_bytes());
    bai.extend_from_slice(&bin.to_le_bytes());
    bai.extend_from_slice(&1_i32.to_le_bytes());
    bai.extend_from_slice(&beg.raw().to_le_bytes());
    bai.extend_from_slice(&end.raw().to_le_bytes());
    bai.extend_from_slice(&BAI_PSEUDO_BIN.to_le_bytes());
    bai.extend_from_slice(&2_i32.to_le_bytes());
    bai.extend_from_slice(&beg.raw().to_le_bytes());
    bai.extend_from_slice(&end.raw().to_le_bytes());
    bai.extend_from_slice(&mapped.to_le_bytes());
    bai.extend_from_slice(&unmapped.to_le_bytes());

    let n_tiles = usize::try_from((max_e >> 14) + 1).unwrap_or(1);
    bai.extend_from_slice(&i32::try_from(n_tiles).unwrap_or(1).to_le_bytes());
    for _ in 0..n_tiles {
        bai.extend_from_slice(&beg.raw().to_le_bytes());
    }
}

type SinkFixtureBundle = (
    Vec<(BamRecord, Vec<u8>)>,
    Vec<(BamRecord, Vec<u8>)>,
    Vec<BamRecord>,
);

fn build_sink_fixture_records(chr4: &[u8]) -> Result<SinkFixtureBundle, IoError> {
    let mm_aux = b"MMZC+m?,0;\0MLBC\x01\x00\x00\x00\xFF".to_vec();
    let anchor_r1 = BamRecord {
        ref_id: 0,
        pos0: 2_860,
        mapq: 60,
        flag: 0x1 | 0x20 | 0x40,
        next_ref_id: 1,
        next_pos0: 1_050,
        qname: b"rescued_pair_1".to_vec(),
        cigar: vec![
            CigarOp::new(CigarKind::SoftClip, 5)?,
            CigarOp::new(CigarKind::Match, 145)?,
        ],
        seq: chr4[2_855..3_005].to_vec(),
        qual: vec![37_u8; 150],
        ..BamRecord::default()
    };
    let remote_r2 = BamRecord {
        ref_id: 1,
        pos0: 1_050,
        flag: 0x1 | 0x10 | 0x80,
        next_ref_id: 0,
        next_pos0: 2_860,
        qname: b"rescued_pair_1".to_vec(),
        cigar: vec![CigarOp::new(CigarKind::Match, 150)?],
        seq: b"CAG".repeat(50),
        qual: vec![37_u8; 150],
        ..BamRecord::default()
    };
    let (decoy_1, decoy_2, unplaced_1, unplaced_2) = build_decoy_and_eof_irrs()?;
    Ok((
        vec![(anchor_r1, mm_aux)],
        vec![
            (remote_r2, Vec::new()),
            (decoy_1, Vec::new()),
            (decoy_2, Vec::new()),
        ],
        vec![unplaced_1, unplaced_2],
    ))
}

fn build_decoy_and_eof_irrs() -> Result<(BamRecord, BamRecord, BamRecord, BamRecord), IoError> {
    let decoy_1 = BamRecord {
        ref_id: 1,
        pos0: 1_100,
        flag: 0x1 | 0x40,
        next_ref_id: 1,
        next_pos0: 1_200,
        tlen: 250,
        qname: b"LH01:1:FC:1:1101:1000:1000".to_vec(),
        cigar: vec![CigarOp::new(CigarKind::Match, 150)?],
        seq: b"CAG".repeat(50),
        qual: vec![36_u8; 150],
        ..BamRecord::default()
    };
    let decoy_2 = BamRecord {
        pos0: 1_200,
        flag: 0x1 | 0x10 | 0x80,
        next_pos0: 1_100,
        tlen: -250,
        ..decoy_1.clone()
    };
    let unplaced_1 = BamRecord {
        ref_id: -1,
        pos0: -1,
        flag: 0x1 | 0x4 | 0x8 | 0x40,
        next_ref_id: -1,
        next_pos0: -1,
        qname: b"eof_irr_pair".to_vec(),
        seq: b"CAG".repeat(50),
        qual: vec![35_u8; 150],
        ..BamRecord::default()
    };
    let unplaced_2 = BamRecord {
        flag: 0x1 | 0x4 | 0x8 | 0x80,
        ..unplaced_1.clone()
    };
    Ok((decoy_1, decoy_2, unplaced_1, unplaced_2))
}

fn two_contigs(c0: u64, c1: u64) -> Vec<BamContig> {
    let c = |n: &str, len| BamContig {
        name: n.to_owned(),
        len,
    };
    vec![c("chr4", c0), c("chrDecoy", c1)]
}

#[test]
fn indexed_and_stream_bam_harvest_rescues_remote_sink_mates_and_unplaced_irrs() -> TestResult {
    let dir = std::env::temp_dir().join(format!("tralala_harv_bam_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);

    let chr4 = [
        synth_flank(3_000, 11),
        b"CAG".repeat(20),
        synth_flank(3_000, 22),
    ]
    .concat();
    let decoy = [
        synth_flank(1_000, 33),
        b"CAG".repeat(200),
        synth_flank(1_000, 44),
    ]
    .concat();
    let fa_path = write_fasta_with_fai(&dir, "ref.fa", &[("chr4", &chr4), ("chrDecoy", &decoy)])?;
    let fasta = IndexedFasta::open(&fa_path)?;
    let specs = parse_trgt_catalog("chr4\t3000\t3060\tID=HTT;MOTIFS=CAG;STRUC=(CAG)n\n")?;

    let (r0, r1, unp) = build_sink_fixture_records(&chr4)?;
    let contigs = two_contigs(chr4.len() as u64, decoy.len() as u64);
    let bam_path = dir.join("sample.bam");
    write_two_contig_indexed_bam(&bam_path, &contigs, &r0, &r1, &unp)?;

    let mode = (TechMode::ShortRead, AssayMode::Auto);
    let ds = harvest_bam_loci(&bam_path, &fasta, &specs, mode, no_sinks())?;
    assert_eq!(ds.sample_name, "TEST_SAMPLE");
    assert_eq!(ds.locus_reads[0].len(), 2);
    assert_eq!(ds.locus_reads[0].to_records()[0].lead_soft_clip, 5);
    let cag_canon = canonical_motif(b"CAG");
    assert_eq!(ds.global_irr_pool.counts_by_motif.get(&cag_canon), Some(&2));

    let prof = profile_bam_file(&bam_path)?;
    let mut prof_tsv = Vec::new();
    write_profile_tsv(&mut prof_tsv, &prof)?;
    let prof_str = String::from_utf8(prof_tsv)?;
    assert!(prof_str.contains("#sample\tTEST_SAMPLE") && prof_str.contains("AGC\t"));

    std::fs::remove_file(dir.join("sample.bam.bai"))?;
    let ds_stream = harvest_bam_loci(&bam_path, &fasta, &specs, mode, no_sinks())?;
    assert_eq!(ds_stream.locus_reads[0].len(), 2);
    assert_eq!(
        ds_stream.global_irr_pool.counts_by_motif.get(&cag_canon),
        Some(&2)
    );

    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

#[test]
fn bam_from_other_reference_build_is_rejected_in_indexed_and_stream_modes() -> TestResult {
    let dir = std::env::temp_dir().join(format!("tralala_harv_len_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let chr4 = [
        synth_flank(3_000, 11),
        b"CAG".repeat(20),
        synth_flank(3_000, 22),
    ]
    .concat();
    let fa_path = write_fasta_with_fai(&dir, "ref.fa", &[("chr4", &chr4)])?;
    let fasta = IndexedFasta::open(&fa_path)?;
    let specs = parse_trgt_catalog("chr4\t3000\t3060\tID=HTT;MOTIFS=CAG;STRUC=(CAG)n\n")?;
    // Same name, 2 bp longer: like hg19 chrM (16,571) vs GRCh37 MT (16,569).
    let contigs = two_contigs(chr4.len() as u64 + 2, 1_000);
    let (r0, r1, unp) = build_sink_fixture_records(&chr4)?;
    let bam_path = dir.join("sample.bam");
    write_two_contig_indexed_bam(&bam_path, &contigs, &r0, &r1, &unp)?;

    let indexed = harvest_bam_loci(
        &bam_path,
        &fasta,
        &specs,
        (TechMode::ShortRead, AssayMode::Auto),
        no_sinks(),
    );
    assert!(matches!(indexed, Err(IoError::ContigLengthMismatch { .. })));
    std::fs::remove_file(dir.join("sample.bam.bai"))?;
    let stream = harvest_bam_loci(
        &bam_path,
        &fasta,
        &specs,
        (TechMode::ShortRead, AssayMode::Auto),
        no_sinks(),
    );
    assert!(matches!(stream, Err(IoError::ContigLengthMismatch { .. })));
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

fn cross_locus_mate(
    chr4: &[u8],
    pos0: usize,
    mate0: usize,
    flag: u16,
) -> Result<BamRecord, IoError> {
    Ok(BamRecord {
        ref_id: 0,
        pos0: i32::try_from(pos0).unwrap_or(0),
        mapq: 60,
        flag,
        next_ref_id: 0,
        next_pos0: i32::try_from(mate0).unwrap_or(0),
        qname: b"split_pair".to_vec(),
        cigar: vec![CigarOp::new(CigarKind::Match, 150)?],
        seq: chr4[pos0..pos0 + 150].to_vec(),
        qual: vec![37_u8; 150],
        ..BamRecord::default()
    })
}

#[test]
fn stream_mode_rescues_mates_split_across_neighbouring_loci_like_indexed_mode() -> TestResult {
    let dir = std::env::temp_dir().join(format!("tralala_harv_split_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let chr4 = [
        synth_flank(3_000, 11),
        b"CAG".repeat(20),
        synth_flank(8_940, 22),
        b"CTG".repeat(20),
        synth_flank(3_940, 33),
    ]
    .concat();
    let fa_path = write_fasta_with_fai(&dir, "ref.fa", &[("chr4", &chr4)])?;
    let fasta = IndexedFasta::open(&fa_path)?;
    let specs = parse_trgt_catalog(
        "chr4\t3000\t3060\tID=A;MOTIFS=CAG;STRUC=(CAG)n\n\
         chr4\t12000\t12060\tID=B;MOTIFS=CTG;STRUC=(CTG)n\n",
    )?;
    // r1 lies only in A's harvest span, r2 only in B's: each locus must still receive both mates.
    let r1 = cross_locus_mate(&chr4, 3_500, 12_500, 0x1 | 0x20 | 0x40)?;
    let r2 = cross_locus_mate(&chr4, 12_500, 3_500, 0x1 | 0x10 | 0x80)?;
    let contigs = two_contigs(chr4.len() as u64, 1_000);
    let bam_path = dir.join("sample.bam");
    write_two_contig_indexed_bam(
        &bam_path,
        &contigs,
        &[(r1, Vec::new()), (r2, Vec::new())],
        &[],
        &[],
    )?;

    let indexed = harvest_bam_loci(
        &bam_path,
        &fasta,
        &specs,
        (TechMode::ShortRead, AssayMode::Auto),
        no_sinks(),
    )?;
    std::fs::remove_file(dir.join("sample.bam.bai"))?;
    let stream = harvest_bam_loci(
        &bam_path,
        &fasta,
        &specs,
        (TechMode::ShortRead, AssayMode::Auto),
        no_sinks(),
    )?;
    for ds in [&indexed, &stream] {
        assert_eq!(ds.locus_reads[0].len(), 2, "locus A");
        assert_eq!(ds.locus_reads[1].len(), 2, "locus B");
    }
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

fn write_paired_fastq_fixture(
    dir: &Path,
    left_flank: &[u8],
    right_flank: &[u8],
) -> Result<(PathBuf, PathBuf), IoError> {
    let mut r1_fq = String::new();
    let mut r2_fq = String::new();
    let allele_25 = [
        &left_flank[2_480..2_500],
        &b"CAG".repeat(25),
        &right_flank[..55],
    ]
    .concat();
    let mate_flank = tralala_core::seq::revcomp_bytes(&right_flank[150..300]);
    for i in 0..12 {
        let _ = writeln!(
            r1_fq,
            "@frag_{i}/1\n{}\n+\n{}",
            String::from_utf8_lossy(&allele_25),
            "I".repeat(allele_25.len())
        );
        let _ = writeln!(
            r2_fq,
            "@frag_{i}/2\n{}\n+\n{}",
            String::from_utf8_lossy(&mate_flank),
            "I".repeat(mate_flank.len())
        );
    }
    let noise = synth_flank(150, 999);
    let _ = writeln!(
        r1_fq,
        "@noise_0/1\n{}\n+\n{}",
        String::from_utf8_lossy(&noise),
        "I".repeat(150)
    );
    let _ = writeln!(
        r2_fq,
        "@noise_0/2\n{}\n+\n{}",
        String::from_utf8_lossy(&noise),
        "I".repeat(150)
    );

    let fq1 = dir.join("r1.fq");
    let fq2 = dir.join("r2.fq");
    std::fs::write(&fq1, r1_fq)?;
    std::fs::write(&fq2, r2_fq)?;
    Ok((fq1, fq2))
}

#[test]
fn fastq_paired_baiting_and_karyotype_index_inference_succeed() -> TestResult {
    let dir = std::env::temp_dir().join(format!("tralala_harv_fq_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);

    let left_flank = synth_flank(2_500, 77);
    let right_flank = synth_flank(2_500, 88);
    let chr4 = [
        left_flank.as_slice(),
        &b"CAG".repeat(15),
        right_flank.as_slice(),
    ]
    .concat();
    let fa_path = write_fasta_with_fai(&dir, "fq_ref.fa", &[("chr4", &chr4)])?;
    let fasta = IndexedFasta::open(&fa_path)?;
    let specs = parse_trgt_catalog("chr4\t2500\t2545\tID=HTT_FQ;MOTIFS=CAG;STRUC=(CAG)n\n")?;

    let (fq1, fq2) = write_paired_fastq_fixture(&dir, &left_flank, &right_flank)?;
    let ds = harvest_fastq_loci(&fq1, Some(&fq2), &fasta, &specs, SHORT_READ)?;
    assert_eq!(ds.locus_reads[0].len(), 24);
    let call = genotype_locus(
        &ds.loci[0],
        &ds.ref_contexts[0],
        &ds.locus_reads[0].to_records(),
        &GenotypeConfig::default(),
        Some(&ds.global_irr_pool),
    );
    assert_eq!(call.alleles[0].repcn, 25);
    assert_eq!(call.alleles[1].repcn, 25);

    verify_sex_inference_and_meth()?;
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

fn verify_sex_inference_and_meth() -> Result<(), IoError> {
    let mut bai = Vec::new();
    bai.extend_from_slice(b"BAI\x01");
    bai.extend_from_slice(&3_i32.to_le_bytes());
    for mapped in [1_000_u64, 500_u64, 500_u64] {
        bai.extend_from_slice(&1_i32.to_le_bytes());
        bai.extend_from_slice(&BAI_PSEUDO_BIN.to_le_bytes());
        bai.extend_from_slice(&2_i32.to_le_bytes());
        bai.extend_from_slice(&0_u64.to_le_bytes());
        bai.extend_from_slice(&100_u64.to_le_bytes());
        bai.extend_from_slice(&mapped.to_le_bytes());
        bai.extend_from_slice(&0_u64.to_le_bytes());
        bai.extend_from_slice(&0_i32.to_le_bytes());
    }
    let idx = BamIndex::from_bai_reader(std::io::Cursor::new(bai))?;
    let mut hdr_buf = Vec::new();
    encode_bam_header(
        &mut hdr_buf,
        "@HD\tVN:1.6\n",
        &[
            BamContig {
                name: "chr1".to_owned(),
                len: 1_000_000,
            },
            BamContig {
                name: "chrX".to_owned(),
                len: 1_000_000,
            },
            BamContig {
                name: "chrY".to_owned(),
                len: 1_000_000,
            },
        ],
    )?;
    let hdr = BamHeader::read_from(&mut std::io::Cursor::new(hdr_buf))?;
    // One autosome is not whole-genome coverage: fall back to XX (#39; XY on WGS counts is
    // covered in `sex_inference_tests`).
    assert_eq!(infer_sex_from_index(&hdr, &idx), Karyotype::Xx);

    let rec = BamRecord {
        mean_cpg_methylation: Some(0.875),
        ..BamRecord::default()
    };
    assert_eq!(bam_record_to_raw(&rec).cpg_meth, Some(0.875));
    Ok(())
}

#[test]
fn unplaced_pure_irr_pairs_reach_pool_without_anchor_and_keep_duplicates() -> TestResult {
    let dir = std::env::temp_dir().join(format!("tralala_harv_unp_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let chr4 = [
        synth_flank(3_000, 11),
        b"CAG".repeat(20),
        synth_flank(3_000, 22),
    ]
    .concat();
    let decoy = synth_flank(2_000, 33);
    let fa_path = write_fasta_with_fai(&dir, "ref.fa", &[("chr4", &chr4), ("chrDecoy", &decoy)])?;
    let fasta = IndexedFasta::open(&fa_path)?;
    let specs = parse_trgt_catalog("chr4\t3000\t3060\tID=HTT;MOTIFS=CAG;STRUC=(CAG)n\n")?;
    let (_, _, unp_1, unp_2) = build_decoy_and_eof_irrs()?;
    let dup_1 = BamRecord {
        qname: b"eof_irr_dup".to_vec(),
        flag: unp_1.flag | 0x400,
        ..unp_1.clone()
    };
    let dup_2 = BamRecord {
        flag: unp_2.flag | 0x400,
        ..dup_1.clone()
    };
    let contigs = two_contigs(chr4.len() as u64, decoy.len() as u64);
    let bam_path = dir.join("sample.bam");
    let unplaced = [unp_1, unp_2, dup_1, dup_2];
    write_two_contig_indexed_bam(&bam_path, &contigs, &[], &[], &unplaced)?;
    // Claim a whole-genome-sized unplaced bin (n_no_coor) so no size shortcut enables the scan.
    let bai_path = dir.join("sample.bam.bai");
    let mut bai = std::fs::read(&bai_path)?;
    let tail = bai.len() - 8;
    bai[tail..].copy_from_slice(&700_000_u64.to_le_bytes());
    std::fs::write(&bai_path, bai)?;

    let ds = harvest_bam_loci(
        &bam_path,
        &fasta,
        &specs,
        (TechMode::ShortRead, AssayMode::Auto),
        no_sinks(),
    )?;
    let cag_canon = canonical_motif(b"CAG");
    // markdup cannot tell in-repeat PCR copies (degenerate coordinates): the 0x400 pair counts.
    assert_eq!(ds.global_irr_pool.counts_by_motif.get(&cag_canon), Some(&2));

    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

#[test]
fn bam_harvest_returns_none_cpg_meth_outside_locus_window() -> TestResult {
    let dir = std::env::temp_dir().join(format!("tralala_harv_meth_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let mut chr4 = vec![b'A'; 6_000];
    chr4[2_010..2_012].copy_from_slice(b"CG");
    chr4[3_000..3_030].copy_from_slice(&b"CAG".repeat(10));
    let fasta = IndexedFasta::open(&write_fasta_with_fai(&dir, "r.fa", &[("chr4", &chr4)])?)?;
    let specs = parse_trgt_catalog("chr4\t3000\t3030\tID=HTT;MOTIFS=CAG;STRUC=(CAG)n\n")?;
    let rec = BamRecord {
        ref_id: 0,
        pos0: 2_000,
        mapq: 60,
        next_ref_id: -1,
        next_pos0: -1,
        qname: b"outside".to_vec(),
        cigar: vec![CigarOp::new(CigarKind::Match, 200)?],
        seq: chr4[2_000..2_200].to_vec(),
        qual: vec![30; 200],
        ..BamRecord::default()
    };
    let aux = b"MMZC+m?,0;\0MLBC\x01\x00\x00\x00\xFF".to_vec();
    let bam = dir.join("m.bam");
    write_two_contig_indexed_bam(
        &bam,
        &two_contigs(chr4.len() as u64, 1_000),
        &[(rec, aux)],
        &[],
        &[],
    )?;
    let mode = (TechMode::HiFi, AssayMode::Auto);
    for drop_bai in [false, true] {
        if drop_bai {
            std::fs::remove_file(dir.join("m.bam.bai"))?;
        }
        let ds = harvest_bam_loci(&bam, &fasta, &specs, mode, no_sinks())?;
        assert_eq!(ds.locus_reads[0].to_records()[0].cpg_meth, None);
    }
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}
