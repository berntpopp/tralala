//! Wave 2 harvester regression & accuracy tests (`Audit #1, #2, #4, #5, #7, #8-#10` & multi-unit `VNTR`).

use std::fmt::Write as _;
use std::path::{Path, PathBuf};

use tralala_core::catalog::{Karyotype, load_pack_json, parse_trgt_catalog};
use tralala_core::genotype::{AssayMode, TechMode};
use tralala_core::rng::RngStream;
use tralala_io::IoError;
use tralala_io::bai::{BAI_DEPTH, BAI_MIN_SHIFT, BAI_PSEUDO_BIN, BamIndex, reg2bin};
use tralala_io::bam::{
    BamContig, BamHeader, BamRecord, CigarKind, CigarOp, encode_bam_header, encode_bam_record,
};
use tralala_io::bgzf::{BGZF_EOF_BLOCK, VirtualOffset, write_bgzf_block};
use tralala_io::fasta::IndexedFasta;
use tralala_io::harvest::SinkTract;
use tralala_io::harvest::{
    best_catalog_motif_purity, compile_catalog_motif_table, harvest_bam_loci, harvest_fastq_loci,
    infer_sex_from_index_with_status,
};

type TestResult = Result<(), Box<dyn std::error::Error>>;

/// No reference sinks, no mate-rescue window cap.
fn no_sinks() -> (&'static [SinkTract], usize, u64, u64, SinkGateParams, usize) {
    let anchor_bp = tralala_core::genotype::ShortModelParams::default().min_anchor_bp;
    (
        &[],
        usize::MAX,
        u64::MAX,
        1 << 20,
        SinkGateParams::DEFAULT,
        anchor_bp,
    )
}
use tralala_core::genotype::sink_gate::{PureIrrParams, SinkGateParams};
type RecPairVec = Vec<(BamRecord, Vec<u8>)>;

/// Short-read `FASTQ` harvest with the default pure-`IRR` tests.
const SHORT_READ: (TechMode, PureIrrParams) = (TechMode::ShortRead, PureIrrParams::DEFAULT);

fn synth_flank(len: usize, seed: u64) -> Vec<u8> {
    let mut rng = RngStream::new(seed, "WAVE2_FLANK");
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
        let off = fa.len() as u64;
        fa.extend_from_slice(seq);
        fa.push(b'\n');
        let n = seq.len() as u64;
        let _ = writeln!(fai, "{cname}\t{n}\t{off}\t{}\t{}", n.max(1), n.max(1) + 1);
    }
    let mut fai_os = fa_path.as_os_str().to_os_string();
    fai_os.push(".fai");
    std::fs::write(&fa_path, fa)?;
    std::fs::write(PathBuf::from(fai_os), fai)?;
    Ok(fa_path)
}

fn append_bai_ref(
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

fn write_indexed_bam_with_rg(
    bam_path: &Path,
    rg_extra: &str,
    contigs: &[BamContig],
    per_ref: &[RecPairVec],
    unplaced: &[BamRecord],
) -> Result<(), IoError> {
    let mut sam_hdr = format!("@HD\tVN:1.6\tSO:coordinate\n@RG\tID:rg1\tSM:W2_SAMPLE{rg_extra}\n");
    for c in contigs {
        let _ = writeln!(sam_hdr, "@SQ\tSN:{}\tLN:{}", c.name, c.len);
    }
    let mut hdr_bytes = Vec::new();
    encode_bam_header(&mut hdr_bytes, &sam_hdr, contigs)?;

    let mut raw = Vec::new();
    let mut cur_off = write_bgzf_block(&mut raw, &hdr_bytes)? as u64;
    let mut bounds = Vec::with_capacity(contigs.len());
    for recs in per_ref {
        let mut blk = Vec::new();
        for (r, aux) in recs {
            encode_bam_record(&mut blk, r, aux)?;
        }
        let c_len = if blk.is_empty() {
            0
        } else {
            write_bgzf_block(&mut raw, &blk)? as u64
        };
        bounds.push((cur_off, cur_off + c_len));
        cur_off += c_len;
    }
    if !unplaced.is_empty() {
        let mut u_blk = Vec::new();
        for r in unplaced {
            encode_bam_record(&mut u_blk, r, &[])?;
        }
        let _ = write_bgzf_block(&mut raw, &u_blk)?;
    }
    raw.extend_from_slice(&BGZF_EOF_BLOCK);
    std::fs::write(bam_path, &raw)?;

    let mut bai = Vec::new();
    bai.extend_from_slice(b"BAI\x01");
    bai.extend_from_slice(&i32::try_from(contigs.len()).unwrap_or(0).to_le_bytes());
    for (recs, &(b0, b1)) in per_ref.iter().zip(&bounds) {
        append_bai_ref(
            &mut bai,
            recs,
            VirtualOffset::new(b0, 0),
            VirtualOffset::new(b1, 0),
        );
    }
    bai.extend_from_slice(&(unplaced.len() as u64).to_le_bytes());
    let mut bai_os = bam_path.as_os_str().to_os_string();
    bai_os.push(".bai");
    std::fs::write(PathBuf::from(bai_os), &bai)?;
    Ok(())
}

fn build_plain_boundary_mate_pairs(
    chr4: &[u8],
    chr_other: &[u8],
) -> Result<(RecPairVec, RecPairVec), IoError> {
    let mut ref0 = Vec::new();
    let mut ref1 = Vec::new();
    for i in 0..10_i32 {
        let qname = format!("plain_boundary_{i}").into_bytes();
        let pos0 = 2_600 + i * 20;
        let mp = 1_000 + i * 30;
        let p_u = usize::try_from(pos0).unwrap_or(0);
        let mp_u = usize::try_from(mp).unwrap_or(0);
        ref0.push((
            BamRecord {
                ref_id: 0,
                pos0,
                mapq: 60,
                flag: 0x1 | 0x20 | 0x40,
                next_ref_id: 1,
                next_pos0: mp,
                qname: qname.clone(),
                cigar: vec![CigarOp::new(CigarKind::Match, 150)?],
                seq: chr4[p_u..p_u + 150].to_vec(),
                qual: vec![37; 150],
                ..BamRecord::default()
            },
            Vec::new(),
        ));
        ref1.push((
            BamRecord {
                ref_id: 1,
                pos0: mp,
                mapq: 60,
                flag: 0x1 | 0x10 | 0x80,
                next_ref_id: 0,
                next_pos0: pos0,
                qname,
                cigar: vec![CigarOp::new(CigarKind::Match, 150)?],
                seq: chr_other[mp_u..mp_u + 150].to_vec(),
                qual: vec![37; 150],
                ..BamRecord::default()
            },
            Vec::new(),
        ));
    }
    Ok((ref0, ref1))
}

#[test]
fn capture_efficiency_ignores_rescued_plain_flank_mates() -> TestResult {
    let dir = std::env::temp_dir().join(format!("tralala_w2_eta_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);

    let f_l = synth_flank(3_000, 101);
    let f_r = synth_flank(3_000, 202);
    let chr4 = [f_l.as_slice(), &b"CAG".repeat(16), f_r.as_slice()].concat();
    let chr_other = synth_flank(4_000, 303);
    let fa_path =
        write_fasta_with_fai(&dir, "eta.fa", &[("chr4", &chr4), ("chrOther", &chr_other)])?;
    let fasta = IndexedFasta::open(&fa_path)?;
    let specs = parse_trgt_catalog("chr4\t3000\t3048\tID=HTT;MOTIFS=CAG;STRUC=(CAG)n\n")?;

    let (ref0, ref1) = build_plain_boundary_mate_pairs(&chr4, &chr_other)?;
    let contigs = vec![
        BamContig {
            name: "chr4".to_owned(),
            len: chr4.len() as u64,
        },
        BamContig {
            name: "chrOther".to_owned(),
            len: chr_other.len() as u64,
        },
    ];
    let bam_path = dir.join("plain_mates.bam");
    write_indexed_bam_with_rg(&bam_path, "\tPL:ILLUMINA", &contigs, &[ref0, ref1], &[])?;

    let ds = harvest_bam_loci(
        &bam_path,
        &fasta,
        &specs,
        (TechMode::Auto, AssayMode::Auto),
        no_sinks(),
    )?;
    assert_eq!(ds.platform_hint, Some(TechMode::ShortRead));
    assert_eq!(ds.locus_reads[0].len(), 20);
    assert!((ds.global_irr_pool.capture_efficiency - 1.0).abs() < 1e-12);

    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

#[test]
fn sparse_panel_sex_inference_falls_back_to_xx_with_flag() -> TestResult {
    let mut bai = Vec::new();
    bai.extend_from_slice(b"BAI\x01");
    bai.extend_from_slice(&3_i32.to_le_bytes());
    for mapped in [2_000_u64, 2_000_u64, 0_u64] {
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
                len: 248_956_422,
            },
            BamContig {
                name: "chrX".to_owned(),
                len: 156_040_895,
            },
            BamContig {
                name: "chrY".to_owned(),
                len: 57_227_415,
            },
        ],
    )?;
    let hdr = BamHeader::read_from(&mut std::io::Cursor::new(hdr_buf))?;
    assert_eq!(
        infer_sex_from_index_with_status(&hdr, &idx),
        (Karyotype::Xx, true)
    );
    Ok(())
}

fn multi_unit_eif4a3_pack_json() -> &'static str {
    r#"{
      "schema": "tralala-locus-pack/1",
      "id": "RCPS_EIF4A3",
      "chrom_class": "autosome",
      "identity": { "strand": "+" },
      "unit_orientation": "reference",
      "builds": {
        "hg38": { "chrom": "chr17", "start0": 2000, "end": 2038 }
      },
      "units": {
        "U18": "CCTCGCTGCCGCAGCCGC",
        "U20": "CCTCGCTGCCGCCGCAGCCG"
      },
      "segments": [
        {
          "id": "vntr",
          "kind": "repeat",
          "chain": {
            "start": { "U18": 0.5, "U20": 0.5 },
            "transitions": {
              "U18": { "U18": 0.5, "U20": 0.5 },
              "U20": { "U18": 0.5, "U20": 0.5 }
            }
          },
          "length": { "kind": "uniform", "min": 3, "max": 12 }
        }
      ]
    }"#
}

fn build_vntr_unplaced_records(mixed_r1: &[u8], mixed_r2: &[u8]) -> Vec<BamRecord> {
    vec![
        BamRecord {
            ref_id: -1,
            pos0: -1,
            flag: 0x1 | 0x4 | 0x8 | 0x40,
            next_ref_id: -1,
            next_pos0: -1,
            qname: b"vntr_irr_1".to_vec(),
            seq: mixed_r1.to_vec(),
            qual: vec![36; mixed_r1.len()],
            ..BamRecord::default()
        },
        BamRecord {
            ref_id: -1,
            pos0: -1,
            flag: 0x1 | 0x4 | 0x8 | 0x80,
            next_ref_id: -1,
            next_pos0: -1,
            qname: b"vntr_irr_1".to_vec(),
            seq: mixed_r2.to_vec(),
            qual: vec![36; mixed_r2.len()],
            ..BamRecord::default()
        },
        BamRecord {
            ref_id: -1,
            pos0: -1,
            flag: 0x1 | 0x4 | 0x8 | 0x200 | 0x40,
            next_ref_id: -1,
            next_pos0: -1,
            qname: b"qc_fail_noise".to_vec(),
            seq: synth_flank(150, 555),
            qual: vec![20; 150],
            ..BamRecord::default()
        },
    ]
}

#[test]
fn multi_unit_vntr_dimers_harvest_paired_irrs_in_bam_and_fastq() -> TestResult {
    let dir = std::env::temp_dir().join(format!("tralala_w2_vntr_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);

    let u18 = b"CCTCGCTGCCGCAGCCGC";
    let u20 = b"CCTCGCTGCCGCCGCAGCCG";
    let fl_l = synth_flank(2_000, 11);
    let fl_r = synth_flank(2_000, 22);
    let chr17 = [
        fl_l.as_slice(),
        u18.as_slice(),
        u20.as_slice(),
        fl_r.as_slice(),
    ]
    .concat();
    let fa_path = write_fasta_with_fai(&dir, "vntr.fa", &[("chr17", &chr17)])?;
    let fasta = IndexedFasta::open(&fa_path)?;
    let specs = vec![load_pack_json(multi_unit_eif4a3_pack_json(), "hg38")?];

    let dimer = [u18.as_slice(), u20.as_slice()].concat();
    let mixed_r1 = dimer.repeat(4);
    let mixed_r2 = tralala_core::seq::revcomp_bytes(&mixed_r1);
    let table = compile_catalog_motif_table(&specs);
    let (matched_cm, pur) = best_catalog_motif_purity(&mixed_r1, &table).unwrap();
    assert!(pur >= 0.95);
    let matched_cm = matched_cm.to_vec();

    let unplaced = build_vntr_unplaced_records(&mixed_r1, &mixed_r2);
    let contigs = vec![BamContig {
        name: "chr17".to_owned(),
        len: chr17.len() as u64,
    }];
    let bam_path = dir.join("vntr.bam");
    write_indexed_bam_with_rg(&bam_path, "", &contigs, &[Vec::new()], &unplaced)?;

    let mode = (TechMode::ShortRead, AssayMode::Auto);
    let ds_bam = harvest_bam_loci(&bam_path, &fasta, &specs, mode, no_sinks())?;
    assert_eq!(
        ds_bam.global_irr_pool.counts_by_motif.get(&matched_cm),
        Some(&1)
    );

    let (fq1, fq2) = (dir.join("v1.fq"), dir.join("v2.fq"));
    let write_fq = |p: &Path, name: &str, s: &[u8]| {
        std::fs::write(
            p,
            format!(
                "@{name}\n{}\n+\n{}\n",
                String::from_utf8_lossy(s),
                "I".repeat(s.len())
            ),
        )
    };
    write_fq(&fq1, "pair1/1", &mixed_r1)?;
    write_fq(&fq2, "pair1/2", &mixed_r2)?;
    let ds_fq = harvest_fastq_loci(&fq1, Some(&fq2), &fasta, &specs, SHORT_READ)?;
    assert_eq!(
        ds_fq.global_irr_pool.counts_by_motif.get(&matched_cm),
        Some(&1)
    );

    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

fn build_duplex_and_windowed_meth_records() -> Result<(Vec<u8>, RecPairVec), IoError> {
    let mut chr_x = vec![b'A'; 12_000];
    chr_x[3_100..3_102].copy_from_slice(b"CG");
    chr_x[3_200..3_202].copy_from_slice(b"CG");
    chr_x[5_010..5_012].copy_from_slice(b"CG");
    chr_x[5_020..5_022].copy_from_slice(b"CG");

    let read_seq = chr_x[3_000..6_000].to_vec();
    let mut aux_dup = Vec::new();
    aux_dup.extend_from_slice(b"dxi\x01\x00\x00\x00");
    aux_dup.extend_from_slice(b"MMZC+m?,0,0,0,0;\0MLBC\x04\x00\x00\x00\xFF\xFF\x00\x00");

    let mut aux_parent = Vec::new();
    aux_parent.extend_from_slice(&b"dxi"[..]);
    aux_parent.extend_from_slice(&(-1_i32).to_le_bytes());

    let duplex_rec = BamRecord {
        ref_id: 0,
        pos0: 3_000,
        mapq: 60,
        next_ref_id: -1,
        next_pos0: -1,
        qname: b"ont_duplex_consensus".to_vec(),
        cigar: vec![CigarOp::new(CigarKind::Match, 3_000)?],
        seq: read_seq,
        qual: vec![30; 3_000],
        ..BamRecord::default()
    };
    let simplex_parent = BamRecord {
        qname: b"ont_simplex_parent".to_vec(),
        ..duplex_rec.clone()
    };
    Ok((
        chr_x,
        vec![(duplex_rec, aux_dup), (simplex_parent, aux_parent)],
    ))
}

#[test]
fn skips_duplex_parents_and_projects_locus_windowed_cpg_methylation() -> TestResult {
    let dir = std::env::temp_dir().join(format!("tralala_w2_ont_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);

    let (chr_x, recs) = build_duplex_and_windowed_meth_records()?;
    let fa_path = write_fasta_with_fai(&dir, "ont.fa", &[("chrX", &chr_x)])?;
    let fasta = IndexedFasta::open(&fa_path)?;
    let specs = parse_trgt_catalog(
        "chrX\t5000\t5030\tID=FMR1_LIKE;MOTIFS=CGG;STRUC=(CGG)n\n\
         chrX\t10500\t10530\tID=FAR_LOCUS;MOTIFS=CAG;STRUC=(CAG)n\n",
    )?;
    let contigs = vec![BamContig {
        name: "chrX".to_owned(),
        len: chr_x.len() as u64,
    }];
    let bam_path = dir.join("ont.bam");
    write_indexed_bam_with_rg(&bam_path, "\tPL:ONT", &contigs, &[recs], &[])?;

    let ds = harvest_bam_loci(
        &bam_path,
        &fasta,
        &specs,
        (TechMode::Auto, AssayMode::Auto),
        no_sinks(),
    )?;
    assert_eq!(ds.platform_hint, Some(TechMode::Ont));
    assert!(
        ds.infer_sex(&tralala_core::catalog::SexInferenceParams::default())
            .1
    );
    assert_eq!(ds.locus_reads[0].len(), 1);
    assert_eq!(
        ds.locus_reads[0].to_records()[0].qname,
        b"ont_duplex_consensus"
    );
    assert!(ds.locus_reads[0].to_records()[0].cpg_meth.unwrap() < 0.01);
    assert_eq!(ds.locus_reads[1].len(), 0);

    std::fs::remove_file(dir.join("ont.bam.bai"))?;
    let ds_stream = harvest_bam_loci(
        &bam_path,
        &fasta,
        &specs,
        (TechMode::Auto, AssayMode::Auto),
        no_sinks(),
    )?;
    assert_eq!(ds_stream.platform_hint, Some(TechMode::Ont));
    assert_eq!(ds_stream.locus_reads[0].len(), 1);
    assert!(ds_stream.locus_reads[0].to_records()[0].cpg_meth.unwrap() < 0.01);

    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

#[test]
fn inverted_21mer_fastq_index_scales_across_hundreds_of_loci() -> TestResult {
    let dir = std::env::temp_dir().join(format!("tralala_w2_fq200_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);

    let mut chr1 = Vec::with_capacity(420_000);
    let mut cat = String::new();
    for i in 0..200_u64 {
        chr1.extend_from_slice(&synth_flank(2_000, 1_000 + i));
        let start0 = chr1.len() as u64;
        chr1.extend_from_slice(&b"CAG".repeat(10));
        let end = chr1.len() as u64;
        let _ = writeln!(
            cat,
            "chr1\t{start0}\t{end}\tID=LOC_{i};MOTIFS=CAG;STRUC=(CAG)n"
        );
    }
    chr1.extend_from_slice(&synth_flank(2_000, 9_999));

    let fa_path = write_fasta_with_fai(&dir, "many.fa", &[("chr1", &chr1)])?;
    let fasta = IndexedFasta::open(&fa_path)?;
    let specs = parse_trgt_catalog(&cat)?;
    assert_eq!(specs.len(), 200);

    let mut fq = String::new();
    for &target in &[0_usize, 99, 199] {
        let s = usize::try_from(specs[target].start0).unwrap();
        let read_seq = &chr1[s - 60..s - 10];
        let _ = writeln!(
            fq,
            "@hit_{target}\n{}\n+\n{}",
            String::from_utf8_lossy(read_seq),
            "I".repeat(read_seq.len())
        );
    }
    for n in 0..500_u64 {
        let noise = synth_flank(150, 50_000 + n);
        let _ = writeln!(
            fq,
            "@noise_{n}\n{}\n+\n{}",
            String::from_utf8_lossy(&noise),
            "I".repeat(150)
        );
    }
    let fq_path = dir.join("many.fq");
    std::fs::write(&fq_path, fq)?;

    let ds = harvest_fastq_loci(&fq_path, None, &fasta, &specs, SHORT_READ)?;
    assert_eq!(ds.locus_reads[0].len(), 1);
    assert_eq!(ds.locus_reads[99].len(), 1);
    assert_eq!(ds.locus_reads[199].len(), 1);
    assert_eq!(ds.locus_reads[50].len(), 0);

    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}

#[test]
fn muc1_60bp_polymorphic_units_switch_mid_read_with_high_12mer_coverage() -> TestResult {
    let muc1_json = r#"{
      "schema": "tralala-locus-pack/1",
      "id": "ADTKD_MUC1",
      "chrom_class": "autosome",
      "identity": { "strand": "+" },
      "unit_orientation": "reference",
      "builds": { "hg38": { "chrom": "chr1", "start0": 1000, "end": 1120 } },
      "units": {
        "UX": "GCCCCGGCTCCACCGCCCCCCCCAGCCCACGGTGTCACCTCGGCCCCGGACACCAGGCCG",
        "UA": "GCCCCGGCTCCACCGCCCCCCAGCCCACGGTGTCACCTCGGCCCCGGACACCAGGCCGGC"
      },
      "segments": [
        {
          "id": "vntr60",
          "kind": "repeat",
          "chain": {
            "start": { "UX": 0.5, "UA": 0.5 },
            "transitions": {
              "UX": { "UX": 0.5, "UA": 0.5 },
              "UA": { "UX": 0.5, "UA": 0.5 }
            }
          },
          "length": { "kind": "uniform", "min": 20, "max": 100 }
        }
      ]
    }"#;
    let spec = load_pack_json(muc1_json, "hg38")?;
    let table = compile_catalog_motif_table(&[spec]);
    let ux = b"GCCCCGGCTCCACCGCCCCCCCCAGCCCACGGTGTCACCTCGGCCCCGGACACCAGGCCG";
    let ua = b"GCCCCGGCTCCACCGCCCCCCAGCCCACGGTGTCACCTCGGCCCCGGACACCAGGCCGGC";
    let switched_read = [ux.as_slice(), ua.as_slice(), &ux[..30]].concat();
    let (_, pur) = best_catalog_motif_purity(&switched_read, &table).unwrap();
    assert!((pur - 1.0).abs() < 1e-12);
    Ok(())
}
