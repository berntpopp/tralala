use super::*;

#[test]
fn nm_tag_sets_the_edit_distance_and_resets_per_record() {
    let mut rec = BamRecord::default();
    decode_aux_block(b"NMC\x03", &mut rec, false).unwrap();
    assert_eq!(rec.nm, Some(3));
    decode_aux_block(b"", &mut rec, false).unwrap();
    assert_eq!(rec.nm, None);
}

#[test]
fn mm_without_ml_is_accepted_for_zero_listed_sites_only() {
    // SAMtags lets ML be omitted when MM lists no sites: '.' mode means every CpG is 0%.
    let mut rec = BamRecord {
        seq: b"ACGTCGCG".to_vec(),
        ..BamRecord::default()
    };
    decode_aux_block(b"MMZC+m.\0", &mut rec, false).unwrap();
    assert_eq!(rec.mean_cpg_methylation, Some(0.0));
    assert_eq!(rec.cpg_methylation_in_query_range(0, 8), Some((0.0, 0.0)));
    // Listed sites still need ML probabilities.
    decode_aux_block(b"MMZC+m.,0\0", &mut rec, false).unwrap();
    assert_eq!(rec.mean_cpg_methylation, None);
}

#[test]
fn next_target_matches_the_per_base_scan_on_both_strands() {
    let seq = b"ACGTNACGTCCGGTTAAC";
    for (is_reverse, target) in [(false, b'C'), (true, b'C'), (true, b'G'), (false, b'N')] {
        let (q_start, q_end) = (0, seq.len());
        let v = ReadView {
            seq,
            is_reverse,
            q_start,
            q_end,
        };
        for from in 0..=seq.len() + 1 {
            let want = (from..seq.len()).find(|&i| target == b'N' || v.base_5to3(i) == target);
            assert_eq!(v.next_target(from, target), want, "{is_reverse} {from}");
        }
    }
}

#[test]
fn filtering_the_whole_read_sites_equals_walking_each_window() {
    // Forward and reverse, explicit and implicit (`.`) calls, two 5mC series and a skipped one.
    let seq = b"ACGTCGCGAACGNCGTTCGCCGA";
    let ml = [200, 10, 128, 77, 255, 3];
    for (rev, mm) in [
        (false, "C+m.,1,0,2;C+h?,0;"),
        (true, "C+m?,0,1;C+m.,2,0;"),
        (true, "G-m.,0,1,1,0,0,0"),
    ] {
        let mut sites = Vec::new();
        let whole = (0, seq.len());
        let ml = &ml[..mm.matches(',').count()];
        walk_cpg_sites((seq, rev), (mm, ml), whole, &mut sites).unwrap();
        assert!(!sites.is_empty(), "{mm}");
        for q0 in 0..=seq.len() {
            for q1 in q0..=seq.len() {
                let want = compute_cpg_methylation_in_range(seq, rev, mm, ml, (q0, q1));
                let got = cpg_stats(&sites, (q0, q1));
                assert_eq!(
                    got.map(|(m, f)| (m.to_bits(), f.to_bits())),
                    want.map(|(m, f)| (m.to_bits(), f.to_bits())),
                    "{rev} {mm} {q0} {q1}"
                );
            }
        }
    }
}

#[test]
fn omitted_mode_defaults_to_dot_and_post_delta_cpgs_count_as_zero() {
    // Fix #2a: omitted mode ('C+m,1,0') defaults to '.' -> 2/3 on "ACGTCGCG"
    let (m1, f1) =
        compute_cpg_methylation_in_range(b"ACGTCGCG", false, "C+m,1,0", &[255, 255], (0, 8))
            .unwrap();
    assert!((m1 - (2.0 / 3.0)).abs() < 1e-5, "got {m1}");
    assert!((f1 - (2.0 / 3.0)).abs() < 1e-5, "got {f1}");

    // Fix #2b: trailing unlisted CpGs after last delta count as 0.0 -> 1/3 on "ACGTCGCG"
    let (m2, f2) =
        compute_cpg_methylation_in_range(b"ACGTCGCG", false, "C+m.,0", &[255], (0, 8)).unwrap();
    assert!((m2 - (1.0 / 3.0)).abs() < 1e-5, "got {m2}");
    assert!((f2 - (1.0 / 3.0)).abs() < 1e-5, "got {f2}");

    // Fix #3: delta walking past seq.len() returns None
    assert!(compute_cpg_methylation_in_range(b"ACGT", false, "C+m.,1", &[255], (0, 4)).is_none());
}

#[test]
fn parses_implicit_dot_multimod_multiseries_and_reverse_strand_5mc() {
    // 1) Explicit '.' mode: "ACGTCGCG" has 3 CpGs at indices 1, 4, 6.
    // Skipping delta=1 CpG (0.0) then calling 255 and 255 -> (0 + 1 + 1) / 3 = 2/3!
    let dot_mean =
        compute_mean_cpg_methylation(b"ACGTCGCG", false, "C+m.,1,0;", &[255, 255]).unwrap();
    assert!((dot_mean - (2.0 / 3.0)).abs() < 1e-5);

    // 2) Preceding 6mA series + interleaved 5mC/5hmC `C+mh?`:
    // A+a? consumes 2 ML bytes [10, 20]; C+mh? consumes 2*2=4 bytes [255, 12, 0, 99] -> m=[255, 0] -> 0.5!
    let multi = compute_mean_cpg_methylation(
        b"AACGCGT",
        false,
        "A+a?,0,0;C+mh?,0,0;",
        &[10, 20, 255, 12, 0, 99],
    )
    .unwrap();
    assert!((multi - 0.5).abs() < 1e-5);
    // Any series walking past seq.len() (2 A deltas on 1-A sequence) returns None:
    assert!(
        compute_mean_cpg_methylation(
            b"ACGCGT",
            false,
            "A+a?,0,0;C+mh?,0,0;",
            &[10, 20, 255, 12, 0, 99],
        )
        .is_none()
    );

    // 3) Reverse-complemented BAM SEQ (`is_reverse = true`):
    // Original sequenced read = "TCGCGA" (two CpGs at C#0 and C#1); BAM SEQ = revcomp("TCGCGA") = "TCGCGA"
    // Let's use asymmetric original read "AACGCGTT" -> BAM SEQ = "AACGCGTT" vs "TTACGCGT" (BAM SEQ = "ACGCGTAA"):
    // Original 5'->3' = revcomp("ACGCGTAA") = "TTACGCGT" (C#0 at idx 3 is CG, C#1 at idx 5 is CG).
    let rev = compute_mean_cpg_methylation(b"ACGCGTAA", true, "C+m?,0,0;", &[255, 255]).unwrap();
    assert!((rev - 1.0).abs() < 1e-6);
}

fn encode_lite_fixture() -> Vec<u8> {
    use crate::bam::{CigarKind, CigarOp, encode_bam_record};
    let base_rec = BamRecord {
        ref_id: 0,
        pos0: 100,
        mapq: 60,
        flag: 0x63,
        next_ref_id: 0,
        next_pos0: 200,
        tlen: 108,
        qname: b"read_lite".to_vec(),
        cigar: vec![
            CigarOp::new(CigarKind::SoftClip, 8).unwrap(),
            CigarOp::new(CigarKind::RefSkip, 8).unwrap(),
        ],
        seq: b"ACGTCGCG".to_vec(),
        qual: vec![30; 8],
        ..BamRecord::default()
    };
    let mut aux = b"NMC\x02dxc\xffHPC\x01SAZchr1,1,+,8M,60,0;\0MMZC+m?,0,0;\0MLBC".to_vec();
    aux.extend_from_slice(&2_u32.to_le_bytes());
    aux.extend_from_slice(&[255, 255]);
    aux.extend_from_slice(b"CGBI");
    aux.extend_from_slice(&2_u32.to_le_bytes());
    for len in [5, 3] {
        aux.extend_from_slice(
            &CigarOp::new(CigarKind::Match, len)
                .unwrap()
                .raw()
                .to_le_bytes(),
        );
    }
    let mut raw = Vec::new();
    encode_bam_record(&mut raw, &base_rec, &aux).unwrap();
    raw
}

#[test]
fn decode_lite_matches_full_except_qual_and_cpg_and_promotes_cg_tag() {
    use crate::bam::CigarKind;
    use crate::bgzf::VirtualOffset;
    let raw = encode_lite_fixture();
    let voff = VirtualOffset::new(12, 34);
    let (mut full, mut lite) = (BamRecord::default(), BamRecord::default());
    full.decode_from_block(&raw[4..], voff).unwrap();
    lite.decode_lite_from_block(&raw[4..], voff).unwrap();
    let hdr = |r: &BamRecord| {
        (
            r.virtual_offset,
            r.ref_id,
            r.pos0,
            r.mapq,
            r.flag,
            r.next_ref_id,
            r.next_pos0,
            r.tlen,
            r.dx,
            r.nm,
        )
    };
    assert_eq!(hdr(&lite), hdr(&full));
    assert_eq!(
        (&lite.qname, &lite.cigar, &lite.seq),
        (&full.qname, &full.cigar, &full.seq)
    );
    assert_eq!(lite.cigar[0].kind(), CigarKind::Match);
    assert_eq!(
        (
            lite.qual.len(),
            lite.cpg_sites.len(),
            lite.mean_cpg_methylation,
            lite.hp,
            lite.has_sa
        ),
        (0, 0, None, None, false)
    );
    assert_eq!(
        (full.mean_cpg_methylation.is_some(), full.hp, full.has_sa),
        (true, Some(1), true)
    );
}

#[test]
fn raw_reference_end0_matches_full_decode_and_defers_cg_placeholder() {
    use super::super::{encode::encode_bam_record, reader::raw_reference_end0};
    use crate::bgzf::VirtualOffset;
    let raw_block = |rec: &BamRecord| {
        let mut out = Vec::new();
        encode_bam_record(&mut out, rec, &[]).unwrap();
        out.split_off(4)
    };
    let op = |k, n| CigarOp::new(k, n).unwrap();
    let mapped = BamRecord {
        pos0: 100,
        qname: b"m".to_vec(),
        seq: b"ACGTACGTAC".to_vec(),
        cigar: vec![
            op(CigarKind::SoftClip, 2),
            op(CigarKind::Match, 5),
            op(CigarKind::Del, 7),
            op(CigarKind::Ins, 1),
            op(CigarKind::SeqMatch, 2),
        ],
        ..BamRecord::default()
    };
    let unmapped = BamRecord {
        pos0: 100,
        flag: 0x4,
        qname: b"u".to_vec(),
        seq: b"ACGT".to_vec(),
        ..BamRecord::default()
    };
    for rec in [&mapped, &unmapped] {
        let raw = raw_block(rec);
        let mut dec = BamRecord::default();
        dec.decode_from_block(&raw, VirtualOffset::new(0, 0))
            .unwrap();
        assert_eq!(raw_reference_end0(&raw, 100), Some(dec.reference_end0()));
    }
    let long = BamRecord {
        pos0: 100,
        qname: b"l".to_vec(),
        seq: vec![b'A'; 70_000],
        cigar: (0..70_000).map(|_| op(CigarKind::Match, 1)).collect(),
        ..BamRecord::default()
    };
    assert_eq!(raw_reference_end0(&raw_block(&long), 100), None);
    assert_eq!(raw_reference_end0(&[0_u8; 8], 100), None);
}

#[test]
fn an_unmapped_read_may_carry_any_cigar_and_a_mapped_one_may_not() {
    // As htslib: samtools 1.19 views and indexes an unmapped read of 50 bp with `100M`, and stops
    // at a mapped one ("CIGAR and query sequence lengths differ").
    let read = |flag, len| BamRecord {
        flag,
        cigar: vec![CigarOp::new(CigarKind::Match, len).unwrap()],
        seq: vec![b'A'; 50],
        pos0: 110,
        ..BamRecord::default()
    };
    let mut bad = read(0x4, 100);
    decode_aux_block(b"", &mut bad, false).unwrap();
    assert_eq!((bad.cigar.len(), bad.reference_end0()), (0, 111));
    // One that fits the read stays as it is in the file.
    let mut fits = read(0x4, 50);
    decode_aux_block(b"", &mut fits, false).unwrap();
    assert_eq!(fits.cigar.len(), 1);
    let err = decode_aux_block(b"", &mut read(0, 100), true).unwrap_err();
    assert!(
        err.to_string()
            .contains("CIGAR query length 100 != l_seq 50")
    );
}

fn mutate_aux_bytes(rng: &mut tralala_core::rng::RngStream, base: &[u8]) -> Vec<u8> {
    let mut out = base.to_vec();
    let ops = 1 + usize::try_from(rng.below(4)).unwrap();
    for _ in 0..ops {
        match rng.below(5) {
            0 if !out.is_empty() => {
                let i = usize::try_from(rng.below(out.len() as u64)).unwrap();
                out[i] ^= 1 << u8::try_from(rng.below(8)).unwrap();
            }
            1 if !out.is_empty() => {
                let i = usize::try_from(rng.below(out.len() as u64)).unwrap();
                out[i] = u8::try_from(rng.below(256)).unwrap();
            }
            2 if out.len() > 1 => {
                let n = usize::try_from(rng.below(out.len() as u64)).unwrap();
                out.truncate(n);
            }
            3 if out.len() < 128 => {
                out.extend_from_slice(b"CGBI\xff\xff\xff\xff");
            }
            _ if out.len() < 128 => {
                out.push(u8::try_from(rng.below(256)).unwrap());
            }
            _ => {}
        }
    }
    out
}

#[test]
fn deterministic_rngstream_aux_block_fuzz_preserves_invariants_and_never_panics() {
    use tralala_core::rng::RngStream;
    let mut rng = RngStream::new(0x4155_5801, "W0_2_BAM_AUX_FUZZ");
    let mut seed_full = b"NMC\x02dxc\xffHPC\x01rqf\x00\x00\x40\x3fSAZchr1,1,+,8M,60,0;\0".to_vec();
    seed_full.extend_from_slice(b"MMZC+m.,0,1;\0MLBC");
    seed_full.extend_from_slice(&2_u32.to_le_bytes());
    seed_full.extend_from_slice(&[200, 50]);
    let seed_b_overflow = b"CGBI\xff\xff\xff\xff\x00\x00\x00\x00".to_vec();
    let seeds: [&[u8]; 3] = [&seed_full, &seed_b_overflow, b"MNc\x08MMZC+m.\0"];

    for iter in 0..1_200_usize {
        let aux = if iter % 3 == 0 {
            let n = usize::try_from(rng.below(64)).unwrap();
            (0..n)
                .map(|_| u8::try_from(rng.below(256)).unwrap())
                .collect()
        } else {
            mutate_aux_bytes(&mut rng, seeds[iter % seeds.len()])
        };
        let lite = iter % 2 == 1;
        let mut rec = BamRecord {
            flag: if iter % 5 == 0 { 0x10 } else { 0 },
            seq: b"ACGTCGCG".to_vec(),
            ..BamRecord::default()
        };
        if decode_aux_block(&aux, &mut rec, lite).is_ok() {
            if let Some(m) = rec.mean_cpg_methylation {
                assert!(m.is_finite() && (0.0..=1.0).contains(&m), "bad mean {m}");
            }
            if let Some(rq) = rec.rq {
                assert!(rq.is_finite(), "non-finite rq {rq}");
            }
            if lite {
                assert_eq!(
                    (
                        rec.hp,
                        rec.rq,
                        rec.has_sa,
                        rec.mean_cpg_methylation,
                        rec.cpg_sites.len()
                    ),
                    (None, None, false, None, 0)
                );
            }
        }
    }
}

#[test]
fn deterministic_rngstream_cpg_walk_fuzz_matches_windowed_invariants() {
    use std::fmt::Write as _;
    use tralala_core::rng::RngStream;
    let mut rng = RngStream::new(0x4155_5802, "W0_2_BAM_CPG_FUZZ");
    let alphabet = *b"ACGTN";
    let headers = ["C+m.", "C+m?", "G-m.", "C+27551?", "C+mh.", "A+a?;C+m."];
    let mut sites = Vec::new();

    for iter in 0..800_usize {
        let len = 1 + usize::try_from(rng.below(32)).unwrap();
        let seq: Vec<u8> = (0..len)
            .map(|_| alphabet[usize::try_from(rng.below(5)).unwrap()])
            .collect();
        let rev = iter % 2 == 1;
        let mut mm = String::from(headers[iter % headers.len()]);
        let n_deltas = usize::try_from(rng.below(6)).unwrap();
        for _ in 0..n_deltas {
            let d = rng.below(5);
            let _ = write!(mm, ",{d}");
        }
        let ml_len = usize::try_from(rng.below(12)).unwrap();
        let ml: Vec<u8> = (0..ml_len)
            .map(|_| u8::try_from(rng.below(256)).unwrap())
            .collect();
        if walk_cpg_sites((&seq, rev), (&mm, &ml), (0, len), &mut sites).is_some() {
            for &(q, _) in &sites {
                assert!((q as usize) < len, "site {q} >= {len}");
            }
            let a = usize::try_from(rng.below((len + 1) as u64)).unwrap();
            let b = usize::try_from(rng.below((len + 1) as u64)).unwrap();
            let (q0, q1) = (a.min(b), a.max(b));
            let got = cpg_stats(&sites, (q0, q1));
            let want = compute_cpg_methylation_in_range(&seq, rev, &mm, &ml, (q0, q1));
            assert_eq!(
                got.map(|(m, f)| (m.to_bits(), f.to_bits())),
                want.map(|(m, f)| (m.to_bits(), f.to_bits()))
            );
        }
    }
}

#[test]
fn the_phase_set_of_a_haplotag_is_read() {
    let mut raw = Vec::new();
    let rec = BamRecord {
        qname: b"r".to_vec(),
        seq: b"ACGT".to_vec(),
        qual: vec![30; 4],
        ..BamRecord::default()
    };
    crate::bam::encode_bam_record(&mut raw, &rec, b"HPC\x01PSi\x39\x30\x00\x00").unwrap();
    let mut got = BamRecord::default();
    let voff = crate::bgzf::VirtualOffset::new(0, 0);
    got.decode_from_block(&raw[4..], voff).unwrap();
    assert_eq!(
        (got.hp, got.ps.map(NonZeroU32::get)),
        (Some(1), Some(12_345))
    );
}
