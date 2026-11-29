use super::*;

#[test]
fn nm_tag_sets_the_edit_distance_and_resets_per_record() {
    let mut rec = BamRecord::default();
    decode_aux_block(b"NMC\x03", &mut rec).unwrap();
    assert_eq!(rec.nm, Some(3));
    decode_aux_block(b"", &mut rec).unwrap();
    assert_eq!(rec.nm, None);
}

#[test]
fn mm_without_ml_is_accepted_for_zero_listed_sites_only() {
    // SAMtags lets ML be omitted when MM lists no sites: '.' mode means every CpG is 0%.
    let mut rec = BamRecord {
        seq: b"ACGTCGCG".to_vec(),
        ..BamRecord::default()
    };
    decode_aux_block(b"MMZC+m.\0", &mut rec).unwrap();
    assert_eq!(rec.mean_cpg_methylation, Some(0.0));
    assert_eq!(rec.cpg_methylation_in_query_range(0, 8), Some((0.0, 0.0)));
    // Listed sites still need ML probabilities.
    decode_aux_block(b"MMZC+m.,0\0", &mut rec).unwrap();
    assert_eq!(rec.mean_cpg_methylation, None);
}

#[test]
fn next_target_matches_the_per_base_scan_on_both_strands() {
    let seq = b"ACGTNacgtCCGGTTAAC";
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
fn platform_hints_detect_ont_hifi_pacbio_and_short_read_headers() {
    assert_eq!(
        parse_platform_hint("@RG\tID:1\tPL:ONT\tSM:S1\n"),
        Some("ont")
    );
    assert_eq!(
        parse_platform_hint("@PG\tID:d\tPN:dorado\tCL:dorado basecaller\n"),
        Some("ont")
    );
    assert_eq!(
        parse_platform_hint("@RG\tID:1\tPL:PACBIO\tDS:READTYPE=CCS\n"),
        Some("hifi")
    );
    assert_eq!(
        parse_platform_hint("@RG\tID:1\tPL:PACBIO\n@PG\tID:p\tPN:pbmm2\n"),
        Some("hifi")
    );
    assert_eq!(
        parse_platform_hint("@RG\tID:1\tPL:PACBIO\n@PG\tID:m\tPN:minimap2\n"),
        Some("pacbio")
    );
    assert_eq!(parse_platform_hint("@RG\tID:1\tPL:ILLUMINA\n"), Some("sr"));
    assert_eq!(parse_platform_hint("@RG\tID:1\tPL:ELEMENT\n"), Some("sr"));
    assert_eq!(parse_platform_hint("@HD\tVN:1.6\n"), None);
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
