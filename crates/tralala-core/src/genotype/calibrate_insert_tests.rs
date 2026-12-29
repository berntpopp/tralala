//! Insert histogram weighting: fixed insert window and locus exclusion (ws-7i).

use super::SampleProfile;
use crate::catalog::parse_trgt_catalog;
use crate::genotype::types::{GenotypeConfig, LocusRefContext, RawReadRecord};

/// Equal numbers of 300 and 900 bp fragments start every 5 bp over a 5 kb region holding the
/// locus, plus one stray read mapped 1 Mb away on the same contig. Flank pairs exclude the locus,
/// which a 900 bp fragment overlaps three times as often, and the stray read stretched the
/// covered span to 1 Mb: the weights went flat (`pmf(900)/pmf(300)` 0.72) and the thin upper
/// insert tail pulled sizes from spanning pairs one unit low (deepedge FRAXE/C9/DM1, ws-7i).
/// The 40 kb reference window must not be used either (issue #21.1).
#[test]
fn insert_pmf_reweights_locus_exclusion_and_ignores_stray_reads() {
    let Ok(mut loci) = parse_trgt_catalog("chr1\t27000\t27030\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n")
    else {
        return;
    };
    let locus = loci.remove(0);
    let window: Vec<u8> = (0..40_000_usize)
        .map(|i| b"ACGT"[(i * 7 + (i >> 2)) % 4])
        .collect();
    let Ok(ref_ctx) = LocusRefContext::from_window(&locus, 0, &window) else {
        return;
    };
    let mk = |name: String, pos: usize, (flag, tlen): (u16, i32)| RawReadRecord {
        qname: name.into_bytes(),
        seq: window[pos % 39_000..pos % 39_000 + 100].to_vec(),
        qual: vec![35; 100],
        pos0: i64::try_from(pos).unwrap_or(0),
        end0: i64::try_from(pos + 100).unwrap_or(0),
        mapq: 60,
        flag,
        tlen,
        cigar_ops: vec![100 << 4],
        ..RawReadRecord::default()
    };
    let mut reads = Vec::new();
    for x in [300_usize, 900] {
        let t = i32::try_from(x).unwrap_or(0);
        for p in (25_000..30_000 - x).step_by(5) {
            reads.push(mk(format!("{x}_{p}"), p, (0x1 | 0x2 | 0x20 | 0x40, t)));
            let mate = (0x1 | 0x2 | 0x10 | 0x80, -t);
            reads.push(mk(format!("{x}_{p}"), p + x - 100, mate));
        }
    }
    reads.push(mk("stray".to_owned(), 1_025_000, (0x1 | 0x8, 0)));
    let prof = SampleProfile::calibrate(&reads, &locus, &ref_ctx, 2, &GenotypeConfig::default());
    let ratio = prof.insert_prob(900) / prof.insert_prob(300);
    assert!(
        (0.95..=1.05).contains(&ratio),
        "pmf(900)/pmf(300) = {ratio}"
    );
}

/// Review short#8: a secondary, supplementary or QC-fail record repeats a template already
/// counted, or a failed one: 60 of them at 900 bp beside 200 pairs of 300 bp moved the insert mean.
#[test]
fn other_records_of_a_template_are_no_inserts() -> Result<(), Box<dyn std::error::Error>> {
    let locus = parse_trgt_catalog("chr1\t27000\t27030\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n")?.remove(0);
    let window: Vec<u8> = (0..40_000_usize)
        .map(|i| b"ACGT"[(i * 7 + (i >> 2)) % 4])
        .collect();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    let left_mate = |k: i64, tlen: i32, other: u16| RawReadRecord {
        seq: vec![b'A'; 100],
        pos0: 25_500 + 5 * k,
        end0: 25_600 + 5 * k,
        flag: 0x1 | 0x2 | 0x20 | 0x40 | other,
        tlen,
        ..RawReadRecord::default()
    };
    let mut reads: Vec<RawReadRecord> = (0..200).map(|k| left_mate(k, 300, 0)).collect();
    let mean = |reads: &[RawReadRecord]| {
        SampleProfile::calibrate(reads, &locus, &ref_ctx, 2, &GenotypeConfig::default()).insert_mean
    };
    let clean = mean(&reads);
    for other in [0x100, 0x200, 0x800] {
        reads.extend((0..20).map(|k| left_mate(k, 900, other)));
    }
    let got = mean(&reads);
    assert!((got - clean).abs() < 1e-9, "{got} vs {clean}");
    reads.extend((0..20).map(|k| left_mate(k, 900, 0)));
    assert!(mean(&reads) > clean + 10.0, "a primary 900 bp pair counts");
    Ok(())
}

/// A pure in-repeat pair's mates may each read up to `min_anchor_bp - 1` bp into a flank
/// unanchored (ws-29; `min_rescue_anchor_bp - 1` before): fragments inside the allele alone left DM1 100
/// units expecting 6.0 pure pairs where 7-9 came, and the pure-pair count called it 2-13 units
/// high once the insert histogram was right (ws-7j).
#[test]
fn pure_pairs_count_mates_reaching_unanchored_into_the_flanks() {
    let Ok(mut loci) = parse_trgt_catalog("chr1\t2000\t2030\tID=T;MOTIFS=CTG;STRUC=(CTG)n\n")
    else {
        return;
    };
    let locus = loci.remove(0);
    let window = vec![b'A'; 5_000];
    let Ok(ref_ctx) = LocusRefContext::from_window(&locus, 0, &window) else {
        return;
    };
    let mut prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &GenotypeConfig::default());
    let pad = u32::try_from(prof.short_model.min_anchor_bp - 1).unwrap_or(0);
    // The unanchored band alone (the pooled flank band past it: `the_pooled_flank_band_..`).
    prof.pure_pad_bp = [pad as usize; 2];
    for len in [0_u32, 150, 300, 900] {
        let want = prof.expected_excess_span(len + 2 * pad + 1);
        let got = prof.pure_pair_positions(len);
        assert!((got - want).abs() < 1e-9, "{len}: {got} vs {want}");
    }
    assert!(prof.pure_pair_positions(300) > 1.2 * prof.expected_excess_span(300));
}

/// A single-end read is its own fragment: an allele holds `len + 2 pad + 1 - read` pure-read starts.
/// The paired insert span left HTT se150 17/40 with no in-repeat expectation, so no missing
/// in-repeat read bounded the 40 from above (`REPCI` 40-216, ws-30).
#[test]
fn single_end_pure_reads_start_inside_the_allele_less_a_read() {
    let Ok(mut loci) = parse_trgt_catalog("chr1\t2000\t2030\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n")
    else {
        return;
    };
    let locus = loci.remove(0);
    let Ok(ref_ctx) = LocusRefContext::from_window(&locus, 0, &[b'A'; 5_000]) else {
        return;
    };
    let mut prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &GenotypeConfig::default());
    (prof.is_paired_end, prof.mean_read_len) = (false, 150.0);
    let pad = u32::try_from(prof.short_model.min_anchor_bp - 1).unwrap_or(0);
    prof.pure_pad_bp = [pad as usize; 2];
    for (len, want) in [(100_u32, 0.0), (131, 0.0), (300, f64::from(151 + 2 * pad))] {
        let got = prof.pure_pair_positions(len);
        assert!((got - want).abs() < 1e-9, "{len}: {got} vs {want}");
    }
}

/// A `GC` 0.93 tract (hg38 `TOF_TBX1`) keeps 0.714 of the pure pairs of an allele past
/// 1.5 mean inserts; an allele no longer than an insert keeps all, and off is exact (ws-11a).
#[test]
fn pure_pairs_of_a_gc_rich_tract_keep_their_fragment_gc_share() {
    let Ok(mut loci) = parse_trgt_catalog("chr1\t2000\t2030\tID=T;MOTIFS=GCC;STRUC=(GCN)n\n")
    else {
        return;
    };
    let locus = loci.remove(0);
    let Ok(ref_ctx) = LocusRefContext::from_window(&locus, 0, &[b'A'; 5_000]) else {
        return;
    };
    let mut prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &GenotypeConfig::default());
    let pad = u32::try_from(prof.short_model.min_anchor_bp - 1).unwrap_or(0);
    prof.pure_pad_bp = [pad as usize; 2];
    prof.tract_gc = Some(0.93);
    prof.short_model.gc_dropout.tract_efficiency_enabled = true;
    let window = |len: u32| len + 2 * pad + 1;
    let kept = |len: u32| prof.pure_pair_positions(len) / prof.expected_excess_span(window(len));
    assert!((kept(1_500) - 0.714).abs() < 1e-9, "{}", kept(1_500));
    assert!((kept(300) - 1.0).abs() < 1e-12, "{}", kept(300));
    let mut off = prof.clone();
    off.short_model.gc_dropout.tract_efficiency_enabled = false;
    for len in [300_u32, 1_500] {
        let plain = off.expected_excess_span(window(len));
        assert!(
            off.pure_pair_positions(len).to_bits() == plain.to_bits(),
            "{len}"
        );
    }
}

/// A profile reading 150 bp mates on `pmf` (an unnormalised insert histogram), with no `GC`,
/// duplicate or tract-efficiency scaling of the in-repeat classes.
fn profile_on(pmf: Vec<f64>) -> Option<SampleProfile> {
    let mut loci =
        parse_trgt_catalog("chr1\t2000\t2030\tID=T;MOTIFS=GGGGCC;STRUC=(GGGGCC)n\n").ok()?;
    let locus = loci.remove(0);
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &[b'A'; 5_000]).ok()?;
    let mut prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &GenotypeConfig::default());
    let t = super::finalize_insert_tables(pmf, prof.max_insert);
    prof.insert = std::sync::Arc::new(t.tables);
    (
        prof.insert_mean,
        prof.mean_read_len,
        prof.gc_ratio,
        prof.dup_scale,
    ) = (t.mean, 150.0, 1.0, 1.0);
    prof.tract_gc = None;
    Some(prof)
}

/// Every fragment over an allele of `L` bp is expected in exactly one class, as the classifier
/// puts it: a mate reading `< min_anchor_bp` flank bases is unanchored (`fragment_pair_irr`),
/// so spanning (`>= A` flank at both fragment ends), partial, anchored IRR (both from the
/// integrated rate) and pure pair (`< A` at both ends) tile the `x + L - 1` overlapping starts
/// of an insert `x`, but for a partial reaching less than a unit into the repeat, which no
/// class takes. Pure pairs widened by `min_rescue_anchor_bp - 1` left 5-9 bp in no class (ws-29).
#[test]
fn every_fragment_over_an_allele_is_expected_in_exactly_one_class() {
    let lognormal = |x: f64| (-(x / 350.0).ln().powi(2) / (2.0 * 0.35 * 0.35)).exp() / x;
    let normal = |x: f64| (-((x - 400.0) / 30.0).powi(2) / 2.0).exp();
    let mut off = Vec::new();
    for (arm, shape) in [
        ("wide", &lognormal as &dyn Fn(f64) -> f64),
        ("narrow", &normal),
    ] {
        // No mass below 2 anchors: such a fragment is all flank or all repeat.
        let pmf: Vec<f64> = (0..=5_000_u32)
            .map(|x| if x < 20 { 0.0 } else { shape(f64::from(x)) })
            .collect();
        let Some(prof) = profile_on(pmf) else {
            return;
        };
        let (unit, anchor) = (6_usize, prof.short_model.min_anchor_bp);
        for len in [60_u32, 140, 160, 240, 360, 480, 900] {
            let (mut overlapping, mut untouched) = (0.0, 0.0);
            for x in 1..=prof.max_insert {
                let f = prof.insert_prob(i64::try_from(x).unwrap_or(0));
                overlapping += f * crate::num::usize_to_f64(x + len as usize - 1);
                untouched +=
                    f * crate::num::usize_to_f64(2 * (unit - 1).min(x.saturating_sub(anchor)));
            }
            let rated = super::super::short_rates::integrated_local_rate(len, 6, &prof) / prof.rho;
            let classes = rated + prof.pure_pair_positions(len);
            let want = overlapping - untouched;
            if (classes - want).abs() > 1e-6 * want {
                off.push(format!("{arm} {len}: {classes:.2} vs {want:.2}"));
            }
        }
    }
    assert!(off.is_empty(), "{off:#?}");
}

/// A pooled mate reads up to `SampleProfile::pure_pad_bp` flank bases (ws-42e; sim gaarep
/// `FRDA_FXN` 19/150: 2.2 pooled pairs per sweep held 10-39 bp of its `A`-rich flank, called
/// +20.5u): the pure class widens by that band at an allele the mates can be pure in, and the
/// local classes lose exactly the fragments it gains, so the classes still tile every fragment.
#[test]
fn the_pooled_flank_band_moves_from_the_local_classes_to_pure_pairs() {
    let cat = "chr1\t1000\t1018\tID=T;MOTIFS=GAA;STRUC=(GAA)n\n";
    let Ok(mut loci) = parse_trgt_catalog(cat) else {
        return;
    };
    let locus = loci.remove(0);
    let window = [vec![b'A'; 1_000], b"GAA".repeat(6), vec![b'C'; 1_000]].concat();
    let Ok(ref_ctx) = LocusRefContext::from_window(&locus, 0, &window) else {
        return;
    };
    let mut cfg = GenotypeConfig::default();
    // A WGS sample with its own GC curve: the pooled band applies (ws-36c r6).
    cfg.short_model.gc_dropout.sample_survival = Some(0.70);
    let mut prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &cfg);
    (prof.gc_ratio, prof.dup_scale, prof.tract_gc) = (1.0, 1.0, None);
    assert_eq!(prof.pure_pad_bp, [68, 22]);
    let mut band = prof.clone();
    band.pure_pad_bp = [9, 9];
    let local = |p: &SampleProfile, len: u32| {
        super::super::short_rates::integrated_local_rate(len, 3, p) / p.rho
    };
    for len in [60_u32, 140, 450, 1_500] {
        let wide = prof.pure_pair_positions(len);
        if len >= 450 {
            let want = prof.expected_excess_span(len + 68 + 22 + 1);
            assert!((wide - want).abs() < 1e-9, "{len}: {wide} vs {want}");
        }
        let total = wide + local(&prof, len);
        let base = band.pure_pair_positions(len) + local(&band, len);
        assert!(
            (total - base).abs() < 1e-6 * base,
            "{len}: {total} vs {base}"
        );
    }
    assert!(prof.pure_pair_positions(450) > band.pure_pair_positions(450) + 1.0);
}

/// An anchored in-repeat fragment holds near-flank and repeat bases, so a measured `WGS` sample
/// curve thins it at its own `GC` (the near flank's plus the repeat share of a mean anchored
/// fragment, at most the allele), as it thins pure pairs at the tract's. sim lowdepthh15/c15
/// FMR1 200/220 (`GC` 1.0, near flank 0.70) kept 0.54-0.80 of the expected anchored `IRR`s
/// (gcnone 0.90-1.08); unthinned, the deficit sized the long allele 22-44 units short.
/// Unchanged: switched off, capture, and without a measured sample curve.
#[test]
fn anchored_irrs_of_a_gc_rich_tract_keep_their_fragment_gc_share() {
    use super::super::short_rates::expected_anchored_irrs as airr;
    use crate::genotype::types::AssayMode;
    let normal = |x: f64| (-((x - 380.0) / 60.0).powi(2) / 2.0).exp();
    let pmf = (0..=5_000_u32)
        .map(|x| if x < 20 { 0.0 } else { normal(f64::from(x)) })
        .collect();
    let Some(mut plain) = profile_on(pmf) else {
        return;
    };
    (plain.tract_gc, plain.airr_flank_gc, plain.assay) = (Some(1.0), Some(0.7), AssayMode::Wgs);
    let mut prof = plain.clone();
    let gcd = &mut prof.short_model.gc_dropout;
    gcd.sample_survival = Some(0.6);
    *gcd = gcd.for_assay(AssayMode::Wgs);
    let anchor = crate::num::usize_to_f64(prof.short_model.min_anchor_bp);
    let mean_repeat = (prof.insert_mean + 150.0 - anchor) / 2.0;
    let kept =
        |share: f64| (prof.short_model.gc_dropout).tract_efficiency_at(0.3f64.mul_add(share, 0.7));
    let want = kept(mean_repeat / prof.insert_mean);
    assert!(want > 0.55 && want < 0.7, "{want}");
    for len in [600_u32, 900] {
        let got = airr(len, &prof) / airr(len, &plain);
        assert!((got - want).abs() < 1e-9, "{len}: {got} vs {want}");
    }
    // A 200 bp allele's anchored fragments hold at most its 200 repeat bases.
    let short = airr(200, &prof) / airr(200, &plain);
    assert!((short - kept(200.0 / prof.insert_mean)).abs() < 1e-9 && short > want);
    let mut off = prof.clone();
    off.short_model.gc_dropout.anchored_tract_efficiency = false;
    let mut capture = prof.clone();
    capture.assay = AssayMode::Capture;
    for p in [&off, &capture] {
        assert_eq!(airr(600, p).to_bits(), airr(600, &plain).to_bits());
    }
}

/// #7a: single-end `integrated_local_rate` counts both flanking partial sides (`2 * part_pos`),
/// so the expected local fragment count grows linearly with allele length `L` instead of being
/// constant in `L`.
#[test]
fn single_end_integrated_local_rate_grows_with_allele_length()
-> Result<(), Box<dyn std::error::Error>> {
    let locus = parse_trgt_catalog("chr1\t2000\t2030\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n")?.remove(0);
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &[b'A'; 5_000])?;
    let mut prof = SampleProfile::calibrate(&[], &locus, &ref_ctx, 2, &GenotypeConfig::default());
    (prof.is_paired_end, prof.mean_read_len, prof.rho) = (false, 150.0, 0.1);
    let r30 = super::super::short_rates::integrated_local_rate(30, 3, &prof);
    let r90 = super::super::short_rates::integrated_local_rate(90, 3, &prof);
    assert!(
        (r90 - r30 - 60.0 * 2.0 * prof.rho).abs() < 1e-9,
        "r30={r30} r90={r90}"
    );
    Ok(())
}

/// #10d + #13c: WGS insert PMF excludes `0x400` duplicates (while Amplicon keeps them); long-read
/// and pure single-end loci skip the unused 1,200-bin insert PMF, while mixed SE+PE still fits it.
#[test]
fn wgs_insert_pmf_skips_duplicates_and_long_or_se_skips_pmf_build()
-> Result<(), Box<dyn std::error::Error>> {
    use crate::genotype::types::{AssayMode, TechMode};
    let locus = parse_trgt_catalog("chr1\t27000\t27030\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n")?.remove(0);
    let window: Vec<u8> = (0..40_000_usize)
        .map(|i| b"ACGT"[(i * 7 + (i >> 2)) % 4])
        .collect();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    let left_mate = |k: i64, tlen: i32, extra_flag: u16| RawReadRecord {
        seq: vec![b'A'; 100],
        pos0: 25_500 + 5 * k,
        end0: 25_600 + 5 * k,
        flag: 0x1 | 0x2 | 0x20 | 0x40 | extra_flag,
        tlen,
        ..RawReadRecord::default()
    };
    let mut reads: Vec<RawReadRecord> = (0..200).map(|k| left_mate(k, 300, 0)).collect();
    let cfg = |assay, tech| GenotypeConfig {
        tech,
        assay,
        ..GenotypeConfig::default()
    };
    let wgs = cfg(AssayMode::Wgs, TechMode::Auto);
    let amp = cfg(AssayMode::Amplicon, TechMode::Auto);
    let clean = SampleProfile::calibrate(&reads, &locus, &ref_ctx, 2, &wgs).insert_mean;
    reads.extend((0..60).map(|k| left_mate(k, 900, 0x400)));
    let wgs_dup = SampleProfile::calibrate(&reads, &locus, &ref_ctx, 2, &wgs).insert_mean;
    let amp_dup = SampleProfile::calibrate(&reads, &locus, &ref_ctx, 2, &amp).insert_mean;
    assert!(
        (wgs_dup - clean).abs() < 1e-9,
        "WGS dup: {wgs_dup} vs {clean}"
    );
    assert!(
        amp_dup > clean + 20.0,
        "Amplicon keeps 0x400: {amp_dup} vs {clean}"
    );
    let long_p = SampleProfile::calibrate(
        &[],
        &locus,
        &ref_ctx,
        2,
        &cfg(AssayMode::Auto, TechMode::HiFi),
    );
    assert_eq!(long_p.max_insert, 0, "long-read skips insert PMF");
    let se_read = RawReadRecord {
        seq: vec![b'A'; 150],
        pos0: 26_000,
        end0: 26_150,
        mapq: 60,
        ..RawReadRecord::default()
    };
    let se_p = SampleProfile::calibrate(std::slice::from_ref(&se_read), &locus, &ref_ctx, 2, &wgs);
    assert!(!se_p.is_paired_end && se_p.max_insert == 0);
    // Mixed SE+PE (< 50% paired): `is_paired_end` is false, yet paired reads still need a PMF.
    let mut mixed = vec![se_read; 6];
    mixed.extend((0..4).map(|k| left_mate(k, 350, 0)));
    let mix_p = SampleProfile::calibrate(&mixed, &locus, &ref_ctx, 2, &wgs);
    assert!(!mix_p.is_paired_end && mix_p.max_insert > 0 && mix_p.insert_prob(350) > 0.0);
    Ok(())
}
