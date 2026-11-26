//! Comprehensive TDD suite for `tralala_core::repeat_mut` across SR, ONT, Amplicon, novel rules, and QC states.

use std::collections::BTreeMap;
use std::error::Error;
use std::fs;
use std::path::Path;

use tralala_core::catalog::{CompiledSegment, IntraUnitVariant, LocusSpec, load_pack_json};
use tralala_core::genotype::{
    AssayMode, GenotypeConfig, LocusRefContext, PcrMode, RawReadRecord, TechMode, genotype_locus,
};
use tralala_core::repeat_mut::{RepeatMutStatus, VntrMutFilter, VntrMutTier};
use tralala_core::rng::RngStream;
use tralala_core::seq::revcomp_bytes;

type TestResult = Result<(), Box<dyn Error>>;

struct LocusFixture {
    spec: LocusSpec,
    ref_ctx: LocusRefContext,
    lf: Vec<u8>,
    rf: Vec<u8>,
}

fn load_bundled_muc1() -> Result<LocusSpec, Box<dyn Error>> {
    let p = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../packs/ADTKD_MUC1/pack.json");
    Ok(load_pack_json(&fs::read_to_string(p)?, "hg38")?)
}

fn muc1_unit_map(locus: &LocusSpec) -> BTreeMap<String, Vec<u8>> {
    let mut map = BTreeMap::new();
    for seg in &locus.branches[0].segments {
        if let CompiledSegment::Repeat { units, .. } = seg {
            for u in units {
                map.insert(u.symbol.clone(), u.seq.clone());
            }
        }
    }
    map
}

fn synth_flanks(seed: u64, flank_len: usize) -> (Vec<u8>, Vec<u8>) {
    let mut rng = RngStream::new(seed, "flanks");
    let bases = b"ACGT";
    let mut mk = || {
        (0..flank_len)
            .map(|_| bases[(rng.next_u64() & 3) as usize])
            .collect::<Vec<u8>>()
    };
    (mk(), mk())
}

fn build_muc1_pack_array(
    umap: &BTreeMap<String, Vec<u8>>,
    total_units: usize,
    mut_inject: Option<(usize, &str, &[u8])>,
) -> Vec<u8> {
    let prefix = ["1", "2", "3", "4", "5", "C"];
    let suffix = ["6p", "7", "8", "9"];
    let mid_len = total_units.saturating_sub(prefix.len() + suffix.len());
    let cycle = ["X", "A", "B", "X", "D", "E", "C", "X"];
    let mut syms: Vec<&str> = Vec::with_capacity(total_units);
    syms.extend_from_slice(&prefix);
    for i in 0..mid_len {
        syms.push(cycle[i % cycle.len()]);
    }
    syms.extend_from_slice(&suffix);

    let mut out = Vec::with_capacity(total_units * 60 + 32);
    for (idx0, &default_sym) in syms.iter().enumerate() {
        if let Some((target_idx0, _unit_sym, mut_bytes)) = mut_inject
            && idx0 == target_idx0
        {
            out.extend_from_slice(mut_bytes);
        } else {
            out.extend_from_slice(&umap[default_sym]);
        }
    }
    out
}

fn make_locus_window(
    mut spec: LocusSpec,
    ref_repeat_plus: &[u8],
    flank_len: usize,
    seed: u64,
) -> Result<LocusFixture, Box<dyn Error>> {
    let (lf, rf) = synth_flanks(seed, flank_len);
    spec.start0 = flank_len as u64;
    spec.end = (flank_len + ref_repeat_plus.len()) as u64;
    let win = [lf.as_slice(), ref_repeat_plus, rf.as_slice()].concat();
    let ref_ctx = LocusRefContext::from_window(&spec, 0, &win)?;
    Ok(LocusFixture {
        spec,
        ref_ctx,
        lf,
        rf,
    })
}

fn tile_short_reads(out: &mut Vec<RawReadRecord>, full_mol_plus: &[u8], tag: &str, step_bp: usize) {
    let (rlen, ins_len) = (150_usize, 420_usize);
    let (mut pos, mut idx) = (0_usize, 0_usize);
    while pos + ins_len <= full_mol_plus.len() {
        let qn = format!("{tag}_{idx}").into_bytes();
        let r2_start = pos + ins_len - rlen;
        out.push(RawReadRecord {
            qname: qn.clone(),
            seq: full_mol_plus[pos..pos + rlen].to_vec(),
            qual: vec![35; rlen],
            ref_id: 0,
            pos0: i64::try_from(pos).unwrap_or(0),
            end0: i64::try_from(pos + rlen).unwrap_or(0),
            mapq: 60,
            flag: 0x1 | 0x2 | 0x20 | 0x40,
            next_ref_id: 0,
            next_pos0: i64::try_from(r2_start).unwrap_or(0),
            tlen: 420,
            cigar_ops: vec![150_u32 << 4],
            ..RawReadRecord::default()
        });
        out.push(RawReadRecord {
            qname: qn,
            seq: full_mol_plus[r2_start..pos + ins_len].to_vec(),
            qual: vec![35; rlen],
            ref_id: 0,
            pos0: i64::try_from(r2_start).unwrap_or(0),
            end0: i64::try_from(pos + ins_len).unwrap_or(0),
            mapq: 60,
            flag: 0x1 | 0x2 | 0x10 | 0x80,
            next_ref_id: 0,
            next_pos0: i64::try_from(pos).unwrap_or(0),
            tlen: -420,
            cigar_ops: vec![150_u32 << 4],
            ..RawReadRecord::default()
        });
        pos += step_bp;
        idx += 1;
    }
}

fn add_noisy_ont_spanning_reads(
    out: &mut Vec<RawReadRecord>,
    lf: &[u8],
    rep_plus: &[u8],
    rf: &[u8],
    params: (&str, usize, u64),
) {
    let (tag, count, seed) = params;
    let mut rng = RngStream::new(seed, tag);
    let fl = lf.len().min(600);
    let lf_tail = &lf[lf.len() - fl..];
    let rf_head = &rf[..rf.len().min(600)];
    let pos0 = i64::try_from(lf.len() - fl).unwrap_or(0);

    for i in 0..count {
        let mut seq = [lf_tail, rep_plus, rf_head].concat();
        for b in &mut seq[lf_tail.len()..lf_tail.len() + rep_plus.len()] {
            if (rng.next_u64() % 1000) < 18 {
                *b = match *b {
                    b'A' => b'G',
                    b'G' => b'A',
                    b'C' => b'T',
                    _ => b'C',
                };
            }
        }
        let len = seq.len();
        out.push(RawReadRecord {
            qname: format!("{tag}_{i}").into_bytes(),
            seq,
            qual: vec![18; len],
            ref_id: 0,
            pos0,
            end0: pos0 + i64::try_from(len).unwrap_or(0),
            mapq: 60,
            flag: if (i & 1) == 1 { 0x10 } else { 0 },
            cigar_ops: vec![u32::try_from(len).unwrap_or(0) << 4],
            ..RawReadRecord::default()
        });
    }
}

fn select_target_unit_for_var(var: &IntraUnitVariant) -> &str {
    if var.id == "insG_pos58" {
        "B"
    } else if var.allowed_units.iter().any(|u| u == "X") {
        "X"
    } else {
        var.allowed_units[0].as_str()
    }
}

fn assert_catalog_variant_calls(
    var: &IntraUnitVariant,
    sr_status: RepeatMutStatus,
    sr_cat: Option<&str>,
    ont_status: RepeatMutStatus,
    ont_cat: Option<&str>,
) {
    if var.is_frameshift {
        assert_eq!(sr_status, RepeatMutStatus::Detected, "SR {}", var.id);
        assert_eq!(sr_cat, Some(var.id.as_str()));
        assert_eq!(ont_status, RepeatMutStatus::Detected, "ONT {}", var.id);
        assert_eq!(ont_cat, Some(var.id.as_str()));
    } else {
        assert_eq!(sr_status, RepeatMutStatus::NotDetected, "SR FP {}", var.id);
        assert_eq!(
            ont_status,
            RepeatMutStatus::NotDetected,
            "ONT FP {}",
            var.id
        );
    }
}

fn verify_single_catalog_variant(
    fx: &LocusFixture,
    umap: &BTreeMap<String, Vec<u8>>,
    wt_plus: &[u8],
    full_wt: &[u8],
    var: &IntraUnitVariant,
) -> TestResult {
    let target_unit = select_target_unit_for_var(var);
    let mut_u = var.apply_to_unit(&umap[target_unit])?;
    let idx0 = usize::from(var.allowed_indices.as_deref() != Some(&[1][..])) * 9;
    let mut_plus = revcomp_bytes(&build_muc1_pack_array(
        umap,
        26,
        Some((idx0, target_unit, &mut_u)),
    ));
    let full_mut = [fx.lf.as_slice(), &mut_plus, fx.rf.as_slice()].concat();

    let mut sr_reads = Vec::new();
    tile_short_reads(&mut sr_reads, full_wt, "wt", 12);
    tile_short_reads(&mut sr_reads, &full_mut, "mut", 12);
    let sr_call = genotype_locus(
        &fx.spec,
        &fx.ref_ctx,
        &sr_reads,
        &GenotypeConfig::default(),
        None,
    );

    let mut ont_reads = Vec::new();
    add_noisy_ont_spanning_reads(&mut ont_reads, &fx.lf, wt_plus, &fx.rf, ("owt", 10, 0x100));
    add_noisy_ont_spanning_reads(
        &mut ont_reads,
        &fx.lf,
        &mut_plus,
        &fx.rf,
        ("omut", 10, 0x200),
    );
    let ont_cfg = GenotypeConfig {
        tech: TechMode::Ont,
        assay: AssayMode::Wgs,
        pcr: PcrMode::PcrFree,
        ..GenotypeConfig::default()
    };
    let ont_call = genotype_locus(&fx.spec, &fx.ref_ctx, &ont_reads, &ont_cfg, None);
    let sr_cat = sr_call
        .repeat_mut
        .calls
        .first()
        .and_then(|c| c.catalog_id.as_deref());
    let ont_cat = ont_call
        .repeat_mut
        .calls
        .first()
        .and_then(|c| c.catalog_id.as_deref());
    assert_catalog_variant_calls(
        var,
        sr_call.repeat_mut.status,
        sr_cat,
        ont_call.repeat_mut.status,
        ont_cat,
    );
    Ok(())
}

fn run_muc1_catalog_shard(start: usize, end: usize) -> TestResult {
    let muc1 = load_bundled_muc1()?;
    let umap = muc1_unit_map(&muc1);
    let wt_plus = revcomp_bytes(&build_muc1_pack_array(&umap, 22, None));
    let fx = make_locus_window(muc1, &wt_plus, 1_200, 0x000A_1119)?;
    let full_wt = [fx.lf.as_slice(), &wt_plus, fx.rf.as_slice()].concat();
    let hi = end.min(fx.spec.variants.len());
    for var in &fx.spec.variants[start..hi] {
        verify_single_catalog_variant(&fx, &umap, &wt_plus, &full_wt, var)?;
    }
    Ok(())
}

#[test]
fn muc1_catalog_variants_shard_a_short_and_noisy_ont() -> TestResult {
    run_muc1_catalog_shard(0, 7)
}

#[test]
fn muc1_catalog_variants_shard_b_short_and_noisy_ont() -> TestResult {
    run_muc1_catalog_shard(7, 13)
}

#[test]
fn muc1_catalog_variants_shard_c_and_minus1_control() -> TestResult {
    run_muc1_catalog_shard(13, usize::MAX)?;
    let muc1 = load_bundled_muc1()?;
    let umap = muc1_unit_map(&muc1);
    let wt_plus = revcomp_bytes(&build_muc1_pack_array(&umap, 22, None));
    let fx = make_locus_window(muc1, &wt_plus, 1_200, 0x000A_1119)?;
    let full_wt = [fx.lf.as_slice(), &wt_plus, fx.rf.as_slice()].concat();

    // -1 mod 3 (1-bp deletion, rem_euclid(3) == 2) must NOT be called under net_len_mod3 == 1
    let mut x_del1 = umap["X"].clone();
    x_del1.remove(20);
    let d1_plus = revcomp_bytes(&build_muc1_pack_array(&umap, 26, Some((9, "X", &x_del1))));
    let full_d1 = [fx.lf.as_slice(), &d1_plus, fx.rf.as_slice()].concat();
    let mut sr_d1 = Vec::new();
    tile_short_reads(&mut sr_d1, &full_wt, "wt", 12);
    tile_short_reads(&mut sr_d1, &full_d1, "d1", 12);
    let call_d1 = genotype_locus(
        &fx.spec,
        &fx.ref_ctx,
        &sr_d1,
        &GenotypeConfig::default(),
        None,
    );
    assert_eq!(call_d1.repeat_mut.status, RepeatMutStatus::NotDetected);
    Ok(())
}

#[test]
fn private_uncataloged_snp_does_not_trigger_false_frameshift() -> TestResult {
    let muc1 = load_bundled_muc1()?;
    let umap = muc1_unit_map(&muc1);
    let wt_plus = revcomp_bytes(&build_muc1_pack_array(&umap, 22, None));
    let fx = make_locus_window(muc1, &wt_plus, 1_200, 0x000A_1119)?;
    let full_wt = [fx.lf.as_slice(), &wt_plus, fx.rf.as_slice()].concat();

    let mut no_snp_spec = fx.spec.clone();
    no_snp_spec.variants.retain(|v| v.id != "snpA_testing");
    let mut x_priv_snp = umap["X"].clone();
    x_priv_snp[2] = b'A';
    let snp_plus = revcomp_bytes(&build_muc1_pack_array(
        &umap,
        26,
        Some((9, "X", &x_priv_snp)),
    ));
    let full_snp = [fx.lf.as_slice(), &snp_plus, fx.rf.as_slice()].concat();
    let mut sr_snp = Vec::new();
    tile_short_reads(&mut sr_snp, &full_wt, "wt", 12);
    tile_short_reads(&mut sr_snp, &full_snp, "psnp", 12);
    let call_snp = genotype_locus(
        &no_snp_spec,
        &fx.ref_ctx,
        &sr_snp,
        &GenotypeConfig::default(),
        None,
    );
    assert_eq!(
        call_snp.repeat_mut.status,
        RepeatMutStatus::NotDetected,
        "unexpected calls: {:?}",
        call_snp.repeat_mut.calls
    );
    Ok(())
}

#[test]
fn novel_frame_rule_discovery_and_homomorphic_28_28() -> TestResult {
    let muc1 = load_bundled_muc1()?;
    let umap = muc1_unit_map(&muc1);
    let wt28_plus = revcomp_bytes(&build_muc1_pack_array(&umap, 28, None));
    let fx = make_locus_window(muc1, &wt28_plus, 1_200, 0x000B_2228)?;
    let full_wt = [fx.lf.as_slice(), &wt28_plus, fx.rf.as_slice()].concat();

    let mut x_nov_ins = umap["X"].clone();
    x_nov_ins.insert(25, b'T');
    let nov_plus = revcomp_bytes(&build_muc1_pack_array(
        &umap,
        28,
        Some((11, "X", &x_nov_ins)),
    ));
    let full_nov = [fx.lf.as_slice(), &nov_plus, fx.rf.as_slice()].concat();

    let mut sr_nov = Vec::new();
    tile_short_reads(&mut sr_nov, &full_wt, "wt", 10);
    tile_short_reads(&mut sr_nov, &full_nov, "nov", 10);
    let sr_res = genotype_locus(
        &fx.spec,
        &fx.ref_ctx,
        &sr_nov,
        &GenotypeConfig::default(),
        None,
    );
    assert_eq!(sr_res.repeat_mut.status, RepeatMutStatus::Detected);
    assert_eq!(sr_res.repeat_mut.calls[0].tier, VntrMutTier::Novel);
    assert!(
        sr_res
            .repeat_mut
            .filters
            .contains(&VntrMutFilter::NovelReview)
    );

    let mut ont_28_28 = Vec::new();
    add_noisy_ont_spanning_reads(
        &mut ont_28_28,
        &fx.lf,
        &wt28_plus,
        &fx.rf,
        ("h0", 12, 0x301),
    );
    add_noisy_ont_spanning_reads(&mut ont_28_28, &fx.lf, &nov_plus, &fx.rf, ("h1", 12, 0x302));
    let ont_cfg = GenotypeConfig {
        tech: TechMode::Ont,
        ..GenotypeConfig::default()
    };
    let ont_res = genotype_locus(&fx.spec, &fx.ref_ctx, &ont_28_28, &ont_cfg, None);
    assert_eq!(ont_res.repeat_mut.status, RepeatMutStatus::Detected);
    assert_eq!(ont_res.repeat_mut.calls[0].tier, VntrMutTier::Novel);
    Ok(())
}

#[test]
fn novel_minus2_del_and_asymmetric_25_85_amplicon() -> TestResult {
    let muc1 = load_bundled_muc1()?;
    let umap = muc1_unit_map(&muc1);
    let wt28_plus = revcomp_bytes(&build_muc1_pack_array(&umap, 28, None));
    let fx = make_locus_window(muc1, &wt28_plus, 1_200, 0x000B_2229)?;
    let full_wt = [fx.lf.as_slice(), &wt28_plus, fx.rf.as_slice()].concat();

    let mut x_nov_del2 = umap["X"].clone();
    x_nov_del2.drain(32..34);
    let del2_plus = revcomp_bytes(&build_muc1_pack_array(
        &umap,
        28,
        Some((11, "X", &x_nov_del2)),
    ));
    let full_del2 = [fx.lf.as_slice(), &del2_plus, fx.rf.as_slice()].concat();
    let mut sr_del2 = Vec::new();
    tile_short_reads(&mut sr_del2, &full_wt, "wt", 10);
    tile_short_reads(&mut sr_del2, &full_del2, "del2", 10);
    let del2_res = genotype_locus(
        &fx.spec,
        &fx.ref_ctx,
        &sr_del2,
        &GenotypeConfig::default(),
        None,
    );
    assert_eq!(del2_res.repeat_mut.status, RepeatMutStatus::Detected);
    assert_eq!(del2_res.repeat_mut.calls[0].net_len, -2);
    verify_asymmetric_25_85_amplicon(&fx, &umap)
}

fn verify_asymmetric_25_85_amplicon(
    fx: &LocusFixture,
    umap: &BTreeMap<String, Vec<u8>>,
) -> TestResult {
    let dup_c = fx
        .spec
        .variants
        .iter()
        .find(|v| v.id == "dupC")
        .ok_or("dupC")?;
    let mut_u = dup_c.apply_to_unit(&umap["X"])?;
    let wt25_plus = revcomp_bytes(&build_muc1_pack_array(umap, 25, None));
    let mut85_plus = revcomp_bytes(&build_muc1_pack_array(umap, 85, Some((20, "X", &mut_u))));
    let mut amp_reads = Vec::new();
    add_noisy_ont_spanning_reads(
        &mut amp_reads,
        &fx.lf,
        &wt25_plus,
        &fx.rf,
        ("a25", 60, 0x401),
    );
    add_noisy_ont_spanning_reads(
        &mut amp_reads,
        &fx.lf,
        &mut85_plus,
        &fx.rf,
        ("a85", 7, 0x402),
    );
    let amp_cfg = GenotypeConfig {
        tech: TechMode::Ont,
        assay: AssayMode::Amplicon,
        pcr: PcrMode::Pcr,
        ..GenotypeConfig::default()
    };
    let amp_call = genotype_locus(&fx.spec, &fx.ref_ctx, &amp_reads, &amp_cfg, None);
    assert_eq!(amp_call.repeat_mut.status, RepeatMutStatus::Detected);
    assert_eq!(
        amp_call.repeat_mut.calls[0].catalog_id.as_deref(),
        Some("dupC")
    );
    Ok(())
}

#[test]
fn four_state_negative_qc_low_depth_and_allele_dropout() -> TestResult {
    let muc1 = load_bundled_muc1()?;
    let umap = muc1_unit_map(&muc1);
    let wt25_plus = revcomp_bytes(&build_muc1_pack_array(&umap, 25, None));
    let wt85_plus = revcomp_bytes(&build_muc1_pack_array(&umap, 85, None));
    let fx = make_locus_window(muc1, &wt25_plus, 1_200, 0x000C_3399)?;
    let full_wt = [fx.lf.as_slice(), &wt25_plus, fx.rf.as_slice()].concat();

    let mut low_sr = Vec::new();
    tile_short_reads(&mut low_sr, &full_wt, "low", 400);
    let low_call = genotype_locus(
        &fx.spec,
        &fx.ref_ctx,
        &low_sr,
        &GenotypeConfig::default(),
        None,
    );
    assert_eq!(low_call.repeat_mut.status, RepeatMutStatus::Inconclusive);
    assert!(
        low_call
            .repeat_mut
            .filters
            .contains(&VntrMutFilter::LowDepth)
    );

    let mut drop_reads = Vec::new();
    add_noisy_ont_spanning_reads(
        &mut drop_reads,
        &fx.lf,
        &wt25_plus,
        &fx.rf,
        ("s25", 60, 0x501),
    );
    add_noisy_ont_spanning_reads(
        &mut drop_reads,
        &fx.lf,
        &wt85_plus,
        &fx.rf,
        ("l85", 3, 0x502),
    );
    let drop_cfg = GenotypeConfig {
        tech: TechMode::Ont,
        assay: AssayMode::Amplicon,
        pcr: PcrMode::Pcr,
        ..GenotypeConfig::default()
    };
    let drop_call = genotype_locus(&fx.spec, &fx.ref_ctx, &drop_reads, &drop_cfg, None);
    assert_eq!(drop_call.repeat_mut.status, RepeatMutStatus::Inconclusive);
    assert!(
        drop_call
            .repeat_mut
            .filters
            .contains(&VntrMutFilter::AlleleDropout)
    );
    Ok(())
}

#[test]
fn paralog_decoy_kmer_masking_suppresses_pseudogene_bleed() -> TestResult {
    let muc1 = load_bundled_muc1()?;
    let umap = muc1_unit_map(&muc1);
    let wt25_plus = revcomp_bytes(&build_muc1_pack_array(&umap, 25, None));
    let fx = make_locus_window(muc1, &wt25_plus, 1_200, 0x000C_339A)?;
    let full_wt = [fx.lf.as_slice(), &wt25_plus, fx.rf.as_slice()].concat();
    let dup_c = fx
        .spec
        .variants
        .iter()
        .find(|v| v.id == "dupC")
        .ok_or("dupC")?;
    let mut_x = dup_c.apply_to_unit(&umap["X"])?;
    let mut decoy_dimer = Vec::new();
    for prev_u in umap.values() {
        decoy_dimer.extend_from_slice(prev_u);
        decoy_dimer.extend_from_slice(&mut_x);
        for next_u in umap.values() {
            decoy_dimer.extend_from_slice(next_u);
            decoy_dimer.extend_from_slice(&mut_x);
        }
    }
    let mut masked_spec = fx.spec.clone();
    masked_spec.decoy_sequences = vec![decoy_dimer];
    let mut_plus = revcomp_bytes(&build_muc1_pack_array(&umap, 25, Some((9, "X", &mut_x))));
    let full_mut = [fx.lf.as_slice(), &mut_plus, fx.rf.as_slice()].concat();
    let mut bleed_sr = Vec::new();
    tile_short_reads(&mut bleed_sr, &full_wt, "wt", 12);
    tile_short_reads(&mut bleed_sr, &full_mut, "paralog", 12);
    let masked = genotype_locus(
        &masked_spec,
        &fx.ref_ctx,
        &bleed_sr,
        &GenotypeConfig::default(),
        None,
    );
    assert_eq!(masked.repeat_mut.status, RepeatMutStatus::NotDetected);
    Ok(())
}

/// Real ONT drops or adds a base in a (C)n run in ~15-25 % of reads (53-BAM cohort at CEL
/// (C)8; HG002 #258), on both haplotypes. A catalog 1-bp frameshift there in 20 % of each
/// allele's reads is that error, not a carrier; a het carried by one allele must be detected.
#[test]
fn ont_homopolymer_indel_at_error_rate_is_not_detected_but_het_is() -> TestResult {
    let muc1 = load_bundled_muc1()?;
    let umap = muc1_unit_map(&muc1);
    let arr = |n: usize, m: Option<&[u8]>| {
        revcomp_bytes(&build_muc1_pack_array(&umap, n, m.map(|u| (9, "X", u))))
    };
    let (wt_a, wt_b) = (arr(22, None), arr(24, None));
    let fx = make_locus_window(muc1.clone(), &wt_a, 1_200, 0x000A_1119)?;
    let dup_c = fx
        .spec
        .variants
        .iter()
        .find(|v| v.id == "dupC")
        .ok_or("no dupC")?;
    let mut_u = dup_c.apply_to_unit(&umap["X"])?;
    let (mut_a, mut_b) = (arr(22, Some(&mut_u)), arr(24, Some(&mut_u)));
    let ont_cfg = GenotypeConfig {
        tech: TechMode::Ont,
        assay: AssayMode::Wgs,
        pcr: PcrMode::PcrFree,
        ..GenotypeConfig::default()
    };
    let status = |groups: [(&[u8], usize); 4]| {
        let mut reads = Vec::new();
        for (i, (rep, n)) in groups.into_iter().enumerate() {
            let tag = format!("h{i}");
            add_noisy_ont_spanning_reads(
                &mut reads,
                &fx.lf,
                rep,
                &fx.rf,
                (&tag, n, 0x300 + i as u64),
            );
        }
        genotype_locus(&fx.spec, &fx.ref_ctx, &reads, &ont_cfg, None)
            .repeat_mut
            .status
    };
    let err_20 = status([(&wt_a, 20), (&mut_a, 5), (&wt_b, 20), (&mut_b, 5)]);
    assert_ne!(
        err_20,
        RepeatMutStatus::Detected,
        "20 % hp error on both alleles called"
    );
    let het = status([(&wt_a, 25), (&mut_a, 0), (&wt_b, 0), (&mut_b, 25)]);
    assert_eq!(het, RepeatMutStatus::Detected, "het on one allele missed");
    Ok(())
}

/// CEL DEL4 deletes a C of the (C)8 that spans units 3|4 (`...CCCCCC|CC...`). Long reads may
/// align the slip to unit 3's tail; it must still match the catalogue's unit-4 edit (#71).
#[test]
fn ont_cel_del1_del4_del5_are_detected_as_the_catalogued_edit() -> TestResult {
    let p = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/MODY8_CEL.sim-76c3ec7.pack.json");
    let cel = load_pack_json(&fs::read_to_string(p)?, "hg38")?;
    let umap = muc1_unit_map(&cel);
    let order = "v0 v1 R R R R R R R v2 v3 v2 R v4 R v5 v6";
    let build = |del_unit: Option<usize>| {
        let mut out = Vec::new();
        for (i, s) in order.split(' ').enumerate() {
            let u = &umap[s];
            out.extend_from_slice(if del_unit == Some(i + 1) { &u[1..] } else { u });
        }
        out
    };
    let wt = build(None);
    let fx = make_locus_window(cel, &wt, 1_200, 0x000C_E14D)?;
    let ont_cfg = GenotypeConfig {
        tech: TechMode::Ont,
        assay: AssayMode::Wgs,
        pcr: PcrMode::PcrFree,
        ..GenotypeConfig::default()
    };
    // DEL1 (v0 head), DEL4 and DEL5 (R head after an R tail: one (C)8 across the boundary).
    for del_unit in [1, 4, 5] {
        let del = build(Some(del_unit));
        let mut reads = Vec::new();
        add_noisy_ont_spanning_reads(&mut reads, &fx.lf, &wt, &fx.rf, ("cwt", 25, 0x500));
        add_noisy_ont_spanning_reads(&mut reads, &fx.lf, &del, &fx.rf, ("cdel", 25, 0x600));
        let rm = genotype_locus(&fx.spec, &fx.ref_ctx, &reads, &ont_cfg, None).repeat_mut;
        assert_eq!(
            rm.status,
            RepeatMutStatus::Detected,
            "DEL{del_unit}: {:?}",
            rm.calls
        );
        let call = rm.calls.first();
        let cat = call.and_then(|c| c.catalog_id.as_deref());
        assert_eq!(cat, Some("del1_proximal"), "DEL{del_unit}: {call:?}");
    }
    Ok(())
}
