use crate::genotype::{GenotypeConfig, LocusCall, LocusRefContext, genotype_locus};

/// Calls a sim fixture (hg38 window, then reads: flag, 0-based pos, `MAPQ`, `CIGAR`, seq, qual)
/// at `pack` with partial class votes on and off.
fn call_both(fixture: &str, pack: &str) -> Result<(LocusCall, LocusCall), String> {
    let rows: Vec<Vec<&str>> = (fixture.lines())
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').collect())
        .collect();
    let locus = crate::catalog::load_pack_json(pack, "hg38").map_err(|e| e.to_string())?;
    let win = rows.first().ok_or("window")?;
    let start: u64 = win[1].parse().map_err(|e| format!("{e}"))?;
    let ref_ctx = LocusRefContext::from_window(&locus, start, win[2].as_bytes())
        .map_err(|e| e.to_string())?;
    let reads = (rows.iter().skip(1).enumerate())
        .map(|(i, r)| crate::genotype::fragment::tests::fixture_read(r, i.to_string().as_bytes()))
        .collect::<Result<Vec<_>, _>>()?;
    let on = GenotypeConfig::default();
    let mut off = on;
    off.short_model.partial_class_min_reads = usize::MAX;
    let call = |cfg: &GenotypeConfig| genotype_locus(&locus, &ref_ctx, &reads, cfg, None);
    Ok((call(&on), call(&off)))
}

/// The voted call equals the vote-free one in every field but the advisory flags it adds.
fn advisory_only(on: &LocusCall, off: &LocusCall) -> Vec<String> {
    let strip = |c: &LocusCall| {
        let mut c = c.clone();
        c.str_flags
            .retain(|f| !f.starts_with(super::PARTIAL_CLASS_FLAG));
        format!("{c:?}")
    };
    assert_eq!(strip(on), strip(off));
    (on.str_flags.iter())
        .filter(|f| !off.str_flags.contains(f))
        .cloned()
        .collect()
}

/// Sim SCA1 se150 sweep-0004 (default 30 + pure 46; no read encloses the 46): tails past the
/// default's `CAT` suggest `pure`, and the call is the vote-free one.
#[test]
fn sca1_pure46_partials_flag_pure_only() -> Result<(), String> {
    let (on, off) = call_both(
        include_str!("../../tests/fixtures/sim/sca1_pure46_se150_s4.tsv"),
        include_str!("../../../../packs/SCA1_ATXN1/pack.json"),
    )?;
    assert_eq!(advisory_only(&on, &off), ["PARTIAL_CLASS_PURE"]);
    assert!(
        on.alleles.iter().all(|a| a.branch_id == "default"),
        "{:?}",
        on.alleles
    );
    Ok(())
}

/// Sim FMR1 se150 sweep-0001 (default 30 + `zero_AGG` 40): `AGG`-free tails suggest it.
#[test]
fn fmr1_zero_agg_partials_flag_zero_agg_only() -> Result<(), String> {
    let (on, off) = call_both(
        include_str!("../../tests/fixtures/sim/fmr1_zero_agg40_se150_s1.tsv"),
        include_str!("../../../../packs/FXS_FMR1/pack.json"),
    )?;
    assert_eq!(advisory_only(&on, &off), ["PARTIAL_CLASS_ZERO_AGG"]);
    Ok(())
}

/// The header line names the class and says the call ignores it.
#[test]
fn partial_class_meta_names_the_class() {
    let m = super::partial_class_meta("PARTIAL_CLASS_PURE");
    assert!(m.starts_with("##tralala_str_flag=<ID=PARTIAL_CLASS_PURE,"));
    assert!(m.contains("class PURE") && m.contains("ignores them"));
}

fn allele(repcn: u32, class: &str) -> crate::genotype::types::CalledAllele {
    crate::genotype::types::CalledAllele {
        repcn,
        ci_lo: repcn,
        ci_hi: repcn,
        allele_bp: 3 * repcn,
        motif_counts: vec![repcn],
        branch_id: class.to_owned(),
        alt_seq: None,
        class_resolved: true,
        purity: None,
        somatic_sd: None,
        cpg_meth: None,
        spread: None,
        km_sized: false,
    }
}

/// [`super::partial_class_flags`] on the SCA1 pack's active branches for `alleles` and voting
/// labels `voted` (class ids, in `(repcn, branch_id)` order).
fn sca1_flags(
    alleles: &[crate::genotype::types::CalledAllele],
    voted: &[&str],
) -> Result<Vec<String>, String> {
    use crate::genotype::fragment::ClassifiedFragments;
    use crate::genotype::params::ShortModelParams;
    let pack = include_str!("../../../../packs/SCA1_ATXN1/pack.json");
    let locus = crate::catalog::load_pack_json(pack, "hg38").map_err(|e| e.to_string())?;
    let frags = ClassifiedFragments::default();
    let p = ShortModelParams::default();
    let branches = crate::genotype::short_grid::select_active_branches(&locus, &frags, &p);
    let idx = |id: &str| {
        (branches.iter())
            .position(|b| b.branch_id == id)
            .ok_or("branch")
    };
    let voted = voted
        .iter()
        .map(|c| idx(c))
        .collect::<Result<Vec<_>, _>>()?;
    Ok(super::partial_class_flags(
        alleles,
        Some(&voted),
        (&branches, &locus),
    ))
}

/// Equal counts on two classes pair by class on both sides: 30 pure / 30 default called in
/// either order against the same voting labels flags nothing; a haploid relabel flags its class.
#[test]
fn partial_class_flags_pair_ties_by_class_and_take_one_allele() -> Result<(), String> {
    let voted = ["default", "pure"];
    let swapped = [allele(30, "pure"), allele(30, "default")];
    assert_eq!(sca1_flags(&swapped, &voted)?, Vec::<String>::new());
    let ordered = [allele(30, "default"), allele(30, "pure")];
    assert_eq!(sca1_flags(&ordered, &voted)?, Vec::<String>::new());
    assert_eq!(
        sca1_flags(&[allele(46, "default")], &["pure"])?,
        ["PARTIAL_CLASS_PURE"]
    );
    assert_eq!(
        sca1_flags(&[allele(46, "pure")], &["pure"])?,
        Vec::<String>::new()
    );
    Ok(())
}
