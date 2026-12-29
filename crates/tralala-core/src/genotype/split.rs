//! Catalogue loci split at long interior literals and genotyped per repeat tract.
//!
//! A `(BGC)n<84 bp>(BGC)n` locus (ARX) is longer than a read, so no read encloses it and the
//! call sat on the partial-read lower bound (reseq2 159/168 bp called 132/132). Each tract fits
//! a read with the literal as its flank, as ExpansionHunter genotypes such segments; the tract
//! calls are summed back into the parent call.

use crate::catalog::{LocusSpec, parse_trgt_catalog};
use crate::genotype::types::{
    CalledAllele, EvidenceCounts, LocusCall, LocusJob, LocusRefContext, sort_coupled_alleles,
};
use crate::repeat_mut::RepeatMutReport;

/// One repeat tract of a split locus.
pub(crate) struct TractPart {
    pub(crate) locus: LocusSpec,
    pub(crate) ref_ctx: LocusRefContext,
}

/// `(MOTIFS)n` groups and literals of a TRGT `STRUC`, or `None` if it does not parse.
pub(crate) fn struc_tokens(struc: &str) -> Option<Vec<(bool, &str)>> {
    let mut out = Vec::new();
    let mut rest = struc;
    while !rest.is_empty() {
        if let Some(r) = rest.strip_prefix('(') {
            let close = r.find(")n")?;
            out.push((true, &rest[..close + 3]));
            rest = &r[close + 2..];
        } else {
            let lit = rest.find('(').unwrap_or(rest.len());
            out.push((false, &rest[..lit]));
            rest = &rest[lit..];
        }
    }
    Some(out)
}

/// Repeat tracts of a catalogue locus between literals of at least `min_literal_bp`, with
/// the literals between them; `None` when the locus does not split (packs keep their own model).
pub(crate) fn split_at_long_literals(
    locus: &LocusSpec,
    ctx: &LocusRefContext,
    min_literal_bp: usize,
) -> Option<(Vec<TractPart>, Vec<Vec<u8>>)> {
    if locus.pack_gene.is_some() {
        return None;
    }
    let mut groups: Vec<Vec<&str>> = vec![Vec::new()];
    let mut literals: Vec<Vec<u8>> = Vec::new();
    for (is_rep, text) in struc_tokens(&locus.struc_summary)? {
        if !is_rep && text.len() >= min_literal_bp {
            literals.push(text.as_bytes().to_vec());
            groups.push(Vec::new());
        } else {
            groups.last_mut()?.push(text);
        }
    }
    if literals.is_empty() || groups.iter().any(|g| !g.iter().any(|t| t.starts_with('('))) {
        return None;
    }
    let off = usize::try_from(locus.start0.checked_sub(ctx.win_start0)?).ok()?;
    let len = usize::try_from(locus.end.checked_sub(locus.start0)?).ok()?;
    let region = ctx.ref_window.get(off..off + len)?;
    let mut bounds = vec![0_usize];
    for lit in &literals {
        let from = *bounds.last()?;
        let at = from + unique_find(region.get(from..)?, lit)?;
        bounds.extend([at, at + lit.len()]);
    }
    bounds.push(len);
    let parts = groups
        .iter()
        .enumerate()
        .map(|(k, g)| tract_part(locus, ctx, (bounds[2 * k], bounds[2 * k + 1]), (k, g)))
        .collect::<Option<Vec<_>>>()?;
    Some((parts, literals))
}

fn unique_find(hay: &[u8], needle: &[u8]) -> Option<usize> {
    let mut hits = hay
        .windows(needle.len())
        .enumerate()
        .filter(|(_, w)| *w == needle);
    let first = hits.next()?.0;
    hits.next().is_none().then_some(first)
}

fn tract_part(
    locus: &LocusSpec,
    ctx: &LocusRefContext,
    (s, e): (usize, usize),
    (k, group): (usize, &[&str]),
) -> Option<TractPart> {
    let mut motifs: Vec<&str> = Vec::new();
    for t in group.iter().filter(|t| t.starts_with('(')) {
        for m in t.trim_start_matches('(').trim_end_matches(")n").split(',') {
            if !motifs.contains(&m) {
                motifs.push(m);
            }
        }
    }
    let line = format!(
        "{}\t{}\t{}\tID={}#{};MOTIFS={};STRUC={}\n",
        locus.chrom,
        locus.start0 + u64::try_from(s).ok()?,
        locus.start0 + u64::try_from(e).ok()?,
        locus.id,
        k + 1,
        motifs.join(","),
        group.concat()
    );
    let sub = parse_trgt_catalog(&line).ok()?.into_iter().next()?;
    let ref_ctx = LocusRefContext::from_window(&sub, ctx.win_start0, &ctx.ref_window).ok()?;
    Some(TractPart {
        locus: sub,
        ref_ctx,
    })
}

/// Sums `tracts` into `n` alleles; when `trans` is true on a diploid 2-tract split, pairs
/// tract 0's allele `i` with tract 1's allele `1 - i`.
fn pair_tracts(
    n: usize,
    tracts: &[LocusCall],
    literals: &[Vec<u8>],
    motifs: &[Vec<u8>],
    (lit_bp, trans): (u32, bool),
) -> Vec<CalledAllele> {
    let mut alleles: Vec<CalledAllele> = (0..n)
        .map(|i| {
            let mut a = empty_allele(lit_bp, motifs.len());
            for (k, t) in tracts.iter().enumerate() {
                let idx = if trans && k == 1 { 1 - i } else { i };
                add_tract_allele(
                    &mut a,
                    (&t.alleles[idx], &t.motifs_ref),
                    motifs,
                    literals.get(k),
                );
            }
            a
        })
        .collect();
    sort_coupled_alleles(&mut alleles);
    alleles
}

/// Whether `alleles`' shortest-bp allele(s) match `phased_short`.
fn matches_phased_short(alleles: &[CalledAllele], phased_short: &[u32]) -> bool {
    let Some(min_bp) = alleles.iter().map(|a| a.allele_bp).min() else {
        return false;
    };
    alleles
        .iter()
        .any(|a| a.allele_bp == min_bp && a.motif_counts == phased_short)
}

/// The parent call from per-tract calls: allele `i` of every tract summed in sorted order with
/// the literals between them (or trans-paired `(0+1, 1+0)` for a diploid 2-tract split when
/// `phased_short` proves that pairing); GQ is the weakest tract's. With two or more het tracts
/// and no matching `phased_short`, GQ is capped at `unphased_gq`, the call is flagged
/// low-support, and each CI spans both pairings. `None` if a tract call has another ploidy.
pub(crate) fn merge_tract_calls(
    job: &LocusJob<'_>,
    tracts: &[LocusCall],
    literals: &[Vec<u8>],
    (unphased_gq, phased_short): (u32, Option<&[u32]>),
) -> Option<LocusCall> {
    let n = job.ploidy;
    if tracts.is_empty() || tracts.iter().any(|t| t.alleles.len() != n) {
        return None;
    }
    let motifs = &job.locus.motifs_ref_oriented;
    let lit_bp: u32 = literals
        .iter()
        .map(|l| u32::try_from(l.len()).unwrap_or(0))
        .sum();
    let mut alleles = pair_tracts(n, tracts, literals, motifs, (lit_bp, false));
    let mut trans = false;
    if n == 2
        && tracts.len() == 2
        && let Some(mc) = phased_short
        && !matches_phased_short(&alleles, mc)
    {
        let swapped = pair_tracts(n, tracts, literals, motifs, (lit_bp, true));
        if matches_phased_short(&swapped, mc) {
            alleles = swapped;
            trans = true;
        }
    }
    let het_tracts = tracts
        .iter()
        .filter(|t| t.alleles.iter().any(|a| a.repcn != t.alleles[0].repcn))
        .count();
    let unphased =
        het_tracts >= 2 && phased_short.is_none_or(|mc| !matches_phased_short(&alleles, mc));
    let mut gq = tracts.iter().map(|t| t.gq).min().unwrap_or(0);
    if unphased {
        gq = gq.min(unphased_gq);
        let lo: u32 = tracts
            .iter()
            .filter_map(|t| t.alleles.iter().map(|a| a.ci_lo).min())
            .sum();
        let hi = (tracts.iter())
            .filter_map(|t| t.alleles.iter().map(|a| a.ci_hi).max())
            .fold(0, u32::saturating_add);
        for a in &mut alleles {
            (a.ci_lo, a.ci_hi) = (lo.min(a.repcn), hi.max(a.repcn));
        }
    }
    let ridge = tracts.iter().any(|t| t.biallelic_ridge);
    let mut call = job.finish_call(
        alleles,
        (gq, ridge),
        RepeatMutReport::default(),
        max_counts(tracts),
    );
    call.capture_lower_bound = tracts.iter().any(|t| t.capture_lower_bound);
    call.lower_bound_bp = tract_lower_bound(tracts, lit_bp, trans);
    call.low_support = unphased || tracts.iter().any(|t| t.low_support);
    Some(call)
}

/// [`merged_lower_bound`] of tract calls whose allele `i` merge (with `lit_bp` of literals;
/// `trans` swaps tract 1's alleles on a diploid 2-tract split).
fn tract_lower_bound(tracts: &[LocusCall], lit_bp: u32, trans: bool) -> Option<u32> {
    let n = tracts.first().map_or(0, |t| t.alleles.len());
    let idx = |k: usize, i: usize| if trans && k == 1 { 1 - i } else { i };
    let bp =
        |t: &LocusCall, k: usize, i: usize| t.alleles.get(idx(k, i)).map_or(0, |a| a.allele_bp);
    let merged: Vec<u32> = (0..n)
        .map(|i| {
            lit_bp
                + tracts
                    .iter()
                    .enumerate()
                    .map(|(k, t)| bp(t, k, i))
                    .sum::<u32>()
        })
        .collect();
    let open: Vec<(Option<u32>, Vec<u32>)> = (tracts.iter().enumerate())
        .map(|(k, t)| (t.lower_bound_bp, (0..n).map(|i| bp(t, k, i)).collect()))
        .collect();
    merged_lower_bound(&open, &merged)
}

/// `lower_bound_bp` of the merged call: just below the shortest merged allele holding an open
/// tract allele (`(tract lower_bound_bp, tract allele bp)`, alleles in `merged_bp` order), or
/// `None` when a merged allele with no open tract allele is as long.
fn merged_lower_bound(tracts: &[(Option<u32>, Vec<u32>)], merged_bp: &[u32]) -> Option<u32> {
    let open = |i: usize| {
        (tracts.iter()).any(|(lb, bps)| lb.zip(bps.get(i)).is_some_and(|(lb, &bp)| bp > lb))
    };
    let (opened, closed): (Vec<_>, Vec<_>) =
        (merged_bp.iter().enumerate()).partition(|(i, _)| open(*i));
    let bound = opened.iter().map(|&(_, &bp)| bp).min()?.saturating_sub(1);
    closed.iter().all(|&(_, &bp)| bp <= bound).then_some(bound)
}

fn empty_allele(allele_bp: u32, n_motifs: usize) -> CalledAllele {
    CalledAllele {
        repcn: 0,
        ci_lo: 0,
        ci_hi: 0,
        allele_bp,
        motif_counts: vec![0; n_motifs],
        branch_id: "default".to_owned(),
        alt_seq: Some(Vec::new()),
        class_resolved: true,
        purity: None,
        somatic_sd: None,
        cpg_meth: None,
        spread: None,
        km_sized: false,
    }
}

/// Per-field max over tracts: a read enclosing the whole locus counts in every tract, so a sum
/// would double the reported depth.
fn max_counts(tracts: &[LocusCall]) -> EvidenceCounts {
    let mut c = EvidenceCounts::default();
    for t in tracts {
        let r = &t.read_counts;
        c.enclosing = c.enclosing.max(r.enclosing);
        c.spanning_pairs = c.spanning_pairs.max(r.spanning_pairs);
        c.flanking_partial = c.flanking_partial.max(r.flanking_partial);
        c.anchored_irr = c.anchored_irr.max(r.anchored_irr);
        c.paired_irr = c.paired_irr.max(r.paired_irr);
        c.censored_long = c.censored_long.max(r.censored_long);
        c.placed_long = c.placed_long.max(r.placed_long);
    }
    c
}

fn add_tract_allele(
    acc: &mut CalledAllele,
    (t, t_motifs): (&CalledAllele, &[Vec<u8>]),
    motifs: &[Vec<u8>],
    lit_after: Option<&Vec<u8>>,
) {
    acc.repcn += t.repcn;
    acc.ci_lo += t.ci_lo;
    acc.ci_hi = acc.ci_hi.saturating_add(t.ci_hi);
    acc.allele_bp += t.allele_bp;
    // An unknown tract split (empty) leaves the whole split unknown, not a partial sum.
    if t.motif_counts.is_empty() {
        acc.motif_counts.clear();
    }
    for (m, &c) in t_motifs.iter().zip(&t.motif_counts) {
        if let Some(j) = motifs.iter().position(|x| x == m)
            && let Some(acc_c) = acc.motif_counts.get_mut(j)
        {
            *acc_c += c;
        }
    }
    acc.alt_seq = match (acc.alt_seq.take(), &t.alt_seq) {
        (Some(mut seq), Some(body)) => {
            seq.extend_from_slice(body);
            seq.extend_from_slice(lit_after.map_or(&[][..], Vec::as_slice));
            Some(seq)
        }
        _ => None,
    };
}

#[cfg(test)]
mod tests {
    use super::{add_tract_allele, empty_allele, merged_lower_bound, split_at_long_literals};

    /// ARX `(GCG)n` + 84 bp + `(GCG)n`: tract 1's 180 bp allele past 150 bp reads is open; the
    /// merged normal allele (tract 1's 30 bp + literal + tract 2's 60 bp = 174 bp) is not.
    #[test]
    fn only_merged_alleles_holding_an_open_tract_allele_are_open() {
        let tracts = [(Some(150), vec![30, 180]), (None, vec![60, 60])];
        assert_eq!(merged_lower_bound(&tracts, &[174, 324]), Some(323));
        assert_eq!(
            merged_lower_bound(&[(None, vec![30, 180])], &[30, 180]),
            None
        );
        // No threshold separates an open 200 bp allele from a closed 250 bp one.
        let crossed = [(Some(150), vec![20, 160]), (None, vec![230, 40])];
        assert_eq!(merged_lower_bound(&crossed, &[250, 200]), None);
    }
    use crate::catalog::parse_trgt_catalog;
    use crate::genotype::types::LocusRefContext;

    const LIT: &str = "CCCTGCGCCGTCCGGCCGTTCCCCGGGC";

    fn split_count(body: &str) -> Result<Option<usize>, String> {
        let flank = "ACGTTGCA".repeat(40);
        let bed = format!(
            "chr1\t320\t{}\tID=S;MOTIFS=GCC;STRUC=(GCC)n{LIT}(GCC)n\n",
            320 + body.len()
        );
        let locus = parse_trgt_catalog(&bed)
            .map_err(|e| e.to_string())?
            .remove(0);
        let window = format!("{flank}{body}{flank}");
        let ctx = LocusRefContext::from_window(&locus, 0, window.as_bytes())
            .map_err(|e| e.to_string())?;
        Ok(split_at_long_literals(&locus, &ctx, 20).map(|(parts, _)| parts.len()))
    }

    /// The literal must occur exactly once in the reference span, or the locus is not split.
    #[test]
    fn split_needs_the_literal_once() -> Result<(), String> {
        let gcc = "GCC".repeat(6);
        assert_eq!(split_count(&format!("{gcc}{LIT}{gcc}"))?, Some(2));
        assert_eq!(
            split_count(&format!("{gcc}{gcc}{gcc}"))?,
            None,
            "literal absent"
        );
        assert_eq!(
            split_count(&format!("{gcc}{LIT}{LIT}{gcc}"))?,
            None,
            "literal twice"
        );
        Ok(())
    }

    /// A tract whose split is unknown (empty `MC`) leaves the merged allele's split unknown,
    /// not a partial sum.
    #[test]
    fn an_unknown_tract_split_makes_the_merged_split_unknown() {
        let motifs = [b"CAG".to_vec(), b"CCG".to_vec()];
        let mut acc = empty_allele(0, 2);
        let mut t = empty_allele(30, 2);
        (t.repcn, t.motif_counts) = (10, vec![10, 0]);
        add_tract_allele(&mut acc, (&t, &motifs), &motifs, None);
        assert_eq!(acc.motif_counts, vec![10, 0]);
        t.motif_counts = Vec::new();
        add_tract_allele(&mut acc, (&t, &motifs), &motifs, None);
        assert_eq!(acc.motif_counts, Vec::<u32>::new());
        t.motif_counts = vec![0, 5];
        add_tract_allele(&mut acc, (&t, &motifs), &motifs, None);
        assert_eq!(acc.motif_counts, Vec::<u32>::new());
    }
}
