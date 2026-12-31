//! CI-honest, sex-aware Mendelian pedigree analyzer (`tralala trio`).

#[path = "trio_model.rs"]
mod model;
#[cfg(test)]
#[path = "trio_tests.rs"]
mod tests;

use std::collections::{BTreeMap, BTreeSet};

use crate::catalog::{ChromClass, Karyotype};
pub use model::*;

use ParentOfOrigin as O;
use TrioVerdict as V;
use VntrMutTransmission as M;

type Outcome = (V, O, Option<i64>);

const LQ_FILTERS: &str = "LowGQ,LowSupport,LowDepth,NoReads,NotAssessable,ReferenceMismatch,SatelliteFlank,PoolOnly,PoolShared";

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum SexState {
    Resolved(Karyotype),
    Fallback,
    Missing,
}

#[derive(Debug, Clone)]
struct EffAllele {
    repcn: u32,
    ci_lo: u32,
    ci_hi: Option<u32>,
    branch_id: String,
    class_resolved: bool,
    is_lower_bound: bool,
    lifted_finite: bool,
}

fn parse_sex(sex: Option<&TrioSex>) -> SexState {
    let Some(s) = sex else {
        return SexState::Missing;
    };
    if s.source == "fallback" {
        return SexState::Fallback;
    }
    match s.value.as_str() {
        "XX" => SexState::Resolved(Karyotype::Xx),
        "XY" => SexState::Resolved(Karyotype::Xy),
        "X0" => SexState::Resolved(Karyotype::X0),
        "XXY" => SexState::Resolved(Karyotype::Xxy),
        "XYY" => SexState::Resolved(Karyotype::Xyy),
        "XXX" => SexState::Resolved(Karyotype::Xxx),
        _ => SexState::Missing,
    }
}

fn has_filt(loc: &TrioLocus, pred: impl Fn(&str) -> bool) -> bool {
    loc.filter
        .as_deref()
        .is_some_and(|f| f.split(';').any(pred))
}

fn is_lq(loc: &TrioLocus) -> bool {
    loc.low_support || has_filt(loc, |t| LQ_FILTERS.split(',').any(|q| q == t))
}

fn eff(loc: &TrioLocus) -> Vec<EffAllele> {
    let unres = loc.str_flags.iter().any(|f| f == "CLASS_UNRESOLVED");
    let max_cn = loc.alleles.iter().map(|b| b.repcn).max();
    let lb_m = loc.str_flags.iter().any(|f| f == "LOWER_BOUND_SIZE")
        || has_filt(loc, |t| t == "LowerBound");
    loc.alleles
        .iter()
        .map(|a| {
            let lb = loc.capture_lower_bound
                || loc.both_alleles_ge.is_some()
                || a.ci_hi.is_none()
                || loc.lower_bound_bp.is_some_and(|bp| a.allele_bp > bp)
                || (lb_m && max_cn == Some(a.repcn));
            EffAllele {
                repcn: a.repcn,
                ci_lo: a.ci_lo,
                ci_hi: if lb { None } else { a.ci_hi },
                branch_id: a.branch_id.clone(),
                class_resolved: a.class_resolved && !unres,
                is_lower_bound: lb,
                lifted_finite: lb && a.ci_hi.is_some(),
            }
        })
        .collect()
}

fn fmt_gt_ci(als: &[EffAllele]) -> (String, String) {
    if als.is_empty() {
        return (".".to_owned(), ".".to_owned());
    }
    let gt = als
        .iter()
        .map(|a| {
            if a.is_lower_bound {
                format!("{}+", a.repcn)
            } else {
                a.repcn.to_string()
            }
        })
        .collect::<Vec<_>>()
        .join("/");
    let ci = als
        .iter()
        .map(|a| {
            a.ci_hi.map_or_else(
                || format!("{}-inf", a.ci_lo),
                |h| format!("{}-{h}", a.ci_lo),
            )
        })
        .collect::<Vec<_>>()
        .join("/");
    (gt, ci)
}

fn overlaps(a: &EffAllele, b: &EffAllele) -> bool {
    a.ci_hi.is_none_or(|h| b.ci_lo <= h) && b.ci_hi.is_none_or(|h| a.ci_lo <= h)
}

fn mosaic_hit(a: &EffAllele, mos: &[u32]) -> bool {
    mos.iter()
        .any(|&v| v >= a.ci_lo && a.ci_hi.is_none_or(|h| v <= h))
}

fn delta(p: &EffAllele, par: &EffAllele) -> i64 {
    if overlaps(p, par) {
        0
    } else if let Some(h) = par.ci_hi
        && p.ci_lo > h
    {
        i64::from(p.ci_lo) - i64::from(h)
    } else if let Some(h) = p.ci_hi
        && par.ci_lo > h
    {
        -(i64::from(par.ci_lo) - i64::from(h))
    } else {
        0
    }
}

fn cls_ok(a: &EffAllele, b: &EffAllele) -> bool {
    !a.class_resolved
        || !b.class_resolved
        || a.branch_id.is_empty()
        || b.branch_id.is_empty()
        || a.branch_id == b.branch_id
}

fn push_flag(flags: &mut Vec<String>, name: &str) {
    if !flags.iter().any(|f| f == name) {
        flags.push(name.to_owned());
    }
}

fn karyo(st: SexState, flags: &mut Vec<String>) -> Option<Karyotype> {
    match st {
        SexState::Resolved(k) => Some(k),
        SexState::Fallback => {
            push_flag(flags, "SEX_FALLBACK");
            None
        }
        SexState::Missing => None,
    }
}

fn resolve_chrom_class(
    chrom: &str,
    pos: u64,
    end: u64,
    lens: &BTreeMap<String, u64>,
) -> ChromClass {
    let base = ChromClass::from_chrom_name(chrom);
    let Some(&len) = matches!(base, ChromClass::X | ChromClass::Y)
        .then(|| lens.get(chrom))
        .flatten()
    else {
        return base;
    };
    if base.par_index((pos.saturating_sub(1), end), len).is_some() {
        if base == ChromClass::X {
            ChromClass::Par
        } else {
            ChromClass::ParY
        }
    } else {
        base
    }
}

struct Ctx<'a> {
    p: Option<&'a TrioLocus>,
    m: Option<&'a TrioLocus>,
    f: Option<&'a TrioLocus>,
    ep: Vec<EffAllele>,
    em: Vec<EffAllele>,
    ef: Vec<EffAllele>,
    flags: Vec<String>,
}

impl Ctx<'_> {
    fn eval_haploid(&mut self, use_father: bool, origin: O) -> Outcome {
        let (par, epar) = if use_father {
            (self.f, &self.ef)
        } else {
            (self.m, &self.em)
        };
        let (Some(pl), Some(parl)) = (self.p, par) else {
            return (V::MissingCall, O::None, None);
        };
        if self.ep.is_empty() || epar.is_empty() {
            return (V::MissingCall, O::None, None);
        }
        if pl.biallelic_ridge || parl.biallelic_ridge {
            push_flag(&mut self.flags, "BIALLELIC_RIDGE");
            return (V::UnresolvableBound, origin, None);
        }
        let (pa, mut lb, mut sw) = (&self.ep[0], false, false);
        for ma in epar.iter().filter(|m| overlaps(pa, m)) {
            if pa.is_lower_bound || ma.is_lower_bound {
                lb = true;
            } else if cls_ok(pa, ma) {
                return (V::Concordant, origin, None);
            } else {
                sw = true;
            }
        }
        if lb {
            return (V::UnresolvableBound, origin, None);
        }
        if sw {
            push_flag(&mut self.flags, "CLASS_SWITCH");
            return (V::ClassTransition, origin, None);
        }
        if mosaic_hit(pa, &parl.mosaic_repcn) {
            push_flag(&mut self.flags, "MOSAIC_MATCH");
            return (V::ParentalMosaicTransmission, origin, None);
        }
        if is_lq(pl) || is_lq(parl) {
            return (V::LowQuality, origin, None);
        }
        let d = epar
            .iter()
            .map(|m| delta(pa, m))
            .min_by_key(|x| x.unsigned_abs())
            .unwrap_or(0);
        push_flag(&mut self.flags, "DROPOUT_CAVEAT");
        (V::SizeShiftExceedsCi, origin, Some(d))
    }

    /// An X0 proband's one X comes from either parent: a shift is reported only when neither
    /// parent explains it.
    fn eval_x0(&mut self) -> Outcome {
        let n_flags = self.flags.len();
        let mother = self.eval_haploid(false, O::Maternal);
        if mother.0 == V::Concordant {
            return mother;
        }
        self.flags.truncate(n_flags);
        let father = self.eval_haploid(true, O::Paternal);
        if (mother.0, father.0) == (V::SizeShiftExceedsCi, V::SizeShiftExceedsCi) {
            return (V::SizeShiftExceedsCi, O::None, mother.2);
        }
        if father.0 == V::SizeShiftExceedsCi {
            self.flags.truncate(n_flags);
            return self.eval_haploid(false, O::Maternal);
        }
        father
    }

    fn eval_diploid(&mut self) -> Outcome {
        let (Some(pl), Some(ml), Some(fl)) = (self.p, self.m, self.f) else {
            return (V::MissingCall, O::None, None);
        };
        if self.ep.is_empty() || self.em.is_empty() || self.ef.is_empty() {
            return (V::MissingCall, O::None, None);
        }
        if pl.biallelic_ridge || ml.biallelic_ridge || fl.biallelic_ridge {
            push_flag(&mut self.flags, "BIALLELIC_RIDGE");
            return (V::UnresolvableBound, O::Biparental, None);
        }
        let p = (&self.ep[0], self.ep.get(1).unwrap_or(&self.ep[0]));
        let (mut fin, mut lb, mut sw) = (false, false, false);
        for (pm, pf) in [p, (p.1, p.0)] {
            for ma in self.em.iter().filter(|m| overlaps(pm, m)) {
                for fa in self.ef.iter().filter(|f| overlaps(pf, f)) {
                    if pm.is_lower_bound
                        || pf.is_lower_bound
                        || ma.is_lower_bound
                        || fa.is_lower_bound
                    {
                        lb = true;
                    } else if cls_ok(pm, ma) && cls_ok(pf, fa) {
                        fin = true;
                    } else {
                        sw = true;
                    }
                }
            }
        }
        if fin {
            return (V::Concordant, O::Biparental, None);
        }
        if lb {
            return (V::UnresolvableBound, O::Biparental, None);
        }
        if sw {
            push_flag(&mut self.flags, "CLASS_SWITCH");
            return (V::ClassTransition, O::Biparental, None);
        }
        self.eval_diploid_disc(pl, ml, fl)
    }

    fn eval_diploid_disc(&mut self, pl: &TrioLocus, ml: &TrioLocus, fl: &TrioLocus) -> Outcome {
        let p = (&self.ep[0], self.ep.get(1).unwrap_or(&self.ep[0]));
        for (pm, pf) in [p, (p.1, p.0)] {
            if mosaic_hit(pm, &ml.mosaic_repcn) && self.ef.iter().any(|fa| overlaps(pf, fa)) {
                push_flag(&mut self.flags, "MOSAIC_MATCH");
                return (V::ParentalMosaicTransmission, O::Maternal, None);
            }
            if mosaic_hit(pf, &fl.mosaic_repcn) && self.em.iter().any(|ma| overlaps(pm, ma)) {
                push_flag(&mut self.flags, "MOSAIC_MATCH");
                return (V::ParentalMosaicTransmission, O::Paternal, None);
            }
        }
        if [pl, ml, fl]
            .iter()
            .any(|l| l.str_flags.iter().any(|f| f == "HEMIZYGOUS_SUSPECT"))
        {
            push_flag(&mut self.flags, "HEMIZYGOUS_SUSPECT");
            return (V::PossibleNullOrDropout, O::Ambiguous, None);
        }
        let (mh, fh) = (
            self.em.iter().any(|m| overlaps(p.0, m)),
            self.ef.iter().any(|f| overlaps(p.0, f)),
        );
        if overlaps(p.0, p.1) && (mh ^ fh) {
            push_flag(&mut self.flags, "DROPOUT_PATTERN");
            let o = if mh { O::Maternal } else { O::Paternal };
            return (V::PossibleNullOrDropout, o, None);
        }
        if is_lq(pl) || is_lq(ml) || is_lq(fl) {
            return (V::LowQuality, O::Ambiguous, None);
        }
        let (orig, d) = best_diploid_shift(p, &self.em, &self.ef);
        push_flag(&mut self.flags, "DROPOUT_CAVEAT");
        (V::SizeShiftExceedsCi, orig, Some(d))
    }

    fn eval_sex(&mut self, class: ChromClass, sex: (SexState, SexState, SexState)) -> Outcome {
        let unres = (V::UnresolvableSex, O::None, None);
        let Some(pk) = karyo(sex.0, &mut self.flags) else {
            return unres;
        };
        if class == ChromClass::Y {
            if pk.copies().1 == 0 {
                let v = if self.ep.is_empty() {
                    V::NotApplicable
                } else {
                    V::UnresolvableSex
                };
                return (v, O::None, None);
            }
            return match karyo(sex.2, &mut self.flags) {
                Some(fk) if pk.copies().1 == 1 && fk.copies().1 >= 1 => {
                    self.eval_haploid(true, O::Paternal)
                }
                _ => unres,
            };
        }
        let Some(mk) = karyo(sex.1, &mut self.flags) else {
            return unres;
        };
        if mk.copies().0 == 0 {
            return unres;
        }
        match pk {
            Karyotype::Xy => self.eval_haploid(false, O::Maternal),
            Karyotype::X0 => self.eval_x0(),
            Karyotype::Xx => match karyo(sex.2, &mut self.flags) {
                Some(fk) if fk.copies().0 == 1 => self.eval_diploid(),
                _ => unres,
            },
            Karyotype::Xxy | Karyotype::Xyy | Karyotype::Xxx => unres,
        }
    }

    fn eval_vntrmut(&mut self) -> M {
        let (ps, ms, fs) = (vmut_st(self.p), vmut_st(self.m), vmut_st(self.f));
        if ps == "not_evaluated" && ms == "not_evaluated" && fs == "not_evaluated" {
            return M::NotEvaluated;
        }
        if ps == "inconclusive" {
            return M::Inconclusive;
        }
        let (pn, mn, fnm) = (vmut_names(self.p), vmut_names(self.m), vmut_names(self.f));
        if ps == "detected" && !pn.is_empty() {
            for name in &pn {
                push_flag(&mut self.flags, &format!("VNTRMUT:{name}"));
            }
            return match (
                pn.iter().any(|n| mn.contains(n)),
                pn.iter().any(|n| fnm.contains(n)),
            ) {
                (true, true) => M::BiparentalTransmission,
                (true, false) => M::MaternalTransmission,
                (false, true) => M::PaternalTransmission,
                (false, false) if ms == "not_detected" && fs == "not_detected" => {
                    M::ProbandOnlyVmut
                }
                (false, false) => M::UnresolvableParentalVmut,
            };
        }
        if ps == "not_detected" {
            return if ms == "detected" || fs == "detected" {
                M::NotTransmitted
            } else {
                M::ConcordantAbsent
            };
        }
        M::NotEvaluated
    }
}

fn vmut_st(l: Option<&TrioLocus>) -> &str {
    l.and_then(|x| x.repeat_mut.as_ref())
        .map_or("not_evaluated", |r| r.status.as_str())
}

fn vmut_names(l: Option<&TrioLocus>) -> BTreeSet<String> {
    l.and_then(|x| x.repeat_mut.as_ref())
        .map(|r| r.calls.iter().map(|c| c.canonical_name.clone()).collect())
        .unwrap_or_default()
}

fn best_diploid_shift(p: (&EffAllele, &EffAllele), em: &[EffAllele], ef: &[EffAllele]) -> (O, i64) {
    let mut best: Option<(u64, O, i64)> = None;
    for (pm, pf) in [p, (p.1, p.0)] {
        for ma in em {
            let dm = delta(pm, ma);
            for fa in ef {
                let df = delta(pf, fa);
                let cost = dm.unsigned_abs() + df.unsigned_abs();
                let (orig, d) = match (dm == 0, df == 0) {
                    (true, false) => (O::Paternal, df),
                    (false, true) => (O::Maternal, dm),
                    _ => (
                        O::Ambiguous,
                        if dm.unsigned_abs() >= df.unsigned_abs() {
                            dm
                        } else {
                            df
                        },
                    ),
                };
                if best.is_none_or(|b| cost < b.0) {
                    best = Some((cost, orig, d));
                }
            }
        }
    }
    best.map_or((O::Ambiguous, 0), |(_, o, d)| (o, d))
}

fn eval_locus(
    id: &str,
    sex: (SexState, SexState, SexState),
    (p, m, f): (Option<&TrioLocus>, Option<&TrioLocus>, Option<&TrioLocus>),
    lens: &BTreeMap<String, u64>,
    packs: &BTreeMap<String, TrioPackMeta>,
) -> TrioRow {
    let anchor = p.or(m).or(f);
    let chrom = anchor.map_or("", |l| l.chrom.as_str()).to_owned();
    let (pos, end) = anchor.map_or((0, 0), |l| (l.pos_1based, l.end_1based));
    let chrom_class = resolve_chrom_class(&chrom, pos, end, lens);
    let gene = packs
        .get(id)
        .and_then(|x| x.gene.as_deref())
        .or_else(|| anchor.and_then(|l| l.pack_gene.as_deref()))
        .unwrap_or(".")
        .to_owned();
    let (ep, em, ef) = (
        p.map(eff).unwrap_or_default(),
        m.map(eff).unwrap_or_default(),
        f.map(eff).unwrap_or_default(),
    );
    let mut flags = Vec::new();
    if ep.iter().chain(&em).chain(&ef).any(|a| a.lifted_finite) {
        flags.push("LOWER_BOUND_LIFTED".to_owned());
    }
    let mut ctx = Ctx {
        p,
        m,
        f,
        ep,
        em,
        ef,
        flags,
    };
    let par_u = [p, m, f].into_iter().flatten().any(|l| {
        l.str_flags.iter().any(|x| x == "PAR_UNRESOLVED") || has_filt(l, |t| t == "ParUnresolved")
    });
    let (verdict, parent_of_origin, delta_units) = if par_u {
        push_flag(&mut ctx.flags, "PAR_UNRESOLVED");
        (V::UnresolvableBound, O::None, None)
    } else {
        match chrom_class {
            ChromClass::Autosome | ChromClass::Par => ctx.eval_diploid(),
            ChromClass::X | ChromClass::Y => ctx.eval_sex(chrom_class, sex),
            ChromClass::Mt => ctx.eval_haploid(false, O::Maternal),
            ChromClass::ParY | ChromClass::SplitParX | ChromClass::SplitParY => {
                (V::UnresolvableBound, O::None, None)
            }
        }
    };
    let vntrmut_transmission = ctx.eval_vntrmut();
    TrioRow {
        locus_id: id.to_owned(),
        chrom,
        pos_1based: pos,
        chrom_class,
        gene,
        proband: fmt_gt_ci(&ctx.ep),
        mother: fmt_gt_ci(&ctx.em),
        father: fmt_gt_ci(&ctx.ef),
        verdict,
        parent_of_origin,
        delta_units,
        vntrmut_transmission,
        flags: ctx.flags,
    }
}

fn collect_contigs(docs: [&TrioCallDoc; 3]) -> (BTreeMap<String, u64>, BTreeMap<String, usize>) {
    let (mut lens, mut rank) = (BTreeMap::new(), BTreeMap::new());
    for doc in docs {
        for (name, len) in &doc.contigs {
            lens.entry(name.clone()).or_insert(*len);
            let next = rank.len();
            rank.entry(name.clone()).or_insert(next);
        }
    }
    (lens, rank)
}

fn index_loci(d: &TrioCallDoc) -> BTreeMap<&str, &TrioLocus> {
    d.loci.iter().map(|l| (l.locus_id.as_str(), l)).collect()
}

/// Analyzes a proband/mother/father trio across the union of called loci.
#[must_use]
pub fn analyze_trio(
    proband: &TrioCallDoc,
    mother: &TrioCallDoc,
    father: &TrioCallDoc,
    packs: &BTreeMap<String, TrioPackMeta>,
) -> Vec<TrioRow> {
    let (lens, rank) = collect_contigs([proband, mother, father]);
    let (pm, mm, fm) = (index_loci(proband), index_loci(mother), index_loci(father));
    let ids: BTreeSet<&str> = pm
        .keys()
        .chain(mm.keys())
        .chain(fm.keys())
        .copied()
        .collect();
    let sex = (
        parse_sex(proband.sex.as_ref()),
        parse_sex(mother.sex.as_ref()),
        parse_sex(father.sex.as_ref()),
    );
    let mut rows: Vec<TrioRow> = ids
        .into_iter()
        .map(|id| {
            let loci = (
                pm.get(id).copied(),
                mm.get(id).copied(),
                fm.get(id).copied(),
            );
            eval_locus(id, sex, loci, &lens, packs)
        })
        .collect();
    rows.sort_by(|a, b| {
        let ra = rank.get(&a.chrom).copied().unwrap_or(usize::MAX);
        let rb = rank.get(&b.chrom).copied().unwrap_or(usize::MAX);
        (ra, &a.chrom, a.pos_1based, &a.locus_id).cmp(&(rb, &b.chrom, b.pos_1based, &b.locus_id))
    });
    rows
}
