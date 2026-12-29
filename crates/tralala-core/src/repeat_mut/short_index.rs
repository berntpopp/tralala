//! Markov-chain dimer `k`-mer index compiler (`catalog` + bounded `novel` frame-rule tier).

use rustc_hash::{FxHashMap, FxHashSet};

use crate::catalog::{CompiledSegment, IntraUnitVariant, LocusSpec, UnitDef};
use crate::num::usize_to_f64;
use crate::repeat_mut::edit_norm::canonicalize_unit_mutation;
use crate::repeat_mut::short_kmer_scan::{
    BuildEnv, add_bucketed_control_homopolymers, build_boundary_groups, build_minus_one_seq,
    collect_unit_mut_kmers, collect_wt_and_decoy_filter, compute_chain_topology, dedup_unit_slices,
    push_mut_template, register_wt_and_minus_for_unit, tag_interior_wt_kmers,
};
use crate::repeat_mut::short_tpl::{MutantUnitTemplate, UnitFlankBank};
use crate::repeat_mut::{VntrMutTier, VntrMutationCall};
use crate::seq::for_each_canonical_kmer;

/// Number of homopolymer run-length buckets (`0..=8`, clamping `>= 8` to `8`).
pub(crate) const NUM_RUN_BUCKETS: usize = 9;

/// Role assigned to a canonical `k`-mer inside [`ShortRepeatMutIndex`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum ShortKmerRole {
    Boundary(u16),
    Mutant {
        hyp_idx: u16,
        ctx_idx: u16,
    },
    HeadMutant {
        hyp_idx: u16,
        idx_is_rc: bool,
    },
    WildType {
        hyp_idx: u16,
        idx_is_rc: bool,
        interior: bool,
    },
    MinusSlip(u16),
    ControlPlus(u8),
    ControlWt(u8),
}

/// Read-only view of [`ShortRepeatMutIndex::kmer_roles`] with per-call `HeadEdit` additions and
/// reference-novel masks stored in a small sparse overlay (no full `kmer_roles` deep clone).
pub(crate) struct RoleOverlay<'a> {
    base: &'a FxHashMap<u64, Vec<ShortKmerRole>>,
    overrides: FxHashMap<u64, Vec<ShortKmerRole>>,
}

impl RoleOverlay<'_> {
    #[inline]
    pub(crate) fn get(&self, km: u64) -> Option<&[ShortKmerRole]> {
        self.overrides
            .get(&km)
            .or_else(|| self.base.get(&km))
            .map(Vec::as_slice)
    }
}

/// Compiled hypothesis metadata for either a cataloged or novel frame-rule mutation.
#[derive(Debug, Clone)]
pub(crate) struct CompiledMutHypothesis {
    pub(crate) canonical_name: String,
    pub(crate) catalog_id: Option<String>,
    pub(crate) tier: VntrMutTier,
    pub(crate) unit_symbol: String,
    pub(crate) pos_1based: u32,
    pub(crate) net_len: i32,
    pub(crate) run_bucket: u8,
    pub(crate) is_pathogenic: bool,
    pub(crate) avg_mut_windows: f64,
    /// Novel insertion at a unit edge: the same DNA as its twin in the adjacent unit (#29).
    pub(crate) junction: Option<JunctionIns>,
}

/// Bases inserted after a unit's last base (`end`) or before its first (`head`, `!end`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct JunctionIns {
    pub(crate) unit: usize,
    pub(crate) end: bool,
    pub(crate) ins: Vec<u8>,
}

impl JunctionIns {
    fn of(unit: usize, wt: &[u8], m_seq: &[u8]) -> Option<Self> {
        let n = m_seq.len().checked_sub(wt.len()).filter(|&n| n > 0)?;
        let (end, ins) = if m_seq.starts_with(wt) {
            (true, &m_seq[wt.len()..])
        } else if m_seq.ends_with(wt) {
            (false, &m_seq[..n])
        } else {
            return None;
        };
        Some(Self {
            unit,
            end,
            ins: ins.to_vec(),
        })
    }
}

/// A catalogued edit in a unit no other unit precedes: reads join it to the reference 5' flank,
/// which the index does not hold, so its junction `k`-mers are built per call (#79).
#[derive(Debug, Clone)]
pub(crate) struct HeadEdit {
    pub(crate) hyp_idx: u16,
    pub(crate) wt_seq: Vec<u8>,
    pub(crate) mut_seq: Vec<u8>,
    pub(crate) heads: Vec<Vec<u8>>,
}

/// Precompiled short-read diagnostic `k`-mer index for `LocusSpec`.
#[derive(Debug, Clone)]
pub struct ShortRepeatMutIndex {
    pub(crate) k: usize,
    pub(crate) kmer_roles: FxHashMap<u64, Vec<ShortKmerRole>>,
    pub(crate) templates: Vec<MutantUnitTemplate>,
    pub(crate) flanks: UnitFlankBank,
    pub(crate) num_boundary_groups: usize,
    pub(crate) avg_boundary_windows: f64,
    pub(crate) hypotheses: Vec<CompiledMutHypothesis>,
    pub(crate) num_novel_hypotheses: usize,
    pub(crate) head_edits: Vec<HeadEdit>,
    pub(crate) filter_set: FxHashSet<u64>,
    pub(crate) interior_wt_frac: Option<f64>,
    /// The primary repeat's id and the units its novel tier searches.
    novel_seg: (String, Vec<bool>),
    valid_next: Vec<Vec<usize>>,
}

fn find_primary_repeat(locus: &LocusSpec) -> Option<&CompiledSegment> {
    locus
        .branches
        .first()?
        .segments
        .iter()
        .find(|s| matches!(s, CompiledSegment::Repeat { .. }))
}

fn unit_flanks_for_hit(
    u_i: usize,
    (has_prev, has_next): (bool, bool),
    env: &BuildEnv<'_>,
) -> (Vec<Vec<u8>>, Vec<Vec<u8>>) {
    let pick = |ok: bool, dedup: &[Vec<Vec<u8>>], all: &[Vec<u8>]| {
        if !ok {
            Vec::new()
        } else if env.topo.cyclic[u_i] {
            dedup[u_i].clone()
        } else {
            all.to_vec()
        }
    };
    (
        pick(has_prev, &env.dedup_tails, &env.all_tails),
        pick(has_next, &env.dedup_heads, &env.all_heads),
    )
}

fn register_catalog_unit_hit(
    var: &IntraUnitVariant,
    u_i: usize,
    hyp_idx: u16,
    env: &mut BuildEnv<'_>,
    seen_mut_seqs: &mut FxHashSet<(usize, Vec<u8>)>,
) -> Option<(String, String, u32, u8, f64)> {
    let u_sym = env.units[u_i].symbol.clone();
    let u_seq = env.units[u_i].seq.clone();
    let u_mut = var.apply_to_unit(&u_seq).ok()?;
    if !seen_mut_seqs.insert((u_i, u_mut.clone())) {
        return None;
    }
    let canon = canonicalize_unit_mutation(&u_sym, &u_seq, u_mut.clone())?;
    let first_only = var.allowed_indices.as_deref() == Some(&[1][..]);
    let (has_prev, has_next) = (
        !first_only && env.topo.has_prev[u_i],
        env.topo.has_next[u_i],
    );
    let (tails, heads) = unit_flanks_for_hit(u_i, (has_prev, has_next), env);
    let bounds = (canon.diff_left0, canon.diff_right0);
    let (kmers, avg_w) = collect_unit_mut_kmers(&canon.mut_seq, bounds, &tails, &heads, env);
    if kmers.is_empty() && has_prev {
        return None;
    }
    let u_minus = build_minus_one_seq(&u_seq, canon.diff_left0, var.net_len, &canon.mut_seq);
    let p0 = canon.pos_1based.saturating_sub(1) as usize;
    register_wt_and_minus_for_unit(
        hyp_idx,
        &u_seq,
        p0,
        u_minus.as_deref(),
        (&tails, &heads, env),
    );
    if !has_prev {
        env.head_edits.push(HeadEdit {
            hyp_idx,
            wt_seq: u_seq,
            mut_seq: u_mut,
            heads,
        });
    }
    if !kmers.is_empty() {
        let tpl = MutantUnitTemplate::new(canon.mut_seq, bounds, has_prev, has_next);
        push_mut_template(env, hyp_idx, tpl, kmers);
    }
    Some((
        canon.canonical_name,
        u_sym,
        canon.pos_1based,
        canon.homopolymer_run_len.min(8),
        avg_w,
    ))
}

fn mask_benign_var_kmers(
    var: &IntraUnitVariant,
    env: &mut BuildEnv<'_>,
    seen_mut_seqs: &mut FxHashSet<(usize, Vec<u8>)>,
) {
    let mut tri = Vec::with_capacity(2 * env.k + 96);
    for (u_i, u) in env.units.iter().enumerate() {
        if var.allowed_units.iter().any(|a| a == &u.symbol)
            && let Ok(m_seq) = var.apply_to_unit(&u.seq)
        {
            for tail in &env.dedup_tails[u_i] {
                for head in &env.dedup_heads[u_i] {
                    tri.clear();
                    tri.extend_from_slice(tail);
                    tri.extend_from_slice(&m_seq);
                    tri.extend_from_slice(head);
                    for_each_canonical_kmer(&tri, env.k, |_, km, _| {
                        env.filter_set.insert(km);
                    });
                }
            }
            seen_mut_seqs.insert((u_i, m_seq));
        }
    }
}

fn register_catalog_variants(
    locus: &LocusSpec,
    env: &mut BuildEnv<'_>,
    seen_mut_seqs: &mut FxHashSet<(usize, Vec<u8>)>,
    hyps: &mut Vec<CompiledMutHypothesis>,
) {
    let mut cat_vars: Vec<&IntraUnitVariant> = locus.variants.iter().collect();
    cat_vars.sort_by_key(|v| (v.is_frameshift, v.allowed_units.len(), v.id.as_str()));
    for var in cat_vars {
        if !var.is_frameshift {
            mask_benign_var_kmers(var, env, seen_mut_seqs);
            continue;
        }
        let hyp_idx = u16::try_from(hyps.len()).unwrap_or(0);
        let (mut win_acc, mut win_n) = (0.0_f64, 0_usize);
        let mut rep_meta: Option<(String, String, u32, u8)> = None;
        for u_i in 0..env.units.len() {
            if !var
                .allowed_units
                .iter()
                .any(|a| a == &env.units[u_i].symbol)
            {
                continue;
            }
            if let Some((cname, usym, pos1, rbuck, avg_w)) =
                register_catalog_unit_hit(var, u_i, hyp_idx, env, seen_mut_seqs)
            {
                win_acc += avg_w;
                win_n += 1;
                if rep_meta.is_none() || usym == "X" {
                    rep_meta = Some((cname, usym, pos1, rbuck));
                }
            }
        }
        if let Some((cname, usym, pos1, rbuck)) = rep_meta {
            hyps.push(CompiledMutHypothesis {
                canonical_name: cname,
                catalog_id: Some(var.id.clone()),
                tier: VntrMutTier::Catalog,
                unit_symbol: usym,
                pos_1based: pos1,
                net_len: var.net_len,
                run_bucket: rbuck,
                is_pathogenic: locus.is_pathogenic_variant(var, 1),
                avg_mut_windows: win_acc / usize_to_f64(win_n.max(1)),
                junction: None,
            });
        } else {
            forget_hypothesis(hyp_idx, env);
        }
    }
}

/// Drops what an unregistered hypothesis left under its index: the next one takes that index and
/// would count this one's wild-type and minus-slip `k`-mers as its own.
fn forget_hypothesis(idx: u16, env: &mut BuildEnv<'_>) {
    for roles in env.roles.values_mut() {
        roles.retain(|r| {
            !matches!(r, ShortKmerRole::Mutant { hyp_idx, .. }
                | ShortKmerRole::HeadMutant { hyp_idx, .. }
                | ShortKmerRole::WildType { hyp_idx, .. }
                | ShortKmerRole::MinusSlip(hyp_idx) if *hyp_idx == idx)
        });
    }
    env.roles.retain(|_, roles| !roles.is_empty());
    env.head_edits.retain(|e| e.hyp_idx != idx);
}

/// Whether some pathogenic rule takes `net_len` at one of its own unit indices: `k`-mers do not
/// place a unit, so an index-restricted rule (CEL units 1, 4, 5) still enumerates (#87).
fn rule_takes(locus: &LocusSpec, seg_id: &str, net_len: i32) -> bool {
    locus.variant_rules.iter().any(|r| {
        let idx = r.allowed_indices.as_ref().and_then(|a| a.first().copied());
        r.clinical_class.is_pathogenic() && r.matches(seg_id, idx.unwrap_or(2), net_len)
    })
}

fn enumerate_novel_unit_edits(locus: &LocusSpec, seg_id: &str, u_seq: &[u8]) -> Vec<Vec<u8>> {
    let mut out = Vec::new();
    if rule_takes(locus, seg_id, 1) {
        for pos in 0..=u_seq.len() {
            for b in *b"ACGT" {
                out.push([&u_seq[..pos], &[b], &u_seq[pos..]].concat());
            }
        }
    }
    if rule_takes(locus, seg_id, -1) && u_seq.len() > 2 {
        for pos in 0..u_seq.len() {
            out.push([&u_seq[..pos], &u_seq[pos + 1..]].concat());
        }
    }
    if rule_takes(locus, seg_id, -2) && u_seq.len() > 3 {
        for pos in 0..=(u_seq.len() - 2) {
            out.push([&u_seq[..pos], &u_seq[pos + 2..]].concat());
        }
    }
    out
}

struct NovelRegState<'a, 'b> {
    env: &'a mut BuildEnv<'b>,
    seen_mut_seqs: &'a mut FxHashSet<(usize, Vec<u8>)>,
    sig_dedup: &'a mut FxHashSet<Vec<u64>>,
    hyps: &'a mut Vec<CompiledMutHypothesis>,
}

fn try_register_novel_edit(
    u_i: usize,
    m_seq: Vec<u8>,
    catalog_kmers: &FxHashSet<u64>,
    st: &mut NovelRegState<'_, '_>,
) -> bool {
    if !st.seen_mut_seqs.insert((u_i, m_seq.clone())) {
        return true;
    }
    let u_seq = st.env.units[u_i].seq.clone();
    let junction = JunctionIns::of(u_i, &u_seq, &m_seq);
    let u_sym = st.env.units[u_i].symbol.clone();
    let Some(canon) = canonicalize_unit_mutation(&u_sym, &u_seq, m_seq) else {
        return true;
    };
    let tails = st.env.dedup_tails[u_i].clone();
    let heads = st.env.dedup_heads[u_i].clone();
    let bounds = (canon.diff_left0, canon.diff_right0);
    let (mut kmers, avg_w) = collect_unit_mut_kmers(&canon.mut_seq, bounds, &tails, &heads, st.env);
    kmers.retain(|km| !catalog_kmers.contains(km));
    if kmers.len() < 4 || !st.sig_dedup.insert(kmers.clone()) {
        return true;
    }
    let Ok(hyp_idx) = u16::try_from(st.hyps.len()) else {
        return false;
    };
    let u_minus = build_minus_one_seq(&u_seq, canon.diff_left0, canon.net_len, &canon.mut_seq);
    let tpl = MutantUnitTemplate::new(
        canon.mut_seq,
        bounds,
        st.env.topo.has_prev[u_i],
        st.env.topo.has_next[u_i],
    );
    push_mut_template(st.env, hyp_idx, tpl, kmers);
    let p0 = canon.pos_1based.saturating_sub(1) as usize;
    register_wt_and_minus_for_unit(
        hyp_idx,
        &u_seq,
        p0,
        u_minus.as_deref(),
        (&tails, &heads, st.env),
    );
    st.hyps.push(CompiledMutHypothesis {
        canonical_name: canon.canonical_name,
        catalog_id: None,
        tier: VntrMutTier::Novel,
        unit_symbol: u_sym,
        pos_1based: canon.pos_1based,
        net_len: canon.net_len,
        run_bucket: canon.homopolymer_run_len.min(8),
        is_pathogenic: true,
        avg_mut_windows: avg_w,
        junction,
    });
    true
}

/// The units of `seg_id` the novel tier searches for new edits (none without a pathogenic rule).
fn novel_search_units(locus: &LocusSpec, seg_id: &str, cyclic: &[bool]) -> Vec<bool> {
    if !(locus.variant_rules.iter())
        .any(|r| r.segment == seg_id && r.clinical_class.is_pathogenic())
    {
        return vec![false; cyclic.len()];
    }
    // An index-restricted rule can name a unit no cycle reaches (CEL unit 1 is v0): enumerate
    // every unit then, or an edit there reads as a confident negative (#87).
    let restricted = (locus.variant_rules.iter()).any(|r| r.allowed_indices.is_some());
    let any_cyclic = !restricted && cyclic.iter().any(|&c| c);
    cyclic.iter().map(|&c| !any_cyclic || c).collect()
}

fn register_novel_candidates(
    locus: &LocusSpec,
    (seg_id, searched): (&str, &[bool]),
    env: &mut BuildEnv<'_>,
    seen_mut_seqs: &mut FxHashSet<(usize, Vec<u8>)>,
    hyps: &mut Vec<CompiledMutHypothesis>,
) -> usize {
    if !searched.iter().any(|&s| s) {
        return 0;
    }
    let catalog_kmers: FxHashSet<u64> = env
        .roles
        .iter()
        .filter_map(|(&km, r)| {
            r.iter()
                .any(|x| matches!(x, ShortKmerRole::Mutant { .. }))
                .then_some(km)
        })
        .collect();
    let (mut sig_dedup, start_len) = (FxHashSet::default(), hyps.len());
    let mut unit_order: Vec<usize> = (0..env.units.len()).filter(|&i| searched[i]).collect();
    unit_order.sort_by_key(|&i| (env.units[i].symbol != "X", env.units[i].symbol.as_str()));

    let mut st = NovelRegState {
        env,
        seen_mut_seqs,
        sig_dedup: &mut sig_dedup,
        hyps,
    };
    for u_i in unit_order {
        let u_seq = st.env.units[u_i].seq.clone();
        for m_seq in enumerate_novel_unit_edits(locus, seg_id, &u_seq) {
            if !try_register_novel_edit(u_i, m_seq, &catalog_kmers, &mut st) {
                return st.hyps.len() - start_len;
            }
        }
    }
    st.hyps.len() - start_len
}

fn init_build_env<'a>(
    locus: &LocusSpec,
    units: &'a [UnitDef],
    trans_ln_sparse: &[Vec<(u16, f64)>],
    k: usize,
) -> BuildEnv<'a> {
    let topo = compute_chain_topology(units.len(), trans_ln_sparse);
    let all_idx: Vec<usize> = (0..units.len()).collect();
    let dedup_tails = topo
        .valid_prev
        .iter()
        .map(|p| dedup_unit_slices(units, p, k - 1, true))
        .collect();
    let dedup_heads = topo
        .valid_next
        .iter()
        .map(|n| dedup_unit_slices(units, n, k - 1, false))
        .collect();
    let all_tails = dedup_unit_slices(units, &all_idx, k - 1, true);
    let all_heads = dedup_unit_slices(units, &all_idx, k - 1, false);
    BuildEnv {
        units,
        topo,
        dedup_tails,
        dedup_heads,
        all_tails,
        all_heads,
        k,
        filter_set: collect_wt_and_decoy_filter(locus, units, k),
        roles: FxHashMap::default(),
        templates: Vec::new(),
        head_edits: Vec::new(),
    }
}

/// Cheap check that [`ShortRepeatMutIndex::compile`] will return `Some` (without building novel
/// hypotheses or boundary/control tables): used by `evaluate_short_repeat_mut` for zero-read loci.
pub(crate) fn has_empty_read_index(locus: &LocusSpec) -> bool {
    if let Some(cached) = locus.repeat_mut_cache.0.get() {
        return cached.is_some();
    }
    if !locus.has_repeat_mut_rules() {
        return false;
    }
    let Some(CompiledSegment::Repeat {
        units,
        trans_ln_sparse,
        ..
    }) = find_primary_repeat(locus)
    else {
        return false;
    };
    let Some(min_u) = units.iter().map(|u| u.seq.len()).min().filter(|&m| m >= 14) else {
        return false;
    };
    let k = (2 * min_u - 2).clamp(24, 31);
    let mut env = init_build_env(locus, units, trans_ln_sparse, k);
    let (mut seen_mut_seqs, mut hyps) = (FxHashSet::default(), Vec::new());
    register_catalog_variants(locus, &mut env, &mut seen_mut_seqs, &mut hyps);
    !hyps.is_empty()
}

impl ShortRepeatMutIndex {
    /// Compiles a `ShortRepeatMutIndex` if `locus` defines repeat mutation rules and `|u| >= 14`.
    #[must_use]
    pub fn compile(locus: &LocusSpec) -> Option<Self> {
        if !locus.has_repeat_mut_rules() {
            return None;
        }
        let CompiledSegment::Repeat {
            id: seg_id,
            units,
            trans_ln_sparse,
            end_states,
            ..
        } = find_primary_repeat(locus)?
        else {
            return None;
        };
        let min_u = units.iter().map(|u| u.seq.len()).min()?;
        if min_u < 14 {
            return None;
        }
        let k = (2 * min_u - 2).clamp(24, 31);
        let flanks = UnitFlankBank::from_units(units);
        let mut env = init_build_env(locus, units, trans_ln_sparse, k);
        let (num_boundary_groups, avg_boundary_windows) =
            build_boundary_groups(units, trans_ln_sparse, end_states, &mut env);
        let (mut seen_mut_seqs, mut hypotheses) = (FxHashSet::default(), Vec::new());
        register_catalog_variants(locus, &mut env, &mut seen_mut_seqs, &mut hypotheses);
        let searched = novel_search_units(locus, seg_id, &env.topo.cyclic);
        let num_novel_hypotheses = register_novel_candidates(
            locus,
            (seg_id, &searched),
            &mut env,
            &mut seen_mut_seqs,
            &mut hypotheses,
        );
        if hypotheses.is_empty() {
            return None;
        }
        add_bucketed_control_homopolymers(&mut env);
        let interior_wt_frac = tag_interior_wt_kmers(units, trans_ln_sparse, &mut env);
        Some(Self {
            k,
            kmer_roles: env.roles,
            templates: env.templates,
            flanks,
            num_boundary_groups,
            avg_boundary_windows,
            hypotheses,
            num_novel_hypotheses,
            head_edits: env.head_edits,
            filter_set: env.filter_set,
            interior_wt_frac,
            novel_seg: (seg_id.clone(), searched),
            valid_next: env.topo.valid_next,
        })
    }

    /// Whether the novel tier searches unit `unit_idx` of segment `seg_id` for new edits.
    #[must_use]
    pub fn searches_unit(&self, seg_id: &str, unit_idx: usize) -> bool {
        self.novel_seg.0 == seg_id && self.novel_seg.1.get(unit_idx).copied().unwrap_or(false)
    }

    /// Drops a called end-of-unit insertion whose twin at the head of a next unit is also
    /// called: the same DNA, named in the next unit by the 3' rule. Without that twin (the next
    /// unit is not searched, or its form lost the template check) the end form stays (#29).
    pub(crate) fn drop_junction_twins(
        &self,
        calls: Vec<(usize, VntrMutationCall)>,
    ) -> Vec<VntrMutationCall> {
        let jn = |h: usize| self.hypotheses.get(h).and_then(|x| x.junction.as_ref());
        let has_twin = |e: &JunctionIns| {
            calls
                .iter()
                .filter_map(|&(j, _)| jn(j))
                .any(|t| !t.end && t.ins == e.ins && self.valid_next[e.unit].contains(&t.unit))
        };
        let keep = |h: usize| jn(h).is_none_or(|e| !e.end || !has_twin(e));
        let kept: Vec<bool> = calls.iter().map(|&(h, _)| keep(h)).collect();
        calls
            .into_iter()
            .zip(kept)
            .filter_map(|((_, c), k)| k.then_some(c))
            .collect()
    }

    /// Sparse per-call overlay over [`Self::kmer_roles`]: adds [`HeadEdit`] 5'-flank junction
    /// `k`-mers (preserving `idx_is_rc` for `StrandBias`) and masks novel-tier `k`-mers present in
    /// `ref_repeat` (#86), without cloning `kmer_roles`.
    pub(crate) fn roles_for_call(&self, left_flank: &[u8], ref_repeat: &[u8]) -> RoleOverlay<'_> {
        let mut overrides: FxHashMap<u64, Vec<ShortKmerRole>> = FxHashMap::default();
        self.add_head_edit_overrides(left_flank, &mut overrides);
        self.mask_reference_novel_overrides(ref_repeat, &mut overrides);
        RoleOverlay {
            base: &self.kmer_roles,
            overrides,
        }
    }

    fn push_override_role(
        &self,
        overrides: &mut FxHashMap<u64, Vec<ShortKmerRole>>,
        km: u64,
        role: ShortKmerRole,
    ) {
        let entry = overrides
            .entry(km)
            .or_insert_with(|| self.kmer_roles.get(&km).cloned().unwrap_or_default());
        if !entry.contains(&role) {
            entry.push(role);
        }
    }

    fn add_head_edit_overrides(
        &self,
        left_flank: &[u8],
        overrides: &mut FxHashMap<u64, Vec<ShortKmerRole>>,
    ) {
        let tail = &left_flank[left_flank.len().saturating_sub(self.k - 1)..];
        if self.head_edits.is_empty() || tail.len() < self.k - 1 {
            return;
        }
        let no_head: [Vec<u8>; 1] = [Vec::new()];
        for e in &self.head_edits {
            let heads = if e.heads.is_empty() {
                &no_head[..]
            } else {
                &e.heads[..]
            };
            for head in heads {
                let mut wt = FxHashSet::default();
                let wt_tri = [tail, &e.wt_seq, head].concat();
                for_each_canonical_kmer(&wt_tri, self.k, |_, km, _| {
                    wt.insert(km);
                });
                let mut_tri = [tail, &e.mut_seq, head].concat();
                // Only flank-touching windows: the in-unit ones keep their template check.
                for_each_canonical_kmer(&mut_tri, self.k, |pos, km, idx_is_rc| {
                    if pos < tail.len() && !wt.contains(&km) && !self.filter_set.contains(&km) {
                        let role = ShortKmerRole::HeadMutant {
                            hyp_idx: e.hyp_idx,
                            idx_is_rc,
                        };
                        self.push_override_role(overrides, km, role);
                    }
                });
            }
        }
    }

    fn mask_reference_novel_overrides(
        &self,
        ref_repeat: &[u8],
        overrides: &mut FxHashMap<u64, Vec<ShortKmerRole>>,
    ) {
        let novel_mut = |r: &ShortKmerRole| {
            matches!(r, ShortKmerRole::Mutant { hyp_idx, .. }
                if self.hypotheses.get(usize::from(*hyp_idx))
                    .is_some_and(|h| h.tier == VntrMutTier::Novel))
        };
        for_each_canonical_kmer(ref_repeat, self.k, |_, km, _| {
            let has_novel = overrides
                .get(&km)
                .or_else(|| self.kmer_roles.get(&km))
                .is_some_and(|v| v.iter().any(novel_mut));
            if has_novel {
                let entry = overrides
                    .entry(km)
                    .or_insert_with(|| self.kmer_roles.get(&km).cloned().unwrap_or_default());
                entry.retain(|r| !novel_mut(r));
            }
        });
    }
}

#[cfg(test)]
#[path = "short_index_tests.rs"]
mod tests;
