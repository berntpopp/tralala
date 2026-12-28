//! Canonical 3'-shifted unit-edit normalization and error-tolerant intra-unit indel extraction.

use crate::catalog::{IntraUnitVariant, LocusSpec, UnitDef};

/// Canonicalized single-unit edit description in pack orientation.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CanonicalUnitEdit {
    /// Canonical 3'-normalized HGVS-like token (`"X:59dupC"`, `"X:25_26insT"`, `"X:33_34del"`).
    pub canonical_name: String,
    /// 1-based start offset of the normalized edit in `wt_seq`.
    pub pos_1based: u32,
    /// Net length delta in bp (`|ins| - |del|`).
    pub net_len: i32,
    /// Resulting mutated unit sequence.
    pub mut_seq: Vec<u8>,
    /// Length of the wild-type homopolymer run touched by the edit (`1` if non-homopolymer).
    pub homopolymer_run_len: u8,
    /// Leftmost 0-based anchor offset in `mut_seq` where mutant differs from wild-type.
    pub diff_left0: usize,
    /// Rightmost 0-based exclusive anchor offset in `mut_seq` covering the edit + homopolymer.
    pub diff_right0: usize,
}

/// Computes `(lcp, lcs)` common prefix and non-overlapping common suffix between `wt` and `mut_s`.
#[must_use]
pub fn trim_common_affixes(wt: &[u8], mut_s: &[u8]) -> (usize, usize, usize) {
    let min_len = wt.len().min(mut_s.len());
    let mut lcp = 0_usize;
    while lcp < min_len && wt[lcp] == mut_s[lcp] {
        lcp += 1;
    }
    let mut lcs = 0_usize;
    while lcp + lcs < min_len && wt[wt.len() - 1 - lcs] == mut_s[mut_s.len() - 1 - lcs] {
        lcs += 1;
    }
    // 3'-rule right-roll across tandem/homopolymer repeats so equivalent edits share 1 coordinate!
    while lcs > 0 {
        let wt_end = wt.len() - lcs;
        let mut_end = mut_s.len() - lcs;
        let wt_b = if lcp < wt_end { wt[lcp] } else { wt[wt_end] };
        let mut_b = if lcp < mut_end {
            mut_s[lcp]
        } else {
            mut_s[mut_end]
        };
        if wt_b == wt[wt_end] && mut_b == mut_s[mut_end] && wt[wt_end] == mut_s[mut_end] {
            lcp += 1;
            lcs -= 1;
        } else {
            break;
        }
    }
    (lcp, wt.len() - lcs, mut_s.len() - lcs)
}

fn measure_local_homopolymer(wt: &[u8], pos0: usize, ins: &[u8], del: &[u8]) -> u8 {
    let target_b = ins
        .first()
        .or_else(|| del.first())
        .or_else(|| wt.get(pos0))
        .copied()
        .unwrap_or(b'N');
    let mut l = pos0.min(wt.len());
    while l > 0 && wt[l - 1] == target_b {
        l -= 1;
    }
    let mut r = pos0.min(wt.len());
    while r < wt.len() && wt[r] == target_b {
        r += 1;
    }
    u8::try_from((r - l).clamp(1, 32)).unwrap_or(32)
}

fn format_hgvs_unit_token(
    unit_sym: &str,
    wt: &[u8],
    lcp: usize,
    del: &[u8],
    ins: &[u8],
) -> (String, u32) {
    let ins_str = String::from_utf8_lossy(ins);
    if del.is_empty() && !ins.is_empty() {
        let ilen = ins.len();
        if lcp >= ilen && &wt[lcp - ilen..lcp] == ins {
            if ilen == 1 {
                let p = u32::try_from(lcp).unwrap_or(1);
                return (format!("{unit_sym}:{p}dup{ins_str}"), p);
            }
            let s = u32::try_from(lcp - ilen + 1).unwrap_or(1);
            let e = u32::try_from(lcp).unwrap_or(s);
            return (format!("{unit_sym}:{s}_{e}dup{ins_str}"), s);
        }
        let left_1b = u32::try_from(lcp).unwrap_or(0);
        let right_1b = left_1b + 1;
        if left_1b == 0 {
            return (format!("{unit_sym}:1ins{ins_str}"), 1);
        }
        return (
            format!("{unit_sym}:{left_1b}_{right_1b}ins{ins_str}"),
            left_1b,
        );
    }
    let start_1b = u32::try_from(lcp + 1).unwrap_or(1);
    let end_1b = u32::try_from(lcp + del.len()).unwrap_or(start_1b);
    if ins.is_empty() {
        if del.len() == 1 {
            return (format!("{unit_sym}:{start_1b}del"), start_1b);
        }
        return (format!("{unit_sym}:{start_1b}_{end_1b}del"), start_1b);
    }
    if del.len() == 1 {
        (format!("{unit_sym}:{start_1b}delins{ins_str}"), start_1b)
    } else {
        (
            format!("{unit_sym}:{start_1b}_{end_1b}delins{ins_str}"),
            start_1b,
        )
    }
}

/// Builds a canonical 3'-normalized [`CanonicalUnitEdit`] from `(unit_sym, wt_seq, mut_seq)`.
#[must_use]
pub fn canonicalize_unit_mutation(
    unit_sym: &str,
    wt_seq: &[u8],
    mut_seq: Vec<u8>,
) -> Option<CanonicalUnitEdit> {
    if wt_seq == mut_seq.as_slice() {
        return None;
    }
    let (lcp, wt_end, mut_end) = trim_common_affixes(wt_seq, &mut_seq);
    let del = &wt_seq[lcp..wt_end];
    let ins = &mut_seq[lcp..mut_end];
    let (canonical_name, pos_1based) = format_hgvs_unit_token(unit_sym, wt_seq, lcp, del, ins);
    let homopolymer_run_len = measure_local_homopolymer(wt_seq, lcp, ins, del);
    let net_len =
        i32::try_from(mut_seq.len()).unwrap_or(0) - i32::try_from(wt_seq.len()).unwrap_or(0);

    let mut diff_l = lcp.min(mut_seq.len());
    if diff_l < mut_seq.len() {
        let b = mut_seq[diff_l];
        while diff_l > 0 && mut_seq[diff_l - 1] == b {
            diff_l -= 1;
        }
    }
    let mut diff_r = mut_end.max(diff_l + 1).min(mut_seq.len());
    if diff_r > 0 && diff_r <= mut_seq.len() {
        let b = mut_seq[diff_r - 1];
        while diff_r < mut_seq.len() && mut_seq[diff_r] == b {
            diff_r += 1;
        }
    }
    Some(CanonicalUnitEdit {
        canonical_name,
        pos_1based,
        net_len,
        mut_seq,
        homopolymer_run_len,
        diff_left0: diff_l,
        diff_right0: diff_r,
    })
}

/// Matched intra-unit mutation extracted from a noisy long-read `UnitSpanRecord`.
#[derive(Debug, Clone)]
pub struct SpanMutMatch {
    /// Canonical 3'-normalized name (`"X:59dupC"`).
    pub canonical_name: String,
    /// Matched `LocusSpec::variants` ID, if cataloged (`Some("dupC")`).
    pub catalog_id: Option<String>,
    /// Wild-type unit symbol (`"X"`).
    pub unit_symbol: String,
    /// 1-based canonical edit position.
    pub pos_1based: u32,
    /// Net indel length delta.
    pub net_len: i32,
    /// Unrelated background substitutions outside the indel window (`<= max_bg_subs`).
    pub bg_subs: u8,
    /// Whether this mutation is pathogenic under `LocusSpec` rules.
    pub is_pathogenic: bool,
}

fn hamming_outside_window(cand: &[u8], obs: &[u8], win_l: usize, win_r: usize) -> Option<u8> {
    if cand.len() != obs.len() {
        return None;
    }
    let guard_l = win_l.saturating_sub(1);
    let guard_r = (win_r + 1).min(cand.len());
    let mut bg = 0_u8;
    for i in 0..cand.len() {
        if cand[i] != obs[i] {
            if (guard_l..guard_r).contains(&i) {
                return None;
            }
            bg = bg.saturating_add(1);
        }
    }
    Some(bg)
}

fn try_match_single_var(
    locus: &LocusSpec,
    var: &IntraUnitVariant,
    u_def: &UnitDef,
    ord_1based: u32,
    obs_and_cap: (&[u8], u8),
) -> Option<(u8, SpanMutMatch, bool)> {
    let (obs_seq, max_bg_subs) = obs_and_cap;
    let mut_len = (u_def.seq.len()).checked_add_signed(isize::try_from(var.net_len).ok()?)?;
    if mut_len != obs_seq.len() {
        return None;
    }
    let mut_seq = var.apply_to_unit(&u_def.seq).ok()?;
    if mut_seq.len() != obs_seq.len() {
        return None;
    }
    let canon = canonicalize_unit_mutation(&u_def.symbol, &u_def.seq, mut_seq)?;
    let bg = hamming_outside_window(&canon.mut_seq, obs_seq, canon.diff_left0, canon.diff_right0)?;
    if bg > max_bg_subs {
        return None;
    }
    let is_path = locus.is_pathogenic_variant(var, ord_1based) && var.is_frameshift;
    let cand = SpanMutMatch {
        canonical_name: canon.canonical_name,
        catalog_id: Some(var.id.clone()),
        unit_symbol: u_def.symbol.clone(),
        pos_1based: canon.pos_1based,
        net_len: var.net_len,
        bg_subs: bg,
        is_pathogenic: is_path,
    };
    Some((bg, cand, !is_path))
}

fn match_catalog_on_noisy_span(
    locus: &LocusSpec,
    seg_id: &str,
    units: &[UnitDef],
    ord_1based: u32,
    ctx: (usize, &[u8], u8),
) -> Option<(SpanMutMatch, bool)> {
    let (assigned_u, obs_seq, max_bg_subs) = ctx;
    let mut best: Option<(u8, usize, SpanMutMatch, bool)> = None;
    for var in &locus.variants {
        if var.segment != seg_id
            || var
                .allowed_indices
                .as_ref()
                .is_some_and(|a| !a.contains(&ord_1based))
        {
            continue;
        }
        for (u_i, u_def) in units.iter().enumerate() {
            if !var.allowed_units.iter().any(|a| a == &u_def.symbol) {
                continue;
            }
            if let Some((bg, cand, is_benign)) =
                try_match_single_var(locus, var, u_def, ord_1based, (obs_seq, max_bg_subs))
            {
                let spec_rank = var.allowed_units.len() * 2 + usize::from(u_i != assigned_u);
                if best.as_ref().is_none_or(|b| (bg, spec_rank) < (b.0, b.1)) {
                    best = Some((bg, spec_rank, cand, is_benign));
                }
            }
        }
    }
    best.map(|(_, _, m, is_benign)| (m, is_benign))
}

/// Finds the best single contiguous indel `(split_pos, bg_subs)` transforming `wt` into `obs`.
fn extract_single_contiguous_indel(
    wt: &[u8],
    obs: &[u8],
    max_bg_subs: u8,
) -> Option<(Vec<u8>, u8)> {
    let wt_len = wt.len();
    let obs_len = obs.len();
    if obs_len == wt_len || obs_len.abs_diff(wt_len) > 12 {
        return None;
    }
    let mut prefix_mm = vec![0_u16; wt_len.min(obs_len) + 1];
    for i in 0..wt_len.min(obs_len) {
        prefix_mm[i + 1] = prefix_mm[i] + u16::from(wt[i] != obs[i]);
    }
    let mut suffix_mm = vec![0_u16; wt_len.min(obs_len) + 1];
    for i in 0..wt_len.min(obs_len) {
        suffix_mm[i + 1] = suffix_mm[i] + u16::from(wt[wt_len - 1 - i] != obs[obs_len - 1 - i]);
    }

    let mut best: Option<(u16, usize)> = None;
    if obs_len > wt_len {
        let ins_len = obs_len - wt_len;
        for split in 0..=wt_len {
            let mm = prefix_mm[split] + suffix_mm[wt_len - split];
            // Guard adjacent bases so a base substitution next to an indel isn't fused!
            let adj_ok = (split == 0 || wt[split - 1] == obs[split - 1])
                && (split == wt_len || wt[split] == obs[split + ins_len]);
            if adj_ok && mm <= u16::from(max_bg_subs) && best.is_none_or(|b| mm < b.0) {
                best = Some((mm, split));
            }
        }
        let (mm, split) = best?;
        let mut clean_mut = Vec::with_capacity(obs_len);
        clean_mut.extend_from_slice(&wt[..split]);
        clean_mut.extend_from_slice(&obs[split..split + ins_len]);
        clean_mut.extend_from_slice(&wt[split..]);
        Some((clean_mut, u8::try_from(mm).unwrap_or(max_bg_subs)))
    } else {
        let del_len = wt_len - obs_len;
        for split in 0..=obs_len {
            let mm = prefix_mm[split] + suffix_mm[obs_len - split];
            let adj_ok = (split == 0 || wt[split - 1] == obs[split - 1])
                && (split == obs_len || wt[split + del_len] == obs[split]);
            if adj_ok && mm <= u16::from(max_bg_subs) && best.is_none_or(|b| mm < b.0) {
                best = Some((mm, split));
            }
        }
        let (mm, split) = best?;
        let mut clean_mut = Vec::with_capacity(obs_len);
        clean_mut.extend_from_slice(&wt[..split]);
        clean_mut.extend_from_slice(&wt[split + del_len..]);
        Some((clean_mut, u8::try_from(mm).unwrap_or(max_bg_subs)))
    }
}

/// Extracts either a cataloged or novel frame-rule mutation from a noisy `UnitSpanRecord` slice.
#[must_use]
pub fn extract_noisy_span_mutation(
    locus: &LocusSpec,
    seg_id: &str,
    units: &[UnitDef],
    span_info: (usize, u32, &[u8]),
    max_bg_subs: u8,
) -> Option<SpanMutMatch> {
    let (assigned_u, ord_1based, obs_seq) = span_info;
    if let Some((cat_match, is_benign)) = match_catalog_on_noisy_span(
        locus,
        seg_id,
        units,
        ord_1based,
        (assigned_u, obs_seq, max_bg_subs),
    ) {
        return (!is_benign).then_some(cat_match);
    }
    let u_def = units.get(assigned_u)?;
    let net_len =
        i32::try_from(obs_seq.len()).unwrap_or(0) - i32::try_from(u_def.seq.len()).unwrap_or(0);
    if net_len == 0 || !locus.matches_pathogenic_rule(seg_id, ord_1based, net_len) {
        return None;
    }
    let (clean_mut, bg_subs) = extract_single_contiguous_indel(&u_def.seq, obs_seq, max_bg_subs)?;
    let canon = canonicalize_unit_mutation(&u_def.symbol, &u_def.seq, clean_mut)?;
    Some(SpanMutMatch {
        canonical_name: canon.canonical_name,
        catalog_id: None,
        unit_symbol: u_def.symbol.clone(),
        pos_1based: canon.pos_1based,
        net_len: canon.net_len,
        bg_subs,
        is_pathogenic: true,
    })
}

/// Renames a novel insertion after the last base of unit `wt` (span `obs`) as the same DNA
/// inserted at the head of the `next` unit: 3' normalization across the junction, as the
/// short-read index enumerates it, so both read alignments share one bucket (#29). Callers
/// roll only into a unit the short-read novel tier searches.
#[must_use]
pub fn roll_end_insertion_to_next(
    m: SpanMutMatch,
    (wt, obs): (&UnitDef, &[u8]),
    next: &UnitDef,
) -> SpanMutMatch {
    if m.catalog_id.is_some() || obs.len() <= wt.seq.len() {
        return m;
    }
    let ins = &obs[wt.seq.len()..];
    let end_name = canonicalize_unit_mutation(&wt.symbol, &wt.seq, [&wt.seq, ins].concat())
        .map(|c| c.canonical_name);
    if end_name.as_deref() != Some(m.canonical_name.as_str()) {
        return m;
    }
    let Some(c) = canonicalize_unit_mutation(&next.symbol, &next.seq, [ins, &next.seq].concat())
    else {
        return m;
    };
    SpanMutMatch {
        canonical_name: c.canonical_name,
        unit_symbol: next.symbol.clone(),
        pos_1based: c.pos_1based,
        ..m
    }
}

/// The mirror of [`roll_end_insertion_to_next`]: renames a novel insertion before the first
/// base of unit `wt` as the same DNA after the last base of `prev`, for a unit the short-read
/// novel tier does not search (MUC1 `6p` after the last variable unit, #29).
#[must_use]
pub fn roll_head_insertion_to_prev(
    m: SpanMutMatch,
    (wt, obs): (&UnitDef, &[u8]),
    prev: &UnitDef,
) -> SpanMutMatch {
    let Some(n) = obs.len().checked_sub(wt.seq.len()).filter(|&n| n > 0) else {
        return m;
    };
    let ins = &obs[..n];
    let head_name = canonicalize_unit_mutation(&wt.symbol, &wt.seq, [ins, &wt.seq].concat())
        .map(|c| c.canonical_name);
    if m.catalog_id.is_some() || head_name.as_deref() != Some(m.canonical_name.as_str()) {
        return m;
    }
    let Some(c) = canonicalize_unit_mutation(&prev.symbol, &prev.seq, [&prev.seq, ins].concat())
    else {
        return m;
    };
    SpanMutMatch {
        canonical_name: c.canonical_name,
        unit_symbol: prev.symbol.clone(),
        pos_1based: c.pos_1based,
        ..m
    }
}

fn eval_dimer_variant_hit(
    locus: &LocusSpec,
    var: &IntraUnitVariant,
    u_pair: (usize, &UnitDef, &UnitDef),
    ctx: (usize, u32, bool, &[u8], u8),
) -> Option<(u8, usize, SpanMutMatch, bool)> {
    let (u_i, flank_def, u_def) = u_pair;
    let (cur_u, ord_1based, mut_second, obs_dimer, max_dimer_bg) = ctx;
    if !var.allowed_units.iter().any(|a| a == &u_def.symbol) {
        return None;
    }
    let mut_len = (u_def.seq.len()).checked_add_signed(isize::try_from(var.net_len).ok()?)?;
    if flank_def.seq.len() + mut_len != obs_dimer.len() {
        return None;
    }
    let mut_u = var.apply_to_unit(&u_def.seq).ok()?;
    if flank_def.seq.len() + mut_u.len() != obs_dimer.len() {
        return None;
    }
    let canon = canonicalize_unit_mutation(&u_def.symbol, &u_def.seq, mut_u)?;
    let mut dimer_cand = Vec::with_capacity(obs_dimer.len());
    let off = if mut_second {
        dimer_cand.extend_from_slice(&flank_def.seq);
        dimer_cand.extend_from_slice(&canon.mut_seq);
        flank_def.seq.len()
    } else {
        dimer_cand.extend_from_slice(&canon.mut_seq);
        dimer_cand.extend_from_slice(&flank_def.seq);
        0
    };
    let bg = hamming_outside_window(
        &dimer_cand,
        obs_dimer,
        off + canon.diff_left0,
        off + canon.diff_right0,
    )?;
    if bg > max_dimer_bg {
        return None;
    }
    let is_path = locus.is_pathogenic_variant(var, ord_1based) && var.is_frameshift;
    let spec_rank = var.allowed_units.len() * 2 + usize::from(u_i != cur_u);
    Some((
        bg,
        spec_rank,
        SpanMutMatch {
            canonical_name: canon.canonical_name,
            catalog_id: Some(var.id.clone()),
            unit_symbol: u_def.symbol.clone(),
            pos_1based: canon.pos_1based,
            net_len: var.net_len,
            bg_subs: bg,
            is_pathogenic: is_path,
        },
        !is_path,
    ))
}

/// Rescues a cataloged mutation when Viterbi rolls bases across a `(u_a, u_b)` boundary.
#[must_use]
pub fn match_catalog_on_dimer_span(
    locus: &LocusSpec,
    seg_id: &str,
    units: &[UnitDef],
    dimer_info: (usize, usize, u32, bool, &[u8]),
    max_bg_subs: u8,
) -> Option<SpanMutMatch> {
    let (flank_u, cur_u, ord_1based, mut_second, obs_dimer) = dimer_info;
    let flank_def = units.get(flank_u)?;
    let max_dimer_bg = max_bg_subs.saturating_mul(2);
    let mut best: Option<(u8, usize, SpanMutMatch, bool)> = None;
    for var in &locus.variants {
        if var.segment != seg_id
            || var
                .allowed_indices
                .as_ref()
                .is_some_and(|a| !a.contains(&ord_1based))
        {
            continue;
        }
        for (u_i, u_def) in units.iter().enumerate() {
            let ctx = (cur_u, ord_1based, mut_second, obs_dimer, max_dimer_bg);
            if let Some(cand) = eval_dimer_variant_hit(locus, var, (u_i, flank_def, u_def), ctx)
                && best.as_ref().is_none_or(|b| (cand.0, cand.1) < (b.0, b.1))
            {
                best = Some(cand);
            }
        }
    }
    best.and_then(|(_, _, m, is_benign)| (!is_benign).then_some(m))
}
