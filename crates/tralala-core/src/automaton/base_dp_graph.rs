//! State-graph compiler converting a `ClassBranch` into base-level Viterbi nodes (`<= 12 bp`).

use std::ops::Range;

use crate::catalog::{ClassBranch, CompiledSegment, UnitDef};
use crate::seq::revcomp_bytes;

/// Log-probability penalty for bypassing a repeat segment with 0 copies.
pub(crate) const LN_ZERO_REPEAT: f64 = -5.5;

/// Completion metadata attached to the final base state of a repeat unit or counted fixed block.
#[derive(Debug, Clone, Copy)]
pub(crate) struct CompletedTag {
    pub(crate) local_unit_idx: u16,
    pub(crate) motif_idx: u16,
    pub(crate) fixed_counted_units: u32,
    pub(crate) is_unit: bool,
}

/// Single expected-base state in the flattened branch state machine.
#[derive(Debug, Clone, Copy)]
pub(crate) struct BaseState {
    pub(crate) expected_base: u8,
    pub(crate) seg_idx: u16,
    pub(crate) is_first: bool,
    pub(crate) unit_start: bool,
    /// The lone odd base of a homopolymer-plus-one repeat unit (the `A` of `TTTTA`, #81).
    pub(crate) odd_base: bool,
    pub(crate) completed: Option<CompletedTag>,
}

/// Index of the one base unlike the rest in a unit of `>= 4` bases (`TTTTA` -> 4).
fn odd_base_index(seq: &[u8]) -> Option<usize> {
    let (&a, &b, &c) = (seq.first()?, seq.get(1)?, seq.get(2)?);
    let major = if a == b || a == c { a } else { b };
    let mut odd = seq.iter().enumerate().filter(|t| *t.1 != major);
    match (odd.next(), odd.next()) {
        (Some((i, _)), None) if seq.len() >= 4 => Some(i),
        _ => None,
    }
}

/// Cyclic unit-wraparound index range into [`StateGraphBuffers`] for a `Repeat` segment.
#[derive(Debug, Clone)]
pub(crate) struct RepeatWrapMeta {
    pub(crate) seg_idx: usize,
    pub(crate) units: Range<usize>,
    pub(crate) floor_ln: f64,
}

/// Segment boundary entry/exit metadata in `BaseDpScratch`.
#[derive(Debug, Clone)]
pub(crate) struct SegMeta {
    pub(crate) bypass_ln: Option<f64>,
    pub(crate) entries: Range<usize>,
    pub(crate) exits: Range<usize>,
    pub(crate) repeat_wrap: Option<RepeatWrapMeta>,
}

struct GraphBuilder<'a> {
    states: &'a mut Vec<BaseState>,
    entry_edges: &'a mut Vec<(u16, f64)>,
    exit_edges: &'a mut Vec<(u16, f64)>,
    repeat_first_states: &'a mut Vec<u16>,
    repeat_last_states: &'a mut Vec<u16>,
    flip: bool,
    is_partial: bool,
}

impl GraphBuilder<'_> {
    fn push_block(&mut self, seg_idx: u16, seq: &[u8], tag: Option<CompletedTag>) -> (u16, u16) {
        let first = u16::try_from(self.states.len()).unwrap_or(0);
        let odd = odd_base_index(seq).filter(|_| tag.is_some_and(|t| t.is_unit));
        for (i, &b) in seq.iter().enumerate() {
            let is_last = i + 1 == seq.len();
            self.states.push(BaseState {
                expected_base: b,
                seg_idx,
                is_first: i == 0,
                unit_start: i == 0,
                odd_base: odd == Some(i),
                completed: if is_last { tag } else { None },
            });
        }
        let last = u16::try_from(self.states.len() - 1).unwrap_or(0);
        (first, last)
    }

    fn build_repeat(&mut self, seg_idx: usize, seg: &CompiledSegment) -> SegMeta {
        let CompiledSegment::Repeat {
            units,
            start_ln,
            trans_floor_ln,
            end_states,
            ..
        } = seg
        else {
            return SegMeta {
                bypass_ln: None,
                entries: 0..0,
                exits: 0..0,
                repeat_wrap: None,
            };
        };
        let floor_ln = *trans_floor_ln;
        let s16 = u16::try_from(seg_idx).unwrap_or(0);
        let in_edge_start = self.entry_edges.len();
        let out_edge_start = self.exit_edges.len();
        let unit_start = self.repeat_first_states.len();

        for (u_i, u) in units.iter().enumerate() {
            let u16_i = u16::try_from(u_i).unwrap_or(0);
            let tag = Some(CompletedTag {
                local_unit_idx: u16_i,
                motif_idx: u.motif_idx,
                fixed_counted_units: 0,
                is_unit: true,
            });
            let (f_st, l_st) = self.push_block(s16, &u.seq, tag);
            self.repeat_first_states.push(f_st);
            self.repeat_last_states.push(l_st);
            self.entry_edges.push((f_st, start_ln[u_i]));
            let exit_pen =
                if self.is_partial || end_states.is_empty() || end_states.contains(&u16_i) {
                    0.0
                } else {
                    floor_ln
                };
            self.exit_edges.push((l_st, exit_pen));
        }

        SegMeta {
            bypass_ln: Some(LN_ZERO_REPEAT),
            entries: in_edge_start..self.entry_edges.len(),
            exits: out_edge_start..self.exit_edges.len(),
            repeat_wrap: Some(RepeatWrapMeta {
                seg_idx,
                units: unit_start..self.repeat_first_states.len(),
                floor_ln,
            }),
        }
    }

    fn build_other(&mut self, seg_idx: usize, seg: &CompiledSegment) -> SegMeta {
        let s16 = u16::try_from(seg_idx).unwrap_or(0);
        let in_edge_start = self.entry_edges.len();
        let out_edge_start = self.exit_edges.len();
        let mut bypass_ln = None;

        match seg {
            CompiledSegment::Fixed {
                seq, counted_units, ..
            } => {
                if seq.is_empty() {
                    bypass_ln = Some(0.0);
                } else {
                    let tag = (*counted_units > 0).then_some(CompletedTag {
                        local_unit_idx: 0,
                        motif_idx: 0,
                        fixed_counted_units: *counted_units,
                        is_unit: false,
                    });
                    let (f, l) = self.push_block(s16, seq, tag);
                    self.entry_edges.push((f, 0.0));
                    self.exit_edges.push((l, 0.0));
                }
            }
            CompiledSegment::ReferenceGap { resolved_seq, .. } => {
                if resolved_seq.is_empty() {
                    bypass_ln = Some(0.0);
                } else {
                    let pack_seq = if self.flip {
                        revcomp_bytes(resolved_seq)
                    } else {
                        resolved_seq.clone()
                    };
                    let (f, l) = self.push_block(s16, &pack_seq, None);
                    self.entry_edges.push((f, 0.0));
                    self.exit_edges.push((l, 0.0));
                }
            }
            CompiledSegment::Choice { options, .. } => {
                for (seq, ln_w) in options {
                    if seq.is_empty() {
                        bypass_ln = Some(bypass_ln.map_or(*ln_w, |old: f64| old.max(*ln_w)));
                    } else {
                        let (f, l) = self.push_block(s16, seq, None);
                        self.entry_edges.push((f, *ln_w));
                        self.exit_edges.push((l, 0.0));
                    }
                }
            }
            CompiledSegment::Array {
                unit_indices,
                units,
                ..
            } => self.push_array_chain(s16, unit_indices, units),
            CompiledSegment::Repeat { .. } => {}
        }

        SegMeta {
            bypass_ln,
            entries: in_edge_start..self.entry_edges.len(),
            exits: out_edge_start..self.exit_edges.len(),
            repeat_wrap: None,
        }
    }

    fn push_array_chain(&mut self, s16: u16, unit_indices: &[u16], units: &[UnitDef]) {
        let mut first_overall = None;
        let mut last_overall = None;
        for &u_idx in unit_indices {
            let u = &units[usize::from(u_idx)];
            let tag = Some(CompletedTag {
                local_unit_idx: u_idx,
                motif_idx: u.motif_idx,
                fixed_counted_units: 0,
                is_unit: true,
            });
            let (f, l) = self.push_block(s16, &u.seq, tag);
            if first_overall.is_some() {
                self.states[usize::from(f)].is_first = false;
            } else {
                first_overall = Some(f);
            }
            last_overall = Some(l);
        }
        if let (Some(f), Some(l)) = (first_overall, last_overall) {
            self.entry_edges.push((f, 0.0));
            self.exit_edges.push((l, 0.0));
        }
    }
}

/// Reusable compiled state-graph storage embedded inside `BaseDpScratch`.
#[derive(Debug, Default)]
pub(crate) struct StateGraphBuffers {
    pub(crate) states: Vec<BaseState>,
    pub(crate) seg_meta: Vec<SegMeta>,
    pub(crate) entry_edges: Vec<(u16, f64)>,
    pub(crate) exit_edges: Vec<(u16, f64)>,
    pub(crate) repeat_first_states: Vec<u16>,
    pub(crate) repeat_last_states: Vec<u16>,
}

/// Populates flattened `BaseState` nodes and boundary edges into `bufs`.
pub(crate) fn compile_branch_graph(
    branch: &ClassBranch,
    flags: (bool, bool),
    bufs: &mut StateGraphBuffers,
) {
    let (flip, is_partial) = flags;
    bufs.states.clear();
    bufs.seg_meta.clear();
    bufs.entry_edges.clear();
    bufs.exit_edges.clear();
    bufs.repeat_first_states.clear();
    bufs.repeat_last_states.clear();

    let mut gb = GraphBuilder {
        states: &mut bufs.states,
        entry_edges: &mut bufs.entry_edges,
        exit_edges: &mut bufs.exit_edges,
        repeat_first_states: &mut bufs.repeat_first_states,
        repeat_last_states: &mut bufs.repeat_last_states,
        flip,
        is_partial,
    };
    for (s_i, seg) in branch.segments.iter().enumerate() {
        let meta = if matches!(seg, CompiledSegment::Repeat { .. }) {
            gb.build_repeat(s_i, seg)
        } else {
            gb.build_other(s_i, seg)
        };
        bufs.seg_meta.push(meta);
    }
}
