//! Validation rule groups of [`ShortModelParams`] (split from `params.rs` for its line budget).

use super::ShortModelParams;

impl ShortModelParams {
    /// Mosaic knobs: a positive share step below one, non-negative gains, a read gate.
    pub(super) fn mosaic_rules(&self) -> [(&'static str, bool); 7] {
        [
            ("mosaic_min_gap_units >= 1", self.mosaic_min_gap_units >= 1),
            (
                "0 < mosaic_frac_step <= mosaic_max_frac < 1",
                self.mosaic_frac_step > 0.0
                    && self.mosaic_frac_step <= self.mosaic_max_frac
                    && self.mosaic_max_frac < 1.0,
            ),
            ("mosaic_min_llr >= 0", self.mosaic_min_llr >= 0.0),
            (
                "mosaic_switch_min_llr >= 0",
                self.mosaic_switch_min_llr >= 0.0,
            ),
            (
                "mosaic_switch_min_read_llr >= 0",
                self.mosaic_switch_min_read_llr >= 0.0,
            ),
            (
                "mosaic_read_min_ratio >= 1",
                self.mosaic_read_min_ratio >= 1.0,
            ),
            ("mosaic_min_reads > 0", self.mosaic_min_reads > 0),
        ]
    }

    /// Rates, weights and scales the likelihood and the grid multiply by or take the `ln` of: a
    /// negative one, or a zero one where `> 0`, turns into `NaN`, `-inf` or an empty grid, not into
    /// a setting. The backgrounds and mismap scales may be `0` (off): a factor of the likelihood
    /// has a floor of its own (`LnProduct`, `ln_irr_count`).
    pub(super) fn rate_rules(&self) -> [(&'static str, bool); 11] {
        [
            ("irr_background_mean >= 0", self.irr_background_mean >= 0.0),
            ("branch_prior_weight >= 0", self.branch_prior_weight >= 0.0),
            (
                "enclosing_mismap_scale >= 0",
                self.enclosing_mismap_scale >= 0.0,
            ),
            ("mismap_rate_scale >= 0", self.mismap_rate_scale >= 0.0),
            ("airr_min_gc_ratio >= 0", self.airr_min_gc_ratio >= 0.0),
            ("stutter_tail_scale >= 0", self.stutter_tail_scale >= 0.0),
            ("stutter_tail_decay >= 0", self.stutter_tail_decay >= 0.0),
            ("insert_pmf_floor > 0", self.insert_pmf_floor > 0.0),
            ("grid_cap_insert_sds >= 0", self.grid_cap_insert_sds >= 0.0),
            ("grid_irr_len_factor > 0", self.grid_irr_len_factor > 0.0),
            ("grid_max_units > 0", self.grid_max_units > 0),
        ]
    }

    /// Repeat-mutation depths, bars and shares.
    pub(super) fn mutation_rules(&self) -> [(&'static str, bool); 7] {
        [
            (
                "mut_long_hp_indel_err in [0, 1]",
                (0.0..=1.0).contains(&self.mut_long_hp_indel_err),
            ),
            (
                "mut_default_units_per_hap > 0",
                self.mut_default_units_per_hap > 0.0,
            ),
            (
                "mut_short_min_units_per_hap >= 0",
                self.mut_short_min_units_per_hap >= 0.0,
            ),
            (
                "mut_short_unresolved_min_ln_bf >= 0",
                self.mut_short_unresolved_min_ln_bf >= 0.0,
            ),
            ("mut_short_min_depth >= 0", self.mut_short_min_depth >= 0.0),
            (
                "mut_short_thin_min_ln_bf >= 0",
                self.mut_short_thin_min_ln_bf >= 0.0,
            ),
            (
                "mut_long_hp_insample_z >= 0",
                self.mut_long_hp_insample_z >= 0.0,
            ),
        ]
    }

    /// Small nested sections without a `rules` list of their own, and the over-read weight.
    pub(super) fn section_rules(&self) -> [(&'static str, bool); 5] {
        let re = self.read_evidence;
        [
            (
                "over_read_enclosing_weight in [0, 1]",
                (0.0..=1.0).contains(&self.over_read_enclosing_weight),
            ),
            (
                "pass_gq.thin_het_max_minor_share in [0, 1]",
                (0.0..=1.0).contains(&self.pass_gq.thin_het_max_minor_share),
            ),
            ("depth_temper.n0 finite", self.depth_temper.n0.is_finite()),
            (
                "read_evidence.censored_slack_units >= 0",
                re.censored_slack_units.is_finite() && re.censored_slack_units >= 0.0,
            ),
            (
                "read_evidence.censored_slack_frac in [0, 1]",
                (0.0..=1.0).contains(&re.censored_slack_frac),
            ),
        ]
    }

    /// Sink-gate sub-sections (`no_reads`, `pool_only`, `pool_shared`, `satellite_flank`).
    pub(super) fn sink_gate_section_rules(&self) -> [(&'static str, bool); 10] {
        let nr = self.sink_gate.no_reads;
        let po = self.sink_gate.pool_only;
        let ps = self.sink_gate.pool_shared;
        let sf = self.sink_gate.satellite_flank;
        [
            (
                "sink_gate.no_reads.slid_anchor_max_tract_frac in [0, 1]",
                (0.0..=1.0).contains(&nr.slid_anchor_max_tract_frac),
            ),
            (
                "sink_gate.no_reads.unenclosed_allele_min_expected >= 0",
                nr.unenclosed_allele_min_expected.is_finite()
                    && nr.unenclosed_allele_min_expected >= 0.0,
            ),
            (
                "sink_gate.pool_only.min_anchored_frac in [0, 1]",
                (0.0..=1.0).contains(&po.min_anchored_frac),
            ),
            (
                "sink_gate.pool_only.capture_background >= 0",
                po.capture_background.is_finite() && po.capture_background >= 0.0,
            ),
            (
                "sink_gate.pool_only.capture_motif_weight >= 0",
                po.capture_motif_weight.is_finite() && po.capture_motif_weight >= 0.0,
            ),
            (
                "sink_gate.pool_only.capture_irr_tail_max in [0, 1]",
                (0.0..=1.0).contains(&po.capture_irr_tail_max),
            ),
            (
                "sink_gate.pool_shared.min_label_frac in [0, 1]",
                (0.0..=1.0).contains(&ps.min_label_frac),
            ),
            (
                "sink_gate.satellite_flank.anchor_slack_bp >= 0",
                sf.anchor_slack_bp >= 0,
            ),
            (
                "sink_gate.satellite_flank.irr_excess_purity in [0, 1]",
                (0.0..=1.0).contains(&sf.irr_excess_purity),
            ),
            (
                "sink_gate.satellite_flank.irr_purity_bar_max in [0, 1]",
                (0.0..=1.0).contains(&sf.irr_purity_bar_max),
            ),
        ]
    }

    /// Mean-Phred low-quality gates within the Phred range reads report.
    pub(super) fn quality_gate_rules(&self) -> [(&'static str, bool); 2] {
        [
            (
                "low_qual_mean_q in [0, 60]",
                (0.0..=60.0).contains(&self.low_qual_mean_q),
            ),
            (
                "long_low_qual_mean_q in [0, 60]",
                (0.0..=60.0).contains(&self.long_low_qual_mean_q),
            ),
        ]
    }

    /// Long-read knobs that are probabilities or shares, by name.
    pub(super) fn long_read_probabilities(&self) -> [(&'static str, f64); 8] {
        [
            ("long_stutter_per_unit", self.long_stutter_per_unit),
            (
                "long_stutter_expansion_share",
                self.long_stutter_expansion_share,
            ),
            (
                "long_amplicon_dup_max_fraction",
                self.long_amplicon_dup_max_fraction,
            ),
            ("long_min_allele_fraction", self.long_min_allele_fraction),
            (
                "long_min_allele_fraction_amplicon",
                self.long_min_allele_fraction_amplicon,
            ),
            (
                "long_small_allele_max_fraction",
                self.long_small_allele_max_fraction,
            ),
            (
                "long_somatic_mad_cap_max_outlier_share",
                self.long_somatic_mad_cap_max_outlier_share,
            ),
            ("long_half_unit_tie_credit", self.long_half_unit_tie_credit),
        ]
    }

    /// Long-read ordering rules, each with its rule text.
    pub(super) fn long_read_ordering_rules(&self) -> [(&'static str, bool); 6] {
        [
            ("long_het_min_unit_sd > 0", self.long_het_min_unit_sd > 0.0),
            (
                "long_het_shared_mode_share in (0, 1]",
                self.long_het_shared_mode_share > 0.0 && self.long_het_shared_mode_share <= 1.0,
            ),
            (
                "long_phase_somatic_sd_ratio >= 1",
                self.long_phase_somatic_sd_ratio >= 1.0,
            ),
            (
                "long_somatic_mad_cap >= 1",
                self.long_somatic_mad_cap >= 1.0,
            ),
            (
                "1 <= long_min_allele_reads <= long_min_allele_reads_cap",
                (1..=self.long_min_allele_reads_cap).contains(&self.long_min_allele_reads),
            ),
            (
                "long_half_unit_max_motif_len >= 2 and even",
                self.long_half_unit_max_motif_len >= 2
                    && self.long_half_unit_max_motif_len.is_multiple_of(2),
            ),
        ]
    }

    /// WS-2K chance-edge knobs the cut cannot use.
    pub(super) fn edge_chance_rules(&self) -> [(&'static str, bool); 14] {
        [
            (
                "partial_class_min_llr >= 0",
                self.partial_class_min_llr >= 0.0,
            ),
            (
                "partial_class_min_reads >= 1",
                self.partial_class_min_reads >= 1,
            ),
            ("edge_chance_min_llr >= 0", self.edge_chance_min_llr >= 0.0),
            (
                "short_anchor_min_llr >= 0",
                self.short_anchor_min_llr >= 0.0,
            ),
            ("far_flank_indel_llr >= 0", self.far_flank_indel_llr >= 0.0),
            (
                "partial_far_homolog_margin >= 0",
                self.partial_far_homolog_margin >= 0.0,
            ),
            (
                "spanning_far_trim_min_llr >= 0",
                self.spanning_far_trim_min_llr >= 0.0,
            ),
            ("joint_bp_decay > 0", self.joint_bp_decay > 0.0),
            ("edge_insert_key_bp > 0", self.edge_insert_key_bp > 0),
            (
                "edge_insert_min_reads >= 2",
                self.edge_insert_min_reads >= 2,
            ),
            (
                "edge_chance_phase_switch_llr >= 0",
                self.edge_chance_phase_switch_llr >= 0.0,
            ),
            (
                "markdup_copy_max_mismatch < min_anchor_bp",
                usize::try_from(self.markdup_copy_max_mismatch)
                    .is_ok_and(|m| m < self.min_anchor_bp),
            ),
            (
                "markdup_copy_min_base_q <= MAX_PHRED",
                self.markdup_copy_min_base_q <= crate::genotype::types::MAX_PHRED,
            ),
            (
                "markdup_copy_max_stutter_units <= STUTTER_HALF_WIDTH",
                usize::try_from(self.markdup_copy_max_stutter_units)
                    .is_ok_and(|k| k <= crate::genotype::short_rates::STUTTER_HALF_WIDTH),
            ),
        ]
    }

    pub(super) fn ordering_rules(&self) -> [(&'static str, bool); 21] {
        [
            // A 1-error piece under 8 bp fits ~1 in 300 random read ends: no anchor.
            (
                "rescue_anchor_mism_min_bp >= 8",
                self.rescue_anchor_mism_min_bp >= 8,
            ),
            (
                "stutter_min_slip <= stutter_max_slip",
                self.stutter_min_slip <= self.stutter_max_slip,
            ),
            (
                "enclosing_min_anchor_bp <= enclosing_max_anchor_bp",
                self.enclosing_min_anchor_bp <= self.enclosing_max_anchor_bp,
            ),
            (
                "grid_min_dense_units <= grid_max_dense_units",
                self.grid_min_dense_units <= self.grid_max_dense_units,
            ),
            (
                "grid_tail_step_breaks ascending",
                self.grid_tail_step_breaks[0] <= self.grid_tail_step_breaks[1],
            ),
            ("gamma_poisson_phi > 0", self.gamma_poisson_phi > 0.0),
            ("triploid_top_k > 0", self.triploid_top_k > 0),
            ("segment_state_cap > 0", self.segment_state_cap > 0),
            ("segment_max_values > 0", self.segment_max_values > 0),
            ("segment_min_run > 0", self.segment_min_run > 0),
            ("seed_anchor_bp > 0", self.seed_anchor_bp > 0),
            (
                "purity_phase_window_bp > 0",
                self.purity_phase_window_bp > 0,
            ),
            (
                "default_max_insert_bp <= 5000 (insert histogram size)",
                self.default_max_insert_bp <= crate::genotype::calibrate::HARD_MAX_INSERT,
            ),
            ("min_anchor_bp > 0", self.min_anchor_bp > 0),
            ("shared_pool_max_iters > 0", self.shared_pool_max_iters > 0),
            (
                "single_read_allele_min_ratio >= 1 and single_read_allele_min_bp >= 30",
                self.single_read_allele_min_ratio >= 1.0 && self.single_read_allele_min_bp >= 30,
            ),
            (
                "flank_reprobe_offsets_bp > 0 and strictly ascending",
                self.flank_reprobe_offsets_bp[0] > 0
                    && self.flank_reprobe_offsets_bp.is_sorted_by(|a, b| a < b),
            ),
            (
                "0 < weak_anchor_base_err <= weak_anchor_max_base_err <= 0.75",
                self.weak_anchor_base_err > 0.0
                    && self.weak_anchor_base_err <= self.weak_anchor_max_base_err
                    && self.weak_anchor_max_base_err <= 0.75,
            ),
            ("max_short_templates > 0", self.max_short_templates > 0),
            ("sink_fetch_window_bp > 0", self.sink_fetch_window_bp > 0),
            (
                "grid_tail_steps > 0",
                self.grid_tail_steps.iter().all(|&s| s > 0),
            ),
        ]
    }
}
