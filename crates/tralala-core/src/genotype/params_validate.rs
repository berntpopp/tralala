//! Parsing and validation of [`ShortModelParams`] (`--model-params`), split from `params.rs`.

use super::ShortModelParams;

impl ShortModelParams {
    /// Parses a JSON object of overrides; missing fields keep their defaults.
    /// # Errors
    /// Returns the `serde_json` message for malformed JSON, wrong types or unknown keys.
    pub fn from_json(text: &str) -> Result<Self, String> {
        let p: Self = serde_json::from_str(text).map_err(|e| e.to_string())?;
        p.validate().map(|()| p)
    }

    /// Fields that are probabilities or purities, by name.
    fn probabilities(&self) -> [(&'static str, f64); 43] {
        [
            ("boundary_probe_max_err", self.boundary_probe_max_err),
            (
                "boundary_probe_max_err_low_qual",
                self.boundary_probe_max_err_low_qual,
            ),
            ("flank_max_err", self.flank_max_err),
            ("flank_max_err_low_qual", self.flank_max_err_low_qual),
            ("short_floor_eps", self.short_floor_eps),
            ("partial_step_factor", self.partial_step_factor),
            ("spanning_step_factor", self.spanning_step_factor),
            ("branch_mismatch_penalty", self.branch_mismatch_penalty),
            ("off_branch_fit", self.off_branch_fit),
            ("motif_mismatch_rate", self.motif_mismatch_rate),
            ("stutter_theta_pcr_free", self.stutter_theta_pcr_free),
            ("stutter_theta_pcr", self.stutter_theta_pcr),
            ("stutter_min_slip", self.stutter_min_slip),
            ("stutter_max_slip", self.stutter_max_slip),
            (
                "stutter_contraction_weight",
                self.stutter_contraction_weight,
            ),
            ("stutter_expansion_weight", self.stutter_expansion_weight),
            (
                "stutter_expansion_share_pcr_free",
                self.stutter_expansion_share_pcr_free,
            ),
            ("stutter_geom_rho", self.stutter_geom_rho),
            ("stutter_geom_continue", self.stutter_geom_continue),
            ("median_max_below_mass", self.median_max_below_mass),
            ("median_min_map_mass", self.median_min_map_mass),
            ("class_resolved_min_mass", self.class_resolved_min_mass),
            ("gq_size_tolerance_frac", self.gq_size_tolerance_frac),
            ("partial_min_purity", self.partial_min_purity),
            ("segment_contiguity_min", self.segment_contiguity_min),
            ("segment_purity_min", self.segment_purity_min),
            ("segment_cross_weight", self.segment_cross_weight),
            ("segment_cover_frac", self.segment_cover_frac),
            ("uncounted_min_purity", self.uncounted_min_purity),
            ("anchored_irr_min_purity", self.anchored_irr_min_purity),
            ("irr_phase_min_purity", self.irr_phase_min_purity),
            ("single_irr_min_purity", self.single_irr_min_purity),
            ("pair_irr_min_purity", self.pair_irr_min_purity),
            ("pair_irr_min_purity_kmers", self.pair_irr_min_purity_kmers),
            ("overflow_gap_min_purity", self.overflow_gap_min_purity),
            (
                "overflow_gap_min_decomp_purity",
                self.overflow_gap_min_decomp_purity,
            ),
            ("refine_mode_min_mass", self.refine_mode_min_mass),
            ("pcr_dup_fraction_min", self.pcr_dup_fraction_min),
            ("weak_anchor_base_err", self.weak_anchor_base_err),
            ("weak_anchor_max_base_err", self.weak_anchor_max_base_err),
            ("joint_bp_eps", self.joint_bp_eps),
            ("joint_retile_rate", self.joint_retile_rate),
            ("joint_state_min_frac", self.joint_state_min_frac),
        ]
    }

    /// Rejects unusable values (probabilities outside `[0, 1]`, inverted bounds, zero steps).
    /// # Errors
    /// Names the first offending field.
    pub fn validate(&self) -> Result<(), String> {
        let (probs, long_probs) = (self.probabilities(), self.long_read_probabilities());
        let mut probs = probs.iter().chain(&long_probs);
        if let Some((name, v)) = probs.find(|(_, v)| !(0.0..=1.0).contains(v)) {
            return Err(format!("{name} = {v} must lie in [0, 1]"));
        }
        let (rules, long_rules) = (self.ordering_rules(), self.long_read_ordering_rules());
        match rules
            .iter()
            .chain(&long_rules)
            .chain(&self.mosaic_rules())
            .chain(&self.sex.rules())
            .chain(&self.quality_gate_rules())
            .chain(&self.rate_rules())
            .chain(&self.mutation_rules())
            .chain(&self.section_rules())
            .chain(&self.sink_gate_section_rules())
            .chain(&self.amplicon.rules())
            .chain(&self.flank_realign.rules(self.flank_max_err))
            .chain(&self.edge_chance_rules())
            .chain(&self.gc_dropout.rules())
            .chain(&self.gc_dropout.sample_tract.rules())
            .chain(&self.read_guard.rules())
            .chain(&self.irr_robust.rules())
            .chain(&self.long_gq.rules())
            .chain(&self.long_censored.rules())
            .chain(&self.long_second_allele.rules())
            .chain(&self.long_consensus.rules())
            .chain(&self.long_slip.rules())
            .chain(&self.mut_long.rules())
            .chain(&self.mosaic_gq.rules())
            .chain(&self.hemizygous.rules())
            .chain(&self.haplotags.rules())
            .chain(&self.mc_split.rules())
            .chain(&self.class_motif.rules())
            .chain(&self.compound.rules())
            .chain(&self.sink_gate.pure_irr.rules())
            .find(|(_, ok)| !ok)
        {
            Some((rule, _)) => Err(format!("model params violate {rule}")),
            None => Ok(()),
        }
    }
}
