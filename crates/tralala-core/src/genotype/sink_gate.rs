//! Whether a short-read harvest runs the reference sink sweep (`"sink_gate"` JSON section).

use serde::{Deserialize, Serialize};

use super::unit_kmers::{
    UnitKmers, best_irr_motif_purity_with_kmers, locus_has_multi_or_long_units,
};
use crate::catalog::LocusSpec;

/// When the reference sink tracts are swept.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum SinkSweepMode {
    /// Every indexed short-read harvest sweeps them (the default).
    Always,
    /// Only when some locus shows long-allele evidence in its own reads.
    Auto,
    /// Only the tracts whose motif a firing locus has.
    Motif,
    /// Never: as `--no-irr-sinks`.
    Never,
}

/// The `auto` trigger: a locus fires on `min_evidence_reads` repeat reads (whole read, or a
/// soft clip of at least `min_clip_bp`, at least `min_purity` pure for its motifs), or on
/// `min_away_mates` anchors near the repeat whose mate is unmapped, on another contig or farther
/// than `away_min_distance_bp`, making up at least `min_away_fraction` of those anchors.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct SinkGateParams {
    /// `always` (default), `auto`, `motif` or `never`.
    pub mode: SinkSweepMode,
    /// Repeat purity of a read or clip counting as long-allele evidence (`0.80`: the harvest's
    /// own `IRR` floor, below which purity is not measured exactly).
    pub min_purity: f64,
    /// Shortest soft clip in bp scored for purity (`24`: the purity scorer's minimum).
    pub min_clip_bp: u32,
    /// Repeat reads or clips firing a locus (`1`: a missed trigger can lose an expansion).
    pub min_evidence_reads: u32,
    /// Distance in bp from the repeat within which reads count (`650`; anchors: `MAPQ >= 10`).
    pub anchor_window_bp: i64,
    /// Mate distance in bp past which an anchor's mate is away (`1000`).
    pub away_min_distance_bp: i64,
    /// Away-mate anchors firing a locus (`3`) ...
    pub min_away_mates: u32,
    /// ... when they are at least this share of the anchors (`0.05`).
    pub min_away_fraction: f64,
    /// Mate-rescue density guard (the `"rescue_guard"` sub-section).
    pub rescue_guard: RescueGuardParams,
}

/// Whether the mate-rescue density guard drops windows.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum RescueGuardMode {
    /// Every planned mate window is decoded (the default).
    Off,
    /// Rescue-only windows estimated too dense per wanted mate are not decoded.
    On,
}

/// Mate-rescue density guard: a merged sweep window holding wanted mates and no sink tract is
/// not decoded when its records estimated from the index exceed `max_records_per_mate` per
/// wanted mate (collapsed pileups: `chrM`, decoys, `rDNA`). Its mates are just not rescued.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct RescueGuardParams {
    /// `off` (default: output-changing, pending a sim A/B) or `on`.
    pub mode: RescueGuardMode,
    /// Estimated records per wanted mate past which a window is dropped (`20000`; a 2 kb
    /// window at 30x holds ~400, its `BAI` estimate up to ~4000 with tile and gap slack).
    pub max_records_per_mate: f64,
    /// Compressed `BAM` bytes per record (`55`: 57 measured on an `HG002` NovaSeq 30x slice).
    pub bam_bytes_per_record: f64,
    /// Compressed `CRAM` bytes per record (`35`; real 30x `CRAM`s run ~25, so this errs
    /// toward fewer estimated records).
    pub cram_bytes_per_record: f64,
}

impl RescueGuardParams {
    /// The defaults, `const` for test fixtures.
    pub const DEFAULT: Self = Self {
        mode: RescueGuardMode::Off,
        max_records_per_mate: 20_000.0,
        bam_bytes_per_record: 55.0,
        cram_bytes_per_record: 35.0,
    };
}

impl Default for RescueGuardParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

impl SinkGateParams {
    /// The defaults, `const` for test fixtures.
    pub const DEFAULT: Self = Self {
        mode: SinkSweepMode::Always,
        min_purity: 0.80,
        min_clip_bp: 24,
        min_evidence_reads: 1,
        anchor_window_bp: 650,
        away_min_distance_bp: 1_000,
        min_away_mates: 3,
        min_away_fraction: 0.05,
        rescue_guard: RescueGuardParams::DEFAULT,
    };
}

impl Default for SinkGateParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

/// Per-locus repeat purity of a read, as the genotyper's `IRR` test scores it (degenerate and
/// multi-unit motifs through the locus unit k-mers, built once): `0.0` when unscored.
pub fn locus_irr_purity(locus: &LocusSpec) -> impl Fn(&[u8]) -> f64 + '_ {
    let uk = locus_has_multi_or_long_units(locus).then(|| UnitKmers::from_locus(locus));
    // No phase-window chunking: gate inputs are short reads and their clips.
    move |seq| {
        best_irr_motif_purity_with_kmers(seq, locus, uk.as_ref(), usize::MAX >> 1)
            .map_or(0.0, |(_, p)| p)
    }
}

#[cfg(test)]
mod tests {
    use super::SinkSweepMode;
    use crate::genotype::ShortModelParams;

    #[test]
    fn default_is_always_and_json_selects_auto() {
        let mode = ShortModelParams::default().sink_gate.mode;
        assert_eq!(mode, SinkSweepMode::Always);
        let p = ShortModelParams::from_json(r#"{"sink_gate":{"mode":"auto"}}"#).unwrap();
        assert_eq!(p.sink_gate.mode, SinkSweepMode::Auto);
        assert!(ShortModelParams::from_json(r#"{"sink_gate":{"mode":"sometimes"}}"#).is_err());
    }

    #[test]
    fn rescue_guard_defaults_off_and_json_turns_it_on() {
        use super::RescueGuardMode;
        let g = ShortModelParams::default().sink_gate.rescue_guard;
        assert_eq!(g.mode, RescueGuardMode::Off);
        let j = r#"{"sink_gate":{"rescue_guard":{"mode":"on","max_records_per_mate":5000}}}"#;
        let g = ShortModelParams::from_json(j)
            .unwrap()
            .sink_gate
            .rescue_guard;
        assert_eq!(g.mode, RescueGuardMode::On);
        assert!((g.max_records_per_mate - 5_000.0).abs() < 1e-9);
        assert!((g.bam_bytes_per_record - 55.0).abs() < 1e-9);
    }
}
