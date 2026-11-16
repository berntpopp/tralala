//! Sink-sweep knobs (`"sink_gate"` JSON section): mate-rescue density guard and where pure
//! in-repeat pairs are counted.

use serde::{Deserialize, Serialize};

/// The `"sink_gate"` JSON section (`--no-irr-sinks` skips the sink sweep).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct SinkGateParams {
    /// Mate-rescue density guard (the `"rescue_guard"` sub-section).
    pub rescue_guard: RescueGuardParams,
    /// Whether pure in-repeat reads in rescue-only sweep windows feed the per-motif pure-pair
    /// pool (`true`, legacy). `false`: only reads placed in declared sink tracts (and unplaced
    /// reads) do, so a motif's pool no longer depends on which other loci sent mates where.
    pub irr_from_rescue: bool,
}

impl Default for SinkGateParams {
    fn default() -> Self {
        Self::DEFAULT
    }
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
    /// Uncompressed `BAM` bytes per record (`380`: 378 measured on the same slice), for the
    /// part of an index chunk inside one `BGZF` block.
    pub bam_uncompressed_bytes_per_record: f64,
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
        bam_uncompressed_bytes_per_record: 380.0,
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
        rescue_guard: RescueGuardParams::DEFAULT,
        irr_from_rescue: true,
    };
}

#[cfg(test)]
mod tests {
    use crate::genotype::ShortModelParams;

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

    #[test]
    fn irr_from_rescue_defaults_on_and_json_turns_it_off() {
        assert!(ShortModelParams::default().sink_gate.irr_from_rescue);
        let j = r#"{"sink_gate":{"irr_from_rescue":false}}"#;
        let p = ShortModelParams::from_json(j).unwrap().sink_gate;
        assert!(!p.irr_from_rescue);
        assert_eq!(p.rescue_guard, super::RescueGuardParams::DEFAULT);
    }
}
