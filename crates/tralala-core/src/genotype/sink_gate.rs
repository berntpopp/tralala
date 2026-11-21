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
    /// Satellite-embedded locus gate (the `"satellite_flank"` sub-section).
    pub satellite_flank: super::satellite::SatelliteFlankParams,
    /// Pool-only supra-fragment call flag (the `"pool_only"` sub-section).
    pub pool_only: super::pool_only::PoolOnlyParams,
    /// Shared-pool loci flag and `REPCI` (the `"pool_shared"` sub-section).
    pub pool_shared: super::pool_shared::PoolSharedParams,
    /// Short-read `NoReads` no-call (the `"no_reads"` sub-section).
    pub no_reads: super::no_reads::NoReadsParams,
    /// Which reads count as pure in-repeat reads for the pool (the `"pure_irr"` sub-section).
    pub pure_irr: PureIrrParams,
}

/// Pure in-repeat read tests of the pure-pair pool (`"sink_gate": {"pure_irr": {..}}`).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct PureIrrParams {
    /// Catalogue-motif purity both mates of a pooled pair reach (`0.85`).
    pub min_purity: f64,
    /// Bases a read's degenerate family class (`CNG`) must explain beyond its best single member
    /// before the read counts under the family label as a codon mix (`3`): a pure `CAG` read
    /// with one sequencing error at the varying position keeps `AGC`.
    pub family_min_explained_bases: usize,
    /// Purity both mates reach on a capture assay (`0.95`): native GC-rich tract reads at
    /// 50-85 % leak into the pool of a capture library, expansion fragments are near pure.
    pub capture_min_purity: f64,
    /// Exact flank bases at a read end that make a pure-scoring read its locus's junction read
    /// (ws-29): `min_anchor_bp` (default 10), which [`ShortModelParams::sink_gate_for`](super::params::ShortModelParams::sink_gate_for) copies
    /// in; not a knob of its own.
    #[serde(skip)]
    pub junction_anchor_bp: usize,
    /// Longest junction flank piece tested at a pure-scoring read's end (`63`, ws-29): the
    /// classifier's 64 bp flank probe (`fragment_anchor::FLANK_PROBE_BP`) less one, the longest
    /// terminal piece `short_terminal_anchor` tests. The fragwide `C9` 2/60 sink pairs held
    /// 10-40 bp (`~/work/tmp/ws29/data/fragwide`, ws-29 trace).
    pub junction_max_piece_bp: usize,
}

impl PureIrrParams {
    /// The defaults, `const` for test fixtures.
    pub const DEFAULT: Self = Self {
        min_purity: 0.85,
        family_min_explained_bases: 3,
        capture_min_purity: 0.95,
        junction_anchor_bp: 10,
        junction_max_piece_bp: 63,
    };

    /// Range rules of the section, each with its rule text.
    #[must_use]
    pub(crate) fn rules(&self) -> [(&'static str, bool); 1] {
        [(
            "sink_gate.pure_irr.junction_max_piece_bp >= 1",
            self.junction_max_piece_bp >= 1,
        )]
    }
}

impl Default for PureIrrParams {
    fn default() -> Self {
        Self::DEFAULT
    }
}

impl super::params::ShortModelParams {
    /// The sink gate of `assay` ([`SinkGateParams::for_assay`]), its junction reads anchored
    /// at `min_anchor_bp` like the classifier's.
    #[must_use]
    pub fn sink_gate_for(&self, assay: super::types::AssayMode) -> SinkGateParams {
        let mut gate = self.sink_gate.for_assay(assay);
        gate.pure_irr.junction_anchor_bp = self.min_anchor_bp;
        gate
    }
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
/// wanted mate (collapsed pileups: `chrM`, decoys, `rDNA`), unless it holds `keep_min_mates`.
/// Its mates are just not rescued.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct RescueGuardParams {
    /// `off` (default: output-changing, pending a sim A/B) or `on`.
    pub mode: RescueGuardMode,
    /// Estimated records per wanted mate past which a window is dropped (`20000`; a 2 kb
    /// window at 30x holds ~400, and the estimate counts only the window's share of its index
    /// tiles, so 20000 is a ~50x pileup per mate). ponytail: the share assumes reads spread evenly
    /// over a tile; a narrow pileup alone in a tile needs ~8x more before it is dropped.
    pub max_records_per_mate: f64,
    /// Windows with at least this many wanted mates are never dropped (`50`): a satellite
    /// holding hundreds of a locus's mates is its evidence, not a stray pileup.
    pub keep_min_mates: usize,
    /// Compressed `BAM` bytes per record, used only when the index has no pseudo-bin counts to
    /// measure it per file (`55`: 57 on an `HG002` NovaSeq 30x slice, 60.4 on the whole file).
    pub bam_bytes_per_record: f64,
    /// Uncompressed `BAM` bytes per record (`380`: 378 measured on the same slice), for the
    /// part of an index chunk inside one `BGZF` block.
    pub bam_uncompressed_bytes_per_record: f64,
    /// Compressed `CRAM` bytes per record (`60`: 62.8 measured on a whole `HiSeq X` 30x `CRAM`;
    /// lossy binned-quality archives run 20-30, so set it lower for those).
    pub cram_bytes_per_record: f64,
}

impl RescueGuardParams {
    /// The defaults, `const` for test fixtures.
    pub const DEFAULT: Self = Self {
        mode: RescueGuardMode::On,
        max_records_per_mate: 20_000.0,
        keep_min_mates: 50,
        bam_bytes_per_record: 55.0,
        bam_uncompressed_bytes_per_record: 380.0,
        cram_bytes_per_record: 60.0,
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
        satellite_flank: super::satellite::SatelliteFlankParams::DEFAULT,
        pool_only: super::pool_only::PoolOnlyParams::DEFAULT,
        pool_shared: super::pool_shared::PoolSharedParams::DEFAULT,
        no_reads: super::no_reads::NoReadsParams::DEFAULT,
        pure_irr: PureIrrParams::DEFAULT,
    };

    /// The gate a sweep of `assay` uses: capture counts pure reads at `capture_min_purity`.
    #[must_use]
    pub fn for_assay(mut self, assay: super::types::AssayMode) -> Self {
        if assay == super::types::AssayMode::Capture {
            let p = &mut self.pure_irr;
            p.min_purity = p.min_purity.max(p.capture_min_purity);
        }
        self
    }
}

#[cfg(test)]
mod tests {
    use crate::genotype::ShortModelParams;

    #[test]
    fn rescue_guard_defaults_on_and_json_tunes_it() {
        use super::RescueGuardMode;
        let g = ShortModelParams::default().sink_gate.rescue_guard;
        assert_eq!(g.mode, RescueGuardMode::On);
        let off = r#"{"sink_gate":{"rescue_guard":{"mode":"off"}}}"#;
        let g = ShortModelParams::from_json(off)
            .unwrap()
            .sink_gate
            .rescue_guard;
        assert_eq!(g.mode, RescueGuardMode::Off);
        let j = r#"{"sink_gate":{"rescue_guard":{"mode":"on","max_records_per_mate":5000}}}"#;
        let g = ShortModelParams::from_json(j)
            .unwrap()
            .sink_gate
            .rescue_guard;
        assert_eq!(g.mode, RescueGuardMode::On);
        assert!((g.max_records_per_mate - 5_000.0).abs() < 1e-9);
        assert!((g.bam_bytes_per_record - 55.0).abs() < 1e-9);
        assert_eq!(g.keep_min_mates, 50);
    }

    /// Capture sweeps count pure reads at the stricter `capture_min_purity`; WGS keeps its gate.
    #[test]
    fn capture_gate_is_stricter_and_wgs_unchanged() {
        use crate::genotype::types::AssayMode;
        let g = super::SinkGateParams::DEFAULT;
        assert_eq!(g.for_assay(AssayMode::Wgs), g);
        let c = g.for_assay(AssayMode::Capture).pure_irr.min_purity;
        assert!((c - 0.95).abs() < 1e-12, "{c}");
    }

    #[test]
    fn irr_from_rescue_defaults_on_and_json_turns_it_off() {
        assert!(ShortModelParams::default().sink_gate.irr_from_rescue);
        let j = r#"{"sink_gate":{"irr_from_rescue":false}}"#;
        let p = ShortModelParams::from_json(j).unwrap().sink_gate;
        assert!(!p.irr_from_rescue);
        assert_eq!(p.rescue_guard, super::RescueGuardParams::DEFAULT);
    }

    #[test]
    fn pool_shared_defaults_on_and_json_turns_it_off() {
        assert!(ShortModelParams::default().sink_gate.pool_shared.enabled);
        let j = r#"{"sink_gate":{"pool_shared":{"enabled":false}}}"#;
        assert!(
            !ShortModelParams::from_json(j)
                .unwrap()
                .sink_gate
                .pool_shared
                .enabled
        );
    }

    #[test]
    fn pure_irr_defaults_and_json_override() {
        let d = ShortModelParams::default().sink_gate.pure_irr;
        assert_eq!(d, super::PureIrrParams::DEFAULT);
        assert!((d.min_purity - 0.85).abs() < 1e-12);
        assert_eq!(d.family_min_explained_bases, 3);
        let j = r#"{"sink_gate":{"pure_irr":{"family_min_explained_bases":5}}}"#;
        let p = ShortModelParams::from_json(j).unwrap().sink_gate.pure_irr;
        assert_eq!(p.family_min_explained_bases, 5);
        assert!((p.min_purity - 0.85).abs() < 1e-12);
        let j = r#"{"sink_gate":{"pure_irr":{"min_purity":0.9}}}"#;
        let p = ShortModelParams::from_json(j).unwrap().sink_gate.pure_irr;
        assert!((p.min_purity - 0.9).abs() < 1e-12);
        assert!(ShortModelParams::from_json(r#"{"sink_gate":{"pure_irr":{"x":1}}}"#).is_err());
    }

    /// The junction piece cap is a validated knob; the anchor length is `min_anchor_bp`'s.
    #[test]
    fn junction_piece_knobs_follow_config() {
        let m = ShortModelParams::default();
        assert_eq!(m.sink_gate.pure_irr.junction_max_piece_bp, 63);
        let j = r#"{"min_anchor_bp":12,"sink_gate":{"pure_irr":{"junction_max_piece_bp":40}}}"#;
        let m = ShortModelParams::from_json(j).unwrap();
        let g = m
            .sink_gate_for(super::super::types::AssayMode::Wgs)
            .pure_irr;
        assert_eq!((g.junction_anchor_bp, g.junction_max_piece_bp), (12, 40));
        let bad = r#"{"sink_gate":{"pure_irr":{"junction_max_piece_bp":0}}}"#;
        assert!(ShortModelParams::from_json(bad).is_err());
    }
}
