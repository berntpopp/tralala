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
    /// Longest junction flank piece tested at a pure-scoring read's end (`63`, ws-29): the
    /// classifier's 64 bp flank probe (`fragment_anchor::FLANK_PROBE_BP`) less one, the longest
    /// terminal piece `short_terminal_anchor` tests. The fragwide `C9` 2/60 sink pairs held
    /// 10-40 bp (`~/development/_data/work/tmp/ws29/data/fragwide`, ws-29 trace).
    pub junction_max_piece_bp: usize,
    /// Shortest junction flank piece that routes a pure-scoring sink read to a locus (`20`,
    /// ws-29), never below `min_anchor_bp`. The piece must be unique genome-wide: hg38 holds
    /// ~1e5 tracts each of `AC`, `AG`, `TC`, so ~2e5 flank ends per motif meet ~4e3 locus keys
    /// of a 2k catalogue; a 10 bp key (4^10 ~ 1e6 values) matched hundreds of them by chance
    /// (HG002 35x WGS, BIH rwspeed70 `5a04de7`: 38,745 pairs routed to 158 loci, 0/0 -> 0/1
    /// 150-390 bp), 4^20 ~ 1e12 does not. Fragwide `C9` junction pieces were 10-40 bp.
    pub junction_key_bp: usize,
    /// Route a sink pair whose pure-scoring read holds a locus junction piece to that locus
    /// as an anchored IRR (`false`, opt-in; ws-29). It recovers junction reads bwa parks on a
    /// sink of the motif (sim fragwide `C9` 2/60: 1.6 pairs per sweep, long median +3 -> +1,
    /// sinkbg bg 64 -> 60.5), but on real WGS same-motif and satellite tracts end with the
    /// same pieces: HG002 35x on the rw2k catalogue (BIH rwspeed70, `5a04de7`) routed 38,745
    /// pairs to 158 loci (0/0 -> 0/1, 150-390 bp alleles); a 20 bp key still routed 1,070
    /// (`AATGG` `HSat`, `TC`/`GA` flanks), and the classifier's unique-flank test rejects the
    /// `C9` piece itself. Off until a genome-unique junction test exists.
    pub route_junctions: bool,
    /// A pure read scored under a degenerate family label or a single-motif locus's motif,
    /// placed (below `placed_min_mapq` only past `placed_tie_margin`), whose alignment costs
    /// fewer edits (`NM` plus soft-clipped bp) than this times its edits to the pure repeat of
    /// the motif (the label's nearest member) is a reference tract's own read, not in-repeat
    /// evidence (`1.0`, the
    /// `irr_robust.flank_mate_err_ratio` rule; `0` disables). A multi-unit locus's canon that no
    /// single-motif locus weighs is not tested (ws-42b: fame3x `SAMD12` junction reads on another same-motif tract moved
    /// -13u); periodic single-motif reads are (ws-42c: gcreal219 `GAA` reference-tract reads
    /// put `SCA27B_FGF14` at ~310u, truth 50u). ws-42 gcreal
    /// FRA2A 250: 3-4 MAPQ-60 GC-mix background pairs per sweep counted under `FMR1`'s `CCN`
    /// label only when `FMR1` was in scope (+23u). Expansion reads are safe through the clip or
    /// indel cost past a reference tract shorter than the read (weakest for 100 bp reads at the
    /// 114-156 bp `TBP`, `RUNX2`, `CNBP` tracts).
    pub placed_edit_ratio: f64,
    /// Placements below this `MAPQ` nearly tie elsewhere (`5`, as `elsewhere_min_mapq`): they
    /// mark a read only past `placed_tie_margin`.
    pub placed_min_mapq: u8,
    /// Edits a placement below `placed_min_mapq` must save beyond the `placed_edit_ratio` rule
    /// to mark a read (`19`, ws-42f; = `junction_key_bp` - 1). bwa puts a multi-mapped
    /// expansion read on whichever reference tract's edge matches its flank piece by chance, and
    /// a piece shorter than `junction_key_bp` is not unique genome-wide, so it saves at most
    /// that many edits (gaarep FXN 19/150, FGF14 102/250, 6 sweeps: 7 reads of the simulated
    /// `GAA` alleles at `MAPQ` 0-2 saved 1-3 edits; without a margin 3 pool pairs were lost). A
    /// reference tract's own interrupted read saves its interruptions: ~1.2 `MAPQ` 0 `AS` =
    /// `XS` pairs per sweep from the `(GAGAAGGAGAAGAGG)n` tract at chr4:48.66 Mb saved 27-31
    /// edits and pooled under `AAG` untested (`FXN` +8u).
    pub placed_tie_margin: usize,
    /// Expect pooled pure mates to read as many flank bases as this gate's `min_purity` lets the
    /// locus's own flank sequence carry, unless the reference tract holds the mate
    /// (`SampleProfile::pure_pad_bp`; `true`, ws-42e; `false`: the classifier's
    /// `min_anchor_bp - 1` band). sim gaarep `FRDA_FXN` 19/150 and 19/250 were called
    /// +20.5u/+32.5u with 2.2-2.9 such pairs per sweep.
    pub flank_pad: bool,
    /// Widen the band only at a `WGS` locus that applies the sample's fitted `GC` curve (`true`,
    /// ws-36c r6). The constant `tract_efficiency` knots of a sample without sinks (the ReSeq2
    /// tune cells) and of capture loci were fitted to pure pairs counted with the classifier's
    /// band, and their `GC`-rich loci are over-expected already: tune v5.3 E/observed 1.3-1.8 at
    /// `NIPA1`/`FRA2A`/`FRAXE`/`C9` without the pad, which then cost >150u alleles 11u (v5.3), 12u
    /// (v5.4) and 10u (fame3x) at it4P115.
    pub flank_pad_needs_sample_curve: bool,
}

impl PureIrrParams {
    /// The defaults, `const` for test fixtures.
    pub const DEFAULT: Self = Self {
        min_purity: 0.85,
        family_min_explained_bases: 3,
        capture_min_purity: 0.95,
        junction_max_piece_bp: 63,
        junction_key_bp: 20,
        route_junctions: false,
        placed_edit_ratio: 1.0,
        placed_min_mapq: 5,
        placed_tie_margin: 19,
        flank_pad: true,
        flank_pad_needs_sample_curve: true,
    };

    /// Range rules of the section, each with its rule text.
    #[must_use]
    pub(crate) fn rules(&self) -> [(&'static str, bool); 2] {
        [
            (
                "sink_gate.pure_irr.junction_max_piece_bp >= 1",
                self.junction_max_piece_bp >= 1,
            ),
            (
                "1 <= sink_gate.pure_irr.junction_key_bp <= junction_max_piece_bp",
                (1..=self.junction_max_piece_bp).contains(&self.junction_key_bp),
            ),
        ]
    }
}

impl Default for PureIrrParams {
    fn default() -> Self {
        Self::DEFAULT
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
        assert!((d.placed_edit_ratio - 1.0).abs() < 1e-12);
        assert_eq!(d.placed_min_mapq, 5);
        assert_eq!(d.placed_tie_margin, 19);
        let j = r#"{"sink_gate":{"pure_irr":{"placed_edit_ratio":0}}}"#;
        let p = ShortModelParams::from_json(j).unwrap().sink_gate.pure_irr;
        assert!(p.placed_edit_ratio.abs() < 1e-12);
    }

    /// The junction piece cap is a validated knob (the anchor length is `min_anchor_bp`).
    #[test]
    fn junction_piece_knobs_follow_config() {
        let m = ShortModelParams::default();
        assert_eq!(m.sink_gate.pure_irr.junction_max_piece_bp, 63);
        let j = r#"{"sink_gate":{"pure_irr":{"junction_max_piece_bp":40}}}"#;
        let m = ShortModelParams::from_json(j).unwrap();
        assert_eq!(m.sink_gate.pure_irr.junction_max_piece_bp, 40);
        assert_eq!(m.sink_gate.pure_irr.junction_key_bp, 20);
        assert!(!m.sink_gate.pure_irr.route_junctions);
        let on = r#"{"sink_gate":{"pure_irr":{"route_junctions":true}}}"#;
        assert!(
            ShortModelParams::from_json(on)
                .unwrap()
                .sink_gate
                .pure_irr
                .route_junctions
        );
        let long_key = r#"{"sink_gate":{"pure_irr":{"junction_key_bp":64}}}"#;
        assert!(ShortModelParams::from_json(long_key).is_err());
        let bad = r#"{"sink_gate":{"pure_irr":{"junction_max_piece_bp":0}}}"#;
        assert!(ShortModelParams::from_json(bad).is_err());
    }
}
