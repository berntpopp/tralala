//! Tunable short-read model parameters (`GenotypeConfig::short_model`, CLI `--model-params`).
//! Defaults are the tuned values; JSON may override any subset, unknown keys are rejected.
//! Numeric-safety clamps (`ln` floors, `exp` clamps, the GQ cap) and geometry stay in code.

use serde::{Deserialize, Serialize};

/// Short-read genotyper model parameters (defaults: the tuned values).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct ShortModelParams {
    // --- Likelihood -------------------------------------------------------------------------
    /// Gamma-Poisson overdispersion `phi` of local and `IRR` fragment counts (`0.04`: WGS depth
    /// variance about 4 % beyond Poisson at typical coverage).
    pub gamma_poisson_phi: f64,
    /// Background mean of paired-`IRR` counts per motif bucket under no expansion (`0.05`).
    pub irr_background_mean: f64,
    /// Weight of a branch's log prior in the genotype score (`0.15`: priors nudge, reads decide).
    pub branch_prior_weight: f64,
    /// Scale of an enclosing read's mismap background relative to other fragments (`0.01`:
    /// both flanks anchored makes a mismap far less likely).
    pub enclosing_mismap_scale: f64,
    /// Mismap background per fragment, times `2 rho` and the `MAPQ` error (`1e-2`).
    pub mismap_rate_scale: f64,
    // --- Anchors ----------------------------------------------------------------------------
    /// Flank bases a read needs on each side to count as anchored in the model (`10`).
    pub min_anchor_bp: usize,
    /// Shortest terminal flank match accepted as an anchor by the read re-anchorer (`10`).
    pub min_short_anchor_bp: usize,
    /// Shortest exact flank piece tried when rescuing a read-end anchor (`5`).
    pub min_rescue_anchor_bp: usize,
    /// Exact unique flank seed that alone places a read-end junction (`12`).
    pub seed_anchor_bp: usize,
    /// Units a placed short-read junction may move back into its anchor (`2`, `0` off; WS-3L).
    pub junction_refine_max_units: usize,
    /// Local flank realigner (#53, see [`crate::genotype::flank_realign`]).
    pub flank_realign: crate::genotype::flank_realign::FlankRealignParams,
    /// Short-read mean Phred below which a read gets the `*_low_qual` probe budgets (`12`: at a
    /// true Q12 the strict budgets lose 4.8 % of 64 bp flank and 12.9 % of 20 bp boundary probes,
    /// at Q10 31 % and 32 %). Far below typical reported Q, so a run-wide few-Q miscalibration
    /// does not move reads across it (`13` moved one q6 call).
    pub low_qual_mean_q: f64,
    /// [`Self::low_qual_mean_q`] for long reads (`20`), whose mean Q sits near the gate by design.
    pub long_low_qual_mean_q: f64,
    /// Boundary-probe mismatch rate for reads at or above the low-quality gate (`0.10`).
    pub boundary_probe_max_err: f64,
    /// Boundary-probe mismatch rate for lower-quality reads (`0.16`).
    pub boundary_probe_max_err_low_qual: f64,
    /// Edits fewer a boundary-probe hit must need on its read bases than the locus repeat (`1`):
    /// bases the repeat fits as well are no junction (a read ending in the repeat, impure flank).
    pub boundary_probe_repeat_excess: u32,
    /// Flank-probe mismatch rate for reads at or above the low-quality gate (`0.11`).
    pub flank_max_err: f64,
    /// Flank-probe mismatch rate for lower-quality reads (`0.18`).
    pub flank_max_err_low_qual: f64,
    // --- Fragment rates ---------------------------------------------------------------------
    /// Soft floor on alleles shorter than a read's observed repeat (design §4.5 D1, `0.05`): a
    /// wrongly anchored far flank (Illumina 3' errors) must not rule the true allele out.
    pub short_floor_eps: f64,
    /// Rate factor for a partial read one unit (or one unit length) past the allele (`0.45`).
    pub partial_step_factor: f64,
    /// Rate factor per spanning pair whose repeat overhang exceeds the allele by up to
    /// [`Self::spanning_step_units`] units (`0.45`: read-end errors mimic the repeat, OPDM1 +1).
    pub spanning_step_factor: f64,
    /// Missing units a spanning pair may show before the soft floor applies (`2`).
    pub spanning_step_units: u32,
    /// Rate penalty for a partial read decomposed on another catalogue branch (`1e-3`).
    pub branch_mismatch_penalty: f64,
    /// Relative fit of an enclosing read on a branch other than its best one (`1e-6`).
    pub off_branch_fit: f64,
    /// Rate of an anchored `IRR` whose motif the branch does not carry (`1e-9`).
    pub motif_mismatch_rate: f64,
    /// Weight of an enclosing read implying an allele longer than it can enclose (`0.02`).
    pub over_read_enclosing_weight: f64,
    /// Slack in bp on the longest allele a read can enclose (`4`).
    pub enclosing_len_slack_bp: u32,
    /// Smallest read length in bp used by the integrated local rate (`50`).
    pub min_model_read_len_bp: u32,
    /// `GC`-ratio floor scaling anchored-`IRR` positions (`0.5`, #21.2): below it longer alleles win.
    pub airr_min_gc_ratio: f64,
    // --- Stutter ----------------------------------------------------------------------------
    /// Per-unit slip probability for PCR-free libraries (`5e-4`).
    pub stutter_theta_pcr_free: f64,
    /// Per-unit slip probability for PCR libraries and `Auto` (`4e-3`).
    pub stutter_theta_pcr: f64,
    /// Lower clamp on the total slip probability (`1e-4`).
    pub stutter_min_slip: f64,
    /// Upper clamp on the total slip probability (`0.45`).
    pub stutter_max_slip: f64,
    /// Share of slips that contract (`0.90`).
    pub stutter_contraction_weight: f64,
    /// Share of slips that expand (`0.10`).
    pub stutter_expansion_weight: f64,
    /// Share of slips that expand in a PCR-free library, replacing the split above (`0.35`, the
    /// v3 sim's HG002 PCR-free fit): at 9:1 two stutter-plus reads made a het (OPMD 10/11).
    pub stutter_expansion_share_pcr_free: f64,
    /// Geometric step-size `rho` of a slip (`0.85`, HipSTR/GangSTR).
    pub stutter_geom_rho: f64,
    /// Geometric continuation `1 - rho` (`0.15`); a separate field so the default is exact.
    pub stutter_geom_continue: f64,
    /// Scale of the stutter tail beyond +-3 units (`1e-5`).
    pub stutter_tail_scale: f64,
    /// Exponential decay per unit of the stutter tail beyond +-3 units (`1.4`).
    pub stutter_tail_decay: f64,
    // --- Calls ------------------------------------------------------------------------------
    /// Posterior-median rule: largest mass below the MAP for a one-sided posterior (`0.10`, R10).
    pub median_max_below_mass: f64,
    /// Posterior-median rule: smallest MAP mass (`0.20`: flat posteriors drift, NIID).
    pub median_min_map_mass: f64,
    /// Short-read posterior mass on an allele's branch that resolves its class without an allele
    /// sequence (`0.99`, #26: supra-read benign `RFC1`/`SCA37` alleles took the worst class band).
    pub class_resolved_min_mass: f64,
    /// GQ of a supra-read allele counts tuples within this fraction of its repeat count (`0.10`,
    /// #18: a 150-unit `GLS` allele's posterior spreads over +-30 units, so exact-match GQ is 0).
    pub gq_size_tolerance_frac: f64,
    /// GQ cap when two or more split tracts are heterozygous (unphased pairing, `3`).
    pub unphased_gq: u32,
    /// Candidates kept per slot in the exhaustive triploid enumeration (`28`).
    pub triploid_top_k: usize,
    /// Log prior of a dynamic motif-switch branch (`-6.0`).
    pub novel_branch_ln_prior: f64,
    /// Shortest interior literal that splits a locus into tracts (`20`: two 10 bp anchors).
    pub split_literal_bp: usize,
    /// Motif purity of sequences longer than twice this many bp is scored per chunk with its own
    /// phase (`150`): one HiFi indel in a multi-kb run would otherwise shift every later base out
    /// of phase (lr2n FRA2A 3.5 kb overflow gaps scored < 0.75 and every spanning read was lost).
    pub purity_phase_window_bp: usize,
    // --- Fragment classification ------------------------------------------------------------
    /// Decomposition purity a flanking partial needs (`0.75`).
    pub partial_min_purity: f64,
    /// Share of reads completing a motif-switch segment that must show it as a run (`0.80`).
    pub segment_contiguity_min: f64,
    /// Units a segment needs to count as a run; a shorter open end is a clipped unit (`2`).
    pub segment_min_run: u32,
    /// Decomposition purity a read needs to vote for a per-segment state (`0.85`).
    pub segment_purity_min: f64,
    /// Exponent on a literal-crossing partial's per-segment stutter: weaker than enclosing (`0.25`).
    pub segment_cross_weight: f64,
    /// Segment-vector states beyond this fall back to 1-D (`3000`; expanded DM2 ~2500, ~0.9 s).
    pub segment_state_cap: usize,
    /// Observed per-segment counts kept as cluster centres, by read support (`4`).
    pub segment_max_values: usize,
    /// Observed per-segment counts are expanded by `±` this many units (`1`).
    pub segment_cluster_radius: u32,
    /// Segment states must lie within `max(radius, frac x total)` of every coarse 1-D allele, else
    /// the branch keeps the 1-D grid (an expanded segment no read completes is unrepresentable).
    pub segment_cover_frac: f64,
    /// Enclosing-read purity that informs an uncounted segment's modal length (`0.80`).
    pub uncounted_min_purity: f64,
    /// Purity of the in-repeat mate of an anchored `IRR` (`0.80`; locus classification only).
    pub anchored_irr_min_purity: f64,
    /// Purity from which such a mate's unit phase restricts its placements (`0.90`, WS-6C).
    pub irr_phase_min_purity: f64,
    /// Purity of an unpaired read counted as `IRR` (`0.88`).
    pub single_irr_min_purity: f64,
    /// Purity of both mates of a pure paired `IRR` (`0.85`). Locus classification only, as above.
    pub pair_irr_min_purity: f64,
    /// As [`Self::pair_irr_min_purity`] for multi-unit/long-unit loci scored by k-mers (`0.78`).
    pub pair_irr_min_purity_kmers: f64,
    /// Purity of the gap before an overflow flank hit (`0.78`, issue #17).
    pub overflow_gap_min_purity: f64,
    /// Long-read repeat-like decomposition purity floor (`0.72`): also passes that gap (indel-dense
    /// reads shift the motif phase, failing motif purity) and admits spanning/censored slices.
    pub overflow_gap_min_decomp_purity: f64,
    /// Offsets into a flank of the 64 bp probes tried when the adjacent probe misses a long read
    /// (`[64, 128, 192]`): an indel next to the repeat (FXN Alu) fails the adjacent one.
    pub flank_reprobe_offsets_bp: [usize; 3],
    /// Read bases a far probe hit must sit past the repeat boundary it places (`8`): a repeat-like
    /// far flank (FRA7A ZNF713 GCG-like, 192 bp out) matches inside the repeat of a read that
    /// ends there, with the boundary at the hit itself. Real hits keep the probe offset minus
    /// flank deletions (>= 17 bp on the long-read gate sets).
    pub flank_reprobe_min_flank_bp: usize,
    /// A single spanning long read calls an expanded allele (`FILTER=LowSupport`,
    /// `SINGLE_READ_ALLELE`) when it is at least this many times the other allele (`2.0`) and
    /// `single_read_allele_min_bp` long; at a locus with clinical bands, also `pathogenic` by them.
    pub single_read_allele_min_ratio: f64,
    /// Length floor of that read in bp (`300`: past the normal range of the known STR loci; at
    /// least 30, below which spanning slices skip the repeat-like check).
    pub single_read_allele_min_bp: u32,
    /// GQ cap of a call with a single-read allele (`3`).
    pub single_read_allele_gq: u32,
    /// Long reads ending inside the expansion (the censored rescue's test: at least 2, past the
    /// normal allele by > 12 units) lift that flag (`true`): they prove the expansion, only its
    /// size rests on one read (ws-12a, real ONT C9orf72: 1 spanning + 8-9 censored reads).
    pub single_read_censored_confirms: bool,
    /// Cap on a long-read cluster's observed unit sd before the somatic test, as a multiple of
    /// its robust sd `1.4826 * MAD` (`2.0`): a few gross outliers stay germline.
    pub long_somatic_mad_cap: f64,
    /// Per-unit chance of a one-unit slip in a native long read (`0.002`), capped at one slip
    /// per read: past ~500 units nearly every read is one unit off the allele.
    pub long_stutter_per_unit: f64,
    /// Share of those slips that expand (`0.65`), so long reads average
    /// `slip * (2 * share - 1)` units over the allele. Both fitted to real HG002 Revio one-unit
    /// errors (tralala-sim #65, JSD 0.0007; ONT JSD 0.006 with the same pair).
    pub long_stutter_expansion_share: f64,
    /// ... applied only while the reads past that cap are at most this share (`0.2`).
    pub long_somatic_mad_cap_max_outlier_share: f64,
    /// Long-read allele support floor in reads (`2`) ...
    pub long_min_allele_reads: u32,
    /// ... and its cap (`10`), so deep targeted data keeps small clusters.
    pub long_min_allele_reads_cap: u32,
    /// Floor as a share of the spanning reads in between (`0.01`) ...
    pub long_min_allele_fraction: f64,
    /// ... and on an amplicon (`0.005`): PCR length bias leaves a long allele 1-3 % of reads.
    pub long_min_allele_fraction_amplicon: f64,
    /// A long-read minority under this share of the reads (`0.08`), or of at most
    /// `long_min_allele_reads` reads, must be a distinct allele, not a stutter tail:
    pub long_small_allele_max_fraction: f64,
    /// its median at least this many units from the major allele's (`5`), all on one side.
    pub long_small_allele_min_sep_units: u32,
    /// Floor of the per-read unit sd fitted from the reads in the long-read het-vs-hom test
    /// (`0.3`, HiFi's real HG002 base sd): reads tighter than the tech prior (two clean modes one
    /// unit apart) are scored at their own spread, capped at the tech sd.
    pub long_het_min_unit_sd: f64,
    /// On an amplicon a minority of at most this many reads (`3`) ...
    pub long_amplicon_dup_max_reads: u32,
    /// ... of one exact length and under this share of the reads (`0.02`) is duplicate PCR
    /// chimeras, not an allele (real alleles spread in length or are a larger share).
    pub long_amplicon_dup_max_fraction: f64,
    /// Use amplicon/Cas9 long reads harvested off-locus (`RawReadRecord::off_target`) that carry
    /// both locus flanks around a locus-motif repeat (`true`): a short-flank amplicon of an
    /// expansion aligns to an off-target tract of the motif (DM2 `CCTG` on chr17).
    pub long_off_target_reads: bool,
    /// Smallest `MAPQ` of a mapped anchor mate of an anchored `IRR` (`5`).
    pub min_irr_anchor_mapq: u8,
    /// `MAPQ` assigned to unmapped pairs and unmapped anchors (`40`).
    pub unmapped_mapq: u8,
    /// Spanning-pair overhang slack in bp for mixed unit lengths / undecomposable tails (`6`).
    pub spanning_mixed_unit_slack_bp: u32,
    /// Smallest unit (bp) of a uniform single-repeat branch whose grid is shifted by the
    /// reference's part unit, so `L(c)` hits the reference allele (PRNP's 27 bp R1). `12` is
    /// measured, not derived: 3 bp moved only two rows, none across an allele-distance class.
    pub ref_offset_min_unit_bp: u32,
    /// Largest unit (bp) that takes the reference's part unit (`30`, measured): a VNTR-length
    /// reference part unit (`MUC1`'s 60 bp) is not a short first unit, and shifting moved it +1.
    pub ref_offset_max_unit_bp: u32,
    /// How far in bp a mate may end past the repeat start (or start before its end) and still
    /// anchor its side of a spanning pair (`12`).
    pub mate_anchor_slack_bp: u64,
    /// Aligned overhang past the repeat in bp trimmed off a partial read (`< 10`).
    pub partial_trim_max_bp: i64,
    /// Shortest partial-read tail in bp (`4`, or the motif length if longer).
    pub partial_min_tail_bp: usize,
    /// Lower clamp on an enclosing read's shorter anchor in bp (`5`).
    pub enclosing_min_anchor_bp: usize,
    /// Upper clamp on an enclosing read's shorter anchor in bp (`30`).
    pub enclosing_max_anchor_bp: usize,
    /// Margin in bp beyond a pair's padded span that makes it distant background (`200`).
    pub background_margin_bp: i64,
    /// Read-name groups kept per locus before deterministic striding (`2000`).
    pub max_short_templates: usize,
    /// Mate-rescue fetch windows per locus past which reads below MAPQ 10 add none (`2000`, in
    /// BAM order): bounds the scattered fetches of a paralogous or ultra-deep locus.
    pub max_rescue_windows_per_locus: usize,
    /// Summed merged interval span in bp fetched per concurrent window (`500000`), locus fetch and
    /// sink sweep alike: bounds records held (×2: one handed, one prefetched); not output.
    pub sink_fetch_window_bp: u64,
    /// `BAM` index chunks closer than this many compressed bytes are read in one request (`256 KiB`).
    pub io_merge_gap_bytes: u64,
    /// A read mapped off the locus window counts as placed elsewhere (a paralogous copy carrying
    /// this locus's flank) when its own `MAPQ` is at least this (`5`, as `min_irr_anchor_mapq`:
    /// the aligner prefers that site; low `MAPQ` ties the locus; copy number is not modelled), ...
    pub elsewhere_min_mapq: u8,
    /// ... at most this many soft-clipped bp (`10`: end trimming, while
    /// an expanded or contracted locus read parked at a copy clips > 20 bp) ...
    pub elsewhere_max_clip_bp: u32,
    /// ... and at most this many inserted plus deleted bp (`2`): such a read is evidence for its own
    /// site and is dropped unless repeat-pure (`anchored_irr_min_purity`).
    pub elsewhere_max_indel_bp: u32,
    // --- Insert size ------------------------------------------------------------------------
    /// Floor added to the smoothed insert-size `PMF` (`1e-7`).
    pub insert_pmf_floor: f64,
    /// Smallest tabulated insert size in bp (`1200`).
    pub default_max_insert_bp: usize,
    // --- Candidate grid ---------------------------------------------------------------------
    /// Insert-size SDs past the mean the dense grid reaches (`2.5`).
    pub grid_cap_insert_sds: f64,
    /// Dense grid extent at least this many units past the minimum (`40`).
    pub grid_min_dense_units: u32,
    /// Dense grid extent at most this many units past the minimum (`220`).
    pub grid_max_dense_units: u32,
    /// Units around an enclosing read's count (`4`).
    pub grid_enclosing_radius: u32,
    /// Units below a partial read's count (`2`).
    pub grid_partial_below: u32,
    /// Units above a partial read's count (`8`).
    pub grid_partial_above: u32,
    /// Units around a spanning pair's implied count (`15`).
    pub grid_spanning_radius: u32,
    /// Dense grid past the last read-supported count without in-repeat evidence (`10`, #8).
    pub grid_dense_past_evidence: u32,
    /// Factor on the `IRR`-implied length for the sparse tail end (`2.2`).
    pub grid_irr_len_factor: f64,
    /// Hard end of the sparse tail in units (`4000`).
    pub grid_max_units: u32,
    /// Sparse tail at least this many units past the dense cap (`60`).
    pub grid_tail_past_cap: u32,
    /// Sparse tail steps below, between and above [`Self::grid_tail_step_breaks`] (`5/10/25`).
    pub grid_tail_steps: [u32; 3],
    /// Unit counts where the sparse tail step widens (`400`, `1200`).
    pub grid_tail_step_breaks: [u32; 2],
    /// Fine-pass units around each coarse MAP state (`15`).
    pub refine_map_radius: u32,
    /// Fine-pass units around each marginal mode (`5`).
    pub refine_mode_radius: u32,
    /// Marginal mass of a mode densified by the fine pass (`0.01`).
    pub refine_mode_min_mass: f64,
    /// `0x400` fraction of primary reads above which `--pcr auto` WGS is treated as PCR (`0.12`).
    pub pcr_dup_fraction_min: f64,
    /// Units kept dense around each MAP state after thinning (`3`).
    pub refine_final_radius: u32,
    // --- Shared-motif IRR pool ----------------------------------------------------------------
    /// Most refine passes splitting a pooled shared motif across loci (`8`); stops early once
    /// the allocation repeats. `1` is the old single refine step.
    pub shared_pool_max_iters: u32,
    // --- Weak anchors ------------------------------------------------------------------------
    /// Floor on the per-base error when an in-repeat mate's end is read as a < `min_anchor_bp`
    /// flank piece rather than repeat (`0.01`; base qualities above it are used as they are).
    /// Also every base's error in the WS-2K chance-edge test, where it prices a mismatch.
    pub weak_anchor_base_err: f64,
    /// Ceiling on that per-base error (`0.4`, Q4): Q2-Q4 bases count alike, so a run-wide shift
    /// that floors tails at Q2 moves them no further, while honestly low tail Q still discounts
    /// the tail. `0.2` kept 3 more q6 calls but read near-random Q2 tails (Illumina's junk
    /// marker) and 3'-degraded tails (FAM193B harsh) as too reliable.
    pub weak_anchor_max_base_err: f64,
    /// Far-flank bases a flanking partial's tail is weighed for (`150`, a whole read): a read
    /// ending in the far flank without anchoring there (fewer than `min_anchor_bp` bases, or a
    /// low-complexity flank such as FRDA's poly-A) shows the repeat end; a shorter range scores
    /// the true placement as unexplained while a shifted one fits. `0` keeps the unit bound.
    pub partial_far_flank_max_bp: usize,
    /// Far-flank log-likelihood ratio a partial's tail needs at the MAP to bound the allele from
    /// above and so skip the posterior-median report (`1.0`): a base that both the flank and the
    /// repeat explain scores just above 0 (DRPLA `CAR | caTC`), which bounds nothing.
    pub far_flank_bound_min_llr: f64,
    /// Far-flank log-likelihood ratio a spanning pair's repeat-side tail end needs before its
    /// bound drops those bases as flank (`1.0`): TCF4's clipped `GGA` flank scores +4.9, while
    /// +0.1-0.3 noise trims pushed TBP bounds off whole units (46/70 -> 45/71).
    pub spanning_far_trim_min_llr: f64,
    /// Spanning-tail far-flank peak needed (`5.0`, WS-3L): one read-end base alone scores 5-5.7.
    pub spanning_far_min_llr: f64,
    /// Log-likelihood ratio by which a stretch at a repeat piece's end (next to a flank, a clip
    /// or the read end) must fit flank-composition sequence better than the edge motif before it
    /// stops counting as repeat (`12.0`, about three Q30 mismatches): a degenerate `GCN` unit
    /// matches random sequence 1 in 16 times, so junk read bases otherwise become units.
    pub edge_chance_min_llr: f64,
    /// Cost of a unit-phase shift (an indel) inside that stretch when it is scored as repeat
    /// (`6.9`, an indel per 1000 bases): bases past an indel near a read end are still repeat.
    pub edge_chance_phase_switch_llr: f64,
    /// Enclosing reads cut at one end with the same `edge_insert_key_bp` flank-side bases that
    /// make the cut a real insertion (`2`): those stay enclosing, trimmed to the repeat; a cut
    /// seen once is junk, which may have replaced units, and the read only bounds from below.
    pub edge_insert_min_reads: u32,
    /// Flank-side bases of a cut compared across reads (`8`): an insertion's outer bases next to
    /// the flank are the same in every read, junk's are not.
    pub edge_insert_key_bp: usize,
    /// Far-flank log-likelihood ratio a flank piece shorter than `min_anchor_bp` at a read end
    /// needs to anchor an enclosing read (`6.9`, 1000:1 flank over repeat continuation). The
    /// flank sequence decides as much as quality: a piece the repeat explains too (`GGGGC` after
    /// OPMD's `GCG` tract: 4.7 at Q37, 3.8 in its Q2 tail) makes the read a partial whose far
    /// flank is weighed; HTT's 5 bp right flank start at Q37 scores 10.1 and anchors.
    pub short_anchor_min_llr: f64,
    /// Longest indel a partial's far-flank overhang may carry against the flank (`15`, five
    /// trinucleotide units; one indel per overhang): flanking microsatellites stutter, and a
    /// gap-free comparison made a read with a 12 bp `(CAC)n` deletion fit a 3-unit-shorter
    /// allele (TBX1 15/16 called 12/16). `0` compares gap-free.
    pub far_flank_max_indel_bp: usize,
    /// Cost in nats of that indel (`30.0`): the placement must beat the gap-free one by more
    /// than about five Q30 flank bases (TBX1's true placement gains 65). At `10` or `20`
    /// degraded 3' tails found shifted fits: EP400 harsh and C9orf72 q6 expansions lost 1-2.
    pub far_flank_indel_llr: f64,
    /// Overhang bases next to the repeat that stay gap-free and must read as flank on their own
    /// (`8`): an indel at the junction is another allele length, which the allele grid already
    /// scores (`0` moved harsh BCLAF3 14/81 to 14/80, truth 14/100).
    pub far_flank_indel_min_flank_bp: usize,
    // --- Joint (count, length) states on mixed unit-length branches ---------------------------
    /// Enclosing-read share off their state's bp at its count: indels, edge jitter (`0.02`).
    pub joint_bp_eps: f64,
    /// Per-bp decay of that bp error, two-sided geometric (`0.7`).
    pub joint_bp_decay: f64,
    /// Enclosing-read share re-tiled to another count at one bp (`TTTTA` as `TTA`+`TA`, `0.01`).
    pub joint_retile_rate: f64,
    /// Reads a `(count, bp)` cluster, or an uncounted run length, needs to become a state (`2`).
    pub joint_state_min_reads: usize,
    /// Share of the enclosing reads (run: of reads completing the run) such a state needs (`0.20`).
    pub joint_state_min_frac: f64,
    pub joint_bp_merge: u32, // reads at one count within this many bp: one cluster (`1`)
    // --- Mosaic minority (`short_mosaic`) ---------------------------------------------------
    /// Log-likelihood gain an expanded minority component needs over the MAP genotype (`8.0`).
    pub mosaic_min_llr: f64,
    /// Gain by which a het's longer allele must fit better as a minority share than as one copy
    /// before `GT` reports the shorter allele's homozygote plus `MOSAIC_REPCN` (`6.5`).
    pub mosaic_switch_min_llr: f64,
    /// Part of that gain the reads that tell the two alleles apart must carry (`2.0`, about a
    /// 5 % one-df chi-square test): insert sizes and depth alone never make a het a mosaic.
    pub mosaic_switch_min_read_llr: f64,
    pub mosaic_max_frac: f64, // largest molecule share of a minority (`0.3`; a het copy: `0.5`)
    pub mosaic_frac_step: f64, // grid step of the minority share fit (`0.005`)
    /// Units a minority must exceed the longest majority allele by (`3`: stutter stays stutter).
    pub mosaic_min_gap_units: u32,
    /// Fragments (or paired `IRR`s) fitting the minority `mosaic_read_min_ratio`x better (`2`).
    pub mosaic_min_reads: u32,
    pub mosaic_read_min_ratio: f64, // that per-fragment rate ratio (`10.0`)
    pub sex: crate::catalog::SexInferenceParams, // `--sex auto` index-count thresholds
    pub sink_gate: super::sink_gate::SinkGateParams,
    pub pass_gq: super::pass_gq::PassGqParams,
    pub read_guard: super::read_guard::ReadGuardParams,
    pub depth_temper: super::depth_temper::DepthTemperParams,
    pub compound: super::compound_split::CompoundSplitParams,
    pub gc_dropout: super::gc_dropout::GcDropoutParams,
    pub irr_robust: super::irr_robust::IrrRobustParams,
    pub insert_window: super::insert_window::InsertWindowParams,
    pub long_gq: super::long::gq::LongGqParams,
    pub mosaic_gq: super::mosaic_gq::MosaicGqParams,
    pub mc_split: super::mc_split::McSplitParams,
}

#[path = "params_default.rs"]
mod defaults;

impl ShortModelParams {
    /// These params for a read technology: long reads keep [`Self::long_low_qual_mean_q`].
    #[must_use]
    pub const fn for_read_tech(self, long_read: bool) -> Self {
        if long_read {
            Self {
                low_qual_mean_q: self.long_low_qual_mean_q,
                ..self
            }
        } else {
            self
        }
    }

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
            .chain(&self.flank_realign.rules(self.flank_max_err))
            .chain(&self.edge_chance_rules())
            .chain(&self.gc_dropout.rules())
            .chain(&self.read_guard.rules())
            .chain(&self.irr_robust.rules())
            .chain(&self.long_gq.rules())
            .chain(&self.mosaic_gq.rules())
            .chain(&self.mc_split.rules())
            .find(|(_, ok)| !ok)
        {
            Some((rule, _)) => Err(format!("model params violate {rule}")),
            None => Ok(()),
        }
    }

    /// Mosaic knobs: a positive share step below one, non-negative gains, a read gate.
    fn mosaic_rules(&self) -> [(&'static str, bool); 7] {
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

    /// Mean-Phred low-quality gates within the Phred range reads report.
    fn quality_gate_rules(&self) -> [(&'static str, bool); 2] {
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
    fn long_read_probabilities(&self) -> [(&'static str, f64); 7] {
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
        ]
    }

    /// Long-read ordering rules, each with its rule text.
    fn long_read_ordering_rules(&self) -> [(&'static str, bool); 3] {
        [
            ("long_het_min_unit_sd > 0", self.long_het_min_unit_sd > 0.0),
            (
                "long_somatic_mad_cap >= 1",
                self.long_somatic_mad_cap >= 1.0,
            ),
            (
                "1 <= long_min_allele_reads <= long_min_allele_reads_cap",
                (1..=self.long_min_allele_reads_cap).contains(&self.long_min_allele_reads),
            ),
        ]
    }

    /// WS-2K chance-edge knobs the cut cannot use.
    fn edge_chance_rules(&self) -> [(&'static str, bool); 8] {
        [
            ("edge_chance_min_llr >= 0", self.edge_chance_min_llr >= 0.0),
            (
                "short_anchor_min_llr >= 0",
                self.short_anchor_min_llr >= 0.0,
            ),
            ("far_flank_indel_llr >= 0", self.far_flank_indel_llr >= 0.0),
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
        ]
    }

    fn ordering_rules(&self) -> [(&'static str, bool); 20] {
        [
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

#[cfg(test)]
#[path = "params_tests.rs"]
mod tests;
