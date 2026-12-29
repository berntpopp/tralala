# Model parameters

All tunable model parameters live in one config struct, `ShortModelParams`, with nested sections. Despite the
name, it also holds the long-read, sex inference and output-gate settings. Every value has a tuned default; a run
without `--model-params` uses the defaults.

## Overriding defaults

Write a JSON object with only the keys you want to change, and pass it to `call`:

```bash
echo '{"short_floor_eps": 0.1, "stutter_theta_pcr": 0.005}' > params.json
tralala call -r sample.bam -f ref.fa -p packs/ --model-params params.json -o out.vcf
```

- Omitted keys keep their defaults. A nested section can be given in part, for example
  `{"sex": {"max_autosome_density_ratio": 2.5}}`.
- An unknown key is an error, so a typo cannot pass silently.
- Values are checked against ordering and range rules (for example `0 < sex.max_xy_locus_depth_ratio <= 1`); a
  file that breaks one is rejected with the rule's text.
- The VCF records the overrides as `##tralala_model_params=<compact JSON, sorted keys>`. A run without
  `--model-params` has no such line. The file is also listed in the JSON provenance (`role` `model_params`).

Numeric-safety clamps (log floors, `exp` clamps, the `GQ` cap) and geometry stay in code and cannot be set.

## Where the defaults are written down

| What | File |
| --- | --- |
| Top-level keys and their meaning (likelihood, anchors, stutter, purity, candidate grid, long-read clustering, mosaic) | [`crates/tralala-core/src/genotype/params.rs`](../../crates/tralala-core/src/genotype/params.rs): each field's doc comment gives its default and why |
| Top-level default values | [`crates/tralala-core/src/genotype/params_default.rs`](../../crates/tralala-core/src/genotype/params_default.rs) |
| Validation rules | [`crates/tralala-core/src/genotype/params_rules.rs`](../../crates/tralala-core/src/genotype/params_rules.rs), applied by [`params_validate.rs`](../../crates/tralala-core/src/genotype/params_validate.rs) |

Each nested section is a struct in its own module, with its defaults next to it:

| JSON section | What it tunes | File |
| --- | --- | --- |
| `flank_realign` | Local flank realignment | [`genotype/flank_realign.rs`](../../crates/tralala-core/src/genotype/flank_realign.rs) |
| `sex` | `--sex auto` thresholds (see below) | [`catalog/contig.rs`](../../crates/tralala-core/src/catalog/contig.rs) |
| `sink_gate` | Sink-tract fetching, mate-rescue density guard, pool-only and capture gates | [`genotype/sink_gate.rs`](../../crates/tralala-core/src/genotype/sink_gate.rs) |
| `pass_gq` | `LowGQ` floors (15 short, 10 long), `THIN_PM1`, band-certain long-read pass, `UNENCLOSABLE` cap | [`genotype/pass_gq.rs`](../../crates/tralala-core/src/genotype/pass_gq.rs) |
| `amplicon` | Amplicon and Cas9 short reads: how partial reads and pairs that enclose nothing count, `LONGER_READS` | [`genotype/amplicon_bound.rs`](../../crates/tralala-core/src/genotype/amplicon_bound.rs) |
| `read_guard` | Single-read guards on a short-read call | [`genotype/read_guard.rs`](../../crates/tralala-core/src/genotype/read_guard.rs) |
| `depth_temper` | Tempering of a call no read encloses | [`genotype/depth_temper.rs`](../../crates/tralala-core/src/genotype/depth_temper.rs) |
| `compound` | Compound catalogue loci sized per counted segment | [`genotype/compound_split.rs`](../../crates/tralala-core/src/genotype/compound_split.rs) |
| `gc_dropout` | GC dropout of in-repeat reads, including the per-sample tract survival estimate | [`genotype/gc_dropout.rs`](../../crates/tralala-core/src/genotype/gc_dropout.rs) |
| `irr_robust` | Robust placement of anchored in-repeat pairs | [`genotype/irr_robust.rs`](../../crates/tralala-core/src/genotype/irr_robust.rs) |
| `insert_window` | Which flank pairs build the insert-size histogram | [`genotype/insert_window.rs`](../../crates/tralala-core/src/genotype/insert_window.rs) |
| `long_gq` | Platform-calibrated long-read `GQ` tables (`hifi_size_gq`, default `[30, 11, 3, 1]`; `ont_size_gq`, default `[15, 11, 3, 1]`), caps (`LongGq*`, `SizeUncertain`), and the het-or-hom margin cap (`margin_phred_scale`) | [`genotype/long_gq.rs`](../../crates/tralala-core/src/genotype/long_gq.rs) |
| `long_censored` | Sizing an expansion from long reads that end inside it. A read end counts up to where its bases stop repeating: `trim_end_junk_match` (`0.35`; at least 0 and below `trim_end_max_repeat_match`, `0` turns this off) is the chance that a base past the repeat still equals the one a unit before it, and the end is the earliest one within `trim_end_margin_nats` (`3`; 0 or more) of the most likely. The repeat's own rate is taken as at most `trim_end_max_repeat_match` (`0.98`) and must be at least `trim_end_min_repeat_match` (`0.5`); a repeat behind the first counts from `trim_next_min_periods` (`3`) longest periods on | [`genotype/long_censored.rs`](../../crates/tralala-core/src/genotype/long_censored.rs) |
| `long_second_allele` | When a one-allele long-read call may have missed a second allele (`SECOND_ALLELE_SUSPECT`, `SECOND_COPY_UNSEEN`, `HAPLOTYPE_MISSING`) | [`genotype/long_second_allele.rs`](../../crates/tralala-core/src/genotype/long_second_allele.rs) |
| `long_consensus` | Long-read consensus alignment of one-unit segments | [`automaton/decomposer.rs`](../../crates/tralala-core/src/automaton/decomposer.rs) |
| `long_slip` | Het-vs-hom test on read lengths when no flank `SNV` phases the reads: real-read slip kernels per tech, motif and length, the thresholds `ont_tau` / `hifi_tau`, and `hp_mismatch` (chance a haplotag names the wrong haplotype) | [`genotype/long_slip_kernel.rs`](../../crates/tralala-core/src/genotype/long_slip_kernel.rs) (tables in `long_slip_kernel_table.rs`) |
| `mut_long` | Long-read `<VNTRMUT>`: when no call means `not_detected`, haplotype split of equal-length alleles by haplotags, haplotag dropout | [`repeat_mut/long_absence.rs`](../../crates/tralala-core/src/repeat_mut/long_absence.rs) |
| `mosaic_gq` | How sure a kept het is against a mosaic minority | [`genotype/mosaic_gq.rs`](../../crates/tralala-core/src/genotype/mosaic_gq.rs) |
| `hemizygous` | One-copy detection on long reads (`HEMIZYGOUS_SUSPECT`) | [`genotype/hemizygous.rs`](../../crates/tralala-core/src/genotype/hemizygous.rs) |
| `haplotags` | When long-read input counts as not haplotagged (`##tralala_haplotags`) | [`genotype/haplotags.rs`](../../crates/tralala-core/src/genotype/haplotags.rs) |
| `paralog_tie` | Paralog-tied short alleles (`PARALOG_UNRESOLVED`) | [`genotype/paralog_tie.rs`](../../crates/tralala-core/src/genotype/paralog_tie.rs) |
| `mc_split` | Per-allele `MC` and sequence of two alleles of one length | [`genotype/mc_split.rs`](../../crates/tralala-core/src/genotype/mc_split.rs) |
| `catalog_mc` | How TRGT-format catalogue calls report `MC` and `REPCN` | [`genotype/catalog_mc.rs`](../../crates/tralala-core/src/genotype/catalog_mc.rs) |
| `class_motif` | Motif-gated allele classes | [`genotype/class_motif.rs`](../../crates/tralala-core/src/genotype/class_motif.rs) |
| `read_evidence` | What `--read-evidence` exports per read | [`genotype/read_evidence.rs`](../../crates/tralala-core/src/genotype/read_evidence.rs) |
| `adapters` | Sequencing adapters cut from read-through reads | [`genotype/adapters.rs`](../../crates/tralala-core/src/genotype/adapters.rs) |

## Sex inference

The `"sex"` section (`SexInferenceParams`):

| Key | Default | Meaning |
| --- | --- | --- |
| `min_autosome_reads` | `50` | Fewest autosomal reads to try index-count inference |
| `min_autosome_read_density` | `1e-4` | Lowest autosomal reads per bp accepted as whole-genome coverage |
| `max_autosome_density_ratio` | `2.0` | Largest max/min reads-per-bp ratio across chr1..22; uniform WGS sits near 1.0–1.3 |
| `y_present_copies` | `0.35` | chrY copy estimate at which Y counts as present |
| `y_gain_copies` | `1.45` | chrY copy estimate calling a second Y |
| `x_gain_with_y_copies` | `1.45` | chrX copy estimate calling a second X when Y is present |
| `x_loss_copies` | `1.35` | chrX copy estimate below which a female-pattern sample is `X0` |
| `x_gain_copies` | `2.55` | chrX copy estimate calling `XXX` |
| `max_xy_locus_depth_ratio` | `0.75` | Locus-depth method: chrX over autosome depth below this is `XY` |
| `min_x_depth_loci` | `3` | Locus-depth method: fewest non-PAR chrX loci with reads |
| `min_autosome_depth_loci` | `10` | Locus-depth method: fewest autosomal loci with reads |
| `x_par1_end` | `2781479` | chrX PAR1 end (0-based, exclusive) |
| `x_par2_start` | `153925834` | chrX PAR2 start (0-based) |

See [sex and karyotype](../user-guide/sex-inference.md) for how they are used.
