# Model parameters

Every model parameter has a tuned default, so most runs need no changes. To override one, pass a JSON file
with `--model-params`. In the code, all parameters live in `ShortModelParams`, including those for long reads,
sex inference, and output filters.

## Overriding defaults

Write a JSON object with only the keys you want to change, and pass it to `call`:

```bash
echo '{"short_floor_eps": 0.1, "stutter_theta_pcr": 0.005}' > params.json
tralala call -r sample.bam -f ref.fa -p packs/ --model-params params.json -o out.vcf
```

- Omitted keys keep their defaults. A nested section can be given in part, for example
  `{"sex": {"max_autosome_density_ratio": 2.5}}`.
- Unknown keys are errors, so typos are caught.
- Values are checked against ordering and range rules (for example `0 < sex.max_xy_locus_depth_ratio <= 1`);
  if one fails, the error message shows the rule.
- The VCF records the overrides as `##tralala_model_params=<compact JSON, sorted keys>`. The JSON provenance
  also lists the file (`role`: `model_params`).

Numeric safety limits (log floors, `exp` clamps, the `GQ` cap) and fixed geometry cannot be changed.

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
| `amplicon` | Amplicon and Cas9 short reads: weight of partial reads and non-enclosing pairs; the `LONGER_READS` flag | [`genotype/amplicon_bound.rs`](../../crates/tralala-core/src/genotype/amplicon_bound.rs) |
| `read_guard` | Single-read guards on a short-read call | [`genotype/read_guard.rs`](../../crates/tralala-core/src/genotype/read_guard.rs) |
| `depth_temper` | Cap confidence (`GQ`) at high depth for calls that no read encloses | [`genotype/depth_temper.rs`](../../crates/tralala-core/src/genotype/depth_temper.rs) |
| `compound` | Compound catalog loci sized per counted segment | [`genotype/compound_split.rs`](../../crates/tralala-core/src/genotype/compound_split.rs) |
| `gc_dropout` | GC dropout of in-repeat reads, including the per-sample tract survival estimate | [`genotype/gc_dropout.rs`](../../crates/tralala-core/src/genotype/gc_dropout.rs) |
| `irr_robust` | Robust placement of anchored in-repeat pairs | [`genotype/irr_robust.rs`](../../crates/tralala-core/src/genotype/irr_robust.rs) |
| `insert_window` | Which flank pairs build the insert-size histogram | [`genotype/insert_window.rs`](../../crates/tralala-core/src/genotype/insert_window.rs) |
| `long_gq` | Platform-calibrated long-read `GQ` tables (`hifi_size_gq`, default `[30, 11, 3, 1]`; `ont_size_gq`, default `[15, 11, 3, 1]`), caps (`LongGq*`, `SizeUncertain`), and the het-or-hom margin cap (`margin_phred_scale`) | [`genotype/long_gq.rs`](../../crates/tralala-core/src/genotype/long_gq.rs) |
| `long_censored` | Sizing an expansion from long reads that end inside it ([keys](#long_censored-keys)) | [`genotype/long_censored.rs`](../../crates/tralala-core/src/genotype/long_censored.rs) |
| `long_second_allele` | When a one-allele long-read call may have missed a second allele (`SECOND_ALLELE_SUSPECT`, `SECOND_COPY_UNSEEN`, `HAPLOTYPE_MISSING`, `READS_WITHOUT_REPEAT`) | [`genotype/long_second_allele.rs`](../../crates/tralala-core/src/genotype/long_second_allele.rs) |
| `long_consensus` | Long-read consensus alignment of one-unit segments, and part-unit allele lengths | [`automaton/decomposer.rs`](../../crates/tralala-core/src/automaton/decomposer.rs) |
| `long_slip` | Het-or-hom test on read lengths when no flank SNV phases the reads: slip-error tables per technology, motif, and length, thresholds (`ont_tau`, `hifi_tau`), and the chance of a wrong haplotag (`hp_mismatch`) | [`genotype/long_slip_kernel.rs`](../../crates/tralala-core/src/genotype/long_slip_kernel.rs) (tables in `long_slip_kernel_table.rs`) |
| `mut_long` | Long-read `<VNTRMUT>`: when to report `not_detected`, splitting equal-length alleles by haplotag, and haplotag dropout | [`repeat_mut/long_absence.rs`](../../crates/tralala-core/src/repeat_mut/long_absence.rs) |
| `mosaic_gq` | Confidence that a het is real and not a mosaic minority | [`genotype/mosaic_gq.rs`](../../crates/tralala-core/src/genotype/mosaic_gq.rs) |
| `hemizygous` | One-copy detection on long reads (`HEMIZYGOUS_SUSPECT`) | [`genotype/hemizygous.rs`](../../crates/tralala-core/src/genotype/hemizygous.rs) |
| `haplotags` | When long-read input counts as not haplotagged (`##tralala_haplotags`) | [`genotype/haplotags.rs`](../../crates/tralala-core/src/genotype/haplotags.rs) |
| `paralog_tie` | Paralog-tied short alleles (`PARALOG_UNRESOLVED`) | [`genotype/paralog_tie.rs`](../../crates/tralala-core/src/genotype/paralog_tie.rs) |
| `mc_split` | Per-allele `MC` and sequence of two alleles of one length | [`genotype/mc_split.rs`](../../crates/tralala-core/src/genotype/mc_split.rs) |
| `catalog_mc` | How TRGT-format catalog calls report `MC` and `REPCN` | [`genotype/catalog_mc.rs`](../../crates/tralala-core/src/genotype/catalog_mc.rs) |
| `class_motif` | Motif-gated allele classes | [`genotype/class_motif.rs`](../../crates/tralala-core/src/genotype/class_motif.rs) |
| `read_evidence` | What `--read-evidence` exports per read | [`genotype/read_evidence.rs`](../../crates/tralala-core/src/genotype/read_evidence.rs) |
| `adapters` | Sequencing adapters cut from read-through reads | [`genotype/adapters.rs`](../../crates/tralala-core/src/genotype/adapters.rs) |

### `long_censored` keys

A read end counts only up to the point where its bases stop repeating. These keys set that point:

| Key | Default | Meaning |
| --- | --- | --- |
| `trim_end_junk_match` | `0.35` | Chance that a base past the repeat still matches the base one unit earlier. At least 0 and below `trim_end_max_repeat_match`; `0` turns trimming off |
| `trim_end_margin_nats` | `3` | Uses the earliest end within this log-likelihood margin of the best one. 0 or more |
| `trim_end_max_repeat_match` | `0.98` | Highest match rate assumed inside the repeat |
| `trim_end_min_repeat_match` | `0.5` | Lowest match rate accepted inside the repeat |
| `trim_next_min_periods` | `3` | Fewest longest-motif periods for a second repeat behind the first to count |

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
| `min_x_depth_loci` | `3` | Locus-depth method: fewest chrX loci with reads outside the pseudoautosomal regions (PARs) |
| `min_autosome_depth_loci` | `10` | Locus-depth method: fewest autosomal loci with reads |
| `x_par1_end` | `2781479` | End of chrX PAR1 (0-based, exclusive) |
| `x_par2_start` | `153925834` | Start of chrX PAR2 (0-based) |

See [sex and karyotype](../user-guide/sex-inference.md) for how they are used.
