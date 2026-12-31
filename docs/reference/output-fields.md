# Output fields

This page lists every field `tralala call` writes. The descriptions in the `INFO`, `FORMAT`, `FILTER`, `ALT`,
and `##tralala_str_flag` tables are the exact header text, generated from the file in the **Source** column.
For plain-English meanings, see [filters and flags](filters-and-flags.md).

## VCF

The default output is VCFv4.2, with one record per locus in reference contig order. For GA4GH VCFv4.5
(`<CNV:TR>`), use `--vcf-format 4.5` or `ga4gh`.

| Column | Value |
| --- | --- |
| `CHROM`, `POS` | Contig and the 1-based position of the padding base immediately before the repeat |
| `ID` | The locus ID (`TRID`) |
| `REF` | The padding base plus the reference repeat |
| `ALT` | The allele sequence if resolved, else `<STRn>` for a repeat of `n` units. If a second allele also has `n` units but another length or class, it is written `<STRn:265bp>` or `<STRn:CLASS>`. `GT` is therefore homozygous only when `AL` and `CLASS` also match |
| `QUAL` | `.` |
| `FILTER` | `PASS` or a `;`-joined list; see [filters and flags](filters-and-flags.md) |
| `FORMAT` | Always `GT:AL:MC:REPCN:REPCI:GQ:AP:SOM_SD:METH:FS:ALLR:ALIQR:SD` |

- `GT` has one slot per allele the karyotype gives the locus: one on male chrX,
  [two in its pseudoautosomal regions](../user-guide/sex-inference.md#pseudoautosomal-regions).
- Per-allele fields have one entry per `GT` slot, in the same order. A `GT` of `./1` has a leading `.` in each.
- An optional list (`AP`, `SOM_SD`, `METH`, `ALLR`, `ALIQR`, `SD`) is a single `.` when no allele has a value.
- A locus with no alleles has a missing `GT` (`./.` if diploid) and `FILTER=NoReads` or `NotAssessable`.

`REPCN` is the clinical repeat count: units of the pack's counted segments only (for *HTT*, the CAG units, not
the CCG units). `AL` is the whole allele length in bp. `REPCI` is the 95% highest posterior density (HPD)
interval per allele, written `lo-hi` and joined by `/`. An upper end of `.` means the allele is longer than the
reads can show.

### INFO

| ID | Number | Type | Description (header text) | Source |
| --- | --- | --- | --- | --- |
| `HEMI_RATIO` | 1 | Float | Long-read diploid hom, --assay wgs, autosomal pack locus (never --catalog loci): spanning plus censored reads (at a pack-paralog locus only those at MAPQ >= hemizygous.paralog_min_mapq) over the locus's expected depth (one copy 0.5): with >= hemizygous.fit_min_loci pack loci without a paralog, a Theil-Sen line of their log depth on reference GC within hemizygous.gc_flank_bp of the tract, taken at the locus's GC; else the median of those loci | `crates/tralala-core/src/genotype/hemizygous.rs` |
| `HEMI_P` | 1 | Float | P(reads <= observed) for two copies at that expected depth: negative binomial with the loci's spread around the GC line past Poisson, Poisson at the median (HEMIZYGOUS_SUSPECT at <= hemizygous.max_diploid_p and HEMI_RATIO in min_depth_ratio..max_depth_ratio) | `crates/tralala-core/src/genotype/hemizygous.rs` |
| `TRID` | 1 | String | Tandem repeat locus identifier | `crates/tralala-core/src/vcf.rs` |
| `END` | 1 | Integer | End position of reference repeat | `crates/tralala-core/src/vcf.rs` |
| `MOTIFS` | . | String | Reference-oriented repeat motifs | `crates/tralala-core/src/vcf.rs` |
| `STRUC` | 1 | String | Repeat structure summary | `crates/tralala-core/src/vcf.rs` |
| `CLASS` | . | String | Structural branch ID per allele | `crates/tralala-core/src/vcf.rs` |
| `BIALLELIC_RIDGE` | 0 | Flag | Supra-fragment sum ridge | `crates/tralala-core/src/vcf.rs` |
| `STR_BAND` | . | String | Clinical band per allele in CLASS order (pack loci only) | `crates/tralala-core/src/vcf.rs` |
| `STR_ZYG` | 1 | String | Clinical status: affected, at_risk (rule met only with reduced-penetrance alleles), carrier, unaffected or inconclusive (pack loci only) | `crates/tralala-core/src/vcf.rs` |
| `STR_FLAGS` | . | String | Clinical flags (CLASS_UNRESOLVED: allele class not seen, worst plausible band reported; SINGLE_READ_ALLELE: an allele from one spanning long read, STR_ZYG inconclusive; LOWER_BOUND_SIZE: the longest allele is sized only from long-read ends inside the repeat, so its REPCN is a lower bound (>=, the longest observed in-repeat tail) and the upper end of its REPCI is an extrapolation; MOSAIC_<BAND>: a mosaic allele (MOSAIC_REPCN) in that band, STR_ZYG not unaffected at premutation or worse; LongGqHomLean, LongGqSomaticSe, LongGqMixedMotif: long-read GQ capped for one-sided +-1-unit reads, an imprecise somatic median, an impure mixed-motif allele; SizeUncertain: a long-read call PASSing on certain clinical bands (pass_gq.long_band_pass) whose GQ is under the floor, its size not confident even to long_gq.size_tolerance_frac; THIN_EVIDENCE: reads at the locus, too few for a genotype, FILTER NotAssessable; CAPTURE_POOL_EMPTY: capture locus covered, but without in-repeat pairs an expansion cannot be assessed, FILTER NotAssessable; UNENCLOSABLE: short reads, no read encloses the locus and an allele is longer than a read can enclose with no partial read through its counted repeat, so its exact size rests on partial and paired reads: GQ capped under the PASS floor, FILTER LowGQ) | `crates/tralala-core/src/vcf.rs` |
| `SUMMED_MOTIFS` | 0 | Flag | Multi-motif catalog line without a pack; REPCN sums all motifs | `crates/tralala-core/src/vcf.rs` |
| `MOSAIC_REPCN` | . | Integer | Counted repeat units (REPCN convention) of each minority (mosaic) component; on clinical loci GT is never rewritten, so it may also be a GT allele | `crates/tralala-core/src/vcf.rs` |
| `MOSAIC_FRAC` | . | Float | Estimated share of the sample's molecules at the locus per MOSAIC_REPCN component | `crates/tralala-core/src/vcf.rs` |
| `FS_VAR` | 1 | String | Detected VNTR frameshift variant | `crates/tralala-core/src/vcf.rs` |
| `SUMCN` | 1 | Integer | Sum of diploid repeat copy numbers on ridge | `crates/tralala-core/src/vcf_mut.rs` |
| `SUMCI` | 1 | String | 95% HPD interval of diploid repeat copy sum | `crates/tralala-core/src/vcf_mut.rs` |
| `BOTH_GE` | 1 | Integer | 95% credible lower bound on both alleles | `crates/tralala-core/src/vcf_mut.rs` |
| `CAPTURE_LB` | 0 | Flag | Supra-fragment capture lower-bound estimate | `crates/tralala-core/src/vcf_mut.rs` |
| `VMUT_TRID` | 1 | String | Parent tandem repeat locus ID for VNTRMUT | `crates/tralala-core/src/vcf_mut.rs` |
| `VMUT_STATUS` | 1 | String | Intra-repeat mutation evaluation status | `crates/tralala-core/src/vcf_mut.rs` |
| `VMUT` | . | String | Canonical 3'-normalized intra-unit mutation | `crates/tralala-core/src/vcf_mut.rs` |
| `VMUT_ID` | . | String | Matched catalog variant ID or . for novel | `crates/tralala-core/src/vcf_mut.rs` |
| `VMUT_TIER` | . | String | Mutation discovery tier (catalog\|novel) | `crates/tralala-core/src/vcf_mut.rs` |
| `VMUT_UNIT` | . | String | Wild-type repeat unit symbol | `crates/tralala-core/src/vcf_mut.rs` |
| `VMUT_POS` | . | Integer | 1-based canonical edit offset in unit | `crates/tralala-core/src/vcf_mut.rs` |
| `VMUT_FRAME` | . | Integer | Net base-pair length delta in unit | `crates/tralala-core/src/vcf_mut.rs` |
| `VMUT_HAP` | . | String | Phased carrier haplotype (1, 2, or .) | `crates/tralala-core/src/vcf_mut.rs` |
| `VMUT_IDX5` | . | String | 1-based 5'-to-3' mutant unit index or . | `crates/tralala-core/src/vcf_mut.rs` |
| `VMUT_IDX3` | . | String | 0-based 3'-distance unit index or . | `crates/tralala-core/src/vcf_mut.rs` |

`HEMI_RATIO` and `HEMI_P` are declared only when a run tests a locus for one copy
([long reads](../user-guide/long-reads.md#what-long-reads-add)).

### FORMAT

| ID | Number | Type | Description (header text) | Source |
| --- | --- | --- | --- | --- |
| `GT` | 1 | String | Genotype | `crates/tralala-core/src/vcf.rs` |
| `AL` | . | Integer | Allele repeat lengths in bp | `crates/tralala-core/src/vcf.rs` |
| `MC` | . | String | Per-motif unit counts per allele | `crates/tralala-core/src/vcf.rs` |
| `REPCN` | 1 | String | Clinical repeat copy counts | `crates/tralala-core/src/vcf.rs` |
| `REPCI` | 1 | String | 95% HPD repeat copy intervals that set STR_BAND and STR_ZYG (FILTER=PoolShared: widened after the band was set); an upper end '.' is open and its lower end is taken from the reads (FILTER=LowerBound marks alleles longer than the reads) | `crates/tralala-core/src/vcf.rs` |
| `GQ` | 1 | Integer | Genotype quality | `crates/tralala-core/src/vcf.rs` |
| `AP` | . | Float | Allele sequence purity | `crates/tralala-core/src/vcf.rs` |
| `SOM_SD` | . | Float | Somatic mosaicism SD in units | `crates/tralala-core/src/vcf.rs` |
| `METH` | . | Float | Mean haplotype CpG methylation | `crates/tralala-core/src/vcf.rs` |
| `FS` | 1 | String | Frameshift variant\|mut\|wt counts | `crates/tralala-core/src/vcf.rs` |
| `ALLR` | . | String | Per-allele min-max unit count over supporting long reads | `crates/tralala-core/src/vcf.rs` |
| `ALIQR` | . | String | Per-allele interquartile unit-count range over supporting long reads | `crates/tralala-core/src/vcf.rs` |
| `SD` | . | Integer | Per-allele supporting long-read count | `crates/tralala-core/src/vcf.rs` |
| `DP` | 1 | Integer | Effective diagnostic read depth | `crates/tralala-core/src/vcf_mut.rs` |
| `AD` | R | Integer | Wild-type and mutant supporting read counts | `crates/tralala-core/src/vcf_mut.rs` |

`DP` and `AD` are used by the `<VNTRMUT>` record only.

### ALT

| ID | Description (header text) | Source |
| --- | --- | --- |
| `STR{n}` | Tandem repeat of {n} units | `crates/tralala-core/src/vcf_alleles.rs` |
| `STR{n}:{bp}bp`, `STR{n}:{class}` | Tandem repeat of {n} units, {bp} bp; Tandem repeat of {n} units, class {class} (beside another allele of {n} units) | `crates/tralala-core/src/vcf_alleles.rs` |
| `VNTRMUT` | Intra-repeat mutation evaluation | `crates/tralala-core/src/vcf_mut.rs` |

### FILTER

| ID | Description (header text) | Source |
| --- | --- | --- |
| `PoolShared` | The long allele is sized by pooled in-repeat pairs that another locus of the same pool label also claims with no enclosing or spanning reads of its own: the split is not identifiable, REPCI runs from the locus's own reads to the whole shared pool (STR_FLAGS=POOL_SHARED) | `crates/tralala-core/src/genotype/pool_shared.rs` |
| `ParUnresolved` | Pseudoautosomal locus, and the reference has its chrY copy unmasked: reads of one copy can be aligned to the other, so an allele may be missing here or lie on the other record; GT has the copies of this chromosome only. Align to a reference with the chrY pseudoautosomal regions masked | `crates/tralala-core/src/genotype/par_split.rs` |
| `ReferenceMismatch` | The reference does not hold the pack's repeat at this locus: the reads there may come from unrelated sequence, so the call is not reliable and has no clinical status. Check that the reference, the reads and the pack's coordinates belong together | `crates/tralala-core/src/genotype/reference_mismatch.rs` |
| `LowDepth` | Insufficient repeat or haplotype read depth | `crates/tralala-core/src/vcf_mut.rs` |
| `LowGQ` | GQ below the read type's floor (##tralala_low_gq_below; not on band-certain long-read calls, pass_gq.long_band_pass) | `crates/tralala-core/src/vcf_mut.rs` |
| `LowSupport` | Second allele at GQ <= 5 with no enclosing/IRR support or a het minor allele from at most pass_gq.thin_het_max_minor_reads reads (short), or a single spanning long read, or reads of a possible second allele that would change STR_ZYG (long) | `crates/tralala-core/src/vcf_mut.rs` |
| `NoReads` | No informative reads at the locus | `crates/tralala-core/src/vcf_mut.rs` |
| `NotAssessable` | Reads present but the locus cannot be assessed (see STR_FLAGS: THIN_EVIDENCE, CAPTURE_POOL_EMPTY) | `crates/tralala-core/src/vcf_mut.rs` |
| `SumRidge` | Supra-fragment biallelic expansion ridge | `crates/tralala-core/src/vcf_mut.rs` |
| `MosaicSwitch` | GT is a majority homozygote replacing a het whose longer allele fits as a minority share (MOSAIC_REPCN); allelic bias can mimic it | `crates/tralala-core/src/vcf_mut.rs` |
| `LowerBound` | An allele longer than the reads is a lower bound (its REPCI stays the HPD that set STR_BAND): the motif GC lies outside the flank GC the sample was fitted on, and too few pure in-repeat pairs show it keeps such reads; or, in amplicon and Cas9 data, no read encloses it | `crates/tralala-core/src/vcf_mut.rs` |
| `PoolOnly` | A supra-fragment allele sized by pooled in-repeat pairs with too few locus-anchored IRRs (STR_FLAGS=POOL_ONLY) | `crates/tralala-core/src/vcf_mut.rs` |
| `SatelliteFlank` | Locus flank is a satellite of its motif: in-repeat pairs unusable, an allele longer than a read is a flanking lower bound (STR_FLAGS=SATELLITE_FLANK) | `crates/tralala-core/src/vcf_mut.rs` |
| `WideCI` | An allele 95% CI spans >= 6 repeat units (imprecise length; not on band-certain long-read calls, pass_gq.long_band_pass) | `crates/tralala-core/src/vcf_mut.rs` |
| `AlleleDropout` | Suspected allele dropout: under 5 reads on one allele of a heterozygous amplicon or phased long-read het | `crates/tralala-core/src/vcf_mut.rs` |
| `StrandBias` | Mutant support confined to a single sequencing strand | `crates/tralala-core/src/vcf_mut.rs` |
| `NovelReview` | Uncataloged frame-rule mutation candidate requiring review | `crates/tralala-core/src/vcf_mut.rs` |
| `HpNoise` | Long-read homopolymer slips in this sample too frequent to rule out a het frameshift in that run | `crates/tralala-core/src/vcf_mut.rs` |

`PoolShared`, `ParUnresolved`, and `ReferenceMismatch` are declared only when a call carries them.

### STR_FLAGS header lines (`##tralala_str_flag`)

Some `STR_FLAGS` values get their own header line, written only when a call in the file carries the flag:

| ID | Description (header text) | Source |
| --- | --- | --- |
| `EXPANSION_EVIDENCE` | Capture: a thin inconclusive call kept (not a no-call) because at least sink_gate.pool_only.capture_min_expansion_molecules distinct molecules carry a pure repeat tract past the normal band (or are anchored in-repeat reads longer than it) | `crates/tralala-core/src/genotype/expansion_evidence.rs` |
| `HAPLOTYPE_MISSING` | Long reads: one allele is called and the haplotagged (HP) reads are almost all of one haplotype, less often than chance (long_second_allele.missing_hap_max_p) for two sampled copies: possible allele dropout or a deletion | `crates/tralala-core/src/genotype/long_second_allele.rs` |
| `HEMIZYGOUS_SUSPECT` | Long reads: an autosomal locus whose reads all show one allele at hemizygous.min_depth_ratio..max_depth_ratio of its expected read depth (HEMI_RATIO) and at most hemizygous.max_diploid_p likely for two copies (HEMI_P), --assay wgs only, at a pack-paralog locus on its reads at MAPQ >= hemizygous.paralog_min_mapq only (a heterozygous deletion of the locus): reported as one allele (GT 1, as on male chrX), not a hom | `crates/tralala-core/src/genotype/hemizygous.rs` |
| `PARALOG_UNRESOLVED` | Short reads at a locus whose pack declares a paralog: every read of the short allele maps equally well to the paralog (MAPQ <= paralog_tie.max_tied_mapq), so it may be the paralog's; beside an expansion no read encloses, that allele is unresolved (GT ./1) | `crates/tralala-core/src/genotype/paralog_tie.rs` |
| `READS_WITHOUT_REPEAT` | Long reads: one allele is called, but at least long_second_allele.max_unread_share of the uniquely placed reads across the locus show no readable repeat (deleted with its flank edges, or replaced or interrupted by other sequence), so an allele may be left out: GQ capped under the PASS floor, a STR_ZYG that needs both copies inconclusive | `crates/tralala-core/src/genotype/long_second_allele.rs` |
| `SECOND_ALLELE_SUSPECT` | Long reads: one allele is called, but as many reads as an undersampled heterozygote could give (long_second_allele.min_het_p) span a clearly different length or end inside a clearly longer repeat; when that allele would change STR_ZYG, STR_ZYG is inconclusive and FILTER is LowSupport | `crates/tralala-core/src/genotype/long_second_allele.rs` |
| `SECOND_COPY_UNSEEN` | Long reads: the clinical status needs both copies, and all reads could come from one of them (chance above long_second_allele.max_one_copy_p, no haplotags or flank SNVs showing both) or are haplotagged to one haplotype: STR_ZYG inconclusive | `crates/tralala-core/src/genotype/long_second_allele.rs` |
| `THIN_PM1` | Het one repeat unit apart whose minor allele has at most pass_gq.thin_pm1_max_minor_fragments enclosing fragments: GQ capped at the PASS floor (sim: such hets are ~10 % wrong at GQ < 40) | `crates/tralala-core/src/genotype/pass_gq.rs` |
| `LONGER_READS` | Amplicon or Cas9 short reads: at least amplicon.longer_min_share of the templates do not enclose the repeat and reach past the longest called allele, too few or too inconsistent to call a longer one: GQ capped at amplicon.longer_max_gq (a poorly amplified expansion, or chimeric templates) | `crates/tralala-core/src/genotype/amplicon_bound.rs` |
| `{flag}` | Advisory: flanking partial reads (reads that do not span the repeat) suggest class {} for an allele the call labels otherwise; the call itself (GT, REPCN, REPCI, GQ, STR_BAND, STR_ZYG) ignores them | `crates/tralala-core/src/genotype/short_class_guard.rs` |

In the last row, `{flag}` stands for `PARTIAL_CLASS_<CLASS>` and `{}` for the class. There is one line per
class that occurs, for example `PARTIAL_CLASS_PURE`.

### Other header lines

| Line | Meaning |
| --- | --- |
| `##source=tralala-v<version>` | The caller version |
| `##tralala_sex=<Value=XY,Source=auto\|fallback\|user>` | The karyotype used and where it came from ([sex and karyotype](../user-guide/sex-inference.md)) |
| `##tralala_sinks=<label>` | Which reference sink tract list was used, or why none was |
| `##tralala_low_gq_below=<ShortRead=15,LongRead=10>` | The `GQ` floors for `FILTER=LowGQ` (`pass_gq` parameters) |
| `##tralala_model_params=<JSON>` | The `--model-params` overrides as compact JSON with sorted keys; absent without `--model-params` |
| `##tralala_tract_survival=<value>` | The per-sample survival of GC-rich in-repeat fragments, estimated near the sink tracts. Written for short-read WGS runs with sinks and an indexed input. Notes when the default was kept for lack of evidence |
| `##tralala_inputs=<a.bam,b.bam>` | Sorted basenames of pooled `-r` inputs (only with more than one) |
| `##tralala_haplotags=<TaggedShare=0.012,SpanningReads=4210,Description="...">` | Long reads only. Written, and logged, when fewer than half of the primary spanning reads carry `HP` 1 or 2 (`haplotags.warn_below_share`). Calls are unchanged. See [haplotags](../user-guide/long-reads.md#haplotags) |
| `##tralala_reference_mismatch=<Loci="ID1,ID2">` | Written only when the reference does not hold the pack's repeat at these pack loci: calls there have `FILTER=ReferenceMismatch` ([the genome build](../user-guide/catalogues-and-packs.md#the-genome-build)) |

### The `<VNTRMUT>` record

A locus whose pack defines `variant_rules` or pathogenic intra-unit `variants` (such as
`packs/ADTKD_MUC1/pack.json`) gets a second record right after its repeat record:

- `ID=<TRID>:VNTRMUT`, `ALT=<VNTRMUT>`, `FORMAT=GT:GQ:DP:AD`.
- `INFO/VMUT_TRID=<TRID>` links it to the parent record (it has no `INFO/TRID`, so each `TRID` stays unique).
- `INFO/VMUT_STATUS` is one of `detected`, `not_detected`, `inconclusive`, or `not_evaluated`. The `VMUT_*`
  fields describe each mutation found.
- `GT` has one slot per locus ploidy, for example `0/0/1` on a ploidy-3 locus.
- Its `FILTER` values are `LowDepth`, `AlleleDropout`, `StrandBias`, `NovelReview`, `HpNoise`, `WideCI`, and
  `ReferenceMismatch`.

## TSV (`--tsv`)

One header line, then one row per locus, in VCF order.

| Column | Meaning |
| --- | --- |
| `sample` | Sample name |
| `locus` | Locus ID |
| `chrom`, `pos`, `end` | Contig, 1-based position (as in the VCF), and repeat end |
| `motifs` | Reference-oriented motifs, `,`-joined (`N` when none) |
| `ploidy` | Alleles the karyotype gives the locus |
| `gt` | Genotype, as in the VCF |
| `repcn`, `repci` | Clinical repeat counts and 95% intervals, as in the VCF |
| `al_bp`, `mc` | Allele lengths in bp and per-motif counts, as in the VCF |
| `class` | Allele class per allele (`INFO/CLASS`) |
| `gq` | Genotype quality, capped at 99 |
| `ridge` | `1` when the call is on a biallelic sum ridge (`INFO/BIALLELIC_RIDGE`), else `0` |
| `fs` | The frameshift field, as `FORMAT/FS` |
| `enclosing`, `spanning`, `anchored_irr`, `paired_irr`, `censored_long` | Reads or pairs used, by kind ([short reads](../user-guide/short-reads.md#which-reads-count)); `censored_long` counts long reads soft-clipped inside the repeat |
| `vmut_status`, `vmut` | `<VNTRMUT>` status and mutations |
| `str_band`, `str_zyg`, `str_flags` | Clinical band per allele, status, and flags. `str_band` and `str_zyg` are `.` for catalog loci. On a no-call, the last `str_flags` value is the `FILTER` (`NoReads` or `NotAssessable`) |

A missing value is `.`.

## JSON (`--json`)

A pretty-printed object. Keys are written in this order; keys marked *optional* are left out when empty.

### Top level

| Key | Meaning |
| --- | --- |
| `schema` | `tralala-call/1`. The number rises when a field is renamed, removed, or changes its meaning; new fields keep it |
| `version` | Caller version |
| `sample` | Sample name |
| `irr_sinks` | Sink tract label, as `##tralala_sinks` (*optional*) |
| `sex` | `value`, `source`, `method` (*optional*), `x_auto_ratio`, `y_auto_ratio` ([sex and karyotype](../user-guide/sex-inference.md)) |
| `provenance` | The run record; see [provenance](#provenance) |
| `contigs` | Reference contig order and lengths as `[[name, length], ...]` (*optional*, omitted when empty) |
| `loci` | One object per locus, below |

### Provenance

| Key | Meaning |
| --- | --- |
| `tralala_version` | Caller version |
| `git_commit` | Build commit; ends in `-dirty` if the sources differed from it (*optional*) |
| `command_line` | The command, quoted for a shell where needed |
| `build` | The `-b` key, only with packs (*optional*) |
| `reference_build` | `hg38`, `hg19`, or `t2t`, from the length of chromosome 1 (*optional*) |
| `reference_mismatch` | IDs of pack loci whose repeat the reference does not hold (*optional*) |
| `tech` | `sr`, `hifi`, `ont`, or `clr`; absent when the called loci differ (*optional*) |
| `tech_source` | `user`, `header`, or `reads` |
| `assay` | As given; `auto` when detected per locus |
| `run_start`, `run_end` | Run times |
| `time_source` | `SOURCE_DATE_EPOCH` when the times came from it (*optional*) |
| `sample` | Sample name |
| `sample_source` | `user` for `-s`; `reads` for the `SM` tag or file name |
| `read_group_sm` | `SM` tag of the first input (*optional*) |
| `read_group_samples` | Every `SM` tag, when there are others besides `read_group_sm` (*optional*) |
| `reads` | `read_length_median`, `read_length_mean`, `insert_size_median` |
| `inputs` | One entry per file: `role`, `path`, `id`, `size_bytes`, `mtime`, `header_sha256`, `sha256` |
| `packs_sha256` | SHA-256 of the packs |
| `haplotags` | The `##tralala_haplotags` advice (*optional*) |

Input `role` is one of `reads`, `reads_index`, `reference_fai`, `pack`, `model_params`, or `catalog`. The read
file's `sha256` is present only with `call --hash-inputs`. Files are recorded before reads are collected; packs
and catalogs are recorded from the text that was read. Reads from `-r -` have no entry. A pipe or `/dev/stdin`
has an entry without digests, because it can be read only once.

### Per locus

| Key | Meaning |
| --- | --- |
| `locus_id`, `chrom`, `pos_1based`, `end_1based` | Locus and position (as in the VCF) |
| `ref_bases` | `REF` bases |
| `has_pad_base` | `true` when `ref_bases` begins with a 1 bp VCF padding base (`false` when the repeat starts at position 1) |
| `motifs`, `struc` | Motifs and structure (`INFO/MOTIFS`, `INFO/STRUC`) |
| `ploidy`, `gq` | Alleles at the locus and genotype quality |
| `filter` | The `FILTER` value of the locus's repeat record: `PASS`, or the names joined by `;` ([filters](filters-and-flags.md)) |
| `biallelic_ridge`, `sum_repcn_ci`, `both_alleles_ge`, `capture_lower_bound` | Ridge and lower-bound fields (`INFO/BIALLELIC_RIDGE`, `SUMCN`/`SUMCI`, `BOTH_GE`, `CAPTURE_LB`) |
| `lower_bound_bp` | Longest allele the reads can show, bp (*optional*; `FILTER=LowerBound` when an allele exceeds it) |
| `alleles` | One object per resolved allele, below, in VCF order (`str_band` and the `read_evidence` allele index follow it) |
| `frameshift` | The top frameshift call or `null`: `variant_name`, `copy_state`, `mut_count`, `wt_count`, `d_hat_per_hap`, `eps_plus`, `ln_bayes_factor`, `phred_qual`, `is_frameshift_pathogenic` |
| `repeat_mut` | The `<VNTRMUT>` evaluation: `status` (`not_evaluated`, `detected`, `not_detected`, `inconclusive`), `filters` (`LowDepth`, `AlleleDropout`, `StrandBias`, `NovelReview`, `HpNoise`, `WideCi`, `ReferenceMismatch`; the VCF writes `WideCi` as `WideCI`), `hap_depth`, `wt_depth`, `spanning_reads`, `minor_hap_reads`, `calls` |
| `read_counts` | `enclosing`, `spanning_pairs`, `flanking_partial`, `anchored_irr`, `paired_irr`, `censored_long`, `placed_long` |
| `pack_gene` | Gene of the pack, `null` for catalog loci |
| `str_band`, `str_zyg`, `str_flags` | Band per allele (`null` where none), status, and flags |
| `low_support` | `true` when `FILTER=LowSupport` |
| `mosaic_repcn`, `mosaic_frac` | Minority (mosaic) components (*optional*; `INFO/MOSAIC_REPCN`, `MOSAIC_FRAC`) |
| `mosaic_switch` | `true` on a `MosaicSwitch` call (*optional*) |
| `no_reads` | `true` on any no-call (*optional*) |
| `no_call_reason` | `no_reads`, `thin_evidence`, or `capture_pool_empty` (*optional*) |
| `read_evidence`, `pool_evidence` | Per-read evidence and pooled pure pairs (*optional*; only with `call --read-evidence`) |
| `hemi_test` | `[HEMI_RATIO, HEMI_P]` for a long-read homozygote evaluated by the hemizygous depth test (*optional*) |

### Per allele

| Key | Meaning |
| --- | --- |
| `repcn` | Clinical repeat count |
| `ci_lo`, `ci_hi` | 95% interval, as in `REPCI`; `ci_hi` is `null` when the upper end is open |
| `allele_bp` | Allele length in bp |
| `motif_counts` | Units per motif |
| `branch_id` | Allele class (`INFO/CLASS`) |
| `class_resolved` | `true` when the reads show the allele class; `false` when it is inferred or unresolved |
| `alt_seq` | Allele sequence, or `null` when not resolved |
| `purity`, `somatic_sd`, `cpg_meth` | `AP`, `SOM_SD`, `METH` (or `null`) |
| `spread` | `{min, q1, q3, max, support}` over supporting long reads (the VCF `ALLR` / `ALIQR` / `SD`), or `null` when the allele has none |
| `structure` | Repeat structure as run lengths, for example `(CAG){17}` (*optional*; absent for unresolved alleles and coding VNTRs with motifs of 20 bp or more) |
| `longest_pure_run` | Length in units of the longest uninterrupted single-motif repeat run in `structure` (*optional*) |
| `structure_strand` | Orientation of `structure`: `gene_5to3` when the locus is flipped relative to the reference `+` strand, else `ref_plus` (*optional*) |
