# Changelog

All notable changes to tralala, a pure-Rust tandem repeat caller, are recorded in this file, one section per release.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).
Releases ship as [GitHub releases](https://github.com/berntpopp/tralala/releases); each release page carries the full notes, with the validation figures behind every change.

## [0.10.0] - 2027-01-01

### Performance
- Indexed BAM: stop at the first index chunk past the region (reads up to 4x less), share the parsed header between readers, decode bases without per-base pushes, and stop copying records inside reader workers.
- Light fetches (sink sweep, fragment GC): bound the look-ahead by records instead of reference span, so one satellite window no longer holds every reader back.
- CRAM 3.0: refill rANS 4x8 states without unpredictable branches, and skip other contigs before searching a CRAI entry's intervals.

### Fixed
- Indexed BAM with empty mid-file BGZF blocks: a read spanning two fetch runs is no longer counted twice.
- HTML report: a repeat mutation detected at a locus without a size call is listed as a finding, not as "not assessable".
- `tralala trio`: compare the one X of a 45,X proband with both parents, so a paternal X is no longer a size shift.
- Short reads: calls no longer depend on the row order of the catalogue.
- Long reads: a catalogue line that does not parse, or a locus past the end of its contig, is reported with its line or ID before any read is fetched.
- Long reads: spool output beside the destination instead of in the temporary directory, and name the file when a write fails.
- Short reads: an allele longer or shorter than a whole number of units (`(CTTT)6 C`) is called at its own length and sequence, homozygous or beside another allele, where exact flank bases outside the junctions confirm the length. It was called at the whole-unit length, often `0/0`.
- Short reads: an allele no read encloses at a locus of mixed unit lengths (*SAMD12* `TAAAA`/`TGAAA`/`TAA`) is sized at the primary motif's length per unit, not the mean of the motifs (25% too many units).
- Long reads: an allele longer or shorter than a whole number of units, of motifs up to 12 bp, is called at its own length and sequence where most of its reads and their flank bases agree on it. The consensus took the reference tract's edge instead (HG002 chr4:15964481 `TTTG` 24/32 bp for 25/32).
- Long reads: reads across a locus that show no readable repeat (deleted with its flank edges, or interrupted by other sequence) no longer vanish from a one-allele call: from 20% of the reads on it is flagged `READS_WITHOUT_REPEAT`, its `GQ` capped under the `PASS` floor, and a status that needs both copies `inconclusive`.
- Long reads: two reads of an allele two to four units from the called one (*HTT* 35/39 at 12 reads) set `SECOND_ALLELE_SUSPECT`, and `inconclusive` when that allele would change `STR_ZYG`.
- Long reads: `--sex auto` on a small panel with a much larger catalogue reads more loci when its first sample of them has too few reads, instead of falling back to `XX`.
- Long reads: haplotags (`HP`) of a second phase set (`PS`) at a locus no longer count as the first set's haplotypes; they are ignored.
- Short reads: a no-call no longer carries `CAPTURE_LB`, `BOTH_GE` or a repeat sum of the alleles it does not report.
- A `BAM` index that lists another number of contigs than its `BAM` is noted: it may be of another file, and its missing contigs gave zero reads without a word.

### Maintenance
- CI: test every push to `main` (a queued run could be cancelled and its code then skipped by the next docs push), run the `full` gate there, and build release archives beside the gate instead of after it.
- Quality gate: link integration tests into one binary per crate and stop rebuilding the workspace for doc tests.

## [0.9.1] - 2026-12-30

### Documentation & CLI
- List `tralala trio` in top-level `tralala --help` and add a `## tralala trio` section to `docs/reference/cli.md`.

### Maintenance & Security
- Update compatible Rust lockfile dependencies (`zlib-rs 0.6.10`, `flate2 1.2.0`, `thiserror 2.0.27`, `sha2 0.11.3`, `bstr 1.14.0`, `hashbrown 0.17.2`, `indexmap 2.15.0`, etc.) and GitHub Actions (`taiki-e/install-action` 2.91.7, `dtolnay/rust-toolchain`).
- Group coupled `noodles-*` dev-dependencies in `.github/dependabot.yml`.
- Enable GitHub Dependabot vulnerability alerts, automated security updates, secret scanning, and push protection.

## [0.9.0] - 2026-12-30

### Security
- CRAM codecs (`rans_nx16`, `tok3`, `cram_blocks`): bound all 5 `rans_nx16` allocation sites and `tok3` `pos`/`DUP` chains strictly against the caller `ulen` budget before allocating, validate `states()` in `[0x8000, 0x8000_0000)`, and add deterministic `RngStream` mutation/OOM regression tests.

### Added
- `tralala trio`: CI-honest, sex-aware pedigree consistency analyzer (`--proband`/`--mother`/`--father` `tralala-call/1` JSON -> 16-column TSV) with `LOWER_BOUND_SIZE` `+∞` CI lifting (`UNRESOLVABLE_BOUND`), `--sex auto` fallback rejection (`UNRESOLVABLE_SEX`), autosomal dropout/null handling (`POSSIBLE_NULL_OR_DROPOUT`), parental mosaic transmission (`PARENTAL_MOSAIC_TRANSMISSION`), `CLASS_TRANSITION`, and `<VNTRMUT>` transmission. Validated on held-out `HG002/HG003/HG004` Illumina & HiFi (`0.200%` combined unexplained MIE, `< 1%` gate).
- `VCFv4.5` Phase 2 cohort interoperability (`bcftools merge -m id`): move per-sample `<CNV:TR>` and `:VNTRMUT` fields into `FORMAT`, emit standard `FORMAT/FT`, escape `:` in `FORMAT` values (`novel_AAGGG`, `X_59dupC`), emit `INFO/RUB` on variable-unit spanners, and enforce `bcftools` CI gates (`TRALALA_REQUIRE_BCFTOOLS=1`).
- Clinical HTML report: 14px inline Okabe-Ito SVG repeat architecture ribbon with `-`-strand `revcomp` color parity, `>= 2%` interruption floor, explicit `(ref +)` strand label, and escaped fallback.
- Packaging & release metadata: automatic `<current_exe>/../share/tralala/packs` discovery (no Conda `activate.d` required), `.zenodo.json`, ORCID in `CITATION.cff`, `conda/recipe/meta.yaml` synced in `scripts/release/version.sh`, Dependabot, and path-aware docs CI.

### Fixed
- Haploid long-read mosaicism (#13): fix `flag_left_out` clobbering confirmed haploid expanded calls (`20×260u + 5×30u`) to `inconclusive` (`LowSupport, GQ=8`), and record spanning minor alleles in `MOSAIC_REPCN`/`MOSAIC_FRAC` during censored rescue.
- Clinical HTML report: add `tr[hidden]{display:table-row!important}` inside `@media print` so filtered/hidden rows never vanish from printed A4/PDF reports, and fix `LowGQ` `affected` / `VNTRMUT_REVIEW` bucket classification.
- Long-read CpG methylation: exclude `op==4` soft-clips from aligned reference span projection (`project_aligned_ref_span_to_query`).
- Alignment-free FASTQ baiting (#47): mask `NON_UNIQUE_ROUTING` out of `side_group`, place paired flank hits before the global IRR pool requiring `!is_unmapped()`, and coerce paired FASTQ `TechMode::Auto` to `ShortRead`.
- Short-read alignment & calibration: partial-unit `flank_realign` template (#100, `-200` net errors on `chr1–18` partial-unit loci, McNemar `p = 4.09e-45`, `0` whole-unit diffs), `past_ref` `nearest_units` rounding fix, and learned coverage-support insert window (#67, `-82%` `del>=1u` on narrow capture `catdense2-r4` with `0` WGS diffs across `3,810` calls).
- Cluster scripts: fail closed (`exit 2` before SSH) on untracked files in `check-remote.sh` and `gate-remote.sh`.

### Performance
- Short-read streaming (#56/#11): exact lock-`eta`-first 2-pass streaming (`B=4096`, `TRL_SR_BATCH_SIZE`) cuts peak RSS **8.6×** (`11.25 GB → 1.31 GB` on 50k HG002 Illumina WGS) with **100% byte-identical (`cmp == 0`)** VCF and TSV output; holdout `chr19–22,X` runs **3.86×** faster (`54s → 14s`, `0` diffs).
- Long-read CRAM (`P2`+`P3`): persistent `LongReadSession`, bounded container-major parallel streaming, `HeldRead::from_slices` 4-bit LUT, and `LiteRecords::fill_full_record` reuse cut 50k ONT CRAM wall time **1.79×** (`523s → 293s`, `3.07×` less I/O); holdout `chr19–22,X` HiFi runs **2.00×** faster (`0` diffs) and PureTarget `69/69` samples are byte-identical.
- Paired FASTQ baiting (`P7`): concurrent 2-way `rayon::join` R1‖R2 batch inflate (**1.47×** median speedup at `-t 4`, `cmp == 0`, `-t 1` FIFO safe).

## [0.8.0] - 2026-12-29

### Added
- Container image (`ghcr.io/berntpopp/tralala`): Debian bookworm-slim glibc image with native CRAM enabled, bundled packs at `TRALALA_PACKS=/usr/local/share/tralala/packs`, non-root user (`65532:65532`), and `/bin/sh` with no `ENTRYPOINT` for Nextflow, Snakemake, and Apptainer; plus a Bioconda recipe draft in `conda/recipe/`.
- `$TRALALA_PACKS`: guarded environment fallback for `call`, `validate-catalog`, `sinks`, and `report`, active only when no explicit `-p`, `-c`, or `--all-motifs-up-to` option is passed.
- `--vcf-format <4.2|4.5|ga4gh>`: opt-in GA4GH VCFv4.5 `<CNV:TR>` output alongside the default VCFv4.2 format.
- JSON and `report`: post-pass allele repeat `structure` breakdown and `<VNTRMUT>` rendering in the HTML review report.

### Changed
- Long reads: platform-calibrated size GQ tables (`long_gq.hifi_size_gq` and `long_gq.ont_size_gq`), untagged homozygote dropout cap, and censored allele GQ caps.

### Fixed
- VNTR mutations: short-read `not_detected` requires sufficient interior cyclic wild-type depth (#107), and ONT split-haplotype `dupC` sensitivity is improved (#108).
- CRAM: resolve slice reference sequences by `rid` for multi-contig determinism (#109).
- Long-read CpG methylation: measure methylation strictly within the locus window without falling back to whole-read methylation when projection misses or no CpGs fall in-window.
- Automaton DP: cap `base_dp` cells and states and pool `UnitViterbiScratch` buffers (#14).

### Performance
- Long-read streaming: single-pass streaming scales to ~1M TRGT loci within `<0.5 GB` peak RSS.
- CRAM and I/O: slice- and record-filtered `Full` decode upgrades (`DecodeFilter::Indices`), unplaced record batching, reusable `RecordBatch` buffers, and amplicon tuple-weight hoisting.

## [0.7.0] - 2026-12-29

Validated on real HG002 (Illumina 30×, HiFi 48×, ONT 43×, ONT M2), SynDip CHM1+13, and PureTarget (Revio, Sequel2e, 21 Coriell lines) datasets in addition to synthetic benchmarks and the real hg38, hg19 and T2T-CHM13 sequence at every pack locus.

### Fixed
- Wrong genome build: `call` and `validate-catalog -f` stop when the reference or the alignment header is on another build than the packs, or when none of three or more pack loci holds its repeat in the reference; a single such locus gets `FILTER=ReferenceMismatch` and an `inconclusive` status. An HTT 17/45 sample called with the wrong `-b` was reported `PASS`, unaffected.
- Short-read amplicon and Cas9 calls: reads and pairs that do not enclose the repeat count as evidence of a longer allele. An expansion no read encloses is a lower bound (`FILTER=LowerBound`) or flagged `LONGER_READS`, no longer a homozygous normal call with `GQ` 99; known adapters are cut before reads are placed (`amplicon.adapter_min_bp`, `amplicon.adapter_max_mismatch`); `--assay auto` recognises paired-end amplicons. Over 6,628 simulated amplicon loci, wrong calls with `PASS` fall from 1,043 to 42 and right ones rise from 2,401 to 2,919; 63 right calls, most of them at 12% stutter or more, lose their `PASS`. (#38)
- Short reads: three-copy loci keep every allele at high depth and beside a very long one (#41); `THIN_PM1` compares tract lengths, so hets at interrupted repeats keep their `GQ`; the size grid allows for the pool's capture efficiency (#40); insert sizes ignore secondary, supplementary and QC-fail records; fixed short-read anchoring, compound phasing, repeat-mutation scoring, and zero-ploidy no-call VCF subfield formatting.
- Long reads: a one-allele call that leaves out reads of a possible second allele is flagged `SECOND_ALLELE_SUSPECT`, and is `inconclusive` when that allele would change `STR_ZYG`; two or more reads alone on their haplotype are called; a status that needs both copies (`unaffected`, or a biallelic one) from reads that may all be of one copy, by their number (6 or fewer) or their haplotags, is `inconclusive` (`SECOND_COPY_UNSEEN`); an empty haplotype is flagged `HAPLOTYPE_MISSING`. High-depth clean homozygotes with a single unphased outlier read (such as 324× PureTarget HiFi *DMPK*) keep `PASS` `GQ`.
- Long reads: a read whose alignment stops beside the repeat, with the repeat in its soft clip, was dropped when the alignment ended before the locus or more than about 1.5 kb was clipped on its left. In simulated *C9orf72*, *FXN* and *HTT* expansions at 8 to 30x this cuts `unaffected` calls with `PASS` from 50 to 9 of 600 on HiFi and from 58 to 10 on ONT. Clipped-read projection requires 5 kb locus proximity and rejects far-off-locus paralogous reads (keeping *NOTCH2NLC* `PASS` on HG002 HiFi and ONT). Where such read ends hold a repeat the pack does not count (telomere or satellite sequence), the call is `inconclusive` with `CLASS_UNRESOLVED` and `LowSupport`.
- Long reads: a read that ends in sequence other than the repeat no longer counts it as units, so `LOWER_BOUND_SIZE` is a lower bound.
- Long reads: duplicate-flagged amplicon and Cas9 reads count for the repeat class, as they do for the size.
- VNTR mutations, long reads: `not_detected` is reported only when a het carrier would have shown, otherwise the call is `inconclusive` with `LowDepth` or `HpNoise` (#28); haplotags split alleles of one length, and a tagged copy without reads gives `AlleleDropout` (#108).
- Alignment & clinical classification: a deletion across a repeat-unit boundary no longer costs a unit (#34), and errors in the partial unit a read starts in count toward purity; `inconclusive` takes precedence before `at_risk`, multi-branch posteriors preserve rank order, and mandatory fixed spacer costs are preserved on 0-bp slices.
- Short reads: in-repeat pairs beside a catalogue locus of another motif count again in the sample pool; adding such a locus no longer shortens expansions elsewhere. A false pool share such a neighbour hid by chance shows again too, as a filtered call.
- CRAM and BAM of the same reads give the same records: unmapped reads have `MAPQ` 0, pairs with an unmapped read `TLEN` 0, and `NM` is counted against the `-f` FASTA.
- CRAM: sparse/reference-free containers whose `.crai` `alignment_span` is 0 (such as files written by samtools 1.22.1 with `embed_ref=2` and `-T`) are decoded natively with parallel header-only end probing and bit-exact BAM parity; only a span-0 container requiring a fallback-only codec stops the run with rewrite instructions.
- `PL:IONTORRENT` is no longer read as Oxford Nanopore; the platform comes from the SAM specification's names.
- chrX loci in the pseudoautosomal regions of GRCh37, GRCh38 and T2T-CHM13 get as many alleles as X and Y copies together, two in males, when the reference masks the chrY copy or has no chrY. With an unmasked chrY each record keeps its own chromosome's copies and gets `FILTER=ParUnresolved`. (#13)
- `STR_BAND` always follows its allele, in VCF, TSV and JSON alike. Two alleles of equal units but different length or class are two `ALT`s (`<STR14>,<STR14:265bp>`), and `./1` records have a `.` for the unresolved allele in every list.
- BED catalogues: `CAG<TAB>HTT` is read as motif and name (it gave the motifs `ATT`, `CTT` and `TTT`); a line where both columns could be the motif is an error. A line on an `NC_` contig name no longer duplicates the pack of its locus.
- `report` shows filtered normal loci as notes, never as plainly normal, does not count unassessed loci as normal, and explains every flag and filter.
- Unindexed BAM, stdin and `profile`: past 262,144 reads waiting for a mate the oldest are given up, not arbitrary ones, and a note says how many. (#46)
- `--sex auto` on panels: QC-fail reads no longer count as locus depth.

### Added
- Call JSON: `schema` (`tralala-call/1`), a `filter` per locus, and `build`, `reference_build`, `tech`, `tech_source` and `assay` in `provenance`; `git_commit` ends in `-dirty` when the binary was built from modified sources.
- `report --redact` leaves out paths, file names and sample names taken from the reads.
- Warnings and notes on stderr: no read at any locus (an index of another file, an empty FASTQ), an index older than its file, a missing index or end-of-file marker, read groups that name several samples, catalogue contigs the header lacks, and catalogue motifs that are the reverse complement of the reference repeat.
- Release archives carry the licences of the linked crates (`THIRD-PARTY-LICENSES.txt`) and of the Rust standard library.

### Changed
- **Breaking:** repeated options, options without effect, unusable sample names, and outputs that name an input or each other are errors. Outputs are checked before the run and put in place only when complete.
- **Breaking:** locus packs with unknown keys, labels or rules, overlapping bands or missing segments are refused, naming the pack and the field; `--model-params` rejects values the model cannot use.
- **Breaking:** a damaged index without a usable one beside it, a damaged CRAM, a CRAM before 3.0, a locus beyond the reach of a `.bai`, and `--fastq` and `--fastq2` with the same reads or with read names that do not match are errors.
- Long reads: `GQ` also reflects how clear the het-or-hom decision is, so fewer one-unit hets without haplotags or flank SNVs `PASS`, right ones included (simulated 15x: 254 to 204 of 320 on HiFi, 143 to 95 on ONT), and about half as many wrong ones; see [known limits](docs/user-guide/known-limits.md). `long_gq.margin_phred_scale: 0` restores the former `GQ`. (#44)
- `--threads` above 64 and above the core count is lowered with a warning.
- **Default:** new `amplicon`, `long_second_allele` and `mut_long` model-parameter sections.

### Performance
- Long-read consensus of two-motif expansions is about 80 times faster at 10 kb and 30 reads, and large long-read expansions take less than half the memory.
- Short-read genotyping takes about a quarter less CPU time on large catalogues, and locus reads are packed while they are fetched. FASTQ and unindexed BAM input is scored on all `-t` threads.
- Header-only CRAM open, parallel `alignment_span == 0` container end probing, and core DP/SIMD/I/O memory reductions cut peak RSS by 15–66% and wall/CPU time across real WGS, CRAM, and PureTarget datasets (`HG002` Illumina 30× wall `17.3 → 9.4 s`, RSS `352 → 208 MB`; `HG002` HiFi 48× RSS `359 → 165 MB`; `PureTarget` Revio RSS `153 → 67 MB`, Sequel2e RSS `295 → 101 MB`).

## [0.6.18] - 2026-12-03

### Performance
- Direct full-mode CRAM decoding (`cram_lite`), zero-allocation mate resolution, 8-bit canonical Huffman LUT, faster rANS decoding, and exact batch-level shared-container tracking cut wall time and peak memory on whole-genome runs with byte-identical VCF and TSV calls: HG002 ONT CRAM `2:09 → 0:17` (**7.7×** faster, peak RAM `1,376 → 310 MB`, **−77%**), CHM Illumina CRAM `2:43 → 0:48` (**3.4×** faster, peak RAM `1,036 → 295 MB`, **−72%**), HG002 Revio HiFi BAM `0:50 → 0:07` (**6.9×** faster, peak RAM `475 → 310 MB`, **−35%**), HG002 Illumina BAM `0:49 → 0:27` (**1.8×** faster), and Cas9 HiFi `puretarget` `final calls` **2.1×** faster.
- Faster short-read `GC` tract survival calibration (5.3×–6.9× via integer GC histogram and grouped `KneeTerms`), header-only BAM/CRAM sink-sweep body skipping, rewritten purity scanning, bounded Myers64 & partial-unit Viterbi pruning, pre-decomposed long-read consensus reuse, coarse parallel VNTR classification, pass-2 WGS read skip, and an exact zero-read shortcut for short-read repeat-mutation evaluation.

### Fixed
- CRAM decoder: reject duplicate order-1 rANS contexts (preventing ~335 MB allocations per block on malformed files) and reject malformed or over-subscribed canonical Huffman tables; fix 3-read linked mate-chain `TLEN` and unify `headers_fallback` virtual offsets across straddling `frag_gc` windows.
- Harvest & core: fix worker-thread starvation under sliding-window backpressure, preserve BAM qualities and CRAM mate coordinates under `--route-junctions`, and guard consensus pre-decomposed reuse against empty `ReferenceGap` fallback slices.

## [0.6.17] - 2026-12-01

### Fixed
- Short reads: a het whose second allele rests on one or two reads no longer passes. When the minor allele has at most 2 reads (enclosing reads nearer it in length than the other allele, plus partial reads longer than the other allele) and under 15% of 10 or more enclosing reads, the call keeps its genotype and `GQ` and gets `FILTER=LowSupport`. On HG002 Illumina, `chr1:229925051` 12/14 (14:2 of 16 reads) and `chr18:24819909` 9/28 (28:1 of 10) no longer pass; a 2-of-8 minor allele still passes, because real hets show that split. (#111)

### Changed
- **Default:** new `pass_gq` keys `thin_het_max_minor_reads` (2), `thin_het_min_enclosing` (10) and `thin_het_max_minor_share` (0.15; 0 turns the rule off). (#111)

## [0.6.16] - 2026-12-01

### Fixed
- Short reads: reads from a nearby copy of a repeat no longer enclose it. Mates the aligner placed on one side of the repeat do not merge, and neither do mates whose alignments lie further apart than any allele allows; a read placed clear of the repeat, reading the reference where it lies, that still finds both flanks loses its anchors. At a 95%-identical copy 450 bp upstream of HG002 `chr4:181403849` `(AG)9`, this removes a false 5/9 het. (#111)
- Short reads: a read ending inside a periodic flank next to the repeat no longer counts the repeat short when a sequencing error or two make several flank positions fit equally well. HG002 `chr10:29833662` `(TA)13` is no longer called 2/13. (#111)
- Short reads: a heterozygous SNV just outside the repeat that lengthens the pure run by more than one unit (a flank that repeats every two units, `AGAC|(AC)8`) no longer makes a second allele. Reads holding only a few bases of that flank weigh both counts alike, as for one-unit flank ties, and the reads that see past the flank decide. HG002 `chr11:130407484` `(AC)8` is no longer called 8/10. A tie of more than one unit only counts toward the reference length, so a real het beside such a flank does not drift (HG002 `chr18:32601851` stays 18/20). The short-read twin of #105. (#111)

## [0.6.15] - 2026-11-30

### Fixed
- Long reads: without haplotags or flank SNVs, a one-unit het is decided by slip rates measured on real HG002 reads instead of a symmetric length model. On real HG002 ONT with tags stripped, one-unit het recall rose 0.21% and false hets fell 0.28%; PASS non-reference calls at 1,640 SNV-free holdout loci fell from 53 to 16. With tags, a hom whose two haplotypes show the same slips stays hom. (#106)
- VNTR frameshifts: short-read strand counts follow the template strand (#27), phased long-read hets get the allele-dropout check (#28), and an insertion at a unit junction is one call (#29).

### Changed
- **Default:** new `long_slip` section (real-read slip kernels, `tau` 2.5, `hp_mismatch` 0.1). (#106)

### Added
- Long reads: a run whose reads mostly carry no `HP` haplotags logs a warning and writes `##tralala_haplotags=` (the tagged share) to the VCF header and a note to the JSON `provenance`. Without tags, one-unit hets at loci with few nearby SNVs are missed somewhat more often, most on ONT dinucleotides at low depth; haplotagging the reads first helps. Calls are unchanged. (#106)

### Performance
- Short-read whole-genome runs: peak memory down 11% (HG002 BAM) and 5% (CHM CRAM), output identical. (#56)

## [0.6.14] - 2026-11-30

### Fixed
- Long reads: a heterozygous SNV just outside a repeat no longer shifts one allele by a unit. On HG002 HiFi, PASS length hets at loci with a het SNV 1-3 bp outside the repeat fell from 32 to 3. (#105)
- ONT: slipped reads at short dinucleotide repeats are no longer called a second allele when both haplotypes share the modal length, its consensus and their median length. On HG002 ONT, PASS non-reference calls at 1,640 SNV-free loci fell from 53 to 21. (#95)

## [0.6.13] - 2026-11-29

### Fixed
- Short reads: a heterozygous SNV inside a repeat keeps both allele sequences, so a same-length het is called 0/1 instead of 1/1 or 0/0. In HG002, PASS het calls at loci with one GIAB het SNV rose from 10 to 550, with no new non-reference calls at SNV-free loci. At polyalanine pack loci, same-length alleles that differ in codons are now 0/1, so `STR_ZYG` can change there. (#101)

### Changed
- **Default:** `mc_split.base_qual` is 20; bases below it do not count when same-length alleles are split. (#101)

## [0.6.12] - 2026-11-29

### Fixed
- Short reads: at a catalogue locus whose reference span ends in a partial repeat unit, a sample that matches the reference is called 0/0 instead of the reference rounded to whole units. In HG002, PASS length errors at such loci fell from 10,841 to 119 of 13,466. (#99)

### Changed
- **Default:** `ref_offset_min_unit_bp` is now 2, down from 12, so the reference's partial unit is a possible allele length for every motif. (#99)
- Faster long-read and pack-mode runs with byte-identical VCF and TSV output: short-read packs −61%, HiFi −25% and ONT −19% wall time on 2,000 loci.
- The code is now licensed under MIT only (`LICENSE`). Releases up to 0.6.11 stay under MIT OR Apache-2.0. The locus packs stay under CC BY 4.0 (`LICENSE-DATA`).

### Added
- Prebuilt release archives for Linux x86_64 (`x86-64-v2` default, opt-in `-v3`), Linux aarch64 and macOS arm64, with `SHA256SUMS`, built by a release workflow; CI on pull requests and pushes to `main`.
- User guide, reference pages, developer guide, code of conduct, contributing and security notes, and this changelog.

## [0.6.11] - 2026-11-29

### Fixed

- Long reads: an edge base parsed inside the repeat units is no longer counted twice, so an allele is no longer called 1–3 bp too long, for example at `(GT)14 GG` followed by a partial `G`. (#97)

### Known limits

- At `(TA)12 T` before a poly-T run, ONT can call one allele two bases long, which gives a false het. (#98)
- On ONT at 15–20x, one-unit hets in dinucleotide repeats of 20–40 units are uncertain in both directions. (#66)

## [0.6.10] - 2026-11-29

### Fixed

- Long reads: the allele consensus keeps a partial repeat unit at the locus edge, so a het SNV on that base is no longer called homozygous; the edge bases come from the reads when `long_consensus.edge_min_read_share` (0.5) of the cluster carries them. (#96)
- Long reads: allele lengths at intervals that end in a partial unit now count that unit. (#96)

## [0.6.9] - 2026-11-28

### Fixed

- Long reads: a phased homozygous locus is no longer split into a false one-unit het by slipped reads when both haplotypes share a majority length and consensus sequence (`long_het_shared_mode_share`, 0.5). (#95)

## [0.6.8] - 2026-11-28

### Added

- Long reads: the hemizygous depth rule also runs at loci whose pack declares a paralog, counting only uniquely placed reads (`hemizygous.paralog_min_mapq`, 1). (#91)

### Fixed

- Long reads: HiFi GC dropout no longer gives false one-copy calls; each locus is compared with its GC-expected depth, and `HEMI_RATIO` now means reads over that depth. (#94)

## [0.6.7] - 2026-11-28

### Fixed

- Long reads: dinucleotide repeats are no longer sized one unit short; a tied parse of a 1 bp indel counts half a unit (`long_half_unit_max_motif_len`, `long_half_unit_tie_credit`). (#92)
- Class assignment: a benign FAME expansion with a poly-T tail is called benign; a single-base run counts neither for nor against the default repeat. (#93)

## [0.6.6] - 2026-11-28

### Added

- Long reads: with `--assay wgs`, a homozygous call at an autosomal pack locus with far too low depth is reported as one allele (`GT 1`) and flagged `HEMIZYGOUS_SUSPECT`, with `INFO/HEMI_RATIO` and `HEMI_P`. (#89)
- Short reads: at a paralog locus, a short allele whose reads all map equally well to the paralog is left unresolved (`GT ./1`, `PARALOG_UNRESOLVED`). (#89)

### Fixed

- Motif composition: a lone unit of another motif inside a pure run is no longer split out as a separate motif. (#88)
- FAME3: a pathogenic allele one unit off is no longer `CLASS_UNRESOLVED`. (#90)
- CEL: a novel -1 frameshift in a proximal unit is no longer reported as the catalogued DEL1 on long reads, and is evaluated on short reads. (#87)

## [0.6.5] - 2026-11-28

### Added

- Locus packs `SCA31_BEAN1`, `FAME6_TNRC6A` and `aFTLD-U_GOLGA8A` (risk locus, GOLGA8B paralog declared); bundled reference sinks regenerated for hg38, hg19 and T2T.
- Long reads: GQ on large alleles means "size within `long_gq.size_tolerance_frac` (5 %)", and a band-certain PASS under the GQ floor carries the flag `SizeUncertain`. (#83)
- Short reads: an allele no read can enclose is not an exact-size PASS (`UNENCLOSABLE`, FILTER `LowGQ`). (#84)

### Changed

- Long reads: somatic expansions are sized by a Kaplan-Meier median over spanning and in-repeat reads. (#80)
- Class assignment: when several classes share a motif set, the allele takes the class its motif counts fit best (`class_motif.fit_tolerance`).

### Fixed

- Long reads: 140-unit FAME TTTTA/TTTTT decoys are no longer over-counted, and FAME7 embedded TTTCA blocks are kept. (#81, #75)
- Short reads: an 8–9 bp read-end anchor with one base error counts as an anchor. (#82)
- Short-read VNTR frameshifts: weak calls on unresolved alleles become Inconclusive, CEL DEL1 next to the flank is detected, and reference-carried units are no longer reported as novel. (#79, #85, #86)

## [0.6.4] - 2026-11-27

### Added

- `-r` is repeatable: several BAM/CRAM files of one sample are pooled, and a read seen in more than one file counts once. (#77)

### Fixed

- `--sex auto` on targeted panels falls back to the depth over the harvested chrX/chrY loci instead of defaulting to XX. (#76)
- Long reads: an expansion CI reaches the second-longest read that ends inside the repeat, so censored longer molecules are not excluded. (#78)

## [0.6.3] - 2026-11-27

### Added

- Locus packs `FAME2_STARD7`, `FAME4_YEATS2`, `FAME7_RAPGEF2`, `MODY8_CEL` and `CPUM_TYMS`; bundled reference sinks regenerated.
- ONT/CLR VNTR frameshifts: the homopolymer-slip null is measured in each sample, and the new FILTER `HpNoise` makes an unclear het Inconclusive, not NotDetected (`mut_long_hp_insample_min_obs`, `mut_long_hp_insample_z`). (#71)
- FAME: a class motif seen in the reads but placed on no allele bands the longest allele `uncertain`. (#73)

## [0.6.2] - 2026-11-27

### Fixed

- ONT/CLR homopolymer slips are no longer called as VNTR frameshifts, with a new null for 1 bp indels in runs of 5 bp or more (`mut_long_hp_indel_err` 0.25, `mut_long_hp_min_run` 5). (#71)
- CEL DEL4/DEL5: a 1 bp deletion in a `(C)8` run that crosses a unit boundary matches the catalogued edit on the right unit. (#71)

## [0.6.1] - 2026-11-26

### Fixed

- `--catalog-format trgt`: `STRUC=<ID>` and any other symbolic `<...>` name no longer loop and run out of memory; an unclosed or empty `<...>` is an error. (#70)

## [0.6.0] - 2026-11-24

### Changed

- Peak memory drops (HG002 at `-t 8`: 1.39 to 1.21 GB; CRAM: 3.08 to 2.20 GB), with byte-identical, thread-count-invariant calls.
- A partial read's tail is ignored as a diverged homolog only when it fits that homolog by more than 10 nats.

### Fixed

- Reads from a nearby repeated block no longer count at the locus.
- Long reads: a 2-read short allele is no longer folded into a false homozygous expansion.

## [0.5.0] - 2026-11-24

### Changed

- Per-sample GC survival curve, a pool-consistent pure-pair pad and anchored-read GC, with a flat default above GC 0.875; FXN sizing error drops.

### Fixed

- Fewer false hets at TG/AC repeats next to periodic flank runs.
- Phantom short alleles at lookalike flanks are removed.

## [0.4.0] - 2026-11-24

### Added

- FILTER `NotAssessable` (`STR_FLAGS` `THIN_EVIDENCE` or `CAPTURE_POOL_EMPTY`) replaces `NoReads` for no-calls that have reads, and the JSON gains `no_call_reason`.
- Reference-checked junctions, a per-sample GC tract-survival estimator (WGS), a placement test for periodic reads, half-unit edge rounding and pool placement for multi-mapped reads.

## [0.3.0] - 2026-11-19

### Added

- FILTER `PoolShared` (on by default): loci with the same repeat unit that short reads cannot tell apart fail the filter, with a widened CI.
- Flag `THIN_PM1`: a ±1-unit het whose minor allele rests on at most 3 fragments has its GQ capped.
- Per-allele motif counts (`mc_split`) for alleles of the same length but different composition.
- Opt-in `short_model.gc_dropout.tract_efficiency_enabled` (default `false`) corrects undersizing of GC-rich expansions.

### Changed

- CRAM reading decodes only the needed fields and decodes containers in parallel, about 1.8x faster with byte-identical output.

### Fixed

- Phantom alleles: a read whose flank sits at the wrong edge of a repeat-like flank no longer counts as covering the repeat.
- The shared pure-repeat read pool uses one labelling rule, so polyalanine reads no longer leak into CAG loci such as HTT.
- Better lower bounds and placement, and fixes for compound and mixed-unit loci (DM2, FXS, RAI1).

## [0.1.0] - 2026-11-15

First tagged release: a pure-Rust tandem repeat caller for STRs, interrupted repeats, motif switches, degenerate coding repeats and coding VNTR frameshifts, on short- and long-read data.

### Added

- `call --max-long-reads <N>` (default 500, 0 disables it) gives a deterministic long-read depth cap.

### Changed

- Breaking: catalogue lines without a motif now fail to load.
- Breaking: a BAM aligned to a different build than the FASTA stops with an error.
- Breaking: single-end FASTQ results change, because pure-repeat reads feed the global IRR pool.

### Fixed

- Haploid long-read loci rescue expansions too long to span, stream mode rescues mates split across loci, and methylation phasing is disabled for karyotypes with two or more X copies.
- Counts in BAM/BAI/CSI headers are capped, so hostile files cannot trigger multi-GB allocations.

[Unreleased]: https://github.com/berntpopp/tralala/compare/v0.8.0...HEAD
[0.8.0]: https://github.com/berntpopp/tralala/releases/tag/v0.8.0
[0.7.0]: https://github.com/berntpopp/tralala/releases/tag/v0.7.0
[0.6.18]: https://github.com/berntpopp/tralala/releases/tag/v0.6.18
[0.6.17]: https://github.com/berntpopp/tralala/releases/tag/v0.6.17
[0.6.16]: https://github.com/berntpopp/tralala/releases/tag/v0.6.16
[0.6.15]: https://github.com/berntpopp/tralala/releases/tag/v0.6.15
[0.6.14]: https://github.com/berntpopp/tralala/releases/tag/v0.6.14
[0.6.13]: https://github.com/berntpopp/tralala/releases/tag/v0.6.13
[0.6.12]: https://github.com/berntpopp/tralala/releases/tag/v0.6.12
[0.6.11]: https://github.com/berntpopp/tralala/releases/tag/v0.6.11
[0.6.10]: https://github.com/berntpopp/tralala/releases/tag/v0.6.10
[0.6.9]: https://github.com/berntpopp/tralala/releases/tag/v0.6.9
[0.6.8]: https://github.com/berntpopp/tralala/releases/tag/v0.6.8
[0.6.7]: https://github.com/berntpopp/tralala/releases/tag/v0.6.7
[0.6.6]: https://github.com/berntpopp/tralala/releases/tag/v0.6.6
[0.6.5]: https://github.com/berntpopp/tralala/releases/tag/v0.6.5
[0.6.4]: https://github.com/berntpopp/tralala/releases/tag/v0.6.4
[0.6.3]: https://github.com/berntpopp/tralala/releases/tag/v0.6.3
[0.6.2]: https://github.com/berntpopp/tralala/releases/tag/v0.6.2
[0.6.1]: https://github.com/berntpopp/tralala/releases/tag/v0.6.1
[0.6.0]: https://github.com/berntpopp/tralala/releases/tag/v0.6.0
[0.5.0]: https://github.com/berntpopp/tralala/releases/tag/v0.5.0
[0.4.0]: https://github.com/berntpopp/tralala/releases/tag/v0.4.0
[0.3.0]: https://github.com/berntpopp/tralala/releases/tag/v0.3.0
[0.1.0]: https://github.com/berntpopp/tralala/releases/tag/v0.1.0
