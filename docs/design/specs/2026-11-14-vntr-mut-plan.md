# Generalized Intra-Repeat Mutation Engine & Clinical Polish Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Implement the pack-driven `repeat_mut` intra-repeat mutation engine (catalog + novel frame-rule discovery across short reads, long reads, and amplicons), clinical VCFv4.2 `<VNTRMUT>` / `FILTER` / `SUMCN` output polish, streaming `stdin` BAM (`-r -`), and full cross-validation against `VNtyper`, `MucOneSpan`, a 19-variant sweep, and the 59-BAM benchmark.

**Architecture:** `tralala-core::repeat_mut` isolates all intra-repeat mutation indexing, canonical edit normalization, short-read dimer `k`-mer calling, and long-read error-tolerant span concordance behind `LocusSpec::has_repeat_mut_rules()`, leaving standard STR/VNTR genotyping untouched. `vcf_mut.rs` formats clinical `FILTER` codes and optional `<VNTRMUT>` sibling records (`INFO/VMUT_TRID`, keeping `INFO/TRID` unique to the repeat copy-number row), while `tralala-io::harvest` adds generic `Read` BAM streaming with mate rescue and UCSC/Ensembl/RefSeq contig alias resolution.

**Tech Stack:** Rust `1.99.1` (Edition `2024`), `#![forbid(unsafe_code)]`, `rustc-hash`, `serde` / `serde_json`, `rayon`, `lexopt`, `cargo nextest`, `./scripts/check.sh full`.

**Spec:** `docs/design/specs/2026-11-14-vntr-mut-design.md`

## Global Constraints

- License: `MIT OR Apache-2.0` clean-room; zero external dependencies added to `Cargo.toml`.
- Safety & Lints: `#![forbid(unsafe_code)]`, `cargo clippy --workspace --all-targets --all-features -- -D warnings`, zero `unwrap()`/`expect()`/`panic!()` in `src/`.
- Size & Complexity Gates: `<= 700` lines per `.rs` file (`check.sh` gate), `<= 60` lines per function, `<= 5` parameters per function, cognitive complexity `<= 15`.
- VCF Benchmark Compatibility: Never emit `INFO/TRID` on `<VNTRMUT>` sibling records (use `ID=<TRID>:VNTRMUT` and `INFO/VMUT_TRID=<TRID>`), and preserve `INFO/FS_VAR` + `FORMAT/FS` on the parent TR record.
- External Repositories: Keep all sibling repositories (`tralala-sim`, `adVNTR`, `VNtyper`, `MucOneSpan`) strictly read-only and git-clean.

## Review Focus

1. **Identical mutant sequence collision (`insG` vs `insG_pos58` on `X`)**: Two catalog variants producing the exact same mutated `X` sequence must not split or double-report on `X` reads (`insG` wins on `X` by unit specificity; `insG_pos58` fires uniquely on `B` reads).
2. **In-frame / wrong-frame indels (`+3`, `-3`, `0`, `-1 mod 3`)**: `insCCC_benign`, `del3bp_pos30_benign`, `snpA_testing`, and `1-bp` deletions (`net_len = -1`, `rem_euclid(3) == 2`) under `net_len_mod3: 1` must never be reported as `Detected` (`Catalog` or `Novel`).
3. **Noisy ONT R10 spanning reads (`~2%` random base substitutions) + `28/28` homomorphic heterozygotes**: A true `+1` insertion (`dupC` or novel `1-bp` ins) on one allele of a `28/28` equal-length pair with 1–2 unrelated substitutions elsewhere in the 60-bp unit must still be `Detected` without flank SNVs.
4. **Low-depth / amplicon long-allele dropout negatives**: A 2x short-read sample or a `25/95` PCR amplicon with `80` reads on `25u` and `2` reads on `95u` and zero mutant hits must emit `VMUT_STATUS=INCONCLUSIVE` (`FILTER=LowDepth` or `AlleleDropout`, `GT=./.`), never a false `NOT_DETECTED` (`PASS`).
5. **Downstream `INFO/TRID` parser collision (`bench.py`)**: Emitting `<VNTRMUT>` immediately after `ADTKD_MUC1` must not overwrite `ADTKD_MUC1` in parsers that index VCF rows by `INFO/TRID`.

---

### Task 1: Catalog Rule Hygiene, `decoy_sequences`, and Bundled `ADTKD_MUC1` Pack

**Files:**
- Modify: `crates/tralala-core/src/catalog/pack_raw.rs`
- Modify: `crates/tralala-core/src/catalog/pack.rs`
- Modify: `crates/tralala-core/src/catalog/types.rs`
- Modify: `_typos.toml`
- Create: `packs/ADTKD_MUC1/pack.json`
- Test: `crates/tralala-core/tests/catalog_tests.rs`

**Interfaces:**
- Produces:
  - `LocusSpec::decoy_sequences: Vec<Vec<u8>>`
  - `LocusSpec::has_repeat_mut_rules(&self) -> bool`
  - `LocusSpec::matches_pathogenic_rule(&self, segment_id: &str, unit_index_1based: u32, net_len: i32) -> bool`

- [ ] **Step 1: Write failing tests in `crates/tralala-core/tests/catalog_tests.rs`**
  - Test that `packs/ADTKD_MUC1/pack.json` loads cleanly for `hg19`, `hg38`, and `t2t`, classifying exact 15 `+1 mod 3` variants as `is_frameshift == true` and 4 controls (`del3bp_pos30_benign`, `delCCC_benign`, `insCCCCCC_benign`, `insCCC_benign`, `snpA_testing` -> 5 controls total: 4 in-frame + 1 SNV!) as `is_frameshift == false`.
  - Test that a variant NOT containing `"benign"` in its ID with `net_len = -1` (`rem_euclid(3) == 2`, e.g. `del1bp_neutral`) on a pack with `net_len_mod3: 1` has `is_frameshift == false`, and a variant named `custom_var` with `"class": "benign"` and `net_len = 1` also has `is_frameshift == false`.
  - Test that `decoy_sequences` parses and normalizes ACGT sequences on `LocusSpec` and rejects invalid characters.
- [ ] **Step 2: Run `cargo nextest run -p tralala-core --test catalog_tests` to verify RED**
- [ ] **Step 3: Implement `decoy_sequences`, rule-first `compile_variants`, and copy `packs/ADTKD_MUC1/pack.json`**
- [ ] **Step 4: Run `cargo nextest run -p tralala-core --test catalog_tests` to verify GREEN**

---

### Task 2: Generalized `repeat_mut` Engine (`edit_norm`, `short_index`, `short_call`, `long_call`)

**Files:**
- Create: `crates/tralala-core/src/repeat_mut/mod.rs`
- Create: `crates/tralala-core/src/repeat_mut/edit_norm.rs`
- Create: `crates/tralala-core/src/repeat_mut/short_index.rs`
- Create: `crates/tralala-core/src/repeat_mut/short_call.rs`
- Create: `crates/tralala-core/src/repeat_mut/long_call.rs`
- Modify: `crates/tralala-core/src/lib.rs`
- Modify: `crates/tralala-core/src/catalog/types.rs`
- Modify: `crates/tralala-core/src/automaton/decomposer.rs`
- Modify: `crates/tralala-core/src/genotype/long_phase.rs`
- Modify: `crates/tralala-core/src/genotype/long.rs`
- Modify: `crates/tralala-core/src/genotype/short.rs`
- Modify: `crates/tralala-core/src/genotype/amplicon.rs`
- Test: `crates/tralala-core/tests/repeat_mut_tests.rs`

**Interfaces:**
- Consumes: `LocusSpec`, `RawReadRecord`, `SpanningLongObs`, `PhaseAssignment`, `TechMode`, `AssayMode`, `PcrMode`
- Produces:
  - `RepeatMutStatus`, `VntrMutTier`, `VntrMutFilter`, `VntrMutationCall`, `RepeatMutReport`
  - `ShortRepeatMutIndex::compile(locus: &LocusSpec) -> Option<Self>`
  - `evaluate_short_repeat_mut(...) -> RepeatMutReport`
  - `evaluate_long_repeat_mut(...) -> RepeatMutReport`

- [ ] **Step 1: Write failing tests in `crates/tralala-core/tests/repeat_mut_tests.rs`**
  - Sweep all 14 distinct pathogenic `ADTKD_MUC1` mutant sequences (`dupC`, `insG` on `X`, `insG_pos58` on `B`, `dupA`, `delinsAT`, `delGCCCA`, `del18_31`, `bigDel`, `ins16bp`, `ins25bp`, `insCCCC`, `insA_pos54`, `insC_pos23`, `insG_pos54`) + all 5 benign/SNV controls + `-1 mod 3` (`1-bp` deletion) across synthetic short-read pairs and noisy ONT long reads (`~2%` random substitutions).
  - Test novel uncataloged `+1` insertion (`X:25_26insT`) and `-2` deletion (`X:33_34del`) discovery (`VntrMutTier::Novel`, `VntrMutFilter::NovelReview`) on short reads and noisy ONT spanning reads.
  - Test `28/28` homomorphic heterozygous long-read detection without flank SNVs AND `25/110` asymmetric amplicon detection (`80` reads on `25u` WT, `8` reads on `110u` mutant).
  - Test 4-state negative semantics: `NotEvaluated` on `HD_HTT`, `NotDetected` on `30x` WT `MUC1`, `Inconclusive(LowDepth)` on `1.5x` WT `MUC1`, and `Inconclusive(AlleleDropout)` on `25/95` WT amplicon with `80` vs `2` reads.
  - Test `decoy_sequences` k-mer masking suppressing paralog-derived false-positive reads.
- [ ] **Step 2: Run `cargo nextest run -p tralala-core --test repeat_mut_tests` to verify RED**
- [ ] **Step 3: Implement `repeat_mut` submodules and wire into `short.rs`, `long.rs`, and `amplicon.rs` (removing legacy `call_concordant_spanning_frameshift` from `long_phase.rs`)**
- [ ] **Step 4: Run `cargo nextest run -p tralala-core` to verify GREEN across all core tests**

---

### Task 3: Clinical VCFv4.2 `<VNTRMUT>` Sibling Records, `FILTER` Codes, and `SUMCN`/`BOTH_GE`

**Files:**
- Modify: `crates/tralala-core/src/genotype/types.rs`
- Modify: `crates/tralala-core/src/genotype/short.rs`
- Create: `crates/tralala-core/src/vcf_mut.rs`
- Modify: `crates/tralala-core/src/vcf.rs`
- Test: `crates/tralala-core/tests/vcf_mut_tests.rs`

**Interfaces:**
- Consumes: `RepeatMutReport`, `LocusCall`
- Produces:
  - Updated `LocusCall` fields: `sum_repcn_ci: Option<(u32, u32, u32)>`, `both_alleles_ge: Option<u32>`, `capture_lower_bound: bool`, `repeat_mut: RepeatMutReport`
  - Sibling `<VNTRMUT>` rows in `write_vcf`, plus `repeat_mut` and ridge fields in `write_json_report_with_contigs` and `write_tsv_report`

- [ ] **Step 1: Write failing tests in `crates/tralala-core/tests/vcf_mut_tests.rs`**
  - Verify `<VNTRMUT>` sibling record formatting for `Detected` (`Catalog` & `Novel`), `NotDetected` (`0/0`, `PASS`), `Inconclusive` (`./.`, `LowDepth` / `AlleleDropout`), and omission when `NotEvaluated`.
  - Verify `INFO/TRID` appears **only** on the parent TR row while the `<VNTRMUT>` row uses `ID=<TRID>:VNTRMUT` and `INFO/VMUT_TRID=<TRID>` (`bench.py` dictionary parser test!).
  - Verify `FILTER=SumRidge` + `INFO/SUMCN`, `SUMCI`, `BOTH_GE` on supra-fragment biallelic expansions, `INFO/CAPTURE_LB` on supra-fragment `AssayMode::Capture`, and `NoSpanning` / `LowDepth` / `LowGQ` filters.
- [ ] **Step 2: Run `cargo nextest run -p tralala-core --test vcf_mut_tests` to verify RED**
- [ ] **Step 3: Implement `vcf_mut.rs`, `LocusCall` fields, and `short.rs` ridge metadata**
- [ ] **Step 4: Run `cargo nextest run -p tralala-core` to verify GREEN**

---

### Task 4: Streaming `stdin` BAM (`-r -`), Stream Mate Rescue, and Contig Alias Resolution

**Files:**
- Modify: `crates/tralala-io/src/harvest/bam_convert.rs`
- Modify: `crates/tralala-io/src/harvest/mod.rs`
- Modify: `crates/tralala-io/src/harvest/profile.rs`
- Modify: `crates/tralala-cli/src/cli.rs`
- Modify: `crates/tralala-cli/src/run.rs`
- Modify: `README.md`
- Test: `crates/tralala-cli/tests/cli_call_integration.rs`

**Interfaces:**
- Produces:
  - `harvest_bam_stream<R: Read>(...) -> Result<HarvestedDataset, IoError>`
  - `profile_bam_reader<R: Read>(...) -> Result<BamIrrProfile, IoError>`
  - `-r -` (`stdin`) support in `tralala call` and `tralala profile`
  - Canonical chromosome alias mapping (`chr1` <-> `1` <-> `NC_000001.10` / `NC_000001.11`)

- [ ] **Step 1: Write failing tests in `crates/tralala-cli/tests/cli_call_integration.rs` (and `tralala-io` tests)**
  - Test `harvest_bam_stream` rescuing an unmapped `R2` (`*`) mate paired to a flank-mapped `R1` without double-counting in `GlobalIrrPool`.
  - Test canonical contig alias resolution when a pack specifies `"chr1"` and the FASTA + BAM use `"1"` (Ensembl) or `"NC_000001.11"` (RefSeq GRCh38).
  - Test `tralala call -r -` piping a valid BAM via `stdin` into the compiled binary and matching indexed BAM output.
- [ ] **Step 2: Run `cargo nextest run -p tralala-io -p tralala-cli` to verify RED**
- [ ] **Step 3: Implement stream mate rescue, `-r -` stdin wiring, contig alias fallback, and `README.md` / `--help` CRAM documentation**
- [ ] **Step 4: Run `cargo nextest run --workspace --all-targets` to verify GREEN**

---

### Task 5: Full End-to-End Cross-Validation & Quality Gate Verification

**Files:**
- Modify (artifacts only): `walkthrough_and_benchmarks.md`, `task.md`

- [ ] **Step 1: Run `./scripts/check.sh full` (all 9 gates: `fmt`, `clippy`, `<=700` LOC, `nextest`, `doctest`, `rustdoc`, `shear`, `typos`, `deny`) and `cargo build --release --locked`**
- [ ] **Step 2: Validate against `VNtyper` multi-reference dataset (`8` samples across `hg19`, `hg38`, `GRCh37`, `GRCh38`, `hg19_ensembl`, `hg38_ensembl`, plus `FASTQ` and `CRAM` via `samtools view -u | tralala call -r -`)**
- [ ] **Step 3: Validate against `MucOneSpan` dataset (`sample_*_reads_amplicon_aligned.bam` across `dupC`, `dupA`, `insG`, `dupCCCC`, `del`, `asymmetric_25_140`, `homozygous_60_60`, `gap3..12`, `normal`)**
- [ ] **Step 4: Run the 59-BAM core benchmark (`eval_tralala.py v2_complete`) verifying zero regressions on speed, memory, or repeat-expansion accuracy**
- [ ] **Step 5: Verify all 7 sibling repositories are git-clean and commit cleanly on `main`**
