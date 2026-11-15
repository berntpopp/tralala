# Generalized Intra-Repeat Mutation Engine, Clinical VCF Polish, and Streaming BAM Design

**Date:** 2026-11-14
**Status:** Approved (`ask_question` Q1-Q7 resolved)
**Scope:** `tralala-core` (`catalog`, `repeat_mut`, `genotype`, `vcf`), `tralala-io` (`harvest`), `tralala-cli`, and `packs/ADTKD_MUC1`.

## 1. Goals and Boundaries

`tralala` is primarily a multi-platform tandem-repeat expansion genotyper. For coding VNTR loci where intra-repeat micro-indels cause disease independent of copy-number expansion (archetype: `ADTKD_MUC1`), `tralala` includes an isolated, pack-driven `repeat_mut` module activated **only** when a locus pack defines `variant_rules` or pathogenic intra-unit `variants`. Standard STR/VNTR loci incur zero runtime, memory, or VCF row overhead.

All code remains clean-room `MIT OR Apache-2.0`, `#![forbid(unsafe_code)]`, Rust 2024, zero new external crates, and passes `./scripts/check.sh full` (`<= 700` lines per `.rs` file, `<= 60` lines per function, `<= 5` parameters, cognitive complexity `<= 15`, zero `unwrap`/`expect`/`panic` in `src/`).

## 2. Pack Schema and Rule Hygiene (`catalog`)

1. **Structured Pathogenicity (`pack.rs`)**:
   - Remove the string-matching heuristic `!vid.contains("benign")`.
   - Evaluate `IntraUnitVariant::is_frameshift` strictly from `clinical_class` when present (`Pathogenic` / `LikelyPathogenic`), else from matching pathogenic `VariantRule` entries (`segment` and `net_len_mod3`), falling back to `net_len.rem_euclid(3) != 0` only when a pack defines no `variant_rules` and no variant `class`.
   - Under `ADTKD_MUC1`'s `net_len_mod3: 1` rule, `-1 mod 3` (`rem_euclid(3) == 2`) variants are never misclassified as `ADTKD-MUC1` pathogenic frameshifts unless explicitly annotated `pathogenic`.
2. **Paralog / Decoy K-mer Masking (`decoy_sequences`)**:
   - Optional `decoy_sequences: Vec<String>` on `RawPack` (`LocusSpec::decoy_sequences: Vec<Vec<u8>>`).
   - Any canonical `k`-mer occurring inside `decoy_sequences` is added to the wild-type/paralog exclusion set `filter_set`, preventing pseudogene reads (e.g. `CELP` vs `CEL`) from triggering false mutant counts.
3. **Bundled Reference Pack**:
   - Ship `packs/ADTKD_MUC1/pack.json` (`CC-BY-4.0`) in the repository for out-of-the-box `ADTKD-MUC1` calling across `hg19`, `hg38`, and `t2t`.

## 3. Generalized `repeat_mut` Engine (`crates/tralala-core/src/repeat_mut/`)

### 3.1 Four-State Clinical Status (`RepeatMutStatus`)
- `NotEvaluated`: Locus has no `variant_rules` and no pathogenic `variants` (no `<VNTRMUT>` row emitted).
- `Detected`: At least one catalog or novel frame-rule intra-repeat mutation passed statistical and strand gates.
- `NotDetected`: No mutation passed AND empirical locus coverage satisfies clinical sensitivity floors (`hap_depth * ploidy >= 6.0` on short reads; `spanning_reads >= 4 * ploidy` and no amplicon allelic dropout on long reads).
- `Inconclusive`: No mutation passed, OR a candidate was rejected solely by `StrandBias`, OR coverage / minor-allele amplicon representation fell below clinical floors (`LowDepth`, `AlleleDropout`, `StrandBias`).

### 3.2 Short-Read / Unspanned Read-Bag Engine (`repeat_mut::short_index` & `short_call`)
1. **Markov-Chain Transition Contexts**:
   - Build dimer `k`-mers (`k = (2 * min_unit_len - 2).clamp(24, 31)`, i.e. `k = 31` for 60-bp `MUC1`) exclusively across valid `(prev_u, u, next_u)` transitions from `trans_ln_sparse` (falling back to all-pairs only when sparse transitions are empty) and honoring `allowed_indices` (restricting `1`-indexed boundary edits to start contexts).
2. **Catalog + Bounded Frame-Rule Discovery (`VntrMutTier`)**:
   - **Catalog tier (`VntrMutTier::Catalog`)**: All pathogenic `IntraUnitVariant` entries in `locus.variants`. Tie-breaks shared mutant signatures toward higher unit specificity (`insG` on `X` vs `insG_pos58` on `B, X`).
   - **Novel tier (`VntrMutTier::Novel`)**: Enumerates all `1-bp` insertions and `2-bp` deletions (for `net_len_mod3 == 1`, or symmetric `2-bp` ins / `1-bp` del for `net_len_mod3 == 2`) across repeat units, canonicalizes homopolymer-equivalent positions via 3'-shifted unit-relative naming (`<unit>:<pos>dup<B>`, `<unit>:<pos>_<pos+1>ins<B>`, `<unit>:<start>_<end>del`), skips any mutant sequence matching a catalog variant (pathogenic or benign), and deduplicates candidates sharing identical sorted diagnostic `k`-mer sets.
3. **Run-Length-Matched Slip Calibration & Capture Depth Cross-Check**:
   - Bucket non-mutant control homopolymers by run length `L_run` (`0..=8`) so `7C` homopolymer edits (`dupC`) calibrate against long `C`/`G` runs while non-homopolymer edits (`insG`, `delinsAT`) use low-run error floors.
   - Cross-check boundary-junction single-copy depth `d_bnd` against interior wild-type unit depth `d_wt_interior = max_wt / (ploidy * est_units_per_hap)` so GC-skewed hybrid capture / WES baits neither under- nor over-estimate `d_hat_per_hap`.
   - Novel tier requires `ln_bf - ln(N_novel) >= 6.0`, `k_mut >= 3`, `p_tail < 1e-5`, bidirectional strand support when the library has both strands, and carries `VntrMutFilter::NovelReview`.

### 3.3 Long-Read & Amplicon Spanning Engine (`repeat_mut::long_call`)
1. **Error-Tolerant Intra-Unit Indel Extraction (`edit_norm`)**:
   - On imperfect `UnitSpanRecord` slices (`edits > 0`), first test catalog mutant sequences allowing `<= 1` (`HiFi`) or `<= 2` (`Ont`/`Clr`) unrelated base substitutions outside the indel anchor window; if unmatched and `variant_rules` defines a pathogenic `net_len_mod3` rule, run a banded Needleman-Wunsch single-indel extractor (`|net_len| <= 12`, outside-indel substitutions `<= max_bg_subs`) and canonicalize the edit.
2. **Phasing-Free Concordance + Empirical Sensitivity `s`**:
   - Estimate per-sample clean-unit survival rate `s` directly from canonical interior repeat units in the sample's own spanning reads (`[0.25, 0.99]`).
   - Estimate per-unit-slot background rule-matching indel noise `eps_peer` from off-window interior spans.
   - Score concordant unit-index windows `[c - 1 ..= c + 1]` in both `5'` (`pos5`) and `3'` (`dist3`) coordinates via Binomial log-likelihood ratio: `max(LLR_unphased_diploid, LLR_phased_haplotype)`.
   - Handles both unphaseable `28/28` identical-length heterozygotes and `25/140` severe-dropout asymmetric PCR amplicons, annotating `haplotype` (`1` or `2`) when `PhaseAssignment` is heterozygous.

## 4. Clinical VCFv4.2, JSON, and TSV Contract (`vcf` & `vcf_mut`)

1. **Core Tandem-Repeat Row Enhancements**:
   - `##FILTER` definitions and per-row `FILTER` evaluation: `NoSpanning` (`0` total informative reads), `LowDepth` (`< 4` total informative reads), `SumRidge` (`biallelic_ridge`), `LowGQ` (`gq < 15`), else `PASS`.
   - Supra-fragment biallelic sum-ridge annotations: `INFO/SUMCN=<u32>`, `INFO/SUMCI=<lo>-<hi>`, `INFO/BOTH_GE=<u32>`, plus `INFO/CAPTURE_LB` flag when `AssayMode::Capture` saturates above fragment length.
   - Retain `INFO/FS_VAR` and `FORMAT/FS` (`variant|mut|wt`) as backward-compatible aliases on the TR row.
2. **Sibling `<VNTRMUT>` VCF Record**:
   - Emitted immediately after the parent TR record **only** when `repeat_mut.status != NotEvaluated`.
   - Uses `ID=<TRID>:VNTRMUT` and `INFO/VMUT_TRID=<TRID>` (**never** `INFO/TRID`, preserving 1:1 `TRID` lookup in `bench.py` and `TRGT` downstream tools).
   - `REF`: 1-bp anchor base at `pos_1based`; `ALT`: `<VNTRMUT>` when `Detected`, else `.`.
   - `QUAL`: Phred score when `Detected`, else `.`.
   - `FILTER`: `PASS` or semicolon-joined `NovelReview`, `LowDepth`, `AlleleDropout`, `StrandBias`.
   - `INFO`: `VMUT_TRID`, `END`, `VMUT_STATUS`, and (when `Detected`) `VMUT`, `VMUT_ID`, `VMUT_TIER`, `VMUT_UNIT`, `VMUT_POS`, `VMUT_FRAME`, `VMUT_HAP`, `VMUT_IDX5`, `VMUT_IDX3`.
   - `FORMAT`: `GT:DP:AD:GQ` (`0/1` or `1/1` when `Detected`, `0/0` when `NotDetected`, `./.` when `Inconclusive`; `AD=wt,mut`).

## 5. Streaming BAM (`-r -`) and Contig Alias Resolution (`tralala-io` & `tralala-cli`)

1. **Stdin BAM Streaming (`-r -`)**:
   - Accept `-` in `tralala call -r -` and `tralala profile -r -`, reading uncompressed/BGZF BAM directly from `BufReader<StdinLock>` via generic `harvest_bam_stream` / `profile_bam_reader`.
   - Rescue paired mates across locus/unmapped boundaries in stream mode and exclude locally paired `qname`s from `GlobalIrrPool` to prevent double counting.
   - Document zero-temp-file `CRAM` piping: `samtools view -u -T ref.fa sample.cram | tralala call -r - -f ref.fa -p packs/ -o out.vcf`.
2. **Canonical Reference Contig Alias Resolution**:
   - Transparently map canonical human chromosome aliases (`chr1..22,chrX,chrY,chrM` <-> `1..22,X,Y,MT` <-> `NC_000001..24`) when resolving `LocusSpec::chrom` against `IndexedFasta` and `BamHeader`, enabling `hg19`, `hg38`, `GRCh37`, `GRCh38`, `hg19_ensembl`, and `hg38_ensembl` inputs without modifying locus packs.
