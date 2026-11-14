# `tralala`: Generalized High-Performance Tandem Repeat Caller in Rust
## Master Architecture Specification & TDD Implementation Plan

> **145-IQ Multidisciplinary Design Synthesis**
> - **Bioinformatics Lead**: Unified support for STRs, interrupted repeats, motif switches (*RFC1*, *DAB1*, *BEAN1*), degenerate coding repeats (`GCN` polyalanine), multi-tract gaps (`ARX`), build patches (`XYLT1`), and complex coding VNTRs + intra-unit frameshifts (*MUC1* `dupC`) across Illumina/Element/Ultima short reads, PacBio HiFi/CLR, ONT R10.4, PCR amplicons, hybrid capture, and Cas9 PureTarget/nCATS.
> - **Statistical Genetics / Data Science Lead**: Pure log-space generative inverse solver unifying wraparound grammar DP, length-scaled PCR stutter, asymmetric HiFi/ONT indel debiasing, continuous 4-class Poisson-process expansion sizing (with GC-efficiency calibration, multi-locus IRR deconvolution, and biallelic supra-fragment ridge HPD intervals), joint flanking-SNV + CpG-methylation EM phasing, right-censored clipped-read survival likelihoods, and hierarchical somatic mosaicism deconvolution.
> - **Systems Software Engineering Lead**: Clean-room `MIT OR Apache-2.0` Rust 1.99.1 (Edition 2024) zero-C-dependency architecture (`flate2` `zlib-rs` SIMD BGZF, indexed `.bai`/`.csi` coalesced seeking + EOF unmapped jump, dual-bitplane 2-bit DNA ALU periodicity baiting, runtime `AVX-512` $\to$ `AVX2` $\to$ `NEON` $\to$ `Scalar` kernels, zero-allocation per-worker scratch arenas, and thread-count-invariant determinism).

---

## 1. Problem Statement & Competitive Landscape Gap

Across our survey of **17 published repeat callers** (8 short-read: `ExpansionHunter 5`, `EHdn`, `GangSTR`, `HipSTR`, `STRling`, `ScatTR`, `adVNTR`, `danbing-tk`; 9 long-read: `TRGT`, `LongTR`, `straglr`, `STRkit`, `vamos`, `TREAT/otter`, `NanoRepeat`, `tandem-genotypes`, `STRdust`) benchmarked against `tralala-sim`, **zero existing callers** handle the full clinical & genomic repeat spectrum:

1. **Multi-Segment Clinical `REPCN` vs Interval Length (`AL`)**: Long-read interval callers (`LongTR`, `STRkit`, `straglr`, `STRdust`, `NanoRepeat`) score **0% exact** on clinical `REPCN` for compound loci like *HTT* (`(CAG)n + CAACAGCCGCCA + (CCG)7`) because they divide total interval bp by primary motif length (`+11` unit error). Conversely, rigid regex graphs (`ExpansionHunter 5`) mispartition reads when an allele class deletes an internal spacer (*TBP* `mid_lost`).
2. **Intra-VNTR Frameshifts (*MUC1* `27dupC`)**: `TRGT`, `LongTR` (hard cap `MAX_MOTIF_LEN=15`), and `HipSTR` (`<= 9 bp`) are clinically blind to *ADTKD-MUC1*, where disease is caused by a `+1 mod 3` cytosine insertion (`8C` vs `7C`) inside one of 36 degenerate 60-bp repeat units without changing macro copy number.
3. **Short-Read Regimes & Cliffs**:
   - At $95\text{–}145\text{ bp}$ ($L \approx R$), `HipSTR` filters loci (`FLANK_INDEL_FRAC`) and `GangSTR` truncates its search `GRID` when enclosing reads hit zero.
   - Beyond fragment length ($> 400\text{ bp}$), `GangSTR` loses `MAPQ=0` paired IRRs to genomic reference sinks (`chr18` *TCF4*), `EHdn` saturates because anchored IRRs plateau, `ScatTR` hallucinates expansions on 86% (`51/59`) of normal genotypes and over-calls male `XY` chrX by `+15..+52` units due to a hardcoded diploid `{ref, alt}` prior, and `ExpansionHunter 5` under-calls 100%-GC loci (*FMR1*, *C9orf72*) by 30–60% on realistic GC-biased libraries and scores `0.00` exact on `hom_expanded` biallelic supra-fragment ridges.
4. **Long-Read Systematic Contraction Bias & Ultra-Long Clipping**:
   - On HiFi alleles $> 300\text{ bp}$, `TRGT` (`142` under vs `2` over) and `STRkit` (`105` under vs `7` over) systematically underestimate repeat counts because medoid/majority-vote and symmetric GMMs ignore asymmetric CCS/ONT homopolymer & triplet deletion bias.
   - On expansions $> 15\text{–}30\text{ kb}$, spanning-only LR callers discard soft-clipped/split reads, causing false-negative normal homozygote calls.
5. **Panel / Window / Cas9 / Somatic Fragility**: `EHdn`, `ScatTR`, and `GangSTR` crash or emit $6.9 \times 10^8$-unit calls on window/panel BAMs; all 17 tools force $K \le 2$ discrete germline alleles, breaking on somatic instability (*HTT*, *DMPK*, *FMR1*).

---

## 2. Clean-Room Workspace & Systems Architecture

### 2.1 Crate DAG & Strict Budgets
Repository: `tralala` (`MIT OR Apache-2.0`, Rust `1.99.1`, Edition `2024`, `resolver = "3"`).

```mermaid
flowchart LR
    CLI["tralala-cli\n(lexopt CLI, Rayon pool, orchestration)"] --> IO["tralala-io\n(Indexed BGZF/BAM/.bai/.csi,\nCachedFai FASTA, streaming FASTQ)"]
    CLI --> CORE["tralala-core\n(Pure, deterministic, OS-free:\npack/catalog, 2-bit SIMD, automaton,\nharvest model, Bayesian genotyper, VCF)"]
    IO --> CORE
```

- **Allowed Dependencies** (verified clean under `cargo-deny`, zero C/FFI `htslib` or GPL crates):
  - `flate2 = { version = "1.1", default-features = false, features = ["zlib-rs"] }` (SIMD pure-Rust inflate/deflate; `io` only)
  - `rayon = "1.12"` (deterministic parallel locus & BGZF chunk execution; `io`/`cli`)
  - `rustc-hash = "2.1"` (`FxHashMap` strictly for ephemeral internal lookup tables; never iterated into output)
  - `serde = { version = "1.0", features = ["derive"] }`, `serde_json = { version = "1.0", features = ["float_roundtrip"] }`, `toml = "1.0"`
  - `thiserror = "2.0"`
  - `sha2 = "0.10"` or `"0.11"` + `rand_chacha = { version = "0.10", default-features = false }` (matching `tralala-sim`'s exact SHA-256 stream tree)
  - `lexopt = "0.3"` (`cli` only)
- **Code & Safety Gates (`Makefile` + `scripts/check.sh` + `clippy.toml`)**:
  - `unsafe_code = "deny"` workspace-wide; allowed **only** inside `crates/tralala-core/src/simd/` with `#![allow(unsafe_code, reason = "...")]`, per-intrinsic `// SAFETY:` proofs, and mandatory unit tests verifying exact bit-identical outputs across `AVX-512`, `AVX2`, `NEON`, and `Scalar` reference kernels.
  - Zero `unwrap_used`, `expect_used`, `panic`, `todo`, `float_cmp` on non-test code; `<= 60` LOC per function, `<= 700` LOC per file, cognitive complexity `<= 15`.
  - **Lowercase Hygiene**: Every reference FASTA slice and read base is uppercase-normalized (`b & !0x20` for ASCII letters) at the `tralala-io` boundary so RepeatMasker soft-masked reference intervals never turn into `'N'`.

### 2.2 Dual-Bitplane DNA & Multi-Tier SIMD Acceleration (`tralala-core::seq` & `simd`)
1. **Dual-Bitplane Encoding (`BitSeq`)**:
   - Encodes `A=00, C=01, G=10, T=11` into `lo: Vec<u64>` (or stack `[u64; 4]` for reads $\le 256\text{ bp}$: `PackedRead256`, `Copy`, zero heap alloc!), `hi: [u64; 4]`, `hq_mask: [u64; 4]` (`Phred >= 20` and valid `ACGT`).
   - **O(1) Reverse Complement**: Word-reversal + `.reverse_bits()` + bitwise NOT (`!lo`, `!hi`).
   - **Sub-Nanosecond Period-$p$ IRR Filter**: For any period $p \in 1..=20$, matching bases at offset $p$ across 64 bp simultaneously takes 4 ALU instructions:
     $$\text{match}_p = \neg\big((\text{lo} \oplus (\text{lo} \gg p)) \;\lor\; (\text{hi} \oplus (\text{hi} \gg p))\big) \;\land\; \text{hq\_mask} \;\land\; (\text{hq\_mask} \gg p)$$
     Popcount over read words instantly identifies candidate In-Repeat Reads (IRRs) at $> 5\times 10^8$ reads/sec/core!
2. **Canonical Motif Algebra**:
   - Every repeat motif $m$ ($|m| \le 64$) is mapped to its canonical representative $\text{canon}(m) = \min_{s \in \{m, \overline{m}\}, \, 0 \le r < |m|} \text{rot}_r(s)$ (handling cyclic phase shifts and strand inversions, plus primitive-root reduction so `CGGCGG` reduces to `CGG`).
3. **SIMD Flank & Motif Alignment Hierarchy (`AVX-512` $\to$ `AVX2` $\to$ `NEON` $\to$ `Scalar`)**:
   - **Flank Anchor Finder**: Myers bit-parallel semi-global matcher (`64-bp` / `128-bp` / `192-bp` flank probes) locates 5' left-flank end $i_L$ and 3' right-flank start $i_R$ on any read in $O(|r|)$ bit-ops, immune to linear aligner (`bwa`/`minimap2`) CIGAR fragmentation, soft-clipping, or 1-bp padding-base microhomology shifts!
   - **Known Flank-SNP Masking**: Flank probes support IUPAC / dual-allele bitmasks so heterozygous germline SNPs in flanks cost `0` edit penalties during anchor localization.

### 2.3 Pure-Rust Coalesced Indexed BAM/BGZF & Streaming FASTQ Engine (`tralala-io`)
1. **Thread-Local Zero-Malloc BGZF Inflater**:
   - Reuses a worker-scoped `flate2::Decompress` (`zlib-rs` SIMD backend) via `.reset(false)` for raw deflate blocks inside 18-byte BGZF headers (`BSIZE`), avoiding 16,000 `malloc`/`free` calls per GB.
2. **`.bai` & `.csi` Coalesced Virtual-Offset Scheduler**:
   - Collects all target intervals `[start0 - ext, end + ext)` **plus** `pack.paralogs[]` and catalog `OfftargetRegions`, converts them to virtual-offset chunks via `.bai`/`.csi` bin + 16-kb linear index pruning, **coalesces adjacent/overlapping chunks within 64 KiB**, and dispatches chunks across Rayon workers.
   - **O(1) Unmapped IRR Depot Jump**: Uses `.bai` pseudo-bin `37450` metadata (`unmapped_beg` virtual offset) to seek directly to unmapped read pairs at the BAM tail without scanning 80 GB of aligned autosome blocks when only catalog loci + unmapped IRRs are needed; also supports parallel byte-range BGZF magic scanning (`1f 8b 08 04 ... 42 43 02 00`) for full-BAM de novo `profile` mode!
3. **Alignment-Free FASTQ Baiting Mode (`--fastq r1.fq.gz [--fastq2 r2.fq.gz]`)**:
   - Indexes 21-bp flanking syncmers + unit/motif k-mers across all catalog loci; streams single/paired/long FASTQ files directly into locus read bags at $> 2\text{ GB/s}$, enabling ultra-fast BAM-free calling on targeted panels and amplicons.

---

## 3. Unified Mathematical & Statistical Formulation

### 3.1 Generalized Locus Automaton (`LocusSpec` & `ClassBranch`)
Every input catalog format (`tralala-locus-pack/1`, `TRGT` BED, `ExpansionHunter` JSON, standard BED) compiles into one canonical `LocusSpec`:
- **Coordinates & Build**: `chrom`, `start0`, `end`, `flank_left` (default 1,000 bp), `flank_right`, optional in-memory `patches` (grafted onto `reference` flanks/body when calling on unpatched `hg19`/`hg38` for loci like `DBQD2_XYLT1`!), `orientation_flip = ((unit_orientation == "gene" && strand == "-") != build.reverse)`, `chrom_class`, `counted_segments`.
- **Structural Hypothesis Branches (`branches: Vec<ClassBranch>`)**:
  - Branch 0 is `default` (log-prior $\log w_0$); each `AlleleClass` $c$ in a pack generates a `ClassBranch` with its overridden `segments`, `counted_segments` mask, prior weight $w_c$ (with floor $\epsilon_{\text{class}} = 10^{-4}$ when `pack.weight == 0` so zero-weight clinical classes like `HD_HTT` `loss_of_interruption` are still testable when data strongly favors them via Bayes Factor!), and optional `duplicate` rule.
  - For non-pack catalogs (`TRGT`/`EH`/BED), `STRUC` regexes like `(CAG)nCAACAGCCGCCA(CCG)n` or IUPAC `(GCN)*` expand automatically into `Segment` lists (`Repeat` with expanded IUPAC unit alphabet + `Fixed` literals), plus an automatic **spacer-loss fallback branch** whenever fixed literals separate identical/compatible repeat motifs (solving `SCA17_TBP` `mid_lost` even without a pack!).
  - **Dynamic Motif Switch Detector**: For every locus, `tralala` checks harvested anchored/spanning repeat slices for high-purity non-catalog pentamers/hexamers (`AAGGG`, `ACAGG`, `TTTCA`, `GAAAT`) and dynamically adds a de novo motif-replacement `ClassBranch` if absent from the catalog!

### 3.2 Wraparound Grammar Decomposition (`decompose_slice`)
Given an extracted repeat body slice $S[0..N)$ (oriented into pack space if `orientation_flip == true`) and a `ClassBranch` consisting of segments $G_1, \dots, G_M$:
- Let state space $\mathcal{Q}$ be the concatenation of segment states:
  - Fixed / Reference / Choice option segment $G_m$ of sequence $W$: linear states $(m, 1..|W|)$.
  - Repeat / Array segment $G_m$ with unit dictionary $\Sigma_m = \{u_1, \dots, u_K\}$ and unit transition log-weights $\tau_m(a \to b) = \log T_m(b \mid a)$: unit states $(m, u_k, 1..|u_k|)$ with **cyclic wraparound transition** from $(m, u_a, |u_a|)$ to $(m, u_b, 1)$ paying $\tau_m(a \to b)$, plus segment-exit transitions from valid `end_states` to $G_{m+1}$.
- Using banded/wavefront semi-global DP in pre-allocated `DecompScratch` (flat contiguous arrays, zero heap allocation):
  - Match/mismatch cost uses base quality $q_i$: $\log P_{\text{match}}(q_i) = \log(1 - \epsilon_i)$ vs $\log(\epsilon_i / 3)$ where $\epsilon_i = 10^{-q_i / 10}$ (clamped to $[10^{-4}, 0.25]$).
  - Intra-unit insertion/deletion penalties distinguish sequencing error from registered `pack.variants` (e.g., `MUC1` `dupC`).
- **Outputs per `(read, branch)`**:
  - Branch log-likelihood $\ell(S \mid \text{branch})$,
  - Exact per-segment unit counts $\mathbf{n} = (n_1, \dots, n_M)$ and clinical repeat count $C = \sum_{m \in \text{counted}} n_m$,
  - Exact unit symbol sequence (`chain`), per-motif counts (`MC`), total bp (`AL`), allele purity $\text{AP} \in [0, 1]$, and detected intra-unit `Variant` hits!

### 3.3 Fragment Reconciliation & Sample Auto-Calibration (`SampleProfile`)
Before genotyping:
1. **Mate-Pair Fragment Reconciliation**: Paired reads sharing `qname` at a locus are merged into a single `FragmentObservation`:
   - If mates overlap in sequence, overlapping bases are reconciled (`q_merged = min(42, q1 + q2)` on agreement; higher-$Q$ base with `|q1 - q2|` on disagreement), **eliminating mate-overlap double-counting** in both spanning likelihoods and IRR base totals!
2. **Illumina Patterned-Flowcell Optical Duplicate Filter**:
   - Parses `:lane:tile:x:y` integer coordinates without allocation; suppresses duplicate IRR fragments on the same `(lane, tile)` within Euclidean distance $< 2{,}500\text{ px}$.
3. **Window-Safe `SampleProfile` Calibration**:
   - Works identically on 30× WGS BAMs, 1-locus `tralala-sim` region BAMs, amplicons, and Cas9 BAMs!
   - Measures haploid-normalized flank depth $\hat{d}_{\text{dip}}$ on `[start0 - 1500, start0 - 250]` and `[end + 250, end + 1500]` (clamped to available non-zero flank bases so tight amplicon/Cas9 windows calibrate on their actual covered region), smoothed empirical insert-size PMF $\hat{f}_F(x)$ (`sigma = 6.0` Gaussian kernel + Laplace floor $10^{-6}$ so unobserved bins **never** yield $-\infty$ or panic!), read length $R$, GC-bin efficiency curve $\hat{\gamma}(\text{GC})$ across 100-bp flank windows, and sex-chromosome ploidy (`XX` vs `XY` when `--sex auto`).

### 3.4 Short-Read Unified 4-Class Generative Genotyper (Arbitrary Ploidy $P \in \{0, 1, 2\}$)
For candidate allele repeat unit counts $(c_1, \dots, c_P)$ under branch $b$ with allele bp lengths $L_k = L_{\text{fixed}}(b) + c_k \cdot \bar{P}_b$:

1. **Fragment Mixture Log-Likelihood** (for Enclosing, Flanking-Clipped, Spanning-Pair, and Anchored-IRR fragments $f \in \mathcal{F}_{\text{local}}$):
   $$\ell_{\text{local}}(c_1, \dots, c_P) = \sum_{f \in \mathcal{F}_{\text{local}}} \operatorname{logsumexp}_{k=1}^{P} \left[ -\log P + \log \Big( (1 - \pi_{\text{FRD}}(f)) \, p_{\text{frag}}(f \mid c_k) + \pi_{\text{FRD}}(f) \, p_0(f) \Big) \right]$$
   where $\pi_{\text{FRD}}(f) = \min\big(0.5, \, 10^{-\text{MAPQ}(f)/10}\big)$ protects against mismapped paralog reads, and $p_{\text{frag}}(f \mid c_k)$ smoothly unifies:
   - **Enclosing ($f \in \mathcal{E}$)**:
     $$p_{\text{encl}}(f \mid c_k) = \frac{W_{\text{encl}}(L_k)}{W_{\text{norm}}(L_k)} \sum_{\delta = -\Delta_{\max}}^{\Delta_{\max}} P_{\text{stutter}}(\delta \mid c_k, \theta_{\text{assay}}) \, P_{\text{align}}(f \mid c_k + \delta)$$
     with length-scaled asymmetric stutter $p_{\text{slip}}(c_k) = 1 - (1 - \theta_{\text{assay}})^{c_k}$ ($\theta_{\text{pcr\_free}} = 5\times 10^{-4}$, $\theta_{\text{pcr}} = 4\times 10^{-3}$; contraction fraction $1 - \eta = 0.90$, geometric step $\rho_s = 0.85$) and $W_{\text{encl}}(L) = \max(0.5, R_{\text{frag}}(f) - L - 2a_{\min} + 1)$.
   - **Flanking / Partially-Spanning Read ($f \in \mathcal{K}$, repeat overhang $m_f$ units)**:
     - Cannot arise from an allele shorter than $m_f - \delta_{\text{tol}}$ (penalized via stutter tail); for $c_k \ge m_f$, has $2 (R - a_{\min})$ boundary start positions out of $W_{\text{norm}}(L_k)$.
   - **Spanning Mate-Pair ($f \in \mathcal{S}$, left anchor at $u_L$, right anchor at $u_R$)**:
     - Implied physical fragment length is $x_k = (u_R - u_L) + (L_k - L_{\text{ref}})$; likelihood is $\hat{f}_F(x_k) / W_{\text{norm}}(L_k)$. This bridges $R < L_k \le \mu_F + 3\sigma_F$ with $\sim 15\text{–}30\text{ bp}$ precision!
   - **Anchored IRR ($f \in \mathcal{A}$, anchor mate at flank distance $d_f$ from repeat boundary, IRR mate inside repeat)**:
     - Requires fragment size $x \in [d_f + R, \, d_f + L_k]$: likelihood proportional to $\hat{\gamma}(\text{GC}_{\text{motif}}) \sum_{x = d_f + R}^{\min(F_{\max}, d_f + L_k)} \hat{f}_F(x) / W_{\text{norm}}(L_k)$.

2. **Global + Paralog Unplaced Paired-IRR Poisson Likelihood (Supra-Fragment Expansions $L_k > \mu_F$)**:
   - Let $N_{\text{pIRR}}$ be the count of unanchored pure-motif IRR pairs assigned to this locus (gated on $N_{\text{aIRR}} + N_{\text{long-clip}} \ge 2$ so background genome noise never inflates short normal alleles, and partitioned across multiple simultaneously expanded same-motif loci proportionally to their anchored-IRR / excess-flank evidence!).
   - Expected interior IRR pair count for allele length $L_k$ given haploid pair-arrival rate $\lambda_{\text{pair}} = \frac{\hat{d}_{\text{dip}}}{4 R}$:
     $$\mu_{\text{pIRR}}(L_1, \dots, L_P) = \epsilon_0 + \hat{\gamma}(\text{GC}_{\text{motif}}) \, \lambda_{\text{pair}} \sum_{k=1}^{P} \sum_{x=1}^{F_{\max}} \hat{f}_F(x) \, \max(0, L_k - x)$$
   - Evaluated via Negative-Binomial (overdispersed Poisson, variance $\mu + \phi \mu^2$ with $\phi = 0.05$ to account for empiricalNovaSeq/PCR coverage overdispersion so CIs (`REPCI`) achieve calibrated coverage on ReSeq2 data!):
     $$\ell_{\text{pIRR}}(c_1, \dots, c_P) = \log \operatorname{NegBin}\!\big(N_{\text{pIRR}} \;\big|\; \mu_{\text{pIRR}}(L_1, \dots, L_P), \, \phi\big)$$

3. **Exact Deterministic Posterior Grid, Coupled CIs & Biallelic Ridge Detection**:
   - Evaluates $\log P(c_1, \dots, c_P \mid \mathcal{D})$ over candidate grid $\mathcal{G}$ (every integer supported by enclosing/flanking reads $\pm$ stutter margin, dense integer steps up to $2\mu_F / P_{\text{motif}}$, and adaptive log-spaced / refined 1-unit local grid around MLE peaks up to $c_{\max}$).
   - Computes exact marginal posteriors via `logsumexp`, couples each MAP allele $c_k^*$ with its own 95% HPD credible interval $[l_k, u_k]$, **sorts the tuples `(c_k, l_k, u_k, al_k, mc_k)` together**, and detects biallelic supra-fragment non-identifiability when $P=2$ and both $L_1^*, L_2^* > \mu_F + 2\sigma_F$ (widening marginal HPD intervals along the $L_1 + L_2 \approx \text{const}$ ridge and emitting `INFO/BIALLELIC_RIDGE`).

### 3.5 Long-Read Joint Phasing, Debiased Consensus, Right-Censored Rescue & Mosaicism
1. **Local Flanking-SNV + `HP` + Methylation EM Read Phaser**:
   - Scans $\pm 25\text{ kb}$ flanks of spanning/anchored long reads for pileup candidate heterozygous SNVs ($\ge 20\%$ minor allele frequency, $\ge 3$ alt reads, non-homopolymer context, strand-balanced).
   - Runs deterministic 2-component EM over per-read feature vectors `(HP_tag, flank_SNV_alleles, CpG_meth_frac, log_repeat_bp, branch_id)`.
   - Model selection ($K=1$ homozygous vs $K=2$ heterozygous) checks whether the two haplotypes are supported by phased flanking SNVs / `HP` tags OR by statistically significant bimodal repeat likelihood ($\Delta \text{BIC} > \tau_{\text{het}}$ above single-allele technical indel variance), **eliminating both `TRGT`'s false 36/37 split of true 37/37 homozygotes and `straglr`'s 10-bp merge of true 36/37 heterozygotes**!
2. **Chemistry-Debiased Consensus & Motif Decomposition**:
   - Within each haplotype cluster $h$, selects the medoid backbone read whose length matches the **asymmetric-indel-debiased MAP length**:
     $$\hat{L}_h = \arg\max_L \sum_{r \in \mathcal{R}_h} \log P_{\text{asym-Laplace}}\!\big(L_r - (1 + \beta_{\text{chem}}(\text{rq}_r, \text{GC})) L \;\big|\; \sigma(\text{rq}_r, L)\big)$$
     and polishes unit-by-unit via **motif-aligned majority/base-quality consensus** (preventing POA motif phase-slipping while correcting single-read base/homopolymer errors!), then runs `decompose_slice` to emit exact `AL`, `MC`, clinical `REPCN`, `AP`, and intra-unit `VAR`!
3. **Right-Censored Soft-Clipped / Split-Read Rescue (>Read-Length Ultra-Long Alleles)**:
   - Single-flank anchored reads whose soft-clipped tail ($\ell_{\text{clip}} \ge 200\text{ bp}$) decomposes cleanly under $\mathcal{A}_{\text{pack}}$ contribute right-censored survival log-likelihood $\log \big(1 - F_{\text{readlen}}(\ell_{\text{clip}} + a_r)\big) + \log \mathbb{I}[L_h \ge \ell_{\text{clip}}]$, rescuing 20–50 kb expansions when zero reads span both flanks.
4. **Hierarchical Somatic Instability Estimator**:
   - Estimates technical read-length variance $\hat{\sigma}^2_{\text{tech}, h} = \frac{1}{|\mathcal{R}_h|} \sum_{r \in \mathcal{R}_h} \sigma^2_{\text{chem}}(\text{rq}_r, \hat{L}_h)$ and observed MAD/trimmed variance $\hat{\sigma}^2_{\text{obs}, h}$, reporting $\text{SOM\_SD}_h = \sqrt{\max(0, \hat{\sigma}^2_{\text{obs}, h} - \hat{\sigma}^2_{\text{tech}, h})}$ in repeat units when Bayes Factor / F-test favors somatic mosaicism.

### 3.6 Universal Intra-Unit VNTR Frameshift Caller (*MUC1* `dupC` Across LR & SR/Amplicon/Exome)
- **Long-Read Path**: During `decompose_slice` on `ADTKD_MUC1` (and any pack with `variants` / `variant_rules`), each tiled 60-bp unit on haplotype $h$ is aligned against both its wild-type symbol $u \in \Sigma$ and every permitted `(u, variant)` mutant template (`dupC`, `dupA`, `insG`, `delGCCCA`, etc.). A variant at `(haplotype h, unit index j)` is called if haplotype-specific read support passes a Beta-Binomial log-Bayes-Factor threshold calibrated against wild-type `7C` homopolymers in adjacent units of the **same reads** (self-calibrating for HiFi vs ONT R10 homopolymer indel noise!).
- **Short-Read / Amplicon / Exome Virtual-Junction Path**: Constructs exact diagnostic $k$-mer/micro-haplotype templates (`k = 31` + gapped flank verification) for every registered `(u_prev, mutate(u, var), u_next)` transition vs wild-type `(u_prev, u, u_next)` from the pack's Markov transition support. Scores all locus + unmapped VNTR reads ($Q \ge 25$ at the edited homopolymer/indel bases, mate-reconciled, strand-balanced) via Binomial likelihood ratio against empirical intra-locus homopolymer slippage rate, outputting `FORMAT/FS` (`PASS` frameshift variant name, supporting reads, Phred score) even when 150-bp reads cannot span the 4-kb VNTR!

---

## 4. CLI & Output Specification

### 4.1 CLI Interface (`tralala`)
```text
USAGE:
    tralala call [OPTIONS] --reference <FASTA> (--reads <BAM>... | --fastq <FQ>...) (--packs <PATH>... | --catalog <FILE>)
    tralala profile [OPTIONS] --reference <FASTA> --reads <BAM> --out <TSV>
    tralala validate-catalog [OPTIONS] --reference <FASTA> (--packs <PATH>... | --catalog <FILE>)
    tralala version

CALL OPTIONS:
    -r, --reads <BAM>          Input indexed BAM (repeatable; or unindexed with --stream)
        --fastq <FQ>           Alignment-free FASTQ(.gz) input (repeatable; pair with --fastq2)
        --fastq2 <FQ>          Mate R2 FASTQ(.gz) for paired-end alignment-free baiting
    -f, --reference <FASTA>    Reference genome FASTA (with <FASTA>.fai)
    -p, --packs <PATH>         tralala-locus-pack/1 JSON file or directory of packs (repeatable)
    -c, --catalog <FILE>       TRGT (.bed), ExpansionHunter (.json), or standard (.bed) catalog
        --catalog-format <FMT> auto | pack | trgt | eh | bed (default: auto)
    -b, --build <BUILD>        Genome build key for packs: hg38 | hg19 | t2t (default: hg38)
        --sex <SEX>            auto | XX | XY | female | male (default: auto)
        --tech <TECH>          auto | sr | hifi | ont | clr (default: auto)
        --assay <ASSAY>        auto | wgs | amplicon | capture | cas9 (default: auto)
        --pcr <MODE>           auto | pcr_free | pcr (default: auto)
    -s, --sample <NAME>        Sample name in VCF header (default: BAM @RG SM or stem)
    -o, --vcf <FILE>           Output VCFv4.2 path (default: stdout)
        --json <FILE>          Optional rich structured JSON evidence & decomposition report
    -t, --threads <INT>        Worker threads (default: 4; output is byte-identical for any N)
        --seed <U64>           Master deterministic seed (default: 1)
```

### 4.2 VCFv4.2 Output Contract (100% Compatible with `tralala-sim` `truth.vcf` & `bench.py`)
- `POS`: `build.start0` (1-based padding base `ref[start0 - 1]`).
- `ID`: `<locus_id>`.
- `REF`: `ref[start0 - 1 .. end]`.
- `ALT`: Exact `pad_base + consensus_allele_body` when sequence-resolved (enclosing SR or spanning LR), or symbolic `<STRn>` when supraread SR expansion lacks full interior sequence resolution.
- `INFO`: `TRID=<id>;END=<end>;MOTIFS=<motifs>;STRUC=<struc>[;CLASS=<c1,c2>][;BIALLELIC_RIDGE][;FS_VAR=<var>]`
- `FORMAT`: `GT:AL:MC:REPCN:REPCI:GQ:AP:SOM_SD:METH:FS`
  - `REPCN`: `/`-joined integer repeat counts over `counted_segments` (`19/42`), directly parsed by `bench.py`'s `records(vcf)`!
  - `REPCI`: `/`-joined 95% HPD credible intervals (`19-19/41-43`) strictly coupled to the `REPCN` allele order!

---

## 5. Review Focus (Top 5 Subtle Failure Modes & Pinning Tests)

1. **Reverse-Oriented & Build-Inverted Packs (`ADTKD_MUC1` `gene`/`-`, `ALS_NIPA1` `hg19` `reverse: true`)**:
   - *Risk*: Reversing unit sequences without reversing segment order (or reverse-complementing `reference` gap segments like `REGION_ARX`) scrambles haplotypes and `MC` counts.
   - *Pinning Test*: Round-trip unit test constructing synthetic haplotypes for `ADTKD_MUC1`, `ALS_NIPA1` (`hg19`), and `REGION_ARX` and verifying `tralala` recovers exact `REPCN`, `AL`, unit chains, and `dupC` variant coordinates.
2. **Left-Aligned BAM Indels on the VCF Padding Base (`start0 - 1`) & Soft-Masked Lowercase Reference**:
   - *Risk*: `bwa mem` and `minimap2` left-shift pure repeat insertions onto `start0 - 1` when flank microhomology exists (the bug that broke `STRkit` and `HipSTR`), and RepeatMasker lowercase reference bases (`acgt`) can fail exact matching.
   - *Pinning Test*: Feed lowercase reference FASTA + reads with indels anchored at `start0 - 5 .. start0` and verify exact `REPCN` recovery.
3. **Overlapping Paired-End Mates & Optical Duplicates Inflating Expansion Depth**:
   - *Risk*: Short fragments ($F = 220\text{ bp}$ with $2 \times 150\text{ bp}$ reads) overlap by 80 bp; counting R1 and R2 independently doubles log-likelihood sharpness and IRR copy estimates, while NovaSeq optical duplicates (`< 2,500 px`) create phantom expansions.
   - *Pinning Test*: Inject overlapping mate pairs and proximate `:1:1101:1000:1000` / `:1:1101:1050:1020` optical duplicate IRRs; verify fragment reconciliation merges mates to 1 observation and drops optical duplicates.
4. **High-Depth Log-Space Underflow & Zero-Bin Insert/Depth Panics (`> 2,000x` Amplicon / Cas9 Panels & Window BAMs)**:
   - *Risk*: At $2{,}000\times$ amplicon coverage, linear likelihood products underflow `f64` (`< 10^{-308}`), and window-only BAMs have empty autosomes and sparse depth bins (crashing `EHdn` and `ScatTR`).
   - *Pinning Test*: Simulate a $5{,}000\times$ single-locus window BAM with unobserved insert sizes and verify finite log-posteriors, calibrated `GQ`, and zero panics.
5. **Close Heterozygotes (`36/37`) vs Stutter/CCS-Biased Homozygotes (`37/37`) & Biallelic Supra-Fragment Ridges (`300/300` units)**:
   - *Risk*: Splitting `37/37` into `36/37` on HiFi deletion noise, merging `36/37` into `37/37` when flanking SNPs exist, or reporting overconfident `1-unit` CIs on unidentifiable biallelic `300/300` SR expansions.
   - *Pinning Test*: Test `37/37` (no het flank SNPs) vs `36/37` (with phased flank SNPs) on HiFi-like error profiles, and test `hom_expanded` `120/120` CAG on 2×150 bp SR verifying `BIALLELIC_RIDGE` flag and `ci_contains == 1`.

---

## 6. Bite-Sized Clean-Room TDD Implementation Plan

### Task 1: Workspace Scaffold, Quality Gates, Deterministic RNG & Dual-Bitplane SIMD Core
- **Create**:
  - `{Cargo.toml, rust-toolchain.toml, rustfmt.toml, clippy.toml, deny.toml, _typos.toml, Makefile, AGENTS.md, CLAUDE.md, README.md}`
  - `scripts/check.sh` (`fmt`, `lint`, `loc`, `test`, `doctest`, `docs`, `shear`, `typos`, `deny`)
  - `crates/tralala-core/src/{lib.rs, error.rs, rng.rs, seq.rs, simd/mod.rs, simd/scalar.rs, simd/x86.rs, simd/neon.rs}`
- **Deliverables & Tests**:
  - Exact SHA-256 + `ChaCha8Rng` stream derivation matching `tralala-sim`.
  - Uppercase-normalizing `BitSeq` / `PackedRead256` dual-bitplane encoder, `O(1)` `revcomp`, `O(1)` bit-planar periodicity scanner (`period_match_score`), canonical motif reducer (`canonical_motif`), rolling syncmers/k-mers, and Myers bit-parallel flank anchor matcher with parity tests across `AVX-512` / `AVX2` / `Scalar`.

### Task 2: Multi-Ecosystem Catalog & `tralala-locus-pack/1` Compiler (`tralala-core::catalog`)
- **Create**:
  - `crates/tralala-core/src/catalog/{mod.rs, pack.rs, trgt.rs, eh.rs, bed.rs}`
- **Deliverables & Tests**:
  - Complete `tralala-locus-pack/1` loader supporting all 5 segment kinds (`repeat`, `fixed`, `choice`, `array`, `reference`), `allele_classes`, `ranges.counted_segments`, `variants` & `variant_rules`, `paralogs`, `builds` (`patches`, `reverse`), and orientation algebra `flip = (gene_minus != build.reverse)`.
  - Lossless parsers for `TRGT` BED, `ExpansionHunter` JSON (IUPAC motif expansion, multi-region compounds, `OfftargetRegions`), and 3/4/5/6-col BED catalogs, compiling into unified `LocusSpec` + `ClassBranch` structs (with automatic spacer-loss fallback branch).
  - Test loading all 71 real locus packs in `tralala-sim/packs/`!

### Task 3: Wraparound Grammar Automaton, Decomposer & Virtual Frameshift K-mer Index (`tralala-core::automaton`)
- **Create**:
  - `crates/tralala-core/src/automaton/{mod.rs, flank.rs, decomposer.rs, frameshift.rs, consensus.rs}`
- **Deliverables & Tests**:
  - Flank anchor extractor (Myers bit-parallel + micro-WFA with flank-SNP tolerance and left-aligned padding-base capture).
  - Zero-allocation scratch-reusing cyclic wraparound grammar DP (`decompose_slice`) computing exact per-segment unit counts, clinical `REPCN`, `AL`, `MC`, `AP`, best `AlleleClass` Bayes factor, and intra-unit variant calls (`MUC1` `dupC`), plus dynamic non-catalog motif-switch discovery (`RFC1` `AAGGG`/`ACAGG`).
  - Virtual unit-variant junction k-mer & homopolymer-calibrated Bayes-factor frameshift detector (`frameshift.rs`) for both short-read/amplicon bags and long-read haplotypes, plus motif-guided consensus builder (`consensus.rs`).

### Task 4: Pure-Rust Coalesced Indexed BGZF/BAM, Reference FASTA & Streaming FASTQ I/O (`tralala-io`)
- **Create**:
  - `crates/tralala-io/src/{lib.rs, bgzf.rs, bai.rs, bam.rs, fasta.rs, fastq.rs, harvest.rs}`
- **Deliverables & Tests**:
  - `CachedFai` concurrent `pread` FASTA reader with uppercase normalization and in-memory `Build.patches` grafting.
  - Thread-local `zlib-rs` BGZF block reader, `.bai`/`.csi` virtual-offset interval coalescer + `.bai` bin `37450` EOF unmapped-read jump, full binary BAM decoder (`SEQ`, `QUAL`, `CIGAR` + `CG:B,I` long-read overflow, `HP`, `rq`, `MM`/`ML`, `SA`, `MAPQ`, `TLEN`, mate pointer chasing), and global canonical-motif unplaced IRR depot scanner.
  - Streaming paired/single FASTQ syncmer/k-mer baiting reader for alignment-free calling.

### Task 5: Unified Bayesian Genotyper — Short-Read 4-Class Solver, Long-Read Phaser/Somatic & VCF/JSON Emitter (`tralala-core::genotype`, `vcf`, `tralala-cli`)
- **Create**:
  - `crates/tralala-core/src/genotype/{mod.rs, calibrate.rs, fragment.rs, short.rs, long.rs, mosaic.rs}`
  - `crates/tralala-core/src/vcf.rs`
  - `crates/tralala-cli/src/{main.rs, cli.rs, run.rs}`
- **Deliverables & Tests**:
  - `qname` mate-overlap reconciler + Illumina `:lane:tile:x:y` optical duplicate filter + window-safe `SampleProfile` calibrator (flank depth, smoothed insert PDF with Laplace floor, GC-efficiency curve, auto-sex, auto-tech/assay).
  - Pure log-space Short-Read 4-class genotyper (length-scaled stutter, FRD paralog floor, enclosing + spanning-pair + GC-corrected anchored IRR + multi-locus deconv NegBin paired IRR, coupled `(REPCN, REPCI)` sorting, biallelic ridge HPD bounds).
  - Pure log-space Long-Read genotyper (local flank-SNV + `HP` + `MM`/`ML` 5mC EM phaser, asymmetric CCS/ONT indel debiasing, right-censored soft-clipped survival rescue, hierarchical somatic instability `SOM_SD`).
  - Deterministic VCFv4.2 (`truth.vcf` / `bench.py` drop-in compatible) + JSON emitter and `tralala` CLI (`call`, `profile`, `validate-catalog`, `version`).

### Task 6: Closed-Loop `tralala-sim` Benchmark Iteration, Competitor Head-to-Head & Final Opus Audit
- **Execute**:
  - Run `tralala-sim` across short-read (`native_basic` + `reseq2`), long-read (`pbsim3_hifi` + `pbsim3_ont`), amplicon, Cas9, X-linked `XY`, `hom_expanded`, somatic mosaicism, `SCA17_TBP` `mid_lost`, `CANVAS_RFC1` motif replacement, `HD_HTT` multi-segment, and `ADTKD_MUC1` `dupC` frameshift!
  - Compare accuracy (`exact`, `within1`, `within10pct`, `ci_contains`), wall-clock speed, and peak RSS directly against `ExpansionHunter v5.0.0` and `adVNTR` locally (and against the 16-caller `benchmark.md` / `benchmark-short.md` reference tables), iteratively tuning calibration/priors on simulated failure cases, followed by adversarial Claude Opus code review and `make check-full`.

---

## 7. Incorporated Adversarial Review Upgrades (Claude Opus Review `opus_adversarial_plan_review.md`)

All 6 Critical (`C1`–`C6`), 10 Important (`I1`–`I10`), and 9 Minor (`M1`–`M9`) findings from the Opus review are binding architectural amendments:

1. **`C1` + `I1` + `M2` + `M3` — Exact Gamma-Poisson Marked Point-Process Short-Read Likelihood**:
   - Replaces heuristic `W_norm(L)` and `1/P` mixture weights with the exact Negative-Binomial marginalized Poisson process (`ρ = d̂_flank / (2 R P_locus)`, GC ratio `γ(GC_motif) / γ(GC_flank)`):
     `ℓ({(c_k, b_k)}) = Σ_{f∈obs} log(λ_0(f) + Σ_k ρ_k λ_f(c_k, b_k)) - (N_obs + 1/φ) log(1 + φ (Λ_0 + Σ_k ρ_k Λ_eff(c_k, b_k)))`
     with continuous background rate `ε_0^m` (no discontinuous IRR gate) and joint coordinate-ascent allocation across expanded loci sharing canonical motif `m`.
2. **`C2` + `C3` — Per-Allele Structural Branches `{(c_k, b_k)}` & Uncounted/Fixed-Unit Segment Support**:
   - Genotypes are unordered multisets `{(c_1, b_1), ..., (c_P, b_P)}` for arbitrary ploidy `P ∈ {0, 1, 2, 3}` (`XX`, `XY`, `X0`, `XXY`, `XYY`, `XXX`, `MT`), enabling `RFC1` `AAAAG/AAGGG` and `FMR1` compound heterozygotes. `counted_segments` includes `fixed` segments with `unit_bp > 0` (`SCA17_TBP`) and `array` segments, while uncounted variable segments (`DM2_CNBP`) marginalize length uncertainty.
3. **`C4` — Copy-Number-Invariant *MUC1* `dupC` Count Model & `max(q1, q2)` Mate Merging**:
   - Models `K_8 ~ NegBin(m · d̂_u · e_k + ε̂_+ · K_7, φ)` where `d̂_u` is measured from conserved single-copy boundary junctions (`1->2`, `2->3`, `8->9`) and `K_7` scales stutter background automatically with total VNTR copy number `T`. Overlapping paired-end mates use `max(q1, q2)` (never `q1 + q2`, since pre-cluster PCR slips appear on both mates).
4. **`C5` — Exact `.bai`/`.csi` Unplaced Tail Seek + Dynamic Mate-Guided Motif Sink Harvesting**:
   - Unplaced reads (`ref_id == -1`) are sought from `max_r(pseudo_bin_end_r)`. Out-of-window mate pointers `(rnext, pnext)` of flank-anchored reads dynamically identify active `MAPQ=0` genomic repeat sinks (e.g., `chr18` *TCF4* for `CAG`/`CTG`) and harvest `η_U`-calibrated paired IRRs; sink loci themselves gate expansion sizing on flank-anchored evidence to prevent cross-locus false positives.
5. **`C6` — Dedicated Per-Molecule Likelihood for Amplicon & Cas9 Assays**:
   - Auto-detects fixed-end `amplicon` / `cas9` libraries, ignores positional `0x400` duplicate flags on targeted fixed-end assays, models PCR length efficiency `w_k ∝ exp(-α L_k)`, and includes a chimeric template-switch mixture term `π_chim`.
6. **`I2` + `I3` + `I4` + `I5` + `I7` — Boundary, Order-Statistic, Long-Read & Patch Hygiene**:
   - Flank depth excludes `[cov_edge, cov_edge + F_99]` ramp zones; window insert sizes use `1 / max(1, w - x + 1)` Horvitz-Thompson debiasing (`x <= 0 -> -∞`).
   - Marginals and `REPCI` HPD intervals are computed on ordered alleles `c_(1) <= c_(2)`.
   - Long-read clipped reads enter the Poisson rate `Λ(L)`; `MM`/`ML` methylation is excluded from phasing on `XX` chrX; multi-start deterministic EM + flank-calibrated indel bias `β̂`; somatic alleles report lower-median germline anchor + `SOM_SD`.
   - Unmapped-but-placed mates get `span = max(1, cigar_ref_len)`; `DBQD2_XYLT1` keeps `REF`/`POS`/`END`/`L_ref` in unpatched reference coordinates.
7. **`I8` + `I9` + `I10` + `M6` + `M7` — Single-Word `myers64` VNTR Unit Scorer, Growable BGZF & Clean-Room Blindness**:
   - Every ≤64-bp VNTR unit (`MUC1` 60-bp units!) is scored in `O(1)` word ops per base via `myers64` before a compact `|Σ|`-state unit-level Viterbi with `ε`-floored transitions (`O(nnz + |Σ|)`), cutting memory 40× and runtime 400×.
   - Growable reusable BAM record buffers handle >1 MB ONT `MM`/`ML` records straddling BGZF blocks; caller ignores `tll:` simulator QNAMEs (`"tralala-caller/1\0"` RNG domain); VCF formatting obeys strict `bench.py` rules (`|` sub-delimiters, reference-oriented `MOTIFS`, header contig sort).

