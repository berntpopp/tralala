# Improvement-loop ledger (append-only)

Method: `docs/research/history/prompts/improvement-loop.md`. Scope and gates: `docs/design/specs/2026-11-15-v0.2.0-design.md` §1.
Cluster runs are submitted by the `tralala-sim-2d` session; job IDs and SHAs are recorded per row.

| id | date | change | predicted | observed (CI) | decision | commits / jobs |
|---|---|---|---|---|---|---|
| iter-000 | 2026-11-15 | Frozen baseline: v0.1.0 + competitors, tuning + held-out (sealed) + Twin60/HG002 | n/a | pending | baseline | caller 268b11f; requested from sim 2026-11-15 |

## Decisions (builder's calls)

- 2026-11-15: PR 2 scaffold (`d569118`, branch `pr2-pack-sync`) committed without the sync itself. Trial sync to sim `b200724`: 144/145 tests pass; the one failure is the MUC1 variant count (caller fork has `ins25bp_saei`, sim does not). Final sync waits for the post-PR1 sim SHA (design §4.3).
- 2026-11-15: `sync-packs.sh --check` runs in `check.sh` fast mode too (it is cheap), and also rejects files under `packs/` not listed in `SHA256SUMS`.
- 2026-11-15: Held-out scores come back only as one sealed line per gate, so tuning never sees per-stratum held-out detail.
- 2026-11-15: PR 3 (branch `pr3-pack-override`, on PR 2): pack-over-catalog precedence (`8835452`), `SUMMED_MOTIFS` (`df4c9f1`), label-aware branch dedup (`c9b04e8`, SCA1 `pure_mutable_normal` was merged into pathogenic `pure`). The dedup fix changes pack-mode class choice: score it in the gate-4 arm. Primary-motif order waits for the sim's `emit::motifs` fixture (Request 4); STR_BAND/ZYG wait for the sim bands schema.
- 2026-11-15: gate 3 verdict = AND over tralala_caller (al-space) and tralala_pack (REPCN vs truth REPCN).
| iter-000 result | 2026-11-15 | baseline scored | – | G1 FAIL 0.614/0.642; G3 FAIL 0.074 vs 0.026 (pack 0.065 vs 0.022); G4 FAIL 118/132 | baseline frozen | harness 3551b45; docs/research/history/loop/iter-000/ |
- 2026-11-15: new hypotheses from iter-000: L5 (1-unit long-read hets collapse to hom: 11/14 gate-4 failures), L6 (long-read GQ calibration: GQ≥99 wrong 35% HiFi / 25% ONT).
- 2026-11-15: PR 4 3′-error fixture (`crates/tralala-core/tests/short_3prime_tests.rs`) rebuilt from scratch; the research-pass 8/34 set was not saved in either repo. On it v0.1.0 scores 22/26 exact (all misses homozygotes with a spurious longer allele, GQ 4–7); arm A alone fixes all four; the partial floor (B) alone fixes none.
- 2026-11-15: D1's quality-aware far-flank anchor deferred to a follow-up arm: `N` is a mismatch in both `hamming_mismatches` and the SIMD Myers kernels, so it needs kernel + parity-test work, and the soft floor already saturates the local fixture. Run it only if iter-001 shows residual 3′-error misses.
- 2026-11-15: arms committed as a cumulative ladder (A–G) so each rung is one caller run and the competitors are reused.
- 2026-11-15: PR 5 dense pileup (`c289cb1`, branch `pr5-dense-pileup`, worktree agent): byte-identical VCF/JSON/TSV on 24 local comparisons; `populate_flank_snv_calls` ~650 → ~75 ms on 500 synthetic reads. Pending /ponytail-review and cluster cost measurement.
- 2026-11-15: iter-000 submitted by the sim session (~750 CPU-h): build 31189586; tuning tralala short 31189992, lr2 31189993, lr3 31189994; held-out sim 31189587, calls 31190476/7, 31190478–81; twin60 31191154/5; HG002 spike-in EH 31191447, tralala 31191448. Seeds: tuning 20261113; held-out 20261115 + salt h7k2. Harness f887d58; frozen sim d18bc1f.
- 2026-11-15: gate 4 "clean (no-error) case" interpreted as: pack-mode arm, every allele fully spanned, error- and stutter-free reads, all 71 packs, hg38, short + HiFi (`gate4-clean`). Not the `normal` stratum. Flag to maintainer.
- 2026-11-15: MUC1 resolved by the sim against Saei 2023 Table S3: `ins25bp` start 31 is correct, the caller's `ins25bp_saei` (start 30) was an orientation off-by-one and is dropped; dupC allows all 12 C7-tract units incl. W (sim 9c86ad9).
- 2026-11-15: PR 5 arms L1 (symmetric model; reproduced ONT 60→61), L2 (one stray read gave 30/68 at GQ 99, four junk slices 30/50), L3a (5 skewed mosaic reads called 61, lower median 55), L3b (spread fields). After a fold under the floor, GQ stays the phasing GQ; check GQ calibration on the cluster.
- 2026-11-15: L6 first attempt (cap GQ at 20 when the close-het veto overrides the BIC) dropped before commit: the test case never reached the veto (BIC chose hom itself at GQ 54), so no evidence the cap matters. Revisit with iter-002 GQ calibration after L1/L5.
- 2026-11-15: INCIDENT (sim side, caught before scoring): the first iter-001/002 rung builds shared one CARGO_TARGET_DIR and `git archive` mtimes stopped cargo from rebuilding, so every rung binary was identical (sha256 20f7f919…). 4,367 call files deleted; rebuilt with one target dir per commit; distinct binary hashes are now checked before scoring. iter-000 unaffected (one build).
- 2026-11-15: iter-001/002 requeued (harness 86372fe, `--tag` per arm): builds 31194624/31194625; iter-001 short 31194626–44, amplicon 31194627–45, gate4 31194628–46, G on lr2 31194647; iter-002 lr2+lr3+gate4 31194648–65 (rungs P, L1, L2, L3a, L3b, L5), L3b short 31194666, L4 31194667–69. Estimate < 150 CPU-h.
- 2026-11-15: sim band spot-check found 5 more packs off GeneReviews (SCA27B, SCA4, SCA8, CCHS, PRNP); not applied; maintainer decision, sim side.
- 2026-11-15: iter-001/002 jobs 31194624–31194669 COMPLETED, 0 failed (8,474 array tasks incl. builds, 98.4 allocated CPU-h). Rung binary sha256 prefixes: A dddef60 20f7f919, B 244874f 95f67a65, C 1663d83 28ecda38, D 8caece7 63fca388, E e34bb67 5768f796, F 42eed9c abf41cb6, G 1ef184c 386e955b; P c289cb1 02ea0544, L1 4efbc53 1be37f27, L2 897b0df 9b3869d3, L3a 695eaef 175e29ef, L3b 7def2b6 64d700b2, L4 e1d1097 60ec827c, L5 7c04742 de7510e3. A's hash equals the incident's shared hash, consistent with the incident binaries all being rung A; asked the sim to confirm. Held-out long 31190479 (178/542) and 31190481 (32/38) still running. Maintainer has not yet answered on b4695a4 or the 5-pack band check.
- 2026-11-15: iter-001/002 scored (harness 3aa77b7, job 31204421). Keep A–G (A: twin sim 14→2 wrong, 0 broke). Keep P (output-identical). REVERT L1 (HiFi .654→.498, amplicon .421→.079, gate 2 FAIL). L1 split into L1a (symmetric kernel, beta kept); long ladder rebased as `pr5-long-v2`. Details in iter-001/002 analysis.md.
- 2026-11-15: local slice debugging (mate-complete slices from the sim, requests 7/7b/8; real CHM1/CHM13 slices kept local, not committed). Found four short-read defects, all TDD-fixed on `pr4-short-accuracy`: H cff89a8 (mixed unit-length branch bp: FAME1/FAME8 gate4), I f1effc3 (off-window opposite-strand mates never anchored: FRDA 8/27 gate4), J 819bafd (anchored-IRR rate zero below read length: FMR1/GLS/NOTCH2NLC/ABCD3 overcall), K 6f502cf (fixed 6 bp insert kernel spiky in sparse tail: HOXA13 14/14→0/14). On the 19 local slices: G 9/19 exact → K 16/19 (ARX/TBP not judged locally: slices lack the genome-wide IRR pool).
- 2026-11-15: K adds per-locus work (adaptive KDE); local CPU over 50 calls 3.50 s (J) vs 3.54 s (K), within noise after evaluating the pilot at sample points only. Cluster cost table decides.
- 2026-11-15: synthetic long-normal test asserts ±1 on the long allele, not exact: its hard-edged uniform inserts carry sizing information smoothing removes; real libraries have no such edges, the slices are the authority.
- 2026-11-15: SIM REALISM (job 31204443, realism 2b9ff71): simulated HiFi spanning reads are biased short, ~15 % >= 3 bp (about a unit) short vs ~1 % in HG002 Revio (GIAB TR v1.0.1 Tier1, 47 loci); sim ONT matches real. Explains "ONT beats HiFi for every caller". Consequences: HiFi deltas from length-model rungs (L1, L1a) are not judgeable on the frozen set; L1 revert stands on amplicon/cas9 regardless; long-read GQ (L6) is fit on ONT + short only until the sim HiFi model is recalibrated (sim-side grid running).
- 2026-11-15: /ponytail-review of H–K (1ef184c..6f502cf): ship, no findings. Noted: K normalizes the kernel, so the 1e-7 pmf floor is relatively ~100x heavier (extreme inserts penalized less).
- 2026-11-15: L6 design data (long_rows_P, ONT wgs n=500, realistic sim): wrong share by max allele REPCI width (units) 0–1: .08, 2–5: .00–.21, 6: .50, >=7: ~.90; censored reads present .60 vs .13; every call PASS, GQ 99. GQ ignores the size posterior it already computes. Mapping is fit after L1a (rows from L5 rung), ONT + short only (sim HiFi biased).
- 2026-11-15: iter-003 queued by the sim (harness 2b9ff71; build 31204457; short H–K 31204465–72; long L2–L5 31204473–90; twin 31204491–94; prime3 3'-perturbation set built, harness cda9627, jobs 31204566–69).
- 2026-11-15: MAINTAINER DECISIONS (pack review: two GeneFoundry reviews + adversarial Gemini 4 Carbon via `agy`; evidence and quotes in the session's packreview folder, summary in recommendation.md):
  - approve sim b4695a4 plus one amendment commit: FRDA 44–65 reduced_penetrance; SCA3 45–59 reduced_penetrance; DM2 interrupted 30–54 uncertain; RFC1 reference normal, AAGGG/ACAGG/AGGGC/Māori uncertain <250 then pathogenic, AAAGG size bands; SCA4 ≤30 / 31–41 uncertain / ≥42 pathogenic; CCHS 24 reduced_penetrance, ≥25 pathogenic; lowest normal bands extended (no "." for small normal alleles).
  - kept: SCA8, PRNP, SCA27B, SCA6 (GeneReviews ≥20), SCA1, SCA10 edges.
  - caller: new STR_ZYG `at_risk` (rule met only with reduced_penetrance alleles), commit 1a08ac8 on pr3. The bug it fixes: FXN 52/800 was 'carrier'.
- 2026-11-15: CRAM (PR 6) confirmed as already decided in the design (§4.7); work on branch `pr6-cram` (WIP stashed: noodles behind `cram` feature, bzip2-1.0.6 in deny.toml + ADR 0001, IndexedAlignments trait, CramIndexedReader; parity test failing with "failed to fill whole buffer", under investigation).
- 2026-11-15: PR 6 CRAM done on `pr6-cram` (eb65a4b). Records are re-encoded via noodles-bam and parsed by our BAM decoder; harvest is generic over IndexedAlignments; parity tests pass (VCF/TSV/JSON byte-identical incl. mate rescue + unplaced tail). Root cause of the earlier parity failure: noodles `query_unmapped` seeks to EOF when CRAI has no unmapped slice. check.sh now runs nextest/doc/deny with --all-features. `_typos.toml` excludes LICENSE-DATA ("Nat Commun" false positive at the real pack sync).
- 2026-11-15: arm L7 cf3e2ab (pr5-long-v2): HiFi per-read unit sd base 0.45 → 0.30, from real HG002 Revio exact-unit rate (~87–90 %). Fixes the last two gate4 HiFi collapses locally (DM1 13/14, EP400 29/30; slices from request 9). Kill criterion is real-data: HG002 Revio GIAB Tier1 exact/false-het for P, L5, L7 (request 10). Pack sync to d641ef5 committed on pr2 (ac7061f), check.sh full green; pending sim merge approval.
- 2026-11-15: ISSUE SWEEP (parallel worktree agents, re-verified by me): fix-issues-short 697c1e3 (#25 IRR pool by anchored IRRs, #1.2, #18.1, #13.3, #13.4, #21.1, #21.2; others fixed-before or deferred), fix-issues-long 778c374 (#17, #20, #13 amplicon triploid; #16/#19 β question NEEDS-DATA), fix-issues-io cc77de4 (#6, #12, #14, #15; #5/#8/#9/#10/#11 deferred with designs). Main session: #4, #7 done (PR 3), #23 done (PR 6), #24 partial (L3b) → v0.3. L6 8ed4d47 (long GQ cap by CI width, FILTER WideCI; ONT-fit). Integration branch v0.2-integration 73fe267: all PRs + fixes, check.sh full green --all-features 187/187. Merge note: arm F's no-ordering-factor amplicon rule (design §4.5 #13) kept over the long agent's ln_orderings. iter-004 = R0–R5 ladder on the merges.
- 2026-11-15: #90 (sim) maintainer decision: GLS keep bands + Hujoel 2026 note, second dominant-risk disease → v0.3; TCF4 keep bands + plateau note.
- 2026-11-15: iter-004 queued by the sim (harness 2bcb4d1): build 31213214 (R0 ac7061f … R5 73fe267 + R5 with --features cram); rungs R0 31213229–32, R1 33–36, R2 37–40, R3 41–44, R4 45–48, R5 49–52; R5 extras prime3 31213253, twin-sim 54, twin-real cut 55, twin-real direct CRAM 56, real HG002 58; scoring 31213261 → ~/work/tmp/iter004/. Packs: integration synced to 89086cd (provenance-only vs d641ef5).
- 2026-11-15: iter-004 scored (docs/research/history/loop/iter-004/analysis.md). Gate 4 131/131, gate 3 PASS, gate 1 FAIL .740. R4/R5 0 changed; CRAM identity end to end. Kept all rungs. LowGQ threshold 20 → 10 (L6 capped long GQ at 15 so no long call was PASS; GQ is phred-calibrated). Gate 2 rule: cells count only with n ≥ 20 and it0 outside the new CI; sim-HiFi cells re-judged on native-HiFi v2. Merged fix-boundary b3bf2a7 (FRDA mismatch-tolerant terminal anchor swallowed a GAA; 20 bp probe clipped at window edge) → 06def36; R6 queued 31219176–79.
- 2026-11-15: R6 06def36 (boundary fix) kept: sr normal .740→.750, prime3 harsh normal .457→.543, gate4 131/131; FECD3 moved −1 in every stratum (1 fixed, 2 broke). R7 65b608b kept: normal .770 [.69–.85], twin-real .800→.850, real HG002 unchanged; traded FRDA exp_in_read 30x 19/40→19/44.
- 2026-11-15: EH-vs-tralala join (R5, sr-reseq2 normal+intermediate, 182 genotypes): both 132, EH-only 24, tralala-only 0. Truth convention is consistent (catalogue mode scored on AL bp / first-motif length), so no rows are lost to convention. Remaining gap = specific anchoring/geometry bugs, fixed one by one against mate-complete slices (TDD with real hg38 flanks):
  - 25034c1 seeded terminal anchor (FMR1 junction errors made partials into IRRs; 24/50→24/43).
  - 65b608b short-anchor rescue cannot place a junction inside a long periodic flank (FRDA poly-A; 21/33→19/33).
  - 50f9525 mixed unit-length partials bounded in bp (DM2 CAGG/CA unit counts floored the truth 20×).
  - 7ce69f2 unique exact flank match anchors a near-periodic flank (SCA7 15/35→15/28; also undoes R7's FRDA exp_in_read trade).
  - 955951a IRR window flat within the 9 bp slack (C9orf72 one-read preference 2.2:1→1.1:1; still 13/25 locally, now a tie).
  - Tried and reverted: primary-motif grid for mixed branches (DM2 collapsed to 43/43 hom without the bp bound; no gain with it).
  - Open finding: observed/expected local fragment count n/λ has median 1.13 over 23 slices (GC-rich/paralogous loci high, AT-rich ≈1), so the NB depth term nudges toward longer alleles. Not changed without cross-locus evidence.
- 2026-11-15: R8 7ce69f2 queued (31222090–31222416, incl. v2 native-HiFi sets). 955951a goes in R9.
- 2026-11-15: d1780e0 enclosing reads on mixed unit-length branches count by length (FAME8 96/102 bp both decompose to 21 units; 20/20 → 19/20). Test asks resolution to half a grid step, since 92/100 bp on a 5 bp grid cannot both be exact.
- 2026-11-15: 91dee75 PERF. Bisect of the R2→R5 +55% short cpu_s_mean found c4d69cd (#25): every short locus was calibrated and classified twice (pool weights, then genotype). Pass 1 now hands profile + fragments to pass 2, and the CLI uses genotype_batch_with_irr_deconv instead of its own copy. The lazy exact-k count saves another ~7 ms. Byte-identical on 23 slices; CPU 0.079 → 0.040 s/locus; RSS unchanged; test suite 50 → 27 s.
- 2026-11-15: cebae6d scale guard (§4.10): warn above 50k loci, README "Large catalogues" sharding note (eta and IRR pool are per shard).
- 2026-11-15: investigated, not changed: SCA17 (no enclosing reads, insert SD ≈ 170 bp → spanning SE ≈ 47 bp at 13 pairs/allele), FECD3 intermediate (Δlnℓ 0.38, 0 enclosing where ~1 expected), FMR1 43 vs 44 (Δ 0.41), TBC1D7 (Δ 0.48): evidence-limited. ARX needs per-segment genotyping across its 85 bp interior literal (EH's advantage); deferred, it costs 2 normal-stratum rows. Insert calibration checked: HT mean 402–415 vs raw flank TLEN 386–399, not biased short.
- 2026-11-15: R9 91dee75 queued (31226346–56), with a head-to-head cost table vs EH/GangSTR/HipSTR/STRling/ScatTR (short) and the v2 HiFi competitors (long).
- 2026-11-15: R8 (7ce69f2) / R9 (91dee75) scored: sr normal .770/.770, intermediate .725→.762→.762; twin-real .850; real HG002 45/45 (46/47 at the sim's truth pad 15). R9 gate4 130/131: FAME8 error-free 20/21→21/21 from d1780e0. EH join R9: EH-only 18 (R5: 24), tralala-only 0. Head-to-head cost (same harness): short tralala R9 cpu .179 s mean vs EH .088, GangSTR .317, HipSTR .834, ScatTR 11.8; RSS 22 MB (HipSTR 301). Long (native HiFi): tralala .258 s, lowest RSS of 10 callers (23 MB; TRGT 2.05 s/32 MB, LongTR 1.60 s/310 MB, Straglr 6.4 s).
- 2026-11-15: 87d2c87 review fixes (independent ponytail review of 2fba263..cebae6d): partial overhang = purity x tail; the seed anchor rejects 1 bp-indel placements; repcn_for_bp overflow. Rejected the reviewer's base clamp (len_bp saturates only the total).
- 2026-11-15: b59e318: 8–9 bp rescue anchors tolerate one repeat mismatch (SCA37 flank AAATAAAT is 1 off (AAAAT)n; real twin short allele 6→7). REVERTED d1780e0: it broke gate 4 and, under al_units rounding, never fixed FAME8 reseq2 (99/102 bp scores 20/20). One count-to-bp map cannot hold both equal-count/different-bp and different-count/close-bp alleles; a bp grid for mixed catalogue loci is the real fix (open).
- 2026-11-15: 1f5648d: het alleles that fit a read with both anchors report the posterior median, not the MAP. Lower-bound-only evidence puts the MAP on the longest overhang. Local: FMR1 43→44, FECD3 int 39→40, 0 others. Hom, ridge and non-enclosable alleles are excluded (order-statistic medians split diffuse homs, test 100/100→99/111; at read length the median overshoots, SCA3 50→53). 3bacf27 tests. R10 queued with sealed held-out (gate-level numbers only).
- 2026-11-15: 5728158 per-tract genotyping across ≥20 bp interior literals in catalogue loci (ARX 16/16→25/28 exact; packs untouched). Remaining EH-only structure: motif-switch loci (SCA8 CTA/CTG, DM2, FAME8) and SCA17's 9 bp CAA literal, too repeat-like to anchor. Open: n/λ median 1.13 (not depth: samtools counts supplementary).
- 2026-11-15: PERF, all byte-identical on 30 slices (sim, real twin, gate-4 pack):
  - d446b82: skip distant background pairs before flank anchoring. 74 % of pairs in a ±2 kb window; both mates on the locus contig ≥ 200 bp past their padded span on the same side; kept if both reads are IRR-pure. 0.040 → 0.027 s/locus.
  - 948f2f6: skip the fine pass when refinement adds no grid points (SCA17 506 → 506). SCA17 0.080 → 0.040 s.
  - Tried and reverted: an upper-bound row pruning of the diploid pair loop. Exact but the per-fragment max bound is too loose to prune anything.
  - The remaining cost is the O(M²·F) pair scoring (≈4 ns/term, ln-bound); grid thinning (#8) changes calls and needs golden tests first.
- 2026-11-15: PONYTAIL AUDIT (whole repo, independent agent). Fixed:
  - f091fc6 split loci: het-het tracts flagged unphased (GQ ≤ 3, low_support, REPCI spans both pairings); ridge/capture flags propagated; the parent is no longer genotyped twice (ARX 0.080 → 0.053 s); tests for split and background rules.
  - 97ed5e7 (audit 3, #8): with no IRRs the dense grid ends 10 units past the read evidence. Same calls/CIs on 8 loci; normal loci 1.5–2× faster. Output-changing → R14.
  - 01d306c (audit 5): one exhaustive tuple posterior (posterior.rs) for the short and amplicon paths; −252/+21 lines plus the new module. Short output byte-identical; amplicon gains the tie-break.
  - Not done: audit 7 (n_local·ln p cancels the 1/p per fragment). Removing it changes floats at the clamp; low value.
- 2026-11-15: fdd3432 #16/#19: dropped the flank-indel beta scaling of long-read repeat lengths. Real HG002 (sim job 31228996): in-repeat mean signed −0.06 (ONT) / +0.10 (HiFi) bp per 100 bp, no length slope; the in-repeat/flank indel ratio is 1.1 (ONT) vs 3.0 (HiFi), so beta × flank was wrong in both directions; the SD model matches (1.5/2.4 vs 1.47/2.30 bp per 100 bp). Test: a 300-unit allele with 1 % flank deletions was called ~303 → 300.
- 2026-11-15: twin-real is now twin59: SCA8's truth was wrong (CHM13 T2T CTA9+CTG9 = 18; we called 18). R9 on twin59 .895 = EH .895.
- 2026-11-15: queued, unscored: R10 3bacf27, R11 5728158, R12 44d582c (perf), R13 fdd3432, R14 97ed5e7; sealed held-out with R10/R11/R13/R14 (gate-level only); sealed gate4 twin (seed 20261118).
- 2026-11-15: TRIED AND REVERTED: per-segment genotyping of motif-switch catalogue loci (iter-005 plan, first cut).
  - First version: replaced the call where segment-complete reads explained ≥ 90 % of observations. It broke FRDA exp_in_read 19/40 → 19/19 and FMR1 24/44 → 24/24: a long allele with no segment-complete reads was dropped.
  - With a partial-lower-bound guard: FRDA and FMR1 restored, but SCA8 got worse (39/50 → 39/46, truth 64) and DM2 did not change.
  - No local gain, one regression → reverted.
  - Next attempt (per plan): diagnose why DM2's segment candidates or phasing fail (each CAGG value needs ≥ 2 reads; CAGC interruptions likely split support). Integrate segment-complete reads as likelihood terms in the 1-D model rather than as an override.
  - DM2 diagnosis (from the segment dump): left partials pin CAGG at 26 (3 reads), 18 (2) and 17 (2); the truth is 26/18. A one-unit read error splits support between 17 and 18, the tie-break takes 17, and the pair then explains < 90 %, so the guard keeps the 1-D call. A retry needs ±1 clustering of segment values (mode within a stutter window) before choosing candidates.
  - Retry with ±1 clustering also reverted: FAME8 (4 segments) went 102/102 → 52/97 (truth 96/102), SCA8 still 50 → 46, DM2 unchanged. Overriding the 1-D call from per-segment modes is the wrong shape. The next attempt must add segment-complete reads as likelihood terms over (segment) states inside the existing posterior, so the 1-D evidence still constrains totals. Not before the gates are confirmed on the cluster.
- 2026-11-15: R10 3bacf27 scored (partial; R11 and held-out are queued behind the cluster CPU cap):
  - Gate 1: normal .800 [.72–.87] (from .770), intermediate .762 [.675–.850] → still FAIL on intermediate.
  - Gate 3: PASS. Gate 4: 131/131 (FAME8 restored).
  - Gate 2: the 7 PBSIM3-HiFi cells are unchanged since R9 (judge on lr2n); the 1 short cell is beyond_5x within1 n=4 genotypes.
  - lr2/lr3: 0 changed (as predicted).
  - EH join: both 141, EH-only 15 (R9: 18), tralala-only 0.
  - Short diff: 9 newly exact (FMR1 normal ×3 and intermediate ×3, FECD3 int, SCA4, ZIC3 — mostly the posterior median), 7 lost. Six of the losses are median overshoots of 1–3 units on a long upper tail: native NIID int 41→44, FMR1 class sweep-0008 ×3 41→42, OPDM1 int 42→43, FRDA t2t 40→43. One is native FAME8 19/20→19/19, from the d1780e0 revert.
  - NEXT: tighten the median rule using these rows (apply only when the MAP mass is low, e.g. < 0.35 as at FMR1 .29, and/or cap the shift at 1 unit). Get slices for NIID native int, FMR1 class sweep-0008 and FRDA t2t exp_in_read sweep-0002 to check before changing.
- 2026-11-15: fbfd505: the posterior median is applied only to one-sided posteriors (< 10 % of the mass below the MAP). This recovers FMR1 sweep-0008 ×3 and OPDM1 int and keeps the FMR1/FECD3 gains; NIID (below .07) stays lost. The next commit reverts the purity-scaled partial overhang from 87d2c87: it was the cause of FRDA t2t exp_in_read 40 → 43 (bisected with saved binaries). R15 = fbfd505 is queued; the overhang revert goes in R16.
- 2026-11-15: c30cbd6: the median also needs MAP mass ≥ .20 (NIID native int 44 → 41 exact). R10 intermediate analysis (eh_join_R10, ~80 genotypes, need +3–4 rows):
  - OPDM1 int fixed locally by fbfd505 (+1).
  - FMR1 int ×3: truth 45 (135 bp), we 44 (MAP 43 → median 44), EH 45. No single posterior summary fixes both FMR1 normal (44, median right; mean 44.9 wrong) and intermediate (45). Evidence-limited at 129–135 bp.
  - EH-only rows left: DM2, SCA17, SCA8 (per-segment loci, iter-005 plan).
  - Both callers wrong: C9 ×3, SCA27B ×3, SCA3, PRNP, TBC1D7, JBS, SCA10, EIF4A3; XYLT1 is no-call.
  - So intermediate ≥ .80 likely needs the per-segment likelihood work or new near-read-length evidence (e.g. short-anchor enclosing reads with exact 5–9 bp flanks on both sides).
- 2026-11-15: ponytail review of 5bdfe70..4bf438e (independent agent): ship. Fixed: split loci reported per-tract evidence counts summed, so a read enclosing several tracts counted twice in the VCF depth fields; now the per-field max (VCF count fields only, calls unchanged). Note: 01d306c (shared posterior solver) is OUTPUT-CHANGING for amplicon diploids: pairs scoring within 1e-6 now take the smallest repeat-count gap (the short path already did).
- 2026-11-15: R10 sealed held-out short (gate level): normal .800, intermediate .738 [.637–.825] (tuning .762), inside the tuning CI, so no overfit. Real HG002 R10 = R9 (pad 15: 46/47 both techs).
- 2026-11-15: near-read-length fixes from the 9 R10 intermediate-miss slices (short_slices6):
  - Calls piled up at exactly 150 bp (read length): DM2 146/176 → 150/150, SCA3 153, JBS 159, SCA8 150/159 → 150/150, SCA17 156 → 150. Cause: the integrated local rate missed IRR depths 141–149 bp (partial ends at read − anchor; IRR started at read + anchor and only when L ≥ read length), so Lambda dipped toward 150 and jumped after it. Fix: IRR depths start where partial depths end; partial depths reach L + anchor − 1. Lambda is now continuous.
  - FMR1 int (truth 45, 135 bp; we 44, EH 45 on all builds): one spanning pair's read holds the full 135 bp (45 units) + right flank, but the spanning floor allowed L ≥ min_repeat − 6 bp, so 43–45 tied. Fix: the bound is whole repeat units in the read's overhang (capped by it; mixed-unit loci keep raw − 6), costing 0.45 per 1–2 missing units, the floor beyond. A strict bound lost OPDM1 int and FMR1 sweep-0008 (read-end errors mimic +1–2 units; base qualities do not flag them).
  - Local slices (36): FMR1 int 132 → 135 exact; C9 normal 150 → 144 exact; SCA3 normal 150 → 162 lost (truth was the old pile point). Past ~141 bp the likelihood is flat to ±0.5 (only ~8 spanning inserts + IRR counts carry information): SCA3/JBS/DM2/SCA8/SCA17 int stay wrong, as for EH.
- 2026-11-15: intermediate misses checked and left (information-limited, EH also wrong): C9 int (truth 150 bp = read length; the longest repeat any read shows is 132 bp), PRNP (123 bp = ref; 0 enclosing reads at 9 possible start positions; 96 vs 120 bp within 1 log unit), EIF4A3 (196/316 bp), TBC1D7 (201 bp), SCA3/JBS/DM2/SCA8/SCA17 (> 141 bp, flat ±0.5). Insert calibration checked: no bias (window ≈ 2 kb, mean/SD = raw TLEN).
- 2026-11-15: SCA27B 102/200 (×3 builds), full benchmark BAM: bwa puts ~80 % of in-repeat-pair mates at other GAA loci with MAPQ 0, which the mate-guided sink never fetches. The capture-efficiency estimator (sink.rs: recovered pure mates / off-locus mates of locus reads) measures the wrong thing (those mates are pure by construction) and falls back to 1.0 below 4 mates; here eta = 1 against a true ~0.2. Lowering eta alone only raises the hom call (eta 0.2 → 166/166); the het split is unresolved because the sim insert SD is 176 bp, so 4 spanning pairs do not pin the 306 bp allele. Open: a config default eta for a missing estimate and/or off-target sink regions per motif (EH-style).
- 2026-11-15: sim realism check (sim session, samtools stats IS): real HG002 NovaSeq PCR-free 30x insert mean 410, SD 167–168, p99 ~873; reseq2 398/164/846 (within ~3 %). My 80–120 bp SD expectation was wrong (older size-selected libraries). So the > 141 bp intermediate misses shared with EH are a real-data limit, not a sim artifact. native_basic (SD 51) overstates spanning-pair power: read its scores as an upper bound only. No narrower-library stratum for now.
- 2026-11-15: R11–R17 scored (sim). R17 (88e7afa) tuning: normal .830 [.75–.90], intermediate .800 [.712–.875] → gate 1 PASS on tuning (at threshold); held-out normal .810, intermediate .762 [.662–.850] → gate 1 NOT met on held-out (−.038, inside CI). Gate 4 131/131; twin59 .895; EH join both 147 / EH-only 9 / neither 26 (R15: 144/12/26). Short diff vs R15: +20/−10.
  - Predictions held: FMR1 int 44→45 ×3 builds; C9 normal 25→24 ×3. SCA3 normal/int 50→55 lost (> 141 bp flat zone).
  - Unexpected losses to chase (slices requested): FMR1 class sweep-0006 ×3 (42→41/43), C9 native normal 24→26, JBS native int 53→54, SCA4 exp_in_read 40→41, FAM193B int 50→47, PRNP normal 6→5, NAXE beyond_2x 60→61.
  - R12 (perf) was NOT output-neutral beyond read length: DM2 sweep-0003 38/101→38/100, ZIC3 10/85→10/84, prime3 ARX/ZIC3 ±1–2 (no exactness change). Bisect pending.
  - R13 (beta drop): real HG002 unchanged; PBSIM3 ONT very_long now overshoots short (−1 share .17); gate 3 passes but skews short (+1 .010 vs −1 .103). Soft: PBSIM3 ONT length realism unvalidated.
  - Cost: medians equal (0.1 s resolution), mean 0.127 (R15 .105) vs EH .088 is a tail; per-row tail requested. Locally R15 = R17 = 0.02 s/slice.
- 2026-11-15: 0e3ee01 reference sink tracts (`tralala sinks`, `call --irr-sinks`). The FGF14 sinks bwa used are exactly hg38's 4 longest pure GAA tracts (186/180/168/150 bp; the locus is #5), i.e. predictable from the reference; at-locus recovery ~1/5 matches 5 tracts ≥ read length. Research (agent; EH, EHdn, STRling, GangSTR, ScatTR, STRetch, STRipy, LUSTR): no tool derives sinks from the reference + models recovery + deconvolves shared motifs; EH off-target regions are cohort-derived per locus (C9: 29 regions, 33 % unaligned), genome-wide scanners cost 27 min–2 h/sample. SCA27B with sinks: pure pairs 1→18 of 23, 142/142→174/174 (truth 102/200; anchored-IRR distances favour the hom). R18 queued with/without the flag. Open: unmapped-bin realism in the sim (benchmark BAM has 0 unmapped records).
- 2026-11-15: Phase 1 (new protocol). Triage of #1–#51 (3 read-only agents) and maintainer decisions:
  - #32 premutation → at_risk; #33 pack overlap match; #37 remove --seed.
  - Closed as fixed: #1, #2, #4, #6, #7, #16, #23.
  - Wave 1 pre-registration: docs/research/history/loop/iter-006/plan.md.
- 2026-11-15: Wave 0, output-neutral (VCF/JSON/TSV byte-identical on 52 short slices; WS-0C also on 19 long/twin slices); each branch had an independent ponytail review before merge.
  - 28cd375: purity counting table, all-slice CPU −45 %. Cluster R19 cost .070 s/call vs EH .088 (R17 .127).
  - WS-0A 9d45f09 + 373cc86: −1,060 lines, −3 deps, --seed removed.
  - WS-0D 42537c3 / d494335 / 6ba5bb5: VNTR union prefilter; FASTQ bait RSS 5.97 → 2.52 GB and wall 25.6 → 12.6 s; CRAM RSS −30 % but small runs +0.5–1 s (follow-up: buffer the last locus contig's sink fetch).
  - WS-0C (#42 p1/p2, #35, #30, #9): ~10 % on multi-locus shared-motif sets; #9 literal DP 20–45× in a micro-benchmark.
- 2026-11-15: sinks default → the 32 longest tracts per motif, ≥ 30 bp (f1c3b53). Coverage of the sim's empirical bwa placement map: 26.5 % (≥ 120 bp) → 97.7 %. TCF4's 72 bp tract takes 84 % of hg38 CAG IRRs (cf. Hujoel 2026: 91 %).
  - R18 (b): 27 changed, 22 closer.
  - R19s: 153 changed (~2:1 closer); +3 exact (DM1 ×2, FECD3), −3 (1 short, 2 prime3). CAG loci split: TCF4's pool feeds SCA3/GLS (→ WS-1C).
- 2026-11-15: lr2n native HiFi very_long regression (.92 at it3L7 → .48 from R5). Bisected locally on 10 sim slices with a fresh build per commit (an earlier bisect reused stale binaries and was retracted).
  - (1) fd37990 (#20): censored reads replaced the minor spanning cluster, which on WGS is the expansion. Fixed by c5664c7: only a shorter, stutter-like minor yields.
  - (2) 0159f88 (#17): the overflow-gap repeat check scored a multi-kb gap with one global motif phase, so a single HiFi indel made pure CCG score < 0.75 and every spanning read was dropped; those became censored reads overshooting into the flank. Fixed by d18b2ff: per-150 bp-window phase above 300 bp (`purity_phase_window_bp`); read-length inputs unchanged.
  - Result: local 0/10 → 9/10 (L7 parity). A censored-tail trim was tried and dropped: no gain once (2) was fixed.
- 2026-11-15: sim results.
  - sr-mm2 (minimap2 -ax sr, same reads): 12.8 % of in-repeat reads unmapped (SCA27B 80 %); neither caller gains yet.
  - hg38-only: EH leads on normal/intermediate by .06–.07.
  - GLS cells (R19 pack arm): sizes track truth (156/221/319 for 150/200/300; EH saturates 105–146); STR_ZYG at_risk 6/9 (100-unit cells indeterminate); GQ 0 on every supra-fragment call (to fix); the co-expansion GLS 150 + TCF4 90 is misassigned (108 / 99) → WS-1C.
  - Packs synced 66aa03b (#33) and ffec814 (GLS #101).
  - R20 = 1c67495 queued, ± sinks.
- 2026-11-15: R20 = 1c67495 (sim build 31245598) scored.
  - lr2n native HiFi wgs exact (R13 → R20): very_long .500 → .940 [.88–1.00] (it3L7 .920), expanded .968 → 1.000, normal .992; 29/1004 changed, +29/−0. Best or tied-best on every lr2n wgs stratum vs 10 competitors (next on very_long: strkit .520).
  - PBSIM3 lr2: +3/−0; HiFi very_long signed error +102 → −9 bp.
  - Real HG002 unchanged (pad 15 46/47 both techs).
  - Short (a) vs R19: 0/1048, 0/390 prime3, 0/142 gate4, 0/57 twin59 changed (Wave 0 output-neutral confirmed). Gate 4 131/131; gate 1 tuning .830/.800, held-out .810/.762. Cost .074 s/call (EH .088).
  - GLS cells unchanged (co-expansion GLS 108 / TCF4 99, GQ 0) with and without sinks → WS-1C likelihood-gain allocation.
- 2026-11-15: merged since R20: 225f77e #32 premutation → at_risk; 2e4262d unconditional unplaced scan + #46 0x400/0x200 (2 s per 30x run); WS-0B 6b07ca3..7f34fab (#49, #36, #33 overlap match, #31 JSON/TSV clinical fields; review fixes for EH SmallVariant, hg19 pack-dir skip). All VCF byte-identical on 52 slices; long 9/10.
- 2026-11-15: WS-1B-b (place pure pairs with an unmapped mate by catalogue flank 21-mers) killed at its gate, no commit. In the GLS 150 + TCF4 90 cell only 1 of ~36 GLS-origin reads at TCF4 has an unmapped mate, and that mate shares 0/131 21-mers with hg38 GLS or TCF4 ±3 kb. The other 17 parked GLS pairs have a MAPQ ≥ 10 chr2 mate inside GLS's window and are already mate-rescued. The joint-cell shortfall (GLS 139 alone → 108 joint) is therefore post-harvest: shared GCA reads/pool between TCF4 and GLS.
- 2026-11-15: GLS 150 + TCF4 90 "co-expansion misassignment" (GLS 108) traced and withdrawn as a caller bug. The joint cell's BAM holds 20 GLS anchored IRRs and 0 GLS pure pairs, vs 33 and 4 in the GLS-alone cell (independent draws). With a GLS-only catalogue the joint cell calls 139 only because TCF4's own 3 pure pairs (FECD3_TCF4.c2.1:693–695) fall into the pool and are credited to GLS; with both loci they stay local to TCF4. 108 [82–150] is the evidence-consistent call; n=1 per cell cannot separate bias from noise → replicate seeds requested from the sim. The parked greedy split (ws1c/greedy.patch) is dropped.
- 2026-11-15: maintainer decisions:
  - gate 2 gates on native lr2n (HiFi) + lr2o (ONT), with the n ≥ 20 / CI reading in the gate text and score.py; PBSIM3 lr2 is reported, non-gating.
  - The sim may download PureTarget Coriell sets #1 + #2 (open, ~11 MB, nothing derived committed); #3/#4 not approved.
  - Sim status: lr2o native ONT built (adapters/native_ont.toml, cd4ea1c); real HG002 pad-5 exact: tralala R20 HiFi 45/47 = TRGT 0.5; within1 46 vs 45; TRGT gives no ONT calls.
- 2026-11-15: gate 2 merged in the sim (#108, main 406c14e): drops count only with n ≥ 20 and the baseline outside the new CI; `--long` = lr2n + lr2o, `--stress` = PBSIM3 lr2. Design doc §1 updated. lrx set (native amplicon very_long 56, cas9 60/57/42) queued.
- 2026-11-15: PureTarget Coriell real data (69 rows, R20 = HEAD 618a709 byte-identical): expanded-in-band tralala 56/69 (.81), TRGT 0.5 35/45 (crashes on Revio), PacBio TRGT 59 (.86). Median |Δ| vs PacBio 3 bp. Bugs: FXN NA16202 2.39 kb allele missed (49/49 from 145 enclosing reads); C9 ND11494 48 vs 4747 bp, ND14442 undersized; FXN NA15850 +~1 kb oversize on 3 platforms; FMR1 NA09237 Sequel IIe 4548 vs ~2.7 kb (14 censored reads). Slices requested.
- 2026-11-15: maintainer decision #18: supra-read short GQ = phred(mass of pairs with each supra-read allele within ±gq_size_tolerance_frac × REPCN, default .10); within-read calls keep the exact-pair GQ.
- 2026-11-15: R21 = 618a709 scored. Short 0/1048 changed vs R20 (both arms); gate 4 131/131; gate 1 tuning .830/.800, held-out unchanged (.810/.762).
  - STR_ZYG on sr/diverse (agree/abstain/wrong): R20 608/405/35 → R21 634/399/15 → R21s (sinks) 631/412/5. #32, #26 and 618a709 removed 20 wrong calls; sinks 10 more.
  - GLS replicates (10 seeds) signed error on the long allele: 21/100 tralala_pack +3.4 ± 17.9 vs EH −10.1 ± 20.2; 21/150 −1.1 ± 14.7 vs EH −35 ± 19.2. Co-expansion conditions pending.
- 2026-11-15: CORRECTION to the GLS entry above. Replicates (10 seeds, R21) show a real joint transfer, not only noise: GLS 150 + TCF4 90 → GLS −8.2 ± 19.9 / TCF4 +17.0 ± 25.6; GLS 300 + TCF4 90 → GLS −48.8 ± 31.9 (≈5σ) / TCF4 +43.8 ± 35.5, sum ≈ conserved. Alone unbiased (100: +3.4 ± 17.9; 150: −1.1 ± 14.7; EH 150: −35 ± 19.2). The single 150 + 90 cell was within noise; the allocation bias grows with the length gap → WS-1C-c (pool allocation fixed point). Sim per-locus in-repeat yield is additive (no sim coupling).
- 2026-11-15: PureTarget FXN NA16202 root cause: the expanded haplotype carries a ~45 bp deletion ~30 bp into FXN's right flank (Alu next to the GAA). The 64 bp right probe straddles it, so no right anchor → the read becomes censored with a 4.4 kb tail (2.3 kb GAA + 2 kb flank) that fails purity → all 40 expanded reads dropped. RFC1 HG04228 is a truth-definition miss (genuine ~142-unit AAGGG, R20 65/744 = PacBio 65/745 with a branch catalogue).
- 2026-11-15: merged #18 (69e55e5, e5adc46, 3626e02): size-tolerant GQ for supra-read short alleles (gq_size_tolerance_frac .10). 15/52 slices change GQ only (0–1 → 1–9); REPCN/GT/REPCI/FILTER identical everywhere; GLS cells GQ 0 → 3–4 (the posterior is wider than ±10 %, so GQ stays honest-low). Review fix: LowSupport keeps the exact-tuple GQ. Independent ponytail review done.
- 2026-11-15: R21 tuning normal/intermediate diagnosis (324 genotypes, sim rows it4R21/short_rows_norm_int.tsv, regenerated after a column bug).
  - Exact: caller (al_units) 261 vs EH 157; EH-only 8, both 149, neither 55.
  - The neither bucket holds convention rows (DBQD2 NA-excluded 4; TBC1D7 al_units = REPCN + 6 for EH; CCD_RUNX2 two-segment catalogue). The real ones are SCA27B (supra-fragment, long allele −60 caller vs −81 EH), SCA8/SCA17/DM2 (motif switch → WS-1C-b4), EIF4A3, JBS and C9.
  - EH is tighter only at the read-length edge: mean |long-allele error| SCA3 1.2 vs 4.5, FAM193B 1.5 vs 3.5, C9 0.9 vs 1.9. Requested a read-length-edge sweep (7 loci × 0.6–1.4× read length × 5 seeds, with EH) as the next short-read target.
- 2026-11-15: merged WS-1C-b3/b4 segment-vector states for catalogue motif-switch loci (7eb0a67, e348bfb, fab1aa3), with an independent review and its fixes (stutter counted once; output-state cap default 3000 bounds CPU; empty state list keeps the 1-D grid; segment_max_values knob).
  - On the 52 slices only the 5 DM2/SCA8 targets change. DM2 AL and per-segment vectors are exact on s2 and s6; s7 has its first allele exact and the expanded allele over (85 vs 75 CAGG). SCA8 s6 is now het 47/50 (truth 50/53); s2 SCA8 is unchanged.
  - Pack loci are gated out (DM2 pack output byte-identical, CCTG-only REPCN). SCA17 is not eligible (literal between repeats).
  - CPU: s7 DM2 0.02 → 0.9 s.
- 2026-11-15: WS-1C-c (shared-motif pool refine iterated to a fixed point, 7518894) under review fixes. Synthetic 300 vs 150 long share .70 → .91 (true .911); merged GLS300 + TCF4_90 cell GLS 244 → 308, TCF4 171 → 109 (truth 300/90); single-locus slices byte-identical. Sim lrfd set (flank-deletion stressor, sim #109) queued as the regression set for the FXN NA16202 mode.
- 2026-11-15: merged WS-1C-c (c061606, d65aaa0) after review: shared-pool refine iterated to a fixed point (shared_pool_max_iters 8), unchanged loci skipped, 2-cycles stop on the earlier allocation. 52 single-locus slices byte-identical; GLS cells unchanged (150 + 90 has an empty pool); merged 300 + 90 cell GLS 244 → 308, TCF4 171 → 109. Sim EH replicate rows: EH shows no GLS↔TCF4 transfer (its calls are independent per locus; GLS 300 IRR-capped at −178).
- 2026-11-15: R22 (3626e02, #18 GQ) scored: GQ-only. 0 REPCN/REPCI changes; FILTER LowGQ dropped on 39/40 rows; held-out gate 1 still FAILS (intermediate .762 [.662–.850], normal .810); gate 2 PASS under the #108 rule.
  - Read-length edge sweep (7 loci × 0.6–1.4× read length × 2 arms × 5 seeds), mean |err| at 1.0×, reseq2, EH vs ours: SCA37 1.4/4.0, OPDM 0.8/5.4, HTT 2.2/7.6, C9 1.6/3.8. At 0.8–0.9×: HTT 0 vs 4–6. At 1.2–1.4× native we win (JBS 1.8 vs 8.6). → the main short-read target.
- 2026-11-15: maintainer decision: a single clean spanning long read may call an expanded allele (band-reaching), FILTER=LowSupport. PureTarget NA15850 FXN truth is Coriell 650/1030 GAA (Cellosaurus CVCL_U734); we call ~637/1052, so the PacBio consensus is the outlier.
- 2026-11-15: R24 = d65aaa0 queued, with a TCF4-alone control (gls_ctl, same 10 seeds) for the 40 replicate cells.
  - TCF4 anchored IRRs are identical across conditions (15.8), so part of its +17 at 150 + 90 may not be transfer.
  - PureTarget with documented truth (NA15850 Coriell 650/1030 ±10 %; HG04228 RFC1 ~149 AAGGG): tralala 58/69 (.84) = PacBio TRGT .84, TRGT 0.5 .49. NA15850: tralala in range on all 3 platforms, PacBio outside on all 3. The remaining tralala-only misses are the WS-LR-real targets (NA16202 ×2, ND11494 Vega); fixing them would make it 61/69.
- 2026-11-15: R23 (fab1aa3) regression: 2 expanded truths were called normal by the segment states (DM2 reseq2 sweep-0005, 144,1572 → 144,144; SCA8 reseq2 sweep-0003, 156,783 → 129,156 PASS). Cause: no free segment, so state totals were sums of observed votes and could not reach the expanded coarse allele.
  - Fixed by 02e4266 + 785f323: keep segment states only if every coarse MAP total is within max(radius, segment_cover_frac .25 × total). Both cases are back to R22 (1518 bp, 489 bp, LowGQ;WideCI); 52 slices identical to d65aaa0. Review: ship.
  - Follow-up: an expansion with coarse mass but not the MAP can still vanish → keep coarse points beyond the largest state, plus a solver-level test.
- 2026-11-15: R24 (d65aaa0) GLS/TCF4 replicates, long-allele signed error: TCF4-alone floor +6.5; 150 + 90 TCF4 +17.0 → +16.1 (FAIL ±5), GLS −7.0; 300 + 90 TCF4 +43.8 → +20.0, GLS −48.8 → −25.3. The TCF4 excess is 100 % pool pairs (all other evidence is identical per seed); each pool pair moves TCF4 by 6–10 units. Hypothesis: a self-reinforcing fixed point (pairs imply supra-fragment length → higher expected yield) → joint-likelihood allocation next.
- 2026-11-15: R25 (785f323) scored. The R23 regression is fixed: DM2 sweep-0005 35/445 and SCA8 sweep-0003 45/334 (= R22), the only R23 → R25 changes. Expanded-called-normal rows equal R22 (37, all LowGQ;WideCI, none PASS); the "known regression" label is lifted.
  - R22 → R25: caller changes DM2 11 + SCA8 5 (diverse), 8 on prime3; pack 0; gate 4 131/131. Held-out gate 1 FAIL (intermediate .775, normal .820); gate 2 PASS.
  - MC vector-exact DM2 0 → 6 (kept), summed segment error 5128 → 1164.
  - Next target noted: SCA27B two supra-read alleles collapse to ~120/125 (truth 102/250, 102/352), pre-existing since R22.
- 2026-11-15: WS-1C-b5 (310926d): fine 1-D totals beyond the largest segment state become segment states, so an expansion with coarse mass but not the MAP survives. Synthetic test fails on HEAD (GQ 25 confident normal) and passes after; all local slices byte-identical. Under review.
- 2026-11-15: WS-1C-d (joint-likelihood pool allocation) killed at its gate, nothing committed. The pool is non-identifiable: with k pool pairs, TCF4 and GLS calls grow at the same ~7 units/pair (s4: k = 0/5/12/26 → TCF4 126/155/205/298, GLS 108/146/193/283). Coordinate ascent depends on catalogue order (s4: 159/252 vs 240/169). TCF4 is already off with zero pool pairs (s1/s4/s9 = 85/126/97; EH 88/122/100), so at most 2/6 seeds can reach ±5. The proportional split stays; a prior or new evidence would be needed.
- 2026-11-15: real bug found by WS-1C-d. A locus window holding only pure in-repeat pairs (TCF4 in gls300_s1) calibrates as assay = Amplicon, so initial_locus_motif_weights returns early with no local pairs, while io excluded those pairs from the pool as "local": they vanish. GLS 300 alone: 136 (2 pairs) with a GLS + TCF4 catalogue vs 287 (22) with GLS only. Affects every real catalogue that holds TCF4 → WS-1C-e.
- 2026-11-15: WS-LR-real rebased: 05436e0 (far-flank reprobe with reference-calibrated edge, long reads only) and 60d763c (single-read expanded allele, LowSupport, maintainer decision). PureTarget: NA16202 FXN 49 → 2465/2444, FMR1 NA09237 4548 → 2733, C9 ND14442 2017 → 4328, ND11494 48 → 4747 LowSupport; controls kept; runlr and fullrun byte-identical. Under review.
- 2026-11-15: process: a read-only reviewer ran `git checkout` in the main checkout and orphaned 81af50f (ledger), recovered as d4188fe. Review briefs now forbid checkout in the main checkout.
- 2026-11-15: merged WS-1C-b5 (fa00fc4, 3a62efd): supra-state 1-D totals become segment states that grow only the expandable segment (free segment, else IRR-motif-matched counted segments), within segment_state_cap. All local slices byte-identical; regression slices held; independent review fixes applied.
- 2026-11-15: WS-2A read-length edge (bba9ae3, in review). Root cause at 0.8–0.9×: an enclosing 151 bp read with < 10 bp of flank on each side lost both anchors and became an anchored IRR with purity-inflated length. Fix: an exact non-repeat 5–9 bp end piece anchors it.
  - Edge sweep: 8 slices wrong → exact, none worse; mean |err| native 0.8× .80 → .66, reseq2 0.9× 1.51 → 1.23; 1.0× unchanged (3.46/4.74 vs EH 1.71/2.03).
  - The 1.0× plateau is the hard 10 bp anchor minimum (partials stop at 141 bp; 141–151 bp alleles look identical). EH uses 1–9 bp-anchor flanking reads. A lower threshold hurts ≥ 1.2×, so it needs a probabilistic short-anchor model → next.
- 2026-11-15: WS-1C-e (c1f078c, in review). Pure pairs at a flankless same-motif locus were dropped. Two causes: (a) detect_assay_mode called the TCF4 window Amplicon (only parked pure pairs with fixed ends), now only reads reaching ≥ min_anchor_bp of flank vote; (b) skipped loci (ploidy 0 / Amplicon / Cas9) returned no local pairs while io excluded them from the pool, now they hand pure pairs to the pool.
  - GLS-alone seeds with a GLS + TCF4 catalogue: GLS 300 s1/s4/s9 136/132/112 → 287/270/203 (= GLS-only catalogue); GLS 150 s1/s4 102/128 → 141/165.
  - fullrun, cells, multi and runlr identical.
- 2026-11-15: maintainer decision: a single-read long allele keeps its size call but gets STR_ZYG = indeterminate, str_flags SINGLE_READ_ALLELE and FILTER = LowSupport (review: one somatic/chimeric read must not label a sample affected). WS-LR-real is applying it plus the boundary fixes; WS-2A is applying its review fixes (repeat-internal piece rejection, negative test, file split).
- 2026-11-15: merged WS-1C-e (eb409d7, 9cf9105) after review: assay votes only from reads reaching flank; only ploidy-0 loci lend pure pairs to the pool (an amplicon locus lending would let a same-motif neighbour steal a full mutation's pairs). GLS-alone with a two-locus catalogue GLS 300: 287/270/203 (= GLS-only). 52 slices and regression slices identical.
- 2026-11-15: merged WS-2A (27a7b5d): two exact short flank pieces (5–9 bp, non-repeat, not recurring inside the read) anchor a read enclosing a near-read-length allele; repeat-piece helpers moved to genotype/repeat_piece.rs. Edge sweep: 8 wrong → exact, none worse, CPU unchanged; fullrun VCFs identical. R26 = 27a7b5d queued (GLS sets with two-locus catalogues, edge sweep). WS-2B (probabilistic short-anchor model for the 1.0× plateau) started.
- 2026-11-15: SCA27B supra-read collapse diagnosed (read-only), no rate-model bug.
  - (1) Large alleles: 80–95 % of paired IRRs are parked at other GAA tracts and not harvested; without sinks eta falls back to 1.0 → the total is capped. In model-simulated replicates, 102/250 → 114/132 and 102/352 → 126/156 (matching the benchmark); with full recovery or the true eta, 210–228 and 330.
  - (2) 102/200 is identifiability-limited (insert SD 183, 4–7 spanning pairs; the anchored-IRR rate saturates with length, so equal splits win at a fixed total; EH also calls homozygous).
  - Fixes: sinks (174/174 with GAA sinks); an eta fallback prior when no sinks; ridge-based honest per-allele CIs.
- 2026-11-15: maintainer decision: bundled reference sinks (hg19/hg38/T2T, embedded) used by default, auto-selected by FASTA build; --no-irr-sinks disables. WS-3A implementing; the sim generates the hg19/T2T BEDs.
- 2026-11-15: R26 = 27a7b5d queued with two-locus GLS sets (gls_*_2c), a full-catalogue CAG set (sr_cag_fc, 42 runs) and clinical status-flip scoring (missed / false_exp). R22 → R25 baseline: diverse caller missed 25 / false_exp 2; prime3 caller false_exp 11 (normal truths called expanded on degraded reads) → to inspect.
- 2026-11-15: merged WS-LR-real (f021c7f, 142992a) after two independent reviews: far-flank reprobe (long reads > 1 kb) with a reference-calibrated repeat edge and unique-12-mer rejection; one long-read repeat-like knob; single-read expanded allele with STR_ZYG = indeterminate, SINGLE_READ_ALLELE and LowSupport (maintainer decisions). PureTarget: NA16202 FXN ×2 recovered, FMR1 NA09237 4548 → 2733, C9 ND14442 2017 → 4328, ND11494 48 → 4747 (flagged). runlr 9/10; 52 short slices body-identical (VCF header text only).
- 2026-11-15: R26 (27a7b5d) scored; clean.
  - sr/diverse caller 1 change (ZIC3), pack 2; prime3 0; gate 4 131/131; twin 0/57; held-out caller 5, pack 4.
  - Status flips identical to R25 everywhere. Tuning caller missed 25 / false_exp 2 (pack 19/1); with sinks (b) caller 16/2, pack 10/1; held-out caller 25/1.
  - Gate 1 FAIL (.775/.820), gate 2 PASS.
  - Edge sweep: WS-2A cells improved (OPDM 0.9× 2.0 → 0.0, native SCA3 0.8× 1.2 → 0.2); 1.0× gap unchanged (HTT 7.6 vs EH 2.2).
  - Pooled-catalogue GLS/CAG sets re-running (a sim linking bug). R27 (142992a) queued with long sets and PureTarget.
- 2026-11-15: sr_cag_fc (42 CAG-family runs with the full benchmark catalogue vs single-locus, same reads) confirms WS-1C-e.
  - R25: long expansions collapsed whenever other same-motif loci were in the catalogue (GLS 500 → 156, SCA3 506 → 168, SCA6 500 → 176, SCA7 500 → 133, DM1 500 → 135, ~20 more). Every real-catalogue run before R26 was affected.
  - R26: exact single → full 90 → 90; the remaining changes are mostly small upward shifts (SCA17 520: 145 → 464). EH is catalogue-independent (144 → 144).
  - GLS two-locus: GLS 300 alone −157.7 → −17.8.
  - New: arm b (sinks) + full catalogue misses HTT 13/40 → 13/33 on 5 runs (arm a already missed them) → slices requested.
- 2026-11-15: WS-2B candidate 64eeba6 (NOT merged): anchored-IRR placements weighted by a flank-vs-repeat base likelihood, so 1–9 bp flank pieces carry length information (knobs weak_anchor_base_err .01, weak_anchor_chance_base .03).
  - Edge sweep (the tuning set): 1.0× mean |err| native 3.46 → 2.14 (EH 1.71), reseq2 4.74 → 3.03 (EH 2.03); ≥ 1.2× 4.38 → 4.03; five ≥ 1.1× cells worse by > .5 (SCA3 native 1.4× consistent).
  - fullrun exact 21 → 24/51.
  - Overfit risk (chance floor tuned on the scoring set) → fresh-seed edge sweep, held-out gate 1 and status flips requested before merge; independent review running.
- 2026-11-15: HTT 13/40 full-catalogue "misses" are not a sinks/catalogue effect (sim correction: the R25s baseline was missing); all arms call al 24/44 vs truth 24/51, the read-length-edge undercall.
  - Out-of-sample check of WS-2B candidate 64eeba6 on these slices (not used for tuning): hg38 60x AL 132 → 153 (exact), 30x 132 → 150 (−1 unit), 15x unchanged (93, LowSupport); single = full catalogue.
- 2026-11-15: WS-2B robustness. weak_anchor_chance_base 0.01 / 0.03 / 0.1 → 1.0× native 2.14 / 2.14 / 2.20, reseq2 3.17 / 3.03 / 2.89, ≥ 1.2× 4.06 / 4.03 / 4.01: flat, every value beats 2A, and it degrades only from 0.25 up.
  - SCA3 native 1.4× "miss" is seed-level: signed +1.8 → +1.6, driven by s3 (219 → 204); the interrupted-tail hypothesis is rejected (pulling reads carry no flank evidence).
  - The "flat edges" ablation loses most of the gain (0.8–1.0× 1.81, ≥ 1.2× 4.46), so the flank-piece weighting carries the improvement.
  - Fresh-seed edge2 (seeds 20261400+s) and held-out C2B are queued on the cluster.
- 2026-11-15: merged WS-3A (1837362, a0c043e, 5fa2110) after review: bundled reference sinks (hg38 827, hg19 824, T2T 851 tracts; cluster hg38 body-identical to local) used by default; build from chr1/1 length; --no-irr-sinks / --irr-sinks precedence; ##tralala_sinks= header + JSON irr_sinks; honest off-labels (stream, long-read, fastq); staleness = motif-set sha256, checked by a Rust unit test.
  - VCF/JSON/TSV bodies are unchanged on the region-FASTA slices (unknown build).
  - Full hg38: gls300_s1 287 with or without sinks; SCA27B _full 174/174. runlr 9/10.
- 2026-11-15: C2B reference (64eeba6, not merged) on the cluster.
  - Held-out gate 1 intermediate .775 → .787, normal .820 → .830 (still FAIL); gate 2 PASS.
  - Diverse caller missed 25 → 19 (HTT 13/40 4/5, FXN 100 ×2, DM2 18/75); sr_cag_fc HTT missed 5 → 1; exact net-neutral (338/1048 changed).
  - Regression on degraded reads: prime3 pack missed 1 → 6 (harsh 100-unit expansions pulled to ~70) plus RCPS 10/15 → 8/13.
  - C2B2 must gate on these slices (requested). edge2/3 re-running after an ivybridge SIGILL failure.
- 2026-11-15: R28 (5fa2110, bundled sinks default) verified exact: R28a == R27p (R27 + bundled-equivalent BEDs) and R28n == R27a on diverse/prime3/gate4/twin with 0 changes; == R27s too. Header auto-detects bundled:hg19/hg38/t2t. Held-out: R28 = R26s.
  - Sinks on vs off within R28 (diverse): caller missed 25 → 16, pack 19 → 10 (SCA27B ×7, FXN 100 ×2 fixed).
  - Gates: 1 FAIL (.775/.820), 2 PASS, 4 131/131.
- 2026-11-15: C2B out of sample (fresh seeds edge2 / edge3), mean |err| EH / R26 / C2B:
  - edge2 native 1.0× 1.74 / 2.74 / 1.77; reseq2 1.0× 1.71 / 4.37 / 2.86; edge3 (FMR1 / FXN) reseq2 1.0× 1.80 / 5.80 / 1.90.
  - Losses at ≥ 1.1× (HTT reseq2 1.0× 5.2 → 7.0, the clearest).
  - FMR1 gray-zone pulls are pre-existing (EH 5/68, R26 8/70, C2B 9/70).
- 2026-11-15: sim harness fixes: score.py long gave single-tech cases a fake missing row for the other tech (lr2n/lr2o/lrfd rates were halved for every caller alike; comparisons stand; sim #110). The pack arm wrote no calls on lrfd/lrx (multi packs dir).
  - Real finding: lrfd FXN fdel-left25 HiFi 9/99 called 9/9 by R26/R27/TRGT (LongTR/TREAT get it) → slices requested.
- 2026-11-15: C2B2 (91a1bc4, not merged): WS-2B review fixes (phase-consensus repeat alternative so an interruption counts once; FR-derived strand; quality-aware per-read chance c = max(e, off)/3; weak_anchor_chance_base removed; right-anchored, unknown-strand and FMR1 all-phase tests).
  - fullrun exact 21 → 25/51; edge 1.0× native 2.03 / reseq2 3.17; HTT 13/40 30x/60x 150.
  - FAILS the harsh gate: FRDA 19/100 → 64 (below the pathogenic 66; R26 84, 2A 78); OPDM, EP400, JBS and DM2-pack below R26; controls 10/11 identical.
  - Root cause: genuine junction reads with harsh flank errors fail to anchor, and the expected-count model reads the deficit as a shorter allele; the old purity window masked it. → WS-2C (classification efficiency).
  - C2B2 is queued on the cluster as a reference only.
- 2026-11-15: C2B2 (91a1bc4, reference) on the cluster: FIRST held-out gate 1 PASS on both arms: intermediate .775 → .800 [.713–.887] (marginal), normal .820 → .830; gate 2 PASS with 0 excused.
  - Tuning exact caller 418 → 420; diverse missed 25 → 19; prime3 pack missed 1 → 2 (C2B 6); sr_cag_fc HTT missed 5 → 1.
  - Harsh rows still below R26 (FXN 84 → 66, at the pathogenic line).
  - edge2 reseq2 1.0× 4.37 → 2.43 (EH 1.71); edge3 ≥ 1.0× equals or beats EH.
  - HTT loses: reseq2 0.9× 3.2 → 6.4, 1.4× 6.6 → 10.6.
  - FMR1 gray zone unchanged (9 vs R26 8).
  - Not merged: WS-2C (harsh) and the HTT cells must pass first → C2C.
- 2026-11-15: WS-2C (harsh-read efficiency) killed, no commit. The diagnosis was falsified: missing anchors are not the driver at FRDA (anchored-IRR efficiency ~0.9; even 0.5 recovers only 1.6 of the 2.6 nats needed).
  - The short pull comes from spanning pairs: across the 18 c2b_regress slices, true locus-crossing fragments are 605 vs 496 predicted (+22 %), fragment-start density is 0.060 vs 0.051/bp centre vs haplotype ends, and ~15 % of fragments are unmarked duplicate families.
  - LL at FRDA: 64 −357.27, 66 −357.30, 100 −363.09.
  - R26's higher harsh calls came from a spurious upward push. → sim-realism questions sent (haplotype edge truncation vs the caller's depth window, unmarked PCR duplicates, real-data check).
- 2026-11-15: sim realism verdict (sim research agents).
  - (a) Haplotypes are flank 2000 + repeat + 2000. native_basic is flat. reseq2/prime3 ramp toward the repeat (1.03 → 1.23 × N/L at −200 bp, tracking local GC, r = .32; ReSeq2's GC model is not disabled by --refBias no). The caller's depth window (~150–1400 bp) avoids edge truncation but sits ~5 % below the near-repeat density.
  - (c) Local-density crossing excess: reseq2 normal +7 %, prime3 harsh +17 %, native +1 %, real CHM1/CHM13 −2 % → a sim artefact.
  - (b) ReSeq2 writes NB-drawn identical fragment copies unmarked (15–19 % of fragments in families; real CRAM 2.6 %, flagged). The harness will markdup for all callers; tralala already skips 0x400 in WGS mode.
  - Marked-duplicate sets (sr_dup, prime3_dup, heldout_sr_dup) are running with EH / R28 / R28n / C2B2; a --noBias GC-ramp experiment is running. The WS-2B merge decision waits on these.
- 2026-11-15: GC-ramp experiment (sim, $W/nobias_test).
  - --noBias removes all GC dependence, and with it the duplicate families. ReSeq2 2.0.3 has no GC-strength knob, and a 10 kb flank doesn't help.
  - Decision (sim): keep ReSeq2 GC bias and markdup duplicates in the harness. The residual reseq2 crossing excess vs local density is +3 % overall / +6 % at GC-rich loci (real −2 %), a small known sim-side short pull at HTT/FMR1/FXN-type loci.
  - v0.3 follow-up: measure a real genome-wide GC curve and damp ReSeq2's in the harness if it is steeper.
  - WS-2B is to be judged on the marked-duplicate sets.
- 2026-11-15: marked-duplicate sets (sim, harness markdup).
  - EH ignores 0x400: its calls are identical marked vs unmarked.
  - tralala bug: markdup flags genuine pure in-repeat pairs parked at one paralogous tract (degenerate coordinates), and the WGS 0x400 skip drops them, in every real markdup'd BAM. Native arm 81/430 genotypes change (OPDM 24/500: 440 → 266); diverse missed R28 16 → 20, pack 10 → 14 → WS-4A (keep in-repeat 0x400 reads).
  - Held-out on marked reads: R28 .775/.830 FAIL; C2B2 .800/.830 PASS.
  - c2b_regress marked: R28n FXN 84 → 96 (toward truth 100), C2B2 66 → 69. C2B2's harsh pull is real, not a duplicate artefact (my hypothesis falsified).
- 2026-11-15: WS-2D (HTT under C2B2), no commit. Root cause: weak_anchor scores mate ends against the read's own phase consensus, so HTT's body literal and CCG tract (and DM2/SCA8 second motifs) earn false flank credit (one read pinned HTT at 144 vs 168, 5.8 nats). A body-aware alternative fixes HTT partly but SCA8/DM2 overshoot, since multi-segment loci need segment-aware placement.
  - Decision: scope WS-2B's weighting to single-repeat-segment branches; multi-segment branches keep 2A placement until segment-aware placement exists → ws-2b-scoped.
- 2026-11-15: WS-2B scoped (d363f23, branch ws-2b-scoped on 91a1bc4, not merged): weak-anchor weights only on single-repeat-segment branches (interruptions allowed); multi-segment branches use the exact 2A placement.
  - HTT / DM2 / SCA8 identical to 2A (70/70 HTT VCFs).
  - Edge 1.0× 2A 4.10 / C2B2 2.60 / scoped 2.96; ≥ 1.2× 4.38 / 3.97 / 4.06.
  - fullrun exact 25/51; c2b_regress unmarked net 15 units better than C2B2.
  - Loses the C2B2 HTT 40 fix (30x/60x 132) and SCA37 gains (multi-segment).
- 2026-11-15: WS-4A (c090b7b) review: depth counting duplicates inflates rho for deduplicated spanning/partial reads (alleles of 150–400 bp pushed longer, ≈ (k−1)·16 bp). Fix in progress: dup_scale applied only to in-repeat rate terms, purity checked before alignment, long reads excluded, optical IRR dedup deleted for consistency.
- 2026-11-16: lrfd (flank-deletion stressor) per case, R26 → R27: right-flank deletions recovered on HiFi and ONT (FXN right25/50 9/9 → 9/99); LEFT-flank deletions missed on HiFi (FXN left25/50 9/99 → 9/9; C9 left 2/92 → 2/2, 5/92 → 5/5); ONT left mostly recovered (C9 4/93, 2/94; SCA27B 449/450). Same in pack mode, so shared code → WS-LR-2. (Slurm had held R27's last 15 lrfd tasks; released by the sim.)
- 2026-11-16: R27 (142992a) long scored (fixed harness #110; absolute rates now real).
  - lrfd: 53/64 newly exact, 0 lost; HiFi very_long 1.00 (LongTR .25), HiFi expanded .857 (= LongTR), ONT expanded .786. Remaining misses: the left-flank cases (WS-LR-2).
  - PureTarget documented truth: R27 .88 (61/69) vs PacBio TRGT .84, TRGT 0.5 .49 (NA16202 ×2 and ND11494 rescued).
  - HG002 unchanged 45/47 (pad 5), 46/47 (pad 15). lr2n: 1 genotype ±1 unit (FRA7A 1667 → 1668); lr2o, lrx 0 changes.
  - Standings: lr2o ONT expanded .952 (best); ONT very_long .26 vs strkit .62 / straglr .52 (within 10 % 1.00, signed −0.39) = small unit misses, the clearest long gap. lrx cas9 best (1.00 / .983 / .976). Amplicon very_long .571 best but signed −381 (≈ 40 % far undercalls) = the second gap.
- 2026-11-16: WS-4A second round, 4995797 on ws-4a-dups (dup_scale on in-repeat terms only, dedup rho, purity before anchoring, long reads unscaled, optical IRR dedup deleted, depth helpers in genotype/flank_depth.rs).
  - Marked vs unmarked within 2–5 units on 130–290-unit alleles (sampling noise; collision-only sim flags vs true PCR copies behave differently). Emulated 30 % PCR copies: SCA27B +7 (c090b7b) → +1.
  - fullrun byte-identical; runlr 9/10. Re-review running.
- 2026-11-16: sim session restarted as tralala-sim-df. bih-hpc is unreachable (ssh timeout; the user must restore VPN/login access); new cluster work is blocked.
  - lr2n cas9 cases were never simulated (align mismatch in the v2 rewrite); lr2n is now scored with --kinds wgs.
- 2026-11-16: merged WS-4A (65fb5e8, 677ff97, 2b4710d) after two reviews: duplicate-flagged templates are classified normally but keep only in-repeat evidence; dup_scale applies to in-repeat rates only; the optical IRR dedup and dead flowcell coordinates are deleted; pcr_dup_fraction_min is configurable.
  - Unmarked fullrun byte-identical; runlr 9/10.
  - Marked vs unmarked within 2–5 units (sampling).
- 2026-11-16: C2C assembled = WS-4A + scoped WS-2B (281d560, branch c2c); check.sh passes; unmarked output = scoped WS-2B.
  - On the marked c2b_regress_dup slices (pack REPCN; WS-4A alone → C2C): FRDA harsh 81 → 65 (truth 100, pathogenic ≥ 66), JBS 91 → 82, others equal or similar. The WS-2B single-segment weighting still pulls harsh FRDA below the pathogenic line.
  - Cluster validation is blocked (bih-hpc unreachable).
- 2026-11-16: WS-LR-2 (9500cf2): left-flank far-reprobe fixes (12-mer guard scans from the corrected boundary; 30 bp piece-tail fallback). lrfd FXN left25/50 HiFi+ONT and C9 left25/50 all exact; PureTarget 11 slices identical; runlr 9/10; fullrun identical. In review.
- 2026-11-16: cluster back.
  - lr2o very_long misses are a systematic −1 unit at ~1667 on ONT (FXN, GLS, ZNF713, GIPC1, LRP12, TBC1D7; strkit exact) → WS-LR-3 bug A.
  - lrx amplicon very_long far undercalls are long-allele dropouts: 9–17/500 reads span the long allele under the sim's (unfitted) PCR length bias, and a fraction-based support filter drops them → WS-LR-3 bug B; the sim will fit alpha before amplicon very_long gates.
  - Sim harness audit: 8 fixes in review (gate 2 PASS on zero compared cells, cas9 missing count, silent no-calls, male chrX truth, ...); an HG002 rescore follows.
  - C2C queued vs R29 = 2b4710d.
- 2026-11-16: merged WS-LR-2 (577d05a) after review (ship): the far-reprobe 12-mer guard scans from the corrected boundary (FXN 16-A left flank); separated-stretch fallback on the 30 bp piece tail (C9). lrfd left-flank FXN/C9 HiFi+ONT exact; PureTarget, runlr and fullrun unchanged. Noted: whole separated pieces > 64 bp can never match the 64-bp Myers probe (pre-existing; the tail is then the only path).
- 2026-11-16: amplicon PCR length bias can't be fitted from the literature (Mangin 2021 size-selected; the TCF4 ONT study gives histograms only); real expanded alleles are always visible, so alpha 5e-5 (~3–4 % long reads) is likely too strong. Decision (sim): lrx amplicon very_long is a report-only STRESS cell, not a gate; the frozen set is unchanged; post-PCR size selection modelling is proposed. The caller-side fix (absolute support instead of a fraction floor) remains WS-LR-3 bug B.
- 2026-11-16: R30 (577d05a) verified on the cluster. lrfd +8 exact, 0 lost (both arms): HiFi expanded .857 → 1.000 (LongTR .857), ONT expanded .786 → .929 (LongTR .750). lr2n/lr2o/lrx 0 changes; HG002 45/47 and 46/47; PureTarget .88; short 0/1048 vs R29, gate 4 131/131.
- 2026-11-16: R29 (2b4710d, WS-4A) verified: unmarked 0 changes vs R28; marked missed = unmarked (sr_dup caller 20 → 16 = unmarked 16, pack 14 → 10; heldout_sr_dup 15 → 13, 14 → 10); marked-vs-unmarked genotype diffs 407 → 260 of 1048. Gate 1 .775/.820 FAIL as R28. (The sr_cag_fc R28 baseline was never run, so its "0 → 5" is an artifact.)
- 2026-11-16: C2C (281d560) NOT merged: held-out gate 1 .787 [.700–.875] FAIL (C2B2 was .800); edge3 FMR1/FXN identical to the base (the scope excluded them); edge2 single-segment gains kept (reseq2 1.0× 4.37 → 2.89); harsh FXN 67 / JBS 82 marked. Status flips no worse.
  - → WS-2B per-junction scoping (weights at a junction whose adjacent segment matches the read's motif family).
- 2026-11-16: WS-2B per-junction scoping (653f92d, candidate). FMR1/FXN were excluded by d363f23 (FMR1 pack body + empty fixed segments; FXN (GAA)n(GAAGGA)n); now weights apply at a junction whose adjacent segment matches the mate's motif family.
  - Edge single-motif loci = C2B2; 1.0× 2.81 (C2B2 2.60, 2A 4.10); HTT reseq2 within 2A, native +0.6 at 1.2×/1.4× (single-seed ±1).
  - FRDA/JBS harsh unchanged (65/82). The remaining short pull comes from spanning-pair (−4.8 nats) and expected-count (−5.1) terms, previously masked by 2A's spurious purity-window push.
  - → WS-2E: profile out a per-locus rate scale (depth calibration) as a nuisance parameter.
- 2026-11-16: WS-LR-3 (163ac99, aa4f277, branch ws-lr-3, in review).
  - Bug A (ONT −1 at ~1667): count-dependent spread pulled toward shorter counts (~κ²·c ≈ −0.96 ONT). Fixed by spread at the cluster median, a slip-aware centre (long_stutter_per_unit .002, expansion share .6) and a MAD cap on somatic spread (ZNF713 false far-flank reads). lr2o 9 misses → 1667, TBC1D7 → 1673; controls, lr_slices1 and PureTarget unchanged.
  - Bug B (amplicon dropout): soft EM starts let a 96 % majority own the minority's median (hidden ~3.7 % floor). Fixed by a hard largest-gap start plus explicit configurable floors and small-allele distinctness checks. 16/23 dropouts recover exactly; the 7 DM2 cases are misaligned to chr17 (alignment, not the caller). Stutter + chimera test stays homozygous.
- 2026-11-16: WS-2E killed (no commit). The model already integrates a common rate scale (Gamma-Poisson φ .04); the count term is within ±0.34 nats on 24 slices, and φ 0.0001–0.5 moves FRDA only 65–66.
  - The driver is the class SHARES: crossing obs/exp 1.18–1.34 (failing) up to 2.3 (controls); flanking partials 0.56–0.91 including native HTT.
  - → WS-2F: class-leak/rate audit against truth geometry.
- 2026-11-16: WS-LR-3 review: HOLD. Three probe-confirmed regressions:
  - broad mosaic minority folded into the normal allele (incl. Cas9/PureTarget);
  - 2 broad expanded reads dropped while 1 is called;
  - amplicon duplicate PCR chimeras become a false het (20/85).
  - Also: the MAD cap zeroes somatic spread for modal-plus-tail clusters; long_min_allele_reads ≥ 1 validation is missing.
  - The slip-aware centre is a simulator fit (always pulls down) → delete it; keep the fixed-SD change. Fixes in progress.
- 2026-11-16: WS-2F killed (no commit). The caller's crossing/partial rate formulas match the empirical inserts on every slice. Classification leak: ~11 % of harsh partials are dropped (no flank anchor at ~10 probe errors), a minor count effect that doesn't move expanded calls (the partial share is length-flat above ~132 bp).
  - The excess crossing fragments are in the SIMULATED reads: vs each haplotype's own density and inserts, true crossing is 1.16× overall and 1.48× on expanded alleles.
  - Sim fragment placement on expanded haplotypes is suspected (reference-coordinate lift or density from the reference length); investigation requested. This decides between WS-2B (C2B2 model) and R26-style calls.
- 2026-11-16: WS-LR-3 review fixes (fd04620): mosaic one-sided minorities form alleles, ≤ min-read minorities skip the small-allele check, amplicon minority plausibility via the PCR length model, MAD cap only with ≤ 20 % outliers, slip-aware centre deleted.
  - lr2o 9 misses stay 1667; amplicon 16 recoveries kept; PureTarget and fullrun identical.
  - lr_slices1 9 → 7/10 (CBL/FRAXE 1668 = what the reads show; the sim slips upward). Re-review running.
- 2026-11-16: INCIDENT: a read-only reviewer ran `rm -rf ~/work/tmp/cdbg` and deleted the shared test tooling (fullrun/runlr/regress/dupreg/cells/multi scripts, baselines, fa/ region FASTAs, bin/ binaries, build dirs, and four detached worktrees incl. c2c's checkout). Commits and branches are safe (c2c = 281d560); data slices under ~/work/tmp/* are intact. Tooling is being rebuilt; review briefs now forbid deleting anything outside the reviewer's own temp worktree.
- 2026-11-16: sim verdict on the expanded-allele crossing excess: not reproduced. Per-start-position expectation with each haplotype's own inserts: native long 0.93, reseq2 long 1.16 (z ≈ 1.5), prime3 harsh 1.06; FXN at expectation.
  - Code trace: fragments are drawn on the assembled haplotype (no reference-length/coordinate step); GC of crossing = other fragments. No sim change.
  - WS-2F's 1.48× was likely an expectation-computation error, so the short pull is caller-side.
  - Real platform property: reseq2 insert SD 172 with a long tail vs native 50 → WS-2G tests whether the caller's insert profile under-represents the tail (crossing at 300–900 bp).
- 2026-11-16: WS-2G killed (no commit): the caller's insert survival S(300–1000 bp) matches or exceeds the empirical TLEN tail (FRDA .700/.241/.040/.003 vs raw .693/.237/.037/.003 at 300/500/800/1000).
  - Conclusion: the residual reseq2 crossing excess (1.10–1.16, native ~0.95, real −2 %) is ReSeq2 GC behaviour; single harsh slices (~9 crossing fragments) are noise-dominated.
  - WS-2B is judged on many-seed cluster stats → C3 = 653f92d (per-junction) queued vs R30. Merge criterion: held-out gate 1 ≥ .80 both arms, no new missed expansion, edge3 gains present.
- 2026-11-16: merged WS-LR-3 (16fa2fb, abff07b, c888105, a52204c) after three reviews. NOTE: the first commit's message still says "slip-aware centre"; c888105 removed it, and the long-allele size now uses only the fixed spread at the cluster median.
  - Amplicon minorities: a one-sided mosaic forms an allele; duplicate PCR chimeras (≤ 3 identical-length reads under 2 %) are rejected; few-read (≤ 2) alleles beside a better-supported allele get LowSupport + SINGLE_READ_ALLELE + indeterminate + capped GQ; the MAD cap applies only with ≤ 20 % outliers.
  - lr2o 9 misses → 1667, TBC1D7 1673; lrx amplicon 16/23 dropouts recovered exactly (7 DM2 misaligned to chr17); PureTarget and short-read output identical.
  - lr_slices1 9 → 7/10 (CBL/FRAXE 1668 = what the sim reads show).
- 2026-11-16: the sim's native long-read stutter (per_unit .002, expansion share .65) is fitted to REAL HG002 Revio (JSD .0007, sim #65), so real reads over-read very long alleles by ~+1 unit (~+0.1 at 200 units). The slip-aware centre removed in review is therefore principled → restoring it with the HG002-fitted defaults (ws-lr-3b).
  - DM2 amplicon long reads align to chr17 (minimap2_amplicon); the sim is checking whether that is realistic aligner behaviour (then the caller should fetch by motif).
- 2026-11-16: C3 (653f92d, per-junction WS-2B) NOT merged: held-out gate 1 .787 [.700–.875] / .840 (R30 .775 / .820) FAIL; 3 new prime3 misses (SCA8 mild 51/72 → 66/67; OPDM harsh 30/100 → 30/82).
  - Gains: diverse caller missed 16 → 11, held-out 13 → 11, sr_cag_fc 5 → 1; edge3 FMR1/FXN 1.0× native 4.80 → 2.30, reseq2 5.80 → 3.10; marked ≈ unmarked.
  - Gate 1 is stuck ~1 genotype below the bar → requested tuning-set intermediate miss rows + slices for a generic fix.
- 2026-11-16: merged ws-lr-3b (slip-aware long-allele centre restored, knobs long_stutter_per_unit .002 / expansion share .65 fitted to HG002 Revio; at most one slip per read): lr_slices1 7 → 9/10 (CBL/FRAXE 1667); lr2o, lrx, PureTarget and short-read output unchanged.
- 2026-11-16: R31 (a52204c) scored. lr2o ONT +44/−4 exact; lrx amplicon +18/0; lrxs +1; lrfd +2/−1; PureTarget .88; short 0 changes.
  - REGRESSIONS: lr2n HiFi very_long .92 → .74 (17 lost; R31 lacked the slip centre, restored in e5be8d6 → R32 queued); real HG002 ONT 45 → 44 exact with 1 new false het (minority-allele logic suspected; slice requested).

## 2026-11-16 — WS-LR-4 merged (662b441, 2e54cf5)
- Fix: a far-flank reprobe hit must leave >= `flank_reprobe_min_flank_bp` (new ShortModelParams knob, default 8) read bases between the repeat boundary it places and the probe, on both sides. Root cause: FRA7A_ZNF713's right flank is ~90% GCG from ~55 bp out, so the 192 bp probe matched inside the repeat of truncated ONT reads (4395 and 22214 bp reads), always with a 0 bp gap. Real hits on the gate sets had >= 17 bp.
- Gates: lr2o ZNF713 ALLR 12-14,367-1668 -> 12-14,1666-1668 (REPCN 13/1667 unchanged). Other 11 lr2o_vl cases, 18 lrfd cases and 11 PureTarget slices unchanged. Short-read fullrun byte-identical. runlr 9/10 on the rebased head, identical to d7e6a6d per case.
- Review: ponytail-review said ship. Finding 1 (no test for the left guard) was fixed by 2e54cf5.
- Gate-1 analysis (C3 tuning intermediate): misses are concentrated where the long allele >= read length. <150 bp 103/104; 150-174 bp 4/14; 175-210 bp 1/6; FGF14 0/4. In that band the caller CI is 151-300 bp. Held-out reseq2 aggregates (sealed): <150 60/64, >=150 2-3/17. WS-2H started on this band. The sim is building a fresh-seed band set (~/work/tmp/band_slices/, seeds 20261600+).

## 2026-11-16 — R32 (3b10544) results
- Long sets, R30 -> R32, caller arm (pack arm in brackets), newly exact / lost: lr2n +3 (2) / 0 (R31 had lost 17); lr2o +44 (46) / 0 (R31 lost 4); lrx +18 (17) / 0; lrxs +1 / 0; lrfd 0 / 0 (R31's CANVAS_RFC1/SCA27B changes are gone).
- PureTarget ok .88, unchanged. HG002 HiFi 45/47 at pad 5 and 46/47 at pad 15, unchanged. HG002 ONT still 44/47 and 45/47, with 1 false het (HFG_HOXA13-II); WS-LR-5 is working on it.
- Verdict: the restored slip centre fixes R31's lr2n regression. R32 is the best long-read rung so far. The next long run takes WS-LR-4 + WS-LR-5.

## 2026-11-16 — HG002 ONT false het was a harness artefact
- The sim harness cut the HG002 ONT loci BAM with one `samtools view` over overlapping ±10 kb windows without `-M`, so 134/5496 records were repeated (HOXA13-I/II/III among them). The HOXA13-II "minority" was one flank-misanchored read written 3x. PureTarget, HiFi HG002 and twin-real were not affected. The harness now uses `-M`.
- Re-run on the clean BAM, pad 5: R20, R30 and R32 HiFi and ONT are all 45/47, with 0 false hets. Pad 15: all six runs are 46/47 exact and 47/47 within 1. R32 is now clean on real data.
- ws-lr-5 (f251d6f): the long-read genotyper drops repeated identical records (name, flag, start). This is kept as robustness for real data that arrives this way. It is in review.

## 2026-11-16 — WS-LR-5 merged (1b02094, d7f714e)
- The long-read genotyper drops repeated identical records (qname, flag, pos0) before the depth cap, and scales flank_depth by the kept share. Long-read amplicon/Cas9 calls go through genotype_long_locus too, so they also get this. Short reads are untouched.
- Review: ship. Finding 1 (every locus copied its reads even when clean) is fixed in d7f714e: duplicates are found first, and clean loci copy nothing.
- Gates: HOXA13-II is 12/12 (36/36 bp) on both the 3x and the clean slice. runlr 9/10. lr2o_vl, lrx, PureTarget and hg002_slices VCFs identical; short fullrun byte-identical (agent run on f251d6f). check.sh full passes.

## 2026-11-16 — R33 (d7f714e: WS-LR-4 + WS-LR-5) results
- Long sets, R32 -> R33, both arms: lr2n +1 exact / 0 lost (likely ZNF713). lr2o, lrx, lrfd, lrxs: no change.
- PureTarget ok .88 (59/69 in-band; PacBio in-band .86), unchanged. HG002 pad 5: HiFi 45/47, ONT 45/47, and the old 3x ONT BAM 45/47 with 0 false hets (repeated-record drop works). Pad 15: 46/47 for all, 0 false hets.
- Verdict: R33 is the best long rung, with no losses vs R32, R30 or R27. Long-read work is done unless new data says otherwise. The open item is gate 1 (short-read intermediate), via WS-2H on the sub-150 band set.

## 2026-11-16 — WS-2H: band hypothesis falsified (no code)
- Ideal simulated caller (knows the short allele, perfect read classes, Poisson; uses in-repeat counts, spanning-pair inserts, partial overhangs and the absence of enclosing reads) on the fresh band set: 58.3/756 (7.7%) exact, vs C3 at 59/756 (7.8%), with EH at 5-10%. Above read length the size information is not in 2x150 data. Insert sd is ~50 bp native and ~150 bp reseq2, giving ±5-7 CAG units; in-repeat reads are 0.1-3 per allele. No band work.
- Sub-150 misses (130 slice-arms): 108 have the long allele at 131-150 bp. With no enclosing read the likelihood is flat, and the call sits on the longest partial. v2 got 0 exact, C3 56 (C3's mechanism; above the ideal caller's 0.16-0.36, partly because the sim places truth at 49 units, the top of the flat region).
- A second mechanism: at <=130 bp, partials reach the far flank with fewer than 10 anchor bp, and flank bases that look like the repeat are counted as repeat, which pushes calls up (SBMA 35/35 -> 35/38-40, ZNF713, FRDA +1-2). Ceiling ~8-12/180. WS-2I (trailing-flank partial signal) is branching from C3 653f92d.
- Machine load: the oracle at -P 12 x 3.5 GB nearly exhausted RAM. It was stopped; agents are now capped (see memory local-resource-caps).

## 2026-11-16 — R34 (94a8221 = C3 + WS-2I 785c056 + integration) results
- Held-out gate 1 PASS on both arms: intermediate .800 [.713-.887] = 64/80, normal .840. Marked: .800 / .850. Gate 2 PASS; gate 4 131/131. The one flip vs C3: the class-3 held-out miss (pure CCG, long -2, 120-129 bp) is now exact. Classes 1 (het->hom, <120), 2 (GGC/GGA, long -1) and 4 (pure CTG, long +2) still miss.
- NEW clinical false call: prime3 mild PRTS_ARX 12/12 -> 12/21 (caller both arms; pack marked 12/20), from a single trailing partial. It matches the review's must-fix (the trailing-flank weight is not clamped at short_floor_eps). C3 prime3 blockers remain (SCA8 mild pack 67/67, OPDM harsh pack 30/86).
- c2b_regress identical; band sub150 +2/+1/+3/0; edge2/3 >= C3 except one cell; long output 1188/1188 identical to R33; HG002 and PureTarget unchanged.
- Not merged: needs the clamp (WS-2I fix 1 + tests), PRTS_ARX back to 12/12, and an explanation or fix for the C3 prime3 blockers. Gate 1 margin is a single genotype.

## 2026-11-16 — seed10 (10 fresh seeds, sr/diverse intermediate grid, long < 130 bp)
- Below 120 bp, tralala is at noise level: reseq2 EH .989 vs caller .983 / pack .969 (R34); native .998 vs .995.
- 120-129 bp is systematic: reseq2 EH .983 vs caller C3 .783 / R34 .817; native EH .967 vs .733 / .767.
  - NIID_NOTCH2NLC 22/41 (GGC body with GGA interruptions): 5-6/10, with the long allele undercalled by 2-8 units.
  - CCD_RUNX2 14/19: 4-6/10, mostly het->hom.
  - Minor: TCF4, AFF3, EP400.
- WS-2I unclamped-veto signature on the pack arm: reseq2 long+1 went 3 -> 11 (FRDA 19/34 -> 19/35, DM1 19/35 -> 19/36).
- Actions: the WS-2I agent fixes the clamp and adds the FRDA/DM1/ARX gates; WS-2J (new, from 785c056) works on NOTCH2NLC/RUNX2.

## 2026-11-16 — WS-2I re-review; Q-recalibration A/B; WS-2J done
- WS-2I 04d82ce re-review, must fix: `far_tails_weighed` disables R10's posterior median on nearly every simple branch. On 1,119 local slices it gains 8 exact calls but loses 2 (C9 edge 0.9, 132 -> 126) and pushes 6 undercalls further from truth. Sent back with an evidence-based gate and an allele-distance gate across all local slices.
- Sim Q-recalibration A/B (tuning only, every reseq2 base Q -6): EH is Q-invariant. R34 caller intermediate .863 -> .825 (C9orf72 13/25 -> 13/24, long allele exactly at read length); 37-43 calls change. So tralala IS Q-sensitive. Base emissions use per-base Q (`qual_emission_ln` in base_dp, motif_switch, unit_viterbi_ext), which corrects my earlier claim. WS-2L (an emission-Q cap or overconfidence knob, gated on sr vs sr_q6 stability) is queued after R35.
- WS-2J (ws-2j-120: 31c6961, bb9036d):
  - NOTCH2NLC root cause: the indexed-BAM mate rescue skipped locus reads with MAPQ < 10; the streaming path had no such gate. The paralogous flank gives the anchors MAPQ 0, so their long-allele mates at the chr7 CCG tract were never recruited. The fix brings indexed/streaming parity to 37/37 seed10 and 467/467 band slices. No sink change was needed.
  - RUNX2: a partial whose tail closes every counted variable segment (fixed pack segments) is scored as enclosing.
  - seed10 misses: NOTCH 0 -> 7/9 per arm; RUNX2 pack 2 -> 10/10; caller 3 -> 10/37, pack 2 -> 17/37, no new misses.
  - Costs: c2b 8 -> 10 FAIL (ctl NOTCH harsh 22/40 -> 22/39, truth 41); HTT 73/73 pack 78 -> 80, caller 85 -> 86/87 (flat likelihood; both wrong; now matches streaming).
  - In review.

## 2026-11-16 — R35 candidate sent (r35-candidate 6c696fb)
- Contents: c3i-candidate + ws-2i-trailing 5b09605 + ws-2j-120 af57635. Merge conflicts resolved in favour of WS-2I's far-tail gate; the dead `FlankingPartialFrag.anchored_left` was removed (replaced by `from_seg0`).
- Choice: 5b09605 (median kept unless a partial truly bounds the allele) over 04d82ce (branch-shape gate). On 1,119 local slices, 5b09605 moves 14 slice-arms further from truth vs 04d82ce's 20; exact 297/80 vs 299/84. Held-out was not used to choose between them.
- Local checks: check.sh full passes, runlr 9/10, fullexact 26/51, seed10 RUNX2 pack 6/6 and NOTCH2NLC 2/2 spot checks exact.
- WS-LR-6 (4ef9811, DM2 amplicon off-target recruit; x1 168/5070 vs truth 5068): in review, separate long rung.
- Ops: /tmp is a RAM tmpfs; scratch cargo targets filled it (EDQUOT). Cleared; builds go on disk from now on.

## 2026-11-16 — R35 (r35-candidate 6c696fb) results
- Held-out gate 1 PASS: .812 [.725-.887] = 65/80 on both arms, up one on R34 (class 2, GGC with GGA interruptions, fixed). Normal .840; marked .812/.850. Gate 2 PASS; gate 4 131/131. CCG and PRNP fixes kept.
- seed10, 120-129 bin: reseq2 caller .817 -> .867, pack .833 -> .933; native caller .767 -> .817, pack .783 -> .917 (EH .97-.98). NOTCH2NLC 5-6 -> 9/10; RUNX2 pack -> 10/10 (the caller arm can't be fixed without segment structure).
- Distance to truth vs R34 (closer/further): held-out caller 54/24, pack 68/24; seed10 9/4 and 22/4; sr 37/27 and 52/27. The prime3 caller arm alone is worse (6/9): FAM193B, GLS, THAP11, BCLAF3.
- Long: 1188/1188 identical to R34; HG002 and PureTarget unchanged. HTT: no status flip anywhere (7 sr_cag_fc moves, 3 closer / 3 further / 1 same).
- Blockers: NEW false expansion SCA51_THAP11 prime3_dup harsh 29/38 -> 29/45 (unaffected -> affected); unmarked 29/43. Also seed10 DM1 pack 19/36 at one seed. Slices requested (r35_slices). PRTS_ARX caller 12/19 predates WS-2I. sr_q6 changes: 37/42, the baseline for WS-2L.

## 2026-11-16 — WS-LR-6 merged (4ef9811, 52c3f6e, 9af7f2a)
- DM2 long-read amplicon false negative: expanded reads all align to a degenerate CCTG tract at chr17:81809119-81809788 (MAPQ ~1); the primers leave only ~35 bp of flank. `tralala sinks` now also emits the 8 longest degenerate tracts per motif (>= 150 bp, `long` column; hg19/hg38/t2t; motifs_sha256 unchanged, pure rows identical). Indexed long-read amplicon/Cas9 runs recruit reads parked there only if both read ends carry locus-flank 12-mers. They are re-anchored by sequence, and the kept reads are de-duplicated. Knob `long_off_target_reads`; WGS and short-read output are unchanged by construction.
- DM2 x0.4/x1/x1.6: 140/2072, 168/5070 (truth 5068), 168/8076. All 7 lrx DM2 slices recover the expansion. Other lrx amplicon cases: calls unchanged; FRDA/SCA27B x1.4/x1.6 gain support.
- Review fixes: duplex parents skipped; dedup against locus primaries only; haplotag cleared; skipped for explicit wgs/capture; dedup ratio on-target only; bundled-sinks test requires the long tracts in every build.
- check.sh full passes on the merged integration branch.

## 2026-11-16 — R36 candidate sent (r36-candidate 5726b5d)
- Contents: v0.2-integration 8497aa2 (with WS-LR-6), R35 6c696fb, and four reviewed fixes:
  - ws-2i-r35fix 43f0e7c: partial_far cap removed, which fixes THAP11 29/38. A +7.5 far-flank observation had been cut to 3.
  - ws-2i-r35fix b84d46f: SCA3 count/bp mismatch (grid_count + bp-matched materialization); 17 closer / 2 further vs R35; exact 305 -> 311 / 97 -> 100.
  - ws-2l dc5021f: short-read mean-Q gate 20 -> 12 and weak-anchor error ceiling 0.4. q6 agreement 10/11 -> 18/18 of 30, with no allele further from truth. The 0.2 ceiling was dropped because it hurts honest low-Q tails (FAM193B).
  - ws-2j-r35fix 26bcb70 + 9a0e74a: weak-flank pairs are pooled only when the locus has anchored IRRs. GLS/BCLAF3/SCA8 recover.
- Local checks: check.sh full passes; runlr 9/10; fullexact 26/51; THAP11 harsh 29/38; DM2 amplicon x1 168/5070.
- Open: the NOTCH2NLC 400-unit overcall (446-820) correlates with IRRs parked at the chr2:86914 kb CCG sink (~25 vs 3) -> ws-2j-sink. Known gap: benchmark long-read base Q is flat (HiFi Q30, ONT Q20), unlike real data.
- 2026-11-16: the NOTCH2NLC 400-unit overcall is a sim artefact, not caller double-counting. Pure pairs are counted once; rho (per-haplotype depth from flank depth) is 0.023-0.032 vs ~0.05 nominal because ~320 of the locus reads mismap to NOTCH2NLA/B and none flow back (single-locus sim). At rho 0.05 the same counts are centred on 400. No caller change. Sim asked to simulate paralog-copy reads; NOTCH2NLC is gated on status only (24/24 pathogenic).

## 2026-11-16 — R36 (5726b5d) results
- Held-out gate 1 PASS: .812 (65/80) on both arms; marked .812/.850. No held-out sub-150 flip vs R35. Distance vs R35 on held-out: caller 23 closer / 14 further, pack 24/14.
- Targets fixed:
  - THAP11 harsh 29/38 on all arms; HOXA13-I harsh 14/15.
  - FAM193B, GLS, BCLAF3 all closer.
  - q6 calls changed 37 -> 25 (caller), 42 -> 30 (pack).
  - DM2 amplicon recovers the expansion in all 14 lrx/lrxs cells. Both alleles are a constant +18-21 units off (an offset is suspected).
  - niidexp status 16/16; niid2 FMR1/AFF2 exact.
  - Long sets, HG002 and PureTarget otherwise identical.
- BLOCKER: HPE5_ZIC2 prime3 mild 15/15 is called 15/25 PASS on the caller arm at every rung since R17. Pack 15/24 -> 15/25 crosses into affected in R36. This is a degenerate GCN polyAla with 3'-degraded tails, the same class as PRTS_ARX caller 12/19.
- Also open: TOF_TBX1 seed10 short allele -3 (new); DM1 pack 19/36; SCA8/OPDM (identifiability).
- Sim flank-depth audit: only NOTCH2NLC (17-18x flank, 40% of reads off-locus to the paralogs) and OPML1_NUTM2B-AS1 deviate. The sim is adding pack `paralogs[]`.
- 2026-11-16: the DM2 amplicon "+18-21 offset" was a sim reporting error (it compared against truth_repcn, the CCTG segment only). Against al_units, R36 is exact on the short allele in all 14 cells and at most +1 unit on the long allele. R36 merged into v0.2-integration (277a2ab); check.sh full passes. WS-2K started: ZIC2 15/15 -> 15/25 PASS, ARX caller 12/19 and TBX1 -3, the degenerate-motif partial-extension class. The fix must not use base quality.
- 2026-11-16: paralog-enabled sets (sim #115; niid_par 28 runs, opml1_par 24). With realistic NOTCH2NLA/B/NOTCH2 reads (MAPQ ~0, carrying their own 7- or 10-unit tracts), R36 calls NOTCH2NLC expanded status in only 9/16 pathogenic runs (EH 12/16). All 4 x 22/66, reseq2 120 x2 and 200 s1 come out 10/22 or 7/22. Normals: 11/12 are false hets and none is a false expansion. OPML1: pathogenic 8/8 (EH 0/8), 10/10 is a false het in 3/4, and one 10/100 is lost. WS-2P started (paralog-aware weighting of enclosing evidence).
- 2026-11-16: every open R36 item is now attributed (sim bisects).
  - NOTCH2NLC paralog false alleles: ws-2j 31c6961 (all-MAPQ mate rescue). WS-2P 587e3cc skips reads whose own off-locus alignment explains them (MAPQ>=1, clip<=10, indel<=2; pure-repeat reads exempt). niid_par normals 1/12 -> 12/12 exact, status 9 -> 12/16 (EH 12; the 66s are 50-61), opml1 10/10 4/4 and 10/100 recovered, about 1,870 other runs identical or closer. In review.
  - ZIC2 pack 15/24 -> 15/25: b84d46f. The caller arm has been 15/25 PASS (GQ 15-17) since R17. Harsh marked reads give 15/15 exactly, so the false allele rides on PCR duplicates of a few partials. Sent to WS-2K.
  - DM1 pack 19/35 -> 19/36 at one seed: 785c056 (the trailing-flank weight / R10 median on the pack arm). Not clinical; queued.

## 2026-11-16 — WS-2P merged (587e3cc, c7c7f40)
- Reads mapped off the locus window whose own alignment explains them there (MAPQ >= 5, clip <= 10, indel <= 2, not repeat-pure) are skipped before short-read classification, after the distant-background skip. The knobs are elsewhere_min_mapq, elsewhere_max_clip_bp and elsewhere_max_indel_bp.
- niid_par: normals 12/12 exact; short allele 28/28; status 12/16 (EH 12; the 22/66 runs are called 50-61). opml1_par: 10/10 4/4; 10/100 recovered; pathogenic 8/8.
- band/edge/seed10: 1,498 runs identical; fullrun byte-identical; runlr 9/10 byte-identical; check.sh full passes on the merged integration branch. About 4% faster on band.
- Open: the 22/66 runs, where depth normalisation likely counts paralog flank reads.
- 2026-11-16 WS-2Q (no code): NOTCH2NLC 22/66 is an information limit, not a rho bug. rho is inflated about 2x by paralog flank reads, but even rho x0.25 gives 0/4 >= 66, and removing every paralog read gives 62/61/50/64. The likelihood is flat (66 is within 0.3-2.7 nats of the best call); there are only 1-2 anchored IRRs, because about 40% of the anchors are parked at NOTCH2NLA/B. The same genotype without paralogs gives 70-75, so the run-to-run spread is about ±8 units with truth exactly on the threshold. Lowering rho pushes other calls further from truth. A possible later lever is fetching reads at pack `paralogs[]` copies (needs a sim pack sync plus loader support). WS-2K (b36d03e, ZIC2/ARX degenerate-edge chance cut) is in review.

## 2026-11-16 — WS-2K merged (d49418c); R37 = v0.2-integration
- edge_chance.rs: a repeat piece's end stretch is scored chance (flank composition) vs motif (IUPAC per-phase masks; degenerate positions carry no information), with no base Q and an offset from the reference end's own score. A partial's far end is cut when chance wins by 12 nats. An enclosing read with one chance end: if the 8 bp key next to the flank recurs in >= 2 distinct molecules it is a real insertion (kept enclosing, trimmed), otherwise junk (the read becomes a partial). Dup-flagged copies are truncated.
- ZIC2 mild/harsh, marked/unmarked: 15/15 PASS on both arms. ARX mild 12/12. SBMA 35/35. Insertion probes give true counts.
- Allele distance vs a165609: 54187 -> 53553 bp; 13 further (all reseq2 LowGQ expansions, mostly +1), 42 closer.
- fullexact 26/51; runlr 9/10 with long-read output byte-identical; check.sh full passes.
- Open: TBX1 12/16 (a flank 12 bp deletion; needs a gap-aware far-flank model); a real insertion in a single molecule is still treated as junk; ZIC2 GQ-15 PASS filter policy.
- 2026-11-16 WS-2M merged (cdeeb38, 7586229): the far-flank score is now the best of a gap-free placement and placements with one indel of up to 15 bp (30 nats; the junction-side >= 8 bp must look like flank on its own). TBX1 12/16 -> 15/16 on both arms; across 1119 slices only TBX1 moves; ~3% CPU. Review: ship (insertion test and saturating span added). check.sh full passes, runlr 9/10, fullexact 26/51. Integration 7586229 = R38 candidate (R37 + WS-2M).
- 2026-11-16: pack sync 1cc4d50 (sim 02ee4c6, paralogs[] for NOTCH2NLC and OPML1) merged; check.sh full passes. Local pack arm (R38 binary): niid_par normals 12/12 unchanged; the 22/66 calls 61/60/50/61 -> 63/60/56/60 (still < 66; information-limited, see WS-2Q); other expanded calls within ±11. opml1_par: every call exact or unchanged vs R36 + WS-2P; all 10/10 exact; 10/100 kept. R38 = v0.2-integration at 1cc4d50.
- 2026-11-16 local FILTER/GQ calibration (r38 = 1cc4d50; 1166 hg38 slices x 2 arms; ~/work/tmp/gqcal/report.md): no PASS call places an allele in a worse clinical band than truth. ZIC2 is 15/15 PASS at GQ 35-52 (r36 had 15/25 PASS at GQ 15-17). The 3 false-status PASS calls are 1-2 unit under-calls on normal/uncertain boundaries, at GQ 15-43. GQ does not separate right from wrong. Raising LowGQ to 20 would lose 25-30 true abnormal calls per arm. Candidate safety net (c*): flag an allele in a non-normal band when it has <=1 enclosing read, its sibling's scaled count predicts >=4, and there is no IRR support. On r38 it flags 0 calls and loses 0 true calls; on r36 it catches both ZIC2 over-calls. Clinical reporting policy, so it goes to the user.

## 2026-11-16 — R37 (d49418c) results
- Gates 1-4 PASS, but gate 1 dropped to .800 (64/80, from R36's 65): one held-out sub-150 het with a 7-unit gap collapsed to hom. Gate 2 PASS; gate 4 131/131. Long: 1188/1188 identical to R36; HG002 and PureTarget unchanged.
- Fixed: ZIC2 15/15 on all 4 prime3 slices on both arms (the harsh unmarked 15/38 is gone); ARX 12/12. Paralog gate as at 9a7d881.
- PASS calls with the wrong status, tuning: 8/8 -> 2/2 per arm. The remaining one is NEW: OPMD_PABPN1 prime3 harsh 10/10 -> 10/13 PASS GQ 15 (R34-R36 had 10/23 LowGQ). Blocker; slices requested.
- Long-read GQ scale is compressed (PASS GQ 10-19 at .97-.99 exact). A "status-crossing allele at GQ < 20" rule would catch ZIC2 (R36) and OPMD (R37), but would filter 261 PASS calls that are 97-100% status-correct.
- 2026-11-16 WS-2N (no code): DM1 pack 19/36 is the R10 posterior median firing on an honest one-sided posterior; the pack arm's (CAG)n STRUC enables far-flank weighting. The caller arm is exact by luck (a single-motif BED also gives 36). No posterior-shape criterion separates the cases where the median hurts from those where it helps. The only fix is a retune fitted to DM1 (median_min_map_mass 0.29). Kept as a known, non-clinical artifact; no retune. WS-2K r37fix (OPMD harsh 10/13 PASS; HOXA13-III het collapse = the gate-1 loss) is in progress.
- 2026-11-16 R38 (1cc4d50) = R37 + TBX1: gates 1-4 PASS (gate 1 .800 = 64/80, with no held-out flip vs R37); HTT 0 changes; TBX1 exact on every seed; ZIC2/ARX fixed; paralog gate unchanged; long 1188/1188 identical. Release blockers, both from WS-2K: the held-out het->hom collapse (no gate-1 margin) and OPMD_PABPN1 harsh 10/13 PASS. WS-2K r37fix in progress; R39 follows.
- 2026-11-16 gap7: the held-out gate-1 flip's tuning twin (SCA36_NOP56 reseq2 8/15) on 10 fresh seeds is a het 10/10 under both R36 and R37, so there are 0 collapses. The held-out loss is a single unlucky draw (1 in 11), not a systematic WS-2K regression. Gate 1 at 64/80 is within ±1 noise. WS-2K r37fix d6ba9ac (OPMD harsh 10/10, short read-end anchors must score as flank) is in review; R39 = R38 + d6ba9ac next.
- 2026-11-16 WS-2K r37fix merged (d6ba9ac, 2b5baf9): a read-end flank piece < min_anchor_bp anchors an enclosing read only if the weak-anchor model scores it as flank by >= short_anchor_min_llr (6.9; decided by flank sequence as much as by Q). Each end is checked on its own; a demoted mate falls back to the other mate and the spanning evidence. OPMD harsh 10/10 PASS (GQ 20-21) on both arms, marked and unmarked; ZIC2/ARX kept; distance unchanged elsewhere. check.sh full passes; runlr 9/10; fullexact 26/51. R39 = v0.2-integration 0c5b0c3.
- 2026-11-16 plan: v0.2.0 is judged on the current frozen benchmark at R39 (0c5b0c3; report ETA ~1.5-2 h). Next cycle is benchmark v2 (sim): paralogs on in the main sets (NOTCH2NLC/OPML1 flank starvation removed), an opt-in ReSeq2 Q-recalibration adapter, a fresh sealed held-out (the current one is partly informed by attribution work, e.g. SCA36), and R39 + EH baselines. The CPU-h estimate comes first (> 2000 needs the user). Margin twins (fresh seeds of the remaining held-out sub-150 miss classes) are queued.
- 2026-11-16 WS-2R (no code): the NOTCH2NLC parked anchors carry NO PSVs. All 13 in the 22/66 runs tie between locus and copy; the flank stretches 300-400 bp before and 100-600 bp after the tract are identical to a copy in hg38. Paralog spans are already fetched at TR ±500. Even a qname oracle reaches only 2-3 of the 4 runs at >= 66, so the bound is 14-15/16. A mate-based rescue (a reference-length copy can't yield a pure 150 bp repeat mate) was NOT built: a real NOTCH2NLA/B expansion would become a false NOTCH2NLC expansion, an untestable clinical risk. Side finding to fix: the left/right_side_anchor fallback compares a read's mapped position with locus coordinates without checking the contig.

## 2026-11-16 — R39 (0c5b0c3) release candidate
- Gate 1 .800 (64/80) on both arms; gate 2 PASS; gate 4 131/131; gate 3 numbers requested (the report said N/A).
- HTT: 3 changes, all now exact, no status changes. OPMD 10/10 PASS on all 4 prime3 slices; ZIC2 15/15; ARX 12/12; TBX1 0 seed10 misses; gap7 10/10. Paralog gate identical. Long 1188/1188 identical; HG002 45/47 and 46/47; PureTarget unchanged.
- GQ/FILTER: 0 PASS calls with the wrong clinical status, short and long, both arms (R36 had 8, R37/R38 had 2). The c* safety net has no case left on this benchmark.
- Known limits: NOTCH2NLC 22/66 (14-15/16 is the oracle bound); SCA8 51/72 (only the sum is identifiable); DM1 19/35 caller overcall at ~20% of seeds, filtered (ws-2n-dm1b in progress); gate-1 margin 0.
- 2026-11-16 R39 gate 3 / long gate 2 (sim g3score):
  - Tuning lr2n + lr2o, n = 1000 per arm, +1/-1 ratio: caller 1.55 PASS (v0.1.0 2.96); pack 2.10 FAIL (limit < 2; 7.0 vs 3.3; v0.1.0 3.96). Tuning long gate 2 PASS.
  - Sealed held-out long (heldout/lr2 + lr3), first R39 run: exact .618 vs v0.1.0 .695; the bias flipped to -1 (.123 vs +1 .010); gate 2 worst counted drop -0.258 (hifi/wgs/expanded).
  - Open: does heldout/lr2 use PBSIM3? Per the maintainer decision PBSIM3 lr2 is non-gating. Which set is the gate-3 "diverse" baseline? Pack-arm gate 3 fails by about 4 errors in 1000.
- 2026-11-16: heldout/lr2 and lr3 are PBSIM3, so per the 2026-11-15 decision the held-out long drop (bias flipped to -1: the long centre is fitted to native/HG002 stutter, while the PBSIM3 consensus loses a unit) is a reported, non-gating stress finding. There is no sealed native held-out long set. Long gate 2 PASSES on native lr2n/lr2o. Gate 3 is checked on both arms (score.py): caller 1.55 PASS; pack 2.10 FAIL by about 4/1000. The pack +1 rows are requested for a fix.
- 2026-11-16 merged ws-2n-dm1b (f3f7c23): far-flank tails are weighed when both edge motifs are one family (rotation/strand/period); this fixes DM1 (CAG)n(CTG)n caller overcalls (margin twins s5/s7 19/39, 19/40 -> 19/35). In the hg38 TRGT catalog only DM1 changes. Cost: seed10 DM1 s3 caller 35 -> 36 (the R10 median, now consistent with the pack arm). Review: ship (follow-up: unify the grid_count one-tract test). check.sh full passes; runlr 9/10. Integration ae10ec2.
- In flight: ws-lr-7 (pack-arm gate 3: ONT 1-unit het collapse to the longer allele, 10 of the 12 +1 errors); fix-anchor-contig cf82625 (byte-identical) in review.
- 2026-11-16 R40 (ae10ec2): gate 1 .812 (65/80; the flip is a het with a 16-unit gap, likely the held-out DM1 19/35 miss); gate 2 PASS; gate 3 pack still 2.10 (expected; long unchanged); gate 4 unchanged. No other short changes. seed10 DM1 19/35 -> 19/36 in 3/30 seeds (caller; R10 median, same band). Kept: it fixes the +4/+5 overcalls and gains a gate-1 genotype. Integration now ce52ca5 (+ fix-anchor-contig, byte-identical).
- 2026-11-16 WS-LR-7 rework (f0ef5e2, test only). The reviewer's one-way-stutter false hets (25-35% +1 slips, hom 17) occur only when the sample lands near 50/50, which can't be told apart from a 1-unit het. HG002-fitted stutter is ~2% +1 at 17 units, so 25-35% is far outside the real fit. A stutter-aware K=1, a fixed 0.5 balance, minority >= 0.40 and a GQ cap don't help (the emitted GQ already caps at 15). Minority >= 0.45 helps but costs about 1/5 of true hets. Bounded-rate regression test added (<= 3/50 at 25%). Decision deferred to R41's real HG002 ONT false-het check.
- 2026-11-16 R41 (7930fdd) long results. Gate 3 PASS on both arms: caller 0.98 (R40 1.55), pack 0.97 (R40 2.10). Long gate 2 PASS, 0 drops. 21 long rows changed vs R40, all of them het->hom collapses now fixed (NIPA1, RUNX2, PHOX2B, COMP, VWA1, PABPN1, HTT LOI, lrx cas9). Real HG002 HiFi/ONT 45/47 at pad 5 and 46/47 at pad 15, 3x BAM the same, 0 false hets, identical to R40. PureTarget .88 identical. WS-LR-7 merged (88b1030 + f0ef5e2); integration 9f97980 has the same code as R41 plus a test. check.sh full passes.
- 2026-11-16 R41 full: gates 1-4 PASS. Gate 1 .812 (65/80) intermediate, .840/.850 normal; gate 2 PASS (short and long); gate 3 caller 0.98, pack 0.97; gate 4 131/131. Short reads byte-identical to R40. Wrong-status PASS calls: 0 short, 0 long. Long PASS GQ calibration improved. Release candidate = v0.2-integration 9f97980 (= R41 code + test). Release proposal at ~/work/tmp/release-proposal-v0.2.0-draft.md, awaiting user decisions.

## 2026-11-16 — v0.2.0 RELEASED (local tag)
- Maintainer decisions: tag v0.2.0 locally (no push); keep filters as they are (no c* safety net); start benchmark v2; close resolved issues.
- v0.2.0 = main = b0b9be1 (R41 code + version bump 0.1.0 -> 0.2.0). check.sh full passes. Gates (R41): 1 .812/.840, 2 PASS, 3 0.98/0.97, 4 131/131. Real HG002 has 0 false hets; PureTarget .88; 0 wrong-status PASS calls.
- Next cycle: benchmark v2 (sim; paralogs on, opt-in Q-6, fresh sealed held-out, and the FIRST native long held-out lr2n_ho/lr2o_ho), ~110-150 CPU-h, submitted. v0.2.0 is the baseline bar.
- 2026-11-16 benchmark v2, short (paralogs on):
  - v2/tune: R41 gate 1 PASS (.812/.830), identical to R39.
  - v2 HELD-OUT (sealed, fresh seeds): gate 1 FAILS, reseq2 intermediate .775 [.688-.863], normal .830; R39 identical, so not a regression. EH on the same held-out: .838/.870. Pack: .800/.830.
  - So v0.2.0's gate-1 pass on the v1 held-out was partly seed luck; the margin on unseen seeds is about -2 genotypes.
  - v0.3 target: the reseq2 intermediate gap to EH. Requested held-out class counts (sealed) and v2/tune EH-win slices.
- 2026-11-16 v2 more:
  - v0.2.0 (b0b9be1) = R41 calls.
  - v2 NATIVE LONG HELD-OUT (first unseen native, n=1000) generalises: caller exact .959, +1/-1 ratio 0.79; pack .964, ratio 0.45; gates 2/3 PASS.
  - v2 short held-out misses (classes only). Intermediate: 18 misses; the 5 below 150 bp are all EH-right; of the 13 at >= 150 bp, EH gets 2 right. Normal: 17 misses, 6 EH-right, mostly below 150.
  - So the v0.3 target is sub-150 long-allele miscounts (±1/±2, long_big, one het->hom).
  - v2/tune EH-win slices: 9 rows in ~/work/tmp/v2tune_ehwins/. 4 are clean like-for-like (FMR1 x2 +1, FAME1 het->hom, PRNP +1); 6 are composite loci where the caller is scored on all units (HTT/SCA17/PRNP).
  - Fresh 10-seed twins requested before any fix.
- 2026-11-16 v3 twins (10 seeds each, 9 EH-win genotypes): only CJD_PRNP is a clean target (R41 caller 8/10, pack 7/10, EH 9-10/10). FAME1, FMR1 and HTT are noise. SCA17 0/10 is a scoring convention (EH is scored on a single CAG segment; both alleles > 150 bp).
- EH-gap decomposition (reseq2 normal + intermediate, n=182): rows where EH's truth equals ours: tune at parity (139 vs 138), held-out real gap 5 (139 vs 134). Rows with a different truth (7 composite loci): tune 15 vs 10, held-out 15 vs 11, i.e. a convention gap. Scoring tralala on an EH-equivalent segment (option a) goes to the user. WS-3A is working on PRNP.
- 2026-11-16 WS-3A merged (1b81dad + 636319c): reference-anchored grid intercept. For the reference branch (b_idx 0, unit = primary motif, unit >= ref_offset_min_unit_bp = 12, with no fixed or uncounted bp), bp_offset = ref_len mod unit, folded. PRNP grid 96/120/144/168 -> 99/123/147/171. PRNP twins 16 -> 18/22 (+3, -1 evidence-limited at 5-6 s6). Of 1830 regression runs, only 2 PRNP rows change, both to exact. Review fixes are output-neutral. check.sh full passes. Integration a76119a. R42 (a5ab823, same output) is running on v1 and v2.
- 2026-11-16 R42 (a5ab823 = WS-3A):
  - v1 gates PASS; normal +1 (.840-.860); long identical; HG002 0 false hets.
  - v2: held-out intermediate .775 unchanged (FAIL), normal .830 -> .840; tune normal +1. PRNP twins 16 -> 17/20.
  - Side effect: ADTKD_MUC1 (60 bp unit) +1 unit in every "further" row; held-out pack on marked reads +82 units in one call. Fix in progress: ref_offset_max_unit_bp upper bound.
- 2026-11-16 merged 514d7b8: ref_offset_max_unit_bp = 30 (30 and 59 give identical results locally; MUC1 back to R41, PRNP kept). Integration 32e18f4 = R43. Requested blinded tuning twins of the held-out miss cells (with decoys) to find the remaining real sub-150 gap.
- 2026-11-16 maintainer: PUSH v0.2.0 with the v2 gap noted; keep the current composite-locus scoring convention. The tag was recreated (unpushed, message plus v2 note), and main b0b9be1 and tag v0.2.0 were pushed to origin.
- R43 (32e18f4): v1 gates PASS; MUC1 = R41 everywhere (+82 gone); v2 held-out intermediate .775 (FAIL), normal .840. The sim declined held-out-derived twins (it would leak) and built SUB150 instead (every v2/tune genotype with long < 150 bp, 5 seeds; held-out agnostic): intermediate EH .981 vs caller .934, pack .953.
- Targets: RAI1 confident PASS miscalls (caller only), and pure-repeat +/-1 at 120-135 bp (TCF4, ABCD3, FMR1 t2t). WS-3B started.
- 2026-11-16 research pass (~/work/tmp/research/str_best_practices.md). EH's edge near read length: (1) spanning reads count with tiny flank anchors (> 0 score after clipping), (2) partial reads are scored against each allele, (3) candidates come only from spanning best fits plus the longest flanking read, (4) a fragment-origin length term; EH has no stutter model. Hypotheses forwarded to WS-3B (clean-room: published descriptions only, never the cloned EH source). The sim is running a ReSeq2-vs-real HG002 PCR-free stutter realism check at 120-150 bp.

## 2026-11-16 — WS-3B + WS-3C merged (f0884e7, R44 candidate); clean-room incident; research pass 2

- WS-3B 303c78a: an enclosing consensus forced to the posterior count is kept only if its length is within half a unit of the median span of reads decomposed to that count; with no such read, the grid length is reported. SUB150 RAI1 s5 86/91 -> 92/97 (exact); twins3 FAME1 s3 19/22 -> 19/21. Sim fast signal vs R43: those 2 rows changed, pack unchanged. RAI1 s4 (89/89 for 89/99, both alleles 21 units) still wrong: needs a joint (count, length) model (see research below).
- WS-3C 41290b8: rescue_short_opposite_flank searched exact flank pieces only up to 10 bp. A period-3 flank (TCF4 GGA next to GCA) matches at 9 and 12, not 10, so a 9 bp piece placed the junction one period early and counted +1 unit. The search now runs to FLANK_PROBE_BP-1. TCF4 s1/s4 25/41 -> 25/40 on both arms; band TCF4 40/49 s3 fixed. fullexact and runlr byte-identical.
- ABCD3 and FMR1 t2t ±1 at 132-135 bp: no read encloses the long allele, so the likelihood is flat to within 0.1-0.7 nats across ±1. Information-limited near the read length; this is not the boundary bug.
- CLEAN-ROOM INCIDENT: ~/work/tmp/research/str_best_practices.md (research pass 1, LEDGER entry dd381d3) says in its header that its ExpansionHunter mechanisms were read from a cloned EH source tree. The dd381d3 entry claimed published descriptions only, and that claim was wrong. The note is quarantined under research/quarantine/. Neither merged fix uses it: both come from our own debug traces. WS-3C tested hypothesis 1 (tiny anchors) only as a diagnostic and rejected it. From here on, ideas must be re-sourced from papers before use.
- Research pass 2 (papers only): joint_count_length_model.md (Option A: (count, length) states for length-mixed branches; stutter S(k)*B_k(delta)); short_read_ideas_v2.md (11 ranked ideas: soft enclosing/partial mixture, boundary-shift marginalisation, single-molecule GQ cap, posterior-predictive misfit flag); issue_triage.md (36 open issues: 11 fixed or obsolete, top 10 starting with #45 zero-evidence loci written as 0/0).

## 2026-11-16 — R44 clean; WS-3D + WS-4A merged (14a97f6 = R45 candidate); real data, perf, stutter realism, stress grid

- R44 (f0884e7) vs R43:
  - v1 gates 1/2/4 PASS; long identical. Every row that moved got closer to truth (TCF4, SCA36 s2, FAME1 s1).
  - v2 held-out gate 1 still FAIL: intermediate .775, normal .850 (+1).
  - SUB150 at 15 seeds, intermediate exact: caller .941/.947, pack .959/.973, EH .981/.975. The remaining gap of about 3 points is caller-arm specific.
- Median-off probe: neutral. Only LowGQ/WideCI rows at GQ 1-2 move, in both directions; no DM1 row changes. The rule stays.
- Real data (70 loci): HG002 caller 45/47 vs EH 44/47 at pad 15; CHM syndip 18/26 vs 17/26. 0 false hets on HG002. The v2 SUB150 gap does NOT show on real data (n is tiny).
- Perf: R43 runs 168 s at 1, 8 and 16 threads, against 6.7 s for EH at 8 threads. 84% of the time is in harvest::purity::best_catalog_motif_purity, single-threaded. WS-5A is on it.
- Stutter realism (sim): real HG002 PCR-free whole-unit slip is 0.0016-0.0025 per unit (±1 rate 5-6% at 60-120 bp). ReSeq2 has 20-50× less, and v1/v2 have none. tralala-sim PR #116 sets pcr_free to 0.002 (expand 0.35). v3 short set (pcr_free, fresh sealed held-out) is launched. Caller prior is 5e-4; retuning waits for the v2→v3 table.
- Stress grid (R43): PCR stutter costs the caller arm about 9 points on normals (.844) while pack holds (.935). Mosaic 10/25% gives 12-30 false PASS per arm. User decision 2026-11-16: "flag mosaic" (GT = majority, flag + fraction for the minority expansion). Coverage 10x: caller ≥ EH.
- Merged: WS-3D 6f69300 (joint count/length states; RAI1 s4 89/89 → 89/99; v3_twins FAME1 s3 fixed; the review asked for T4/T6 tests → WS-3D2) and WS-4A 5863a26/81fd78d (#43 mate-merge order; #39 sex guard, verified on real HG002 XY and CHM XX).
- Pending: WS-4B 69ca65b (#45 NoReads ./., approved output change) under review; WS-3D2 (robustness tests + pre-existing mixed-unit homozygote false het 98/98 → 93/98); WS-4A2 (sex params, sex reporting, ARX overlap question); WS-5A (perf).
- GitHub: closed #3 #9 #15 #21 #26 #30 #35 #48 #50 (user-approved); stale tag comments updated. EH source clone deleted (user-approved).

## 2026-11-16: R45 clean; v3 benchmark + relative gate 1 (user decision); #45 and perf merged (6a8c764)

- R45 (14a97f6): v1 shows no change at all; v2 normal +.01/+.02; v3/tune normal +.02.
- v2→v3 (realistic PCR-free stutter, sim 1852fcc):
  - caller loses .05-.06 on normal/intermediate; EH loses 0 on normals.
  - The bench runs `--pcr auto`, and with no dup flags that resolves to PcrFree, so the live slip prior is stutter_theta_pcr_free = 5e-4, about 4x below HG002's 0.002.
  - Config-only probe P1-P4 (theta .001/.002/.004; contraction/expansion .65/.35 vs .90/.10) is running on v3/tune + sub150x.
- USER DECISION 2026-11-16: v3 is the next-cycle benchmark. Gate 1 is now per stratum, PASS if exact >= EH - .02 or >= .80.
- Merged #45 (69ca65b + review follow-up 368ea6b):
  - VCF: `./.` FILTER NoReads; the dead NoSpanning FILTER and its header line are removed.
  - JSON: `"no_reads": true`.
  - Known gap, marked with a ponytail comment: an amplicon/Cas9 fallback that ignores local paired IRRs.
- Merged WS-5A (cf28764 + 32-Mbase batch cap): the purity kernel is now a division-free residue table, and the unplaced sweep scores reads in parallel. Byte-identical on all gates. Local stress BAM: 38 s -> 4.5 s at -t 8.
- ARX pack overlap refusal is intended (#33, 2396a6e).

## 2026-11-16: stutter probe; R47 candidate e5e0548 (WS-4A2 + prior + WS-3D2); WS-3F mosaic started

- Stutter prior probe (R45, v3/tune, config only), theta .001/.002/.004:
  - All three remove the 3 stutter hom→het calls on normals, and the rate barely matters otherwise. The direction split doesn't matter either; .90/.10 is as good as .65/.35 or better.
  - sub150x (no stutter) is unchanged within one row.
  - Took P4 as the default: stutter_theta_pcr_free 5e-4 -> 2e-3 (b38705d).
- The real v3 loss is structural. Of 17 rows lost from v2 to v3, nearly all are the long allele of a normal/intermediate het at 100-150 bp, off by 1-4 units, and 15 of 17 are already non-PASS. Hypothesis: partial/flanking evidence is not stutter-aware. Next: WS-3E, once the sim sends the lost-row BAMs.
- New gate 1 (sim PR #118) is live. R45/R44/v0.2.0 all FAIL on v3. Bars: tune intermediate needs +.03, normal +.04.
- Merged into e5e0548:
  - WS-4A2: sex params from --model-params, validated (review fix); sex reporting on stderr, in the JSON and as a ##tralala_sex VCF meta line; mate tie-break.
  - WS-3D2: fixes the mixed-unit homozygote false het (98/98 called 93/98, which predates WS-3D); bp kernel on calibrated mixed-unit 1-D states; separate re-tile term with a zero-slip guard (review fix).
  - Merge fix: sink_tests mock updated to the index_sex_counts trait.
- Review backlog (config rule): branch_calib MIN_CALIB_READS = 2 and the purity >= 0.80 calibration gate are const literals that are now output-changing. They should move to ShortModelParams.
- Mosaic tune/held-out sets are ready (sim 2a797f9; truth INFO MOSAIC_REPCN/MOSAIC_FRAC). R44 baseline: tune f.25 exact .476 with 4 false PASS; held-out f.25 .300 with 8 false PASS. WS-3F is implementing the flag.

## 2026-11-16 — prior reverted; WS-3E, WS-3F, WS-5B, WS-5C merged (14f9af0 = R48 candidate)

- R47 and the attribution run: theta 2e-3 merged balanced near-equal hets on v1, all of them stutter-free: SCA3 34/36 → 36/36, HOXA13-I 14/15 → 15/15, FRDA 19/40 → 19/41, EIF4A3 9/14 → 5/13. Reverted in b574e93. WS-3D2 on its own is caller +2 and pack −1; the pack loss is prime3 mild RAI1 20/21 → 20/20, the known limit of its equal-length re-tile rule.
- WS-3E: the v3 lost rows are mostly not stutter-model errors. Most are flat insert-only posteriors or sampling variance, because the v2 and v3 BAMs are separate read draws. TCF4 is a soft-clip bug: GAG flank counted as repeat; WS-3G is on it. Merged stutter_expansion_share_pcr_free 0.35, which brings back 3 hom calls (OPMD, SPD1, HOXA13-II) and loses fullexact FXS_FMR1_XY 44 → 43. Balanced 34/36 and 14/15 hets hold at both priors in synthetic data.
- WS-3F mosaic: INFO MOSAIC_REPCN / MOSAIC_FRAC. Clinical loci never rewrite GT; on a clinical hom, STR_FLAGS gets MOSAIC_<BAND> and STR_ZYG goes from unaffected to indeterminate at premutation or worse. Non-clinical loci may rewrite to hom, carrying FILTER MosaicSwitch, which is never PASS. Review probe: 0 of 400 clinical GT rewrites. On mos_tune the caller goes .857 → 1.0 at f.10 and .476 → .619 at f.25; false PASS at f.25 is still 4. The sim's bench scores the flag (tralala-sim #119).
- Perf, from the sim profile and sink sizing on HG002: the sink sweep (827 tracts fetched serially, latency-bound) took about 20 of 33 s at -t 8; purity scoring was 62% of CPU; inflate was serial.
  - WS-5B: lag-bound STR prefilter, which is exact because every caller thresholds at ≥ .80 (audited); 12-mer bitset; concurrent sink fetch over a shared BAM index, with sink_fetch_window_bp windows (default 500 kb) and CRAM capped at 4 readers.
  - WS-5C: parallel BGZF read-ahead inflate, with slots that grow lazily; UnitKmers memoised per locus.
  - Both are byte-identical on every gate.
- Mosaic STR_ZYG gap noted: under-sampled true hets (≤ 30% of the expected long-allele reads) can be called hom-normal by the base caller. That predates WS-3F.

## 2026-11-16 — R49, rw2k real data, satellite cost; WS-3G and WS-3H merged (96ebaed)

- WS-3G (spanning lower bound trims a clipped near-motif flank; spanning_far_trim_min_llr 1.0 nat after review) = R49.
  - v1 net closer: prime3 caller 39 closer / 13 further. Regression to check: SCA12 18/33 → 18/18.
  - v3 tune intermediate .750 → .762. Gate 1 still FAIL (EH .800/.860).
  - sub150x normal .942, best so far.
- rw2k real HG002, 1,828 GIAB Tier1 loci, R46: exact .840 vs EH .881; false het 170 vs 109, mainly 2-mers and 4–6-mers. This is the biggest open accuracy gap.
- rw2k time: per-locus cost is about 0.28 s at -t 8 vs EH's 0.1 s.
- Satellite cost: any HSat2/3-class motif (AATGG/TCCAT) adds about 45 s and 3 GB per run, because the global IRR pool collects every genome-wide satellite read. WS-5D is working on this.
- WS-3H: a kept het's GQ is capped by the het-vs-mosaic margin, with 6.5 nats prior against mosaic.
  - USER DECISION 2026-11-16: "ship, honest GQ".
  - mos_tune false PASS at f.25 goes 4 → 0 per arm, with 0 GT changes.
  - Cost: hets with an undersampled long allele (≤ 50% of reads) lose GQ. A balanced 30× het now tops out at about GQ 40.
  - Review fix: mosaic_min_gap_units >= 1.
- Disk: / reached 100%. About 450 GB of agent cargo caches were removed. Every brief now deletes its target dir when done.

## 2026-11-16 — WS-5D, WS-3J, WS-3I merged (3f1b53b); real-data false hets; WS-3K finds no rate bias

- R48 full: speed merges are byte-identical, including on real HG002 at -t 1/8/16 and with sinks on/off.
  - 70 loci at -t 8: short reads 10.4 s (R46 19.2, EH 6.8); HiFi 10.7 s (R46 22.3, TRGT 12.1).
  - Sealed mosaic, caller f.25 at 30x: .30 → .80.
  - WS-3H (sealed): false PASS goes from 3/2/1/2 to 1/1/0/1.
- rw2k real data:
  - HG002 (1,828 loci): R48 exact .841, false het 164; EH .881, false het 109.
  - CHM syndip (2,000 loci): R48 .863, false het 130; EH .900, false het 72.
  - The gap is mostly far-short spurious alleles (class B) and 4-6-mers.
- rw2k profile: harvest is serial (about 15 min at 0.82 of 8 cores). Every locus is harvested and held before genotyping starts. RSS reaches 4.9 GB (EH 0.4). WS-5E is working on this.
- WS-5D: the satellite cost came from the pending-mate tracker, which held each pure read's sequence and re-scored it serially. It now keeps only mate bit + motif. On 3M AATGG pairs: 12 s/348 MB → 3.3 s/24 MB, byte-identical. FASTQ now counts IRRs per motif. TRL_DBG prints irr_pool lines.
- WS-3J: the 20 bp boundary probe was anchoring on repeat bases next to a near-repeat flank, so lower bounds were scored as point lengths. The probe is now rejected when a unit tiling fits as well; new knob boundary_probe_repeat_excess = 1. HG002 pack: false het 158 → 129, far-short class 28/59 now exact, 4-6-mer exact .558 → .663, controls 164/164. All simulated gates are byte-identical.
- WS-3I: a het → mosaic switch now needs ≥ mosaic_switch_min_read_llr (2.0) of its gain from reads that resolve the alleles. This fixes the SCA12 and SCA1 false switches. SCA12 is now 18/33 at GQ 8 (LowGQ). The hand-built unit test proves the guard.
- WS-3K: no bias in the shared rates. Per-class counts are within 3% at every allele length; insert mean 497.8 vs true 499.3. On clean hets the het beats the mosaic by 1.5-1.75 nats. The "+1.9" came from an unbalanced decomposition. The real SCA12 bias is in the sim data: 88 unflagged duplicate pairs, and read ends garbled past 18 CTG units. Reported to the sim.

## 2026-11-16 — v3m equivalent; gate 1 like-for-like (user decision); WS-5E merged (6425baa = R50 candidate)

- v3m (v3 with every ReSeq2 BAM duplicate-marked): no cell moves by more than one row, and EH does not move at all. v3 stays the benchmark of record. v3m is a realism cross-check. New sim sets mark duplicates by default (tralala-sim #120). Prime3 read-end degradation is by design; it stays a non-gating set.
- EH-only-correct analysis, v3/tune: 10 of 16 EH-only rows are EH-segment convention (SCA17 TBP, RUNX2, DM2 CNBP, HTT). Like-for-like, 3f1b53b matches or beats EH on tune except reseq2 normal (−.023, 2 genotypes). The real gap is held-out reseq2: −.068 normal, −.042 intermediate.
- USER DECISION 2026-11-16: gate 1 = exact ≥ EH − .02 (or ≥ .80) per stratum, on the like-for-like subset (EH truth region == whole interval). Segment-only loci are reported as a separate, non-gating cell.
- WS-5E merged: parallel locus and sink fetch over position-ordered runs on sibling readers (shared index, CRAM capped at 4), a purity skip for locally paired sink reads, window prefetch. Byte-identical. Local CRAM sr at -t 8: 41.5 → 16.2 s. Two-pass memory design is documented but not landed.
- rw2k a08b317: −17% wall vs R48, still 5.1× EH (907 s vs 178 s). RSS 4.9 GB is unchanged; that is the all-loci hold. The irr_pool is dominated by AATGG at 97,741 pairs; the next motif has ≤ 99. The pool is counts-only, so no cap is needed.
- Open: WS-5F (CRAM stack overflow at the default stack, pre-existing); WS-3L (6 genuine EH-only misses: long ±1, TCF4 median, FMR1/PRNP het→hom, two PASS errors).

## 2026-11-16 — R50 gate 1 on tune PASS; held-out generalisation gap; WS-5F and WS-5H merged (43cff1a)

- R50 (6425baa), v3 like-for-like gate 1 (scorer ed4b620):
  - tune: normal_cmp .831 vs EH .865 → PASS; intermediate_cmp .781 vs .795 → PASS. This is the first passing rung.
  - held-out: .789 vs .878 and .781 vs .849 → FAIL. This is a generalisation gap; asked the sim for v3/dev, a fresh open set from the held-out generator.
  - sub150 intermediate .953, the best caller result so far.
  - sealed mosaic f.25 at 30x: .800 exact, 1 false PASS.
  - -t 1 and -t 8 are byte-identical on 61 BAMs.
- WS-5F: the rayon worker stack is now 4 MiB. noodles' CRAM 3.1 rANS order-1 decode needs ~2.07 MiB in the fat-LTO release build, which overflowed the 2 MiB default. This bug predates the change.
- PULSAR review (~/work/tmp/research/pulsar_perf_ideas.md): at genome scale, harvest uses about 0.5 of 8 cores for 949 of 997 s, so it is waiting on I/O (CephFS), not CPU-bound. Fixes, by construction byte-identical:
  - flate2 `runtime_detection`: it had been dropped by default-features = false, so zlib-rs ran its scalar inflate and CRC.
  - BAM BufReader raised from 8 KiB to 256 KiB.
  - Cluster measurement is pending; /proc/pid/io will test the I/O hypothesis.
- rw2k HG002 timing: 5deb48f 690 s vs a08b317 907 s, against EH 178 s.
- Local machine overload: the user said "dont crash machine" (load 75–130 from other projects). Local heavy work is paused, and agents run at cargo -j 2 and serial.
- Cluster: the cephfs-1 group quota filled; the sim moved its outputs to cephfs-2.
- Open:
  - WS-3L: the 6 genuine EH-only v3 tune misses. Gate runs n1–n3 are in ~/work/tmp/ws3l/; paused by the restart.
  - WS-5G: TRL_TIMING phase timer; paused.

## 2026-11-16 — Real-data perf attribution; WS-5G/3L/5I merged (e64361f = R51 candidate); issues #52-55; strict gate 1

- io50 (rw2k HG002 at -t 8, same node): f78645e took 251 s and 6.6 GB; EH 186 s and 0.40 GB. That puts us at ~1.35x EH, down from ~5x before WS-5E.
  - TRL_TIMING phases: the sink sweep (with mate-rescue windows) is 141 of 231 s, reads 17.9 GB and adds 6.2 GB RSS; locus fetch 64 s at -t 8 vs 31 s at -t 1; genotyping ~24 s.
  - CHM CRAM: the sink sweep is 151 of 165 s, which is the whole 6.6x gap to EH.
  - The 256 KiB BufReader read 2.8x more bytes and was 12 s slower, so it is reverted (b41ef27). zlib-rs runtime detection is kept.
- Strict like-for-like gate 1 (tralala-sim #122): comparable now requires EH interval == TRGT interval exactly, which moves 26 packs to _seg. R50 tune normal_cmp is then .783 vs EH .817 and intermediate .729 vs .750, both FAIL. The earlier tune PASS was partly an interval artefact.
- Held-out vs tune: identical genotypes, only read draws differ. EH is stable across draws and we are not, so the gap is read-draw variance. Asked the sim for reseed (5 public seeds) with per-genotype flip rates per arm, and for v3/dev (fresh genotypes).
- Merged:
  - WS-5G: TRL_TIMING timer plus -35% CPU, byte-identical.
  - WS-3L: far-flank tails on spanning pairs (spanning_far_min_llr) and strict junction refinement. The review found a SNP-in-poly-A +1/+2 risk; it is fixed by the strict-fit rule. Fresh draws 287 → 290/320; HG002 pack 33 → 35; regression 487 → 485 (LowGQ near-ties).
  - WS-5I: merged-range positional BAM reads with exact linear-index bounds, parallel unplaced tail, single-read BAI. Locally 30-50x fewer read requests, byte-identical.
- WS-5J (user decision: build a gated sink sweep, benchmark it, default stays always): a global gate fires on 8.5% of real normal loci, so it never skips at genome scale. Now building a per-motif sweep. Report: ~/work/tmp/ws5j/report.md.
- Issues #52-55 (user-filed proposals):
  - #54 lock contention: falsified, there is no shared queue. The real t8 slowdown was 8 KiB small reads (fixed by WS-5I).
  - #55 zero-copy: mmap ruled out (needs unsafe, slow on CephFS). The read-count part is done by WS-5I; compact held reads are still to do.
  - #52 hybrid catalog mode: already exists as --packs + --catalog; the per-arm stability answer is pending from reseed.
  - #53 local flank realigner: design doc ~/work/tmp/research/flank_realigner_design.md (Design B: grammar automaton with fixed flanks, per-count LL). WS-3M is building it in shadow mode.
- Backlog: params.rs is at exactly 700 lines, so the next knob needs a split.

## 2026-11-16 (late) — v3dev and reseed; realigner merged (off); WS-5J motif gate; open work

- v3dev (299 fresh, open genotypes, one seed): gate 1 PASS. R50 normal .916 / intermediate .552; pack .940 / .582; EH .928 / .522.
- reseed (5 public seeds on tune genotypes, like-for-like):
  - mean exact, normal_cmp: R50 .845 / pack .854 / EH .864.
  - mean exact, intermediate_cmp: R50 .771 / pack .786 / EH .834. FAIL at −.063.
  - flip rate, intermediate_cmp: R50 .155 / pack .143 / EH .122.
  - So the remaining gap is read-draw instability concentrated in a few loci: FGF14 (supra-read short allele lost or hom collapse), EIF4A3 (het/hom flip), and a one-off at ATXN10. TBC1D7's 36 vs 30 is a definition offset, not an error.
  - The pack arm is more accurate and more stable everywhere. That is evidence for #52: packs by default.
- WS-5I timing on HG002 at -t 8: 264 → 208 s (EH 186). Fetch and prep are near their floor. The sink sweep is 155 s, from 33 M records over 667 intervals.
- WS-5J: a global gate is useless at scale (8.5% per-locus fire rate). Built a per-motif mode, `sink_gate.mode = "motif"` (branch ws-5j-motif 2b641ab, default always). It skips ~80% of sink tracts on the HG002 subset, and a TRL_DBG sink_profile was added. There are no satellite tracts in the bundled sinks. The cluster sg.sh run measures the profile, time and VCF diff on full BAMs.
- #53 realigner:
  - Merged 374a10c (stages 0–1.5, off by default, byte-identical). Shadow overhead is +14% genotype CPU. The HG002 census favours the realigner, 152 reads vs 26.
  - Stage 2 "on" (ws-3m2-on 4b0d0a3): HG002 false hets 127 → 110, exact 35 → 52, controls 164/164. But SCA3_ATXN3 regresses 34 → 33: the impure CTG tail is absorbed as a gap.
  - WS-3M3 is building a reference-consistency guard that skips loci where the realigner miscounts the reference.
- Open: WS-3N (FGF14/EIF4A3/ATXN10 instability); WS-3M3 guard; the R51 rung and rw2k results; the sg.sh sink measurement. Multi-unit realigner support is not done (ponytail note in the module).

## 2026-11-16 (late): WS-3N merged; motif sink gate measured

- WS-3N merged (44c12b4, fix 4f4c3e5, OUTPUT-CHANGING): the mate-merge self-shift alias check now allows the overlap's own mismatch count (`max(len/12, best_mism)`). This fixes SCA10's fake merge (11/20 → 20/27); no other gate cells changed. Independent review: Ship. On 20k random genuine 16–64 bp overlaps with 1–2 errors, 0 were rejected by either old or new code. `check.sh full` passes.
  - FGF14 and EIF4A3 are information-limited: the posterior is flat along the sum on reseq2. They are already LowGQ/WideCI. Follow-up: a joint-posterior flat-split test, plus the RCPS C-unit misassignment in `best_irr_motif_purity_with_kmers`. A posterior-median attempt was reverted (net churn).
- WS-5J sg.sh (sim job 31527162, one node, HG002 rw2k -t 8; CHM CRAM 200 loci):
  - The motif gate changes 0 VCF body lines (HG002 a/b/c, CHM a/b).
  - Tract records are only 1.5% of the 33 M records swept; 98.5% come from the 667 sink+rescue windows (widest 74 kb, 11,803 chunks). The gate removes 35% (HG002) and 70% (CHM) of tract records, which is ≤0.5% of the sweep, so no measurable speed gain. Wall time on the node varies by ±40 s.
  - The CRAM io counters are not wired (`fetches=0`).
  - Gate stays opt-in until the sim's expansion-set check (always vs motif) is done.
- Next lever is the rescue-window set. WS-5K (ws-5k-winprof) adds a TRL_DBG per-window profile (purpose, cause, records decoded vs used) and a report on how windows are built.

## 2026-11-16 (night): WS-3M3 + WS-5N merged; R51 results

- WS-3M3 merged (c015b5c): realigner stage 2 "on" plus a reference-consistency guard. The default stays off (byte-identical).
  - The guard scores an error-free reference read at a fixed `guard_qual` (37) and blocks moves when the reference read would be miscounted or can't be built (fail-safe). "on" is short-read only; long.rs maps "on" to off.
  - Two independent reviews, all findings fixed.
  - Quick gates for on+guard vs off:
    - HG002: false hets 127 → 110, exact 35 → 52, controls 164/164.
    - fullexact 27/51 (SCA3 34 kept).
    - 1920-row gate 485 = 485, with one swap (PPP2R2B 42 → 41, GLS fixed).
  - The earlier "on is neutral" claim came from a broken gate run; "on" alone lost 6 ATXN3 rows.
- WS-5N merged (06955e4): reference contexts are resolved per locus in parallel. The serial small FASTA preads explain a 0.4–43 s "index+header+locus prep" phase at 2% CPU on cephfs (sim A/B). Byte-identical. Timing not yet confirmed.
- Sim, R51 (e64361f):
  - Interleaved A/B on HG002 rw2k at -t 8: R51 166 s vs R50 209–296 s vs EH 186 s. The earlier +55 s was node noise.
  - Sink sweep ~100 s.
- rw2k exact rate (R51 vs EH):

| sample | R51 | EH |
|---|---|---|
| HG002 | .864 | .881 |
| CHM | .894 | .900 (within CI) |

  - CHM CRAM is still the worst speed cell (~2.7x EH, 10.5 GB).
- v3 strict, gate 1:

| set | normal R51 | normal EH | intermediate R51 | intermediate EH | gate 1 |
|---|---|---|---|---|---|
| tune | .874 | .874 | .803 | .803 | PASS |
| held-out | .818 | .886 | .803 | .859 | PASS only via the .80 bar |

  - Info/legacy lines FAIL.
- Mosaic: R51 beats EH and R44 in every cell, with ≤1 false PASS per cell (R44 had up to 8). The flag never fires at 15x (power floor; document it).
- WS-5K profile (d52036b): the sink sweep cost is rescue windows for 1–12 mates in collapsed pileups (chrM, decoys, rDNA/satellite). The worst window decodes 3.46 M records for 3 mates.
  - In rescue-only satellite windows, `used` is pure-IRR satellite reads, not rescued mates.
  - So per-motif pure-pair counts depend on which rescue windows exist, i.e. on the catalogue (a non-locality bug).
  - Bundled sinks cover only pack motifs (38), and none of AATGG/AAAG.
- Plan:
  - WS-5L (running): index-estimated density guard on rescue windows.
  - WS-5M: bundled sinks for all canonical motifs ≤6 bp, plus `irr_from_rescue` (legacy true), so IRR evidence becomes catalogue-local.

## 2026-11-16 (late night): WS-5L stack merged; WS-3O diagnosis; motif gate deleted

- Merged 626c51e (ws-5l-density). Default output is byte-identical: on the local HG002 rw2k slice the full VCF and TSV match ac8190d. check.sh full passes on both the branch and the merge.
  - Mate-rescue density guard `sink_gate.rescue_guard` (default off). It drops rescue-only merged windows when the index estimate exceeds max_records_per_mate (20k) × mates. The estimate uses BAM 55 B/record compressed, or 380 B/record uncompressed inside a block; CRAM uses the CRAI slices.
    - The review's BAM estimate test found a real bug: a chunk inside a single block was estimated at 0. Fixed.
  - Per-window TRL_DBG profile, and CRAM io counters (previously fetches=0).
  - `##tralala_model_params=<sorted JSON>` header line when overrides are given.
- sink_gate auto/motif modes DELETED (user decision, with numbers):
  - 0/7,766 expansion-set rows differ, and the gate was verified to fire.
  - 0 rw2k VCF diffs.
  - It drops 35–70 % of tract records, but tracts are only 1.5 % of the sweep, so there is no speed gain.
- The guard's expansion-set check came out 0/7,766, but it is VACUOUS: sim BAMs have no pileups, so the guard never fires. Sim realism fix in progress: `bench.py --background-extra` spikes real HG002 pileups (chrM, decoys, sinks, HSat, mate neighbourhoods) into expansion sims.
- Reseed like-for-like (fixed report; supersedes earlier tables), R51:

| stratum | R51 | R51pack | EH |
|---|---|---|---|
| intermediate_cmp | .800 | .818 | .839 |
| normal_cmp | .867 | .877 | .865 |

  69 % of the intermediate gap is long alleles at 0.7–1.0 × read length (C9orf72, FXN, TCF4). FGF14/EIF4A3/SCA3 contribute 0, because EH is equally wrong there.
- WS-3O (no code; the work stopped on machine load) diagnosed the 40-row near-read-length bundle:
  - C9 at 150 bp = read length is information-limited (flat likelihood above the longest-partial wall; EH spreads over 23–26 too).
  - The posterior median moves a correct MAP on 2 rows. Median off gives +2/40 with nothing else changed. A sim arm is testing it.
  - Unflagged duplicate stutter reads beat the truth (TCF4 s5). v3 and reseed BAMs are not dup-marked, while real pipelines are. The sim is building reseed-m (markdup).
  - The sim's stutter rate is the HG002 MLE (0.002 per unit; 0.0016–0.0028 by motif length). Our stutter_theta_pcr_free of 5e-4 is about 4× low. A sim arm is testing it.
  - FRDA mixed-unit (GAA)n(GAAGGA)n has far-flank weighting off (1 row). This is a small caller item.
- Sim arms on 06955e4, each on reseed1–5 and reseed1–5m:
  - R52 default;
  - R53 realigner on;
  - R54 median_min_map_mass 1.0;
  - R55 stutter_theta_pcr_free 2e-3.
- The user will decide whether reseed-m becomes the set of record, using both tables.

## 2026-11-17: realigner ON by default; WS-5M2/WS-3R started

- b49ad23 merges ws-3p-realign-loss (OUTPUT-CHANGING). The flank realigner is now on by default (user decision, from R53: rw2k HG002 exact .864 → .878, CHM .894 → .903, false hets 131 → 121 and 77 → 64; expansion sets net +9; mosaic equal or better; gates hold).
  - Loss fixes:
    - substitution floor `mismatch_floor_ln` -4.6 (a sample-only interruption is no longer cheaper as −1 unit plus an insertion);
    - band 3 → 6, with no move at the band edge or on a flat top;
    - tract-end flank check (`edge_flank_rate` 0.25, `edge_flank_slack` 1), so a sample-only insertion of 8 bp or more blocks the move. Insertions of 1–4 bp can still slip through (ponytail note).
  - r53loss slices vs plain on: HG002 losses fixed 7/13, gains kept 36/38; CHM 6/10 and 26/28; SCA12 2/2. Quick gates unchanged. `mode off` stays byte-identical to the pre-flip build.
  - Two independent reviews; the flat-top tie bug and the hardcoded tolerance were fixed before merge.
- 7f69dd1 merges WS-5L2. Guard η now uses a proportional IRR/plain split of dropped mates; keep_min_mates=50; the estimator counts the tile share plus a per-file BAM calibration; CRAM 60 B/record (measured 62.8). Default off, byte-identical.
- fbb4b01 merges WS-5M. `irr_from_rescue` (default legacy) and `tralala sinks --all-motifs-up-to` (opt-in in gen-sinks.sh). Pure-pair allocation gives the whole motif pool to any locus with at least one anchored IRR against a 0.05 background (the non-locality bug).
- HSat spike test: a synthetic AATGG locus in real HG002 context. Default calls hom 3991/3991 (20 kb) for every truth from 4/5 to 4/1000; EH gets 4/5 right. `irr_from_rescue=false` does not fix it and pushes the short allele from 4 to ~80. WS-5M2 (reference background + short-allele contamination + honest GQ) is running. TOP correctness bug.
- Sim findings:
  - Flank SNPs (snpA 1.5/kb, snpB 8/kb) are not what the realigner fixes; R53 = R52 on them.
  - WS-3Q: only 2/14 snpB long-allele errors are caused by SNVs; the rest is drift from no spanning reads. The quality-scored terminal-anchor fallback stays unmerged (branch ws-3q-flank-snv), because it costs HG002 controls.
  - The catalog-vs-pack gap (.739 vs .760, reseed-m) is 100 % on two-segment TRGT STRUC loci: FXS (CGG)n(AGG)n and FRDA (GAA)n(GAAGGA)n, long allele +1 second-segment unit. WS-3R is running.
- Reseed-m (dup-marked) barely moves the numbers. R54 (median off) and R55 (stutter 2e-3) are within noise, so no change. Only R51pack passes reseed gate 1.
- WS-5N confirmed on the cluster: the prep phase dropped from 21–37 s to about 2.8 s. R52/R53 HG002 run in about 180–189 s vs EH's 176–199 s on the same node.

## 2026-11-17 (night 2): R59 = 56d19f4 (segment grammar, satellite flank, PoolOnly)

- f52a12a: WS-3R (OUTPUT-CHANGING). On multi-segment TRGT branches, far-flank weighting was off, so partial reads running into the far flank only set a lower bound and their flank bases counted as repeat.
  - Partial tails whose units sit in one segment of a no-literal, unit-step branch are now weighed.
  - Results: FRDA nearrl caller 23 → 27/30; 1920-row 485 → 487; fullexact 27 → 28; 0 lost. The catalog-vs-pack gap on the reseed set is 100% FXS + FRDA.
  - The (n1,n2) split-count hypothesis was falsified.
- 9b538ed: WS-3S (feb89bf..edbb6a9). FAME8 guard test, pack decision doc, and spanning-pair far tails weighed with the same test (OUTPUT-CHANGING, small: SCA37 reseq2 18/27 → 18/26, noise per review).
  - The split-prior commit 5979366 was dropped. It enumerated split counts rather than true ones, so MAP and mass came from two models (GQ can contradict the call; REPCN vs MC can disagree). Re-land only with the real split counts in both MAP and mass.
- 56d19f4: WS-5M2 (OUTPUT-CHANGING).
  - HSat spike diagnosis: the locus sits inside degenerate HSat3. The pool comes from collapsed HSat rescue windows; the locus claims it via MAPQ<20 parked HSat reads and degenerate-flank "pure" mates; the flank probes match satellite 75–1800 bp away. A reference background is ruled out (hg38 HSat3 purity ~0.51).
  - Satellite-flank loci are decided from the reference: an in-repeat window within 500 bp. There:
    - MAPQ>=20 own-contig evidence;
    - anchors must agree with the alignment;
    - IRR must be at least +0.05 purer than the flank;
    - no pool share;
    - SatelliteFlank filter with GQ cap 10, also for FASTQ input and for IRR-blind flanks.
  - PoolOnly: an allele longer than the insert, sized from the pool while anchored IRRs are below 0.1 × the model's own expected anchored rate on the thinned profile. GQ <= 10; GT is never changed.
  - Results:
    - HSat spike: 4/5 → exact PASS; 4/120 and 4/1000 → under-call flagged GQ 2 (was 3991/3991 GQ 99).
    - rw2k slice: false-het exact 35 → 39; controls 164/164.
    - gcdrop 1000× and capture: 0 PoolOnly.
    - Satellite flank fires on 0/70 packs.
  - Two reviews caught the clinical blockers before merge: thinning and gc_ratio missing from the PoolOnly expectation.
- New findings, in progress:
  - WS-3T: in a capture panel with GC dropout, FXS 24/250 is called 24/72 (CI 67–78, excludes truth) and C9 13/50 is called 13/33 PASS GQ 42. EH under-calls too. The flank-based gc_ratio can't see pure-repeat dropout. Planned: a repeat-GC-aware expected IRR rate plus lower-bound output.
  - WS-3U: SCA37 pure-AAAAT alleles are reported as MC [1,41] (41 GAAAT). The sim's MC scoring now covers the caller arm.
  - At 1000×, large expansions get GQ 3–8 and a normal C9 13/25 gets GQ 5 (GQ-at-depth issue; diagnosis only).
- The rescue guard after WS-5L2 is call-neutral on rw2k (0/0 both genomes); RSS −38 %, CHM sink −17 %. Default-on decision after R59.

## 2026-11-17 (early morning): MC from read evidence; per-allele uncounted runs

- 49b83ff WS-3U (OUTPUT-CHANGING, MC only):
  - Per-segment motif counts now come from read evidence: a closest-motif unit tally, flank-partial unit majorities over counted segments only, and an uncounted run taken from the allele's own tails. MC is `.` when unknown (user decision).
  - Cause: `allocate_segment_targets` gave read-less segments 1 unit and the excess to the last segment (SCA37 pure AAAAT → `1_40`).
  - Gate results:
    - mc_exact 93 → 137 / 749 multi-motif rows;
    - right-total-wrong-split 126 → 84;
    - FXS AGG per allele 31 → 106 / 188;
    - 0 rows went from MC-correct to wrong.
  - REPCN/GT/GQ/FILTER identical on every gate.
  - HTT MC convention: TRGT counts CCA under CCG (doc example 17_9,24_9), same as tralala. Sim truth aligned (#126).
- 54df8c4 WS-3V (OUTPUT-CHANGING REPCN):
  - The pre-existing bug: an uncounted variable run (HTT CCG, DM2 tctg/tg, RUNX2 polyQ, XYLT1) had one length per class, from the short allele, so the long allele was miscounted when the alleles differed (HTT (CAG)60(CCG)10 beside CCG7 → 62–63).
  - Fix: the run length is a per-allele latent state, and run-completing reads are scored by stutter on every run-branch point. Partial reads also score the counted segment, which fixes a DM2 run swap found in review.
  - Synthetic results:

    | genotype | before | after |
    |---|---|---|
    | HTT 17/36 (CCG10) | 38–39 | 36 |
    | HTT 36/39 with differing CCG | 39/39 | 36/39 on every seed |
    | DM2 15/40 | 43 | 40 |
    | DM2 swap probe | 18–20/37 | 12/39 |

  - Gate: 1920-row 486 → 487, 0 lost; HTT band pack short alleles 39/43/16 → 13 (truth).
  - Watch: mosaic HTT i1-C7-s3 13/15 LowGQ → 13/14 PASS GQ10 (truth 13/13).
- In review / measurement:
  - WS-3T LowerBound, 1401fc9. Power-aware: every check must have ≥5 expected pairs to flag; the reach rule is kept. Capture: all FXS/C9 GC-dropout under-calls flagged; 30× 13/60 never flagged. 1920-row: 166 tokens flagged, 0 previously PASS. Sim R63 is measuring PCR-WGS 30× plus the GC stress cells. The default goes to the user.
  - Open: deep 1000× GQ (template cap 2000 plus the mosaic-vs-het GQ cap), RUNX2/XYLT1 uncounted-run tests, polyAla codon-mix MC.

## 2026-11-17: WS-3V2 XYLT1 long-run undercount, diagnosis (no fix)

- Case: `DBQD2_XYLT1` (internal, body) (7,16)/(12,25) calls 23-24, (7,16)/(17,25) 21-23 (test `xylt1_long_allele_with_longer_internal_run_is_exact`, still ignored).
- Per-class LL, seed 1, short allele fixed at (16, run 7), long allele (c, run 12):

  | c | span | partial | anchored IRR | total |
  |---|---|---|---|---|
  | 21 | -546.21 | -78.67 | 142.10 | -1005.69 |
  | 22 | -545.63 | -78.67 | 142.91 | -1004.94 |
  | 23 (MAP) | -545.68 | -78.67 | 143.63 | -1004.91 |
  | 25 (truth) | -547.53 | -78.67 | 144.76 | -1006.90 |
  | 27 | -551.44 | -78.67 | 145.54 | -1011.29 |

  Run 7 at c=24 scores partial -458.2: the run states work. The partial class is flat for c >= 21.
- Candidates checked:
  - Partial bounds use the body units only: correct.
  - Spanning pairs use the state's length (298 for (25,12), 283 for (25,7)): correct.
  - Far-flank weighting never fires: spanning far peaks are below 5.0, and the tails are not weighed on this multi-segment branch.
  - `run_factors` ratio: flat in c.
- Cause: geometry. From the 5' flank, anchor + 36 + 24 + 75 bp > 150, so partials stop at 21 units. The 3' flank is 163 bp of literal `tail` away. No read shows the count. Spanning pairs alone peak low: seeds 1-6 give 19-23. The passing control does too (20-24); there, partials that read the whole body pin the count.
- Fix: a new evidence path is needed. Reads anchored on the `tail` literal would read the whole body (body 75 + spacer 24 + 20 bp anchor < 150). XYLT1 is the only pack with a long edge literal. Under hg38 the locus is a 15 bp patch, so trimming the locus is not a small change. Needs a decision.
- Side finding: the short allele's partials read into the `tail` (overhang up to 140 > 93) but are not `closes_count`. The `tail` is a literal reported as 0 units, so `closed_segments` leaves the body open, and they only bound from below. MC `17_0` for body 16 (15 GCC + 1 GCT) is 2 GCC too many and 1 GCT short. The cause was not traced, and it is not fixed.

## 2026-11-17 (morning): GC realism, spanning-pair sizing, structure-aware IRR (parked)

- The deep-cell C9/FXS undercall is a simulator artefact. ReSeq2's learned fragment-GC curve over-represents GC 0.8–0.9 fragments relative to real HG002 (full-depth real: 0.80 → 0.89, 0.85 → 0.85; ReSeq2 1.30, 1.43). That inflates spanning pairs at GC-rich expansions by about 1.45×, which pulls lengths short. The sim's `gc = none` does not turn ReSeq2's curve off.
  - The bracket cells (raw, deepgc, deepirr, deepreal) show sizing at C9 ≥ 125 / FXS ≥ 250 moves 20–25 % with the IRR GC weight alone.
  - WS-3W (cap 20000) gives a confident wrong PASS on C9 13/49 and 13/50 in all 4 cells. Blocked.
- WS-3Z (fragment-GC latent-bias model) works at cap 2000 but breaks C9 controls at cap 20000. It ships default-off and is NOT merged (branch ws-3z-gc-robust).
- WS-4A (248e0dd, tests only): spanning-pair sizing is unbiased once its own expected count is included.
  - Synthetic, 4 insert models: 0–3 units low at 2.5× read length.
  - flatspan (real-like flat GC): R59 within CI everywhere; EH is the one biased low (−13/−20 at 2.0/2.5×).
- XYLT1 undercount, parked:
  - The expected in-locus / anchored-IRR count (`integrated_local_rate`) treats literals/spacers as pure repeat.
  - WS-4B made it structure-aware, but expectation and per-read placement (`anchored_irr_point_rate`) still disagree: the classifier absorbs ~30 off-motif bases, and the observed IRRs likely come from motif-like flank sequence.
  - Neither ws-4b-struct-irr (cancelling errors) nor the ws-4c-irr-window fallback 0f00360 (gate-identical, XYLT1 (17,25) = 20, worse than baseline) is merged.
  - Proper fix: one shared in-repeat eligibility rule for expectation and placement, counting off-motif bases from the actual flank/literal sequence.
  - No gate covers XYLT1.
- Mosaic: the dup-marked _m sets show the remaining wrong PASS are low-fraction mosaic expansions called as hets at GQ 11–16, not dup artefacts.
- GQ calibration (WS-3Y, all local gates): PASS GQ 10–14 is 53 % right, 15–19 78 %, ≥ 20 ~95 %. The LowGQ threshold is a hardcoded 10.

## 2026-11-17 (late morning): user decisions; R59/R63/R65/R66/R67 results; handover

- User decisions:
  - PASS floor GQ ≥ 15 for short reads, 10 for long reads.
  - Dup-marked sets and flank SNPs at 1.5/kb are the record from the next generation.
  - 4-variant GC gate (no wrong PASS in raw/deepgc/deepirr/deepreal): `$C/bin2/gcgate.sh`.
  - LowerBound: fix the trigger, then default on.
- R59:
  - v3 and v2 gates PASS; reseed-m intermediate .815 vs EH .839 (gate 1 info FAIL); mosaic beats EH in all 6 cells.
  - rw2k exact: HG002 1623 / CHM 1822 (EH 1610 / 1800).
  - New false expansion at chr13_99464136 ATCC (24 → 964, regressed vs R57) and chr21_37383837 TG (22 → 1570, CHM). Both are sink-pileup loci.
- R63 (LowerBound):
  - Correct on capture, GC stress and PCR-WGS 30× (7/7); 0 effect on real data.
  - But in the 30× expansion sets the lower end exceeds truth on 33/107 flagged rows, concentrated at 1–2× read length (the spanning regime). Fix in progress on branch merge-3t.
- R65:
  - v3 identical apart from MC.
  - MC fails the invariant sum(MC) == REPCN: HTT drops interruption units, DM2 folds CAGC, and FXS AGG MC is 0/41.
  - HTT on tralala-uncounted at 30× is poorly sized (GQ 0–5).
- R66 (cap 20000): no time or call change on rw2k. Still blocked by gcgate: C9 13/49–50 wrong PASS, plus 13/25 → 26 PASS GQ 99 at 1000×, where GQ saturates.
- R67 (WS-4D mosaic GQ cap): mosaic wrong PASS on tuning 7 → 1, but sealed only 20 → 17. Not targeted: at floor 15 it costs 17 correct hets. Revision in progress.

- WS-4D (OUTPUT-CHANGING, GQ/FILTER only, no GT change): low-fraction mosaic expansions called as PASS hets.
  - Diagnosis: in every wrong-PASS C8 row the mosaic `a/a + b` already beats the het on all reads (+3.6..+4.9 nats). The het is kept because the switch needs 6.5 nats total and 2.0 on resolving reads, and the long allele has few enclosing reads (read_llr −0.8..+1.0). `het_gq_vs_mosaic` phred-scaled the het's shortfall of those strict switch thresholds, not the het-vs-mosaic odds, so it gave GQ 11–16 and PASS. The prior and eligibility are not the cause.
  - Fix: a kept het's GQ is also capped at the Phred odds of (`pass_gq.mosaic_prior_nats` − whole-read mosaic gain), default 5.5. A 1e9 prior restores the old cap byte-identically (checked on the mosaic gate). `pass_gq.low_gq_below` (default 10) is the LowGQ floor, byte-identical.
  - Prior window: 5.24 or more keeps the balanced 19/42 30x het test at GQ ≥ 20; 5.77 or less puts DM1 C8 s1 below 10. The window is narrow and tuned on these rows.
  - Mosaic gate: wrong PASS 6 → 1 (the remaining one is HTT 13/14 at GQ 10, a 1-unit error, not a contest); exact 60/84 unchanged.
  - 1920-row gate: exact unchanged; 2 wrong and 2 right PASS → LowGQ (dm1_19-35_s6, a true het indistinguishable from a 12 % mosaic). PASS GQ 10–14: 21/40 → 28/45 right.
  - No other gate changes FILTER or GT; many correct hets lose a few GQ points.
  - Still open: these rows get no MOSAIC_* INFO; that needs a weaker switch, which breaks SCA12-like true hets.
- WS-4D follow-up (OUTPUT-CHANGING, FILTER/GQ only): per-read-type PASS floor and a targeted mosaic cap.
  - Floor: `pass_gq.low_gq_below_short` 15 (user decision) and `low_gq_below_long` 10, chosen by the run's effective tech; the LowGQ header names both. Floor 15 alone vs floor 10 (1920-row gate): 21 right PASS lost, 19 wrong PASS removed.
  - Cap: applies only while mosaic − het > −`pass_gq.mosaic_competitive_nats` (default 0: the reads must favour the mosaic). k does not separate the losses: the 9 correct hets that dropped below 15 at prior 5.5 (17→13 and similar) all have the mosaic ahead by about 2.5–2.8 nats, so every k ≥ 0 still caps them.
  - Prior: `mosaic_prior_nats` 5.5 → 6.5. On the 1920-row gate at floor 15 with no cap: 26 wrong / 278 right PASS. At 5.5 (k 0/1/3): 26 / 269 (9 right lost, 0 wrong removed). At 6.5/7/8: identical to no cap. Mosaic gate at floor 15: 0 wrong PASS for every setting, cap or not. Locally the cap at 6.5 is inert at the floor; it still caps C8-like hets (gain +3.6..+4.9 → GQ ≤ 13). The R67 held-out benefit was not re-measured.
  - Dropped (R68): at 6.5 the cap removes nothing beyond floor 15 on all 12 sim sets; at 5.5 it costs more than it saves. The cap code and both knobs were deleted, and `het_gq_vs_mosaic` is back to the v0.2-integration switch-shortfall cap. Only the per-read-type floor ships. Het-vs-mosaic odds belong in a future, properly specified model change.

## 2026-11-17: fce685e per-read-type PASS floor merged (release note)

- LowGQ is now set per call from the read technology: GQ < 15 for short reads (was 10), GQ < 10 for long reads (unchanged). A `##tralala_low_gq_below=<ShortRead=15,LongRead=10>` header line records it. Genotypes are unchanged.
- Effect on the tuning benchmarks:
  - removes 22 wrong PASS calls: 16 low-fraction mosaic expansions called as hets, and 6 germline;
  - demotes 34 of 1535 correct germline PASS calls (2.2 %) and 16 correct mosaic-set PASS calls to LowGQ.
- The het-vs-mosaic GQ cap was dropped: R68 showed it inert at prior 6.5 and costly at 5.5.
- Long-read gate 3 on the merge head is pending as sim R70.
- LowerBound v2 (merge-3t c6f1545) is pending as sim R69.
- WS-4F (unenclosed-allele insert-model σ_bias, branch ws-4f-unenclosed-gq) is in progress.

## 2026-11-17: 58a7cb7 IRR stutter mixture merged; WS-6 status

- Merged f999fdf (WS-6A): an in-repeat mate's placement mass is a mixture over the allele ±1–3 units, weighted by the existing `stutter_probs_7`. No new knob.
  - R72 vs R71: gcgate wrong PASS 2 → 1 (FXS deepirr 24/45 fixed). v4 tune gates identical (1 wrong PASS removed, 0 right PASS lost). v4 heldout normal .851 → .862. Mosaic, gcrun and long gates identical. LowerBound 98/107 inside, unchanged.
  - Same-node timing on HG002 rw2k: within ±1 % of R71.
- Falsified (WS-6A): the C9 13/25 → 26 gcgate row is not count-term overdispersion. The gamma-Poisson φ is already 0.04, and raising it to 1.0 changed nothing.
  - The cause was in-repeat mate placement. It counted every 1 bp shift where only 1 in 6 keeps the unit phase, so 26 was favoured up to 7×.
  - Separately, the flank unit CGCCCC is one mismatch from GGCCCC.
- Candidates in flight:
  - ws-6f 8ba18e7 = R77: in-phase IRR placement + a supra-read GQ rule + `irr_robust`. Pending: the rlen cell and an edge-flip audit (does the new GQ rule cost right PASS near read length?).
  - ws-6i 7e1161e = R78, a compound split + per-segment states. Fixes three sim-found defects:
    - FAME1 pack false het from the branch penalty;
    - HTT short allele −2, caused by the flank realigner on split segments;
    - RUNX2 per-segment overconfidence.
  - ws-6j: SCA17 same-motif segments.

## 2026-11-17: integration merges R82 + R84 + R83 (caller-side cluster rungs)

- From R82 on, the caller session submits its own rungs on bih-hpc ($C/bin2/r8N*.sh). The sim session finished R81 and rw77.
- Merged 99df8e1 (R82, C9 line):
  - in-phase IRR placement, `irr_robust` outlier share;
  - supra-read GQ rule;
  - mixed-unit phase-blind fallback (EIF4A3 10/16 point-CI collapse fixed).
  - R82 vs R72: GC gate 0 wrong PASS, the first build to pass it.
  - v4 tune intermediate_cmp .803 → .817 (EH .859), normal .852 → .841. Held-out gates identical; 0 calls changed, 1 right PASS lost (tune), 1 wrong PASS removed (held-out).
  - Near-read-length edge audit (R77, sim): ~20 wrong PASS removed for 6 right PASS lost near the floor.
- Merged 29f2dee (R84): LowerBound now fires on unspanned supra-read alleles even when the pure-pair count matches.
  - FXS 24/250, 24/500 and C9 13/125, 13/250 now carry LowerBound.
  - Audit: v4/gcrun/pcrwgs 127/128 inside, capture 28/28, gx sets 214/215 (known OPDM_FAM193B), 0 PASS demoted.
- Merged 6e84d44 (R83, depth temper, default on). Pre-registered default rules were met on the fresh SEALED deep cell deep_ho (594 genotypes, 100×/300×):
  - PASS precision .596 → 1.000;
  - wrong PASS removed 103, right lost 71;
  - 0 calls changed.
  - It is identical to R72 on v4, mosaic, gcrun and compound.
- Still open:
  - 30× enclosed GQ 15–19 is overconfident (14 % error), and the temper does not reach it.
  - At depth, read-length-edge sizing trails EH by 49 exact on deep_ho.
  - The compound line (R80, +36 right PASS) carries 2 overconfident wrong PASS. afa6a2e (R85) removes them but costs 4 right PASS locally; R85 is pending.
- v4 tune EH-only exact rows (R72): 18, of which 10 are compound loci (HTT ×5, RUNX2, SCA17, DM2). A 5-seed reseed (R72/R80/R82, plus R86 = median off) is running to separate real gap from seed noise.

## 2026-11-17: integration afc176b (+ compound R85); EH gap measured over 5 seeds

- Merged afa6a2e (R85, compound line): vs R72, exact +54, right PASS +30/−2, 0 wrong PASS added in any cell. R87 confirmed 2850585: all gates pass, GC gate 0 wrong PASS. R88 confirmed afc176b: gate 1 PASS, GC gate 0 wrong PASS.
- The EH intermediate gap over 5 dup-marked reseeds (v3dev reseed1m-5m):
  - Aggregate: EH .835±.022 vs R72 .774, R80 .784, R82 .790 (R86 = median off: .782).
  - The aggregate is NOT like-for-like. 150 of our 385 intermediate rows have no matching EH whole-locus row, because EH scores compound loci per segment.
  - On matched rows (n = 235), R82 has EH-only 5 vs us-only 4 (intermediate) and 4 vs 4 (normal). That is parity. The v4 tune single-seed encgap agrees (7 vs 4).
  - So gate 1's intermediate_cmp gap (.817 vs .859, n = 71) is about 3 genotypes, within noise.
- The median-off reporting step (7da3b32, R86): +.008 over 5 seeds, within noise. Not merged.
- Insert-histogram bias (ws-7d) is 13–18 bp short. The read-window part only fits the simulator's haplotype-limited BAMs, so it was rejected. A locus-exclusion-only variant is under test (ws-7d2).
- 30× enclosing-read outlier mixture: dd0f2fd plus 373d202 (off in segment sub-solves).
  - At GQ 15–19, error goes 20 % → 11 % (target 5 % not met).
  - 2 wrong PASS removed, 1 right PASS lost. R89 is pending.
- Long-read GQ (ws-lr-8, 5b7e8c3): the 9 wrong long PASS → GQ 9. L8 is pending on the sim.

## 2026-11-17: merges L8c, ws-5x (memory), R93 (deepedge + gross calls); integration 61691bd

- L8c a39925f, long-read GQ caps:
  - One-sided hom lean and imprecise somatic median are on; the mixed-motif cap is off (it capped 21 exact DM2 calls).
  - Open: 2 right PASS lost / 6 wrong removed. Sealed: 2 / 6.
  - Long PASS error at GQ 10–14 is 2.3 % → 1.0 %; HG002 and PureTarget unchanged.
  - The merged head's long calls are identical to L8c on all 5 open long sets (sim L9).
- ws-5x b984a8f: sink-sweep records are reduced to summaries during decode.
  - HG002 BAM: 85 s / 7.4 GB → 70 s / 1.9 GB.
  - CHM CRAM: 1048 s / 11.1 GB → 809 s / 3.6 GB.
  - Byte-identical on HG002, CHM and 404 v4 configs.
- R93 c96916b:
  - ws-7f 06f0125: on a one-tract counted branch, the IRR mate's far end is now scored next to an empty second segment. This fixes FRDA +1..+4 and FXS at the read-length edge.
  - ws-7g2: DM2 interruption fold; FAME8 re-tiling tie.
  - Results vs R88: 0 wrong PASS added in 17 cells, 2 removed; right PASS +13/−7; deepedge exact +34; GC gate 0.
  - mosaic_gq 5.5 was rejected (5 right lost per 1 wrong, the same result as R68) and stays at 6.5.
- R89 (30× enclosing-read outlier mixture) is not merged: 5 wrong removed vs 11 right lost against R88.
- Rejected: insert-histogram read-window correction (simulator artefact); median-off reporting step (+.008 over 5 seeds, noise).
- deepedge after R93: the FRAXE/C9/DM1 −1 bias remains (spanning + count favour −1); ws-7i is on it. ws-5y CRAM I/O batching (76a65f8) is pending its CHM run.
- Same-node cost on HG002 30×: tralala 105 s / 7.4 GB before ws-5x; EH 197 s / 0.4 GB; GangSTR 43 s; HipSTR 72 s.

## 2026-11-17: merges ws-7k (DM2 fold fix), ws-5y (CRAM I/O), ws-7l (insert window); integration d4d9702

- ws-7k 55b6b61 fixes the R93 regression (DM2 v4 tune sweep-0000 140/232 → 140/180 PASS).
  - Cause: ws-7g2's fold-back over-counted.
  - Fix: fold only when the tail run's outermost unit is the closed segment's motif.
  - R94 gates: 1/2 PASS, GC 0, long gate 3 PASS.
- ws-5y 76a65f8, CRAM: one sorted pass per fetch, 4 MiB buffers, shared reference. Byte-identical.
  - CHM CRAM warm: 809 → 696 s. HG002: 70 → 65 s.
  - Against EH: HG002 3× faster. CHM still 1.9× slower; CRAM decode CPU now dominates. Memory is about 5× EH (see #56).
- ws-7l a630db7: insert histogram fitted from locus ±1500 bp flank pairs (the old window spanned all reads, 81–160 Mb), plus a pure-pair rescue pad.
  - R95 vs R94: 0 wrong PASS added, right PASS +5/−3, exact net +1.
- Gate 5 (expanded alleles; within 10 % or CI-contains, plus band) was adopted by the user via tralala-sim #133. R93 tune 319/388 vs EH 198/424.
- Falsified: het allele-balance GQ (ws-7m).
  - In true germline hets the long allele gets only a 0.22–0.25 share of enclosing reads, because read length biases enclosure.
  - A 12.5 % clone therefore looks like a het. No setting met the bar: clearing clone-hets cost ≥ 100 right PASS.
  - The mosfrac cell (open) shows we already beat EH on minority clones (f = 0.25: 4 vs 10 clone-as-het at 30×).
- Limit (mosaic clones at 30×): the full-likelihood mixture test already exists. `het_contest` fits the minority share over all fragment classes, and `het_gq_vs_mosaic` caps a het's GQ by the mosaic−het LLR.
  - Threshold sweeps: R68 prior, then ws-7g min_llr 5.5 and 3.0. Each cost ≥ 5 right PASS per wrong PASS removed.
  - A 25 % clone at 30× gains about 3 nats over a het, inside the germline het range, so the reads lack the information.
  - Floor: mosfrac f = 0.25 at 30× has 2 clone-as-het PASS (EH 10–13); 100× has 0. The DM1 mos_tune_m C8 case is the same limit.

## 2026-11-18: merges ws-7o (spacer_lost GQ), ws-7r (template cap), ws-5z (CRAM decode); integration 85cd46f

- ws-7o 662ff1d + aff3e5f: one-tract read-end scoring skips spacer_lost branches (HTT GQ). Adds the `gc_dropout.span_tie_ratio` knob, default 1.0 (inert).
- ws-7r 5a11a3d: distant background pairs are dropped before the `max_short_templates` stride, not after.
  - Truth trace: about half of the true IRRs were thinned at 300×.
  - R96: tune 320/388 vs EH 198/424; heldout status .940; missed pathogenic 12.
- ws-5z fc1493d: CRAM records go straight to BAM bytes, with one-request contig reads. Byte-identical. CHM CRAM 1048 → 483 s (about 1.3× EH).
- DRPLA 300× after 5a11a3d (deepedge-sub, 33/cell): wrong PASS 0 → 0, PASS 6 → 5, exact 23 → 16.
  - Every changed row is a LowGQ;WideCI ±1 at 46–52 units (about read length), spread symmetrically.
  - Net exact at 300× over DRPLA, FRAXE and C9: 56 → 53. Non-gating.
  - Falsified (ws-7t, code reading): "distant pairs with pure far mates are dropped". The test already keeps any pair with a mate at ≥ 0.85 purity. 5a11a3d moved the same test before the stride, so the change is more surviving templates and a thin ratio closer to 1.
- CAG sink catalogue (f326a8a, AGC=160; DRPLA mates in sinks 57 → 115/116) is calling as R97 (2adb540). hg19 sinks were regenerated from the cluster FASTA (bfdb5bb): non-AGC rows unchanged.
- Merged ws-5s2-cand (CAG sinks, AGC=160, + hg19 bfdb5bb) as 2e71dcf; check.sh full passes.
  - R97 vs R96: 0 PASS flips in v4 tune/heldout, deepedge, deep_ho, mbranch, compound, htccg, gcrun, rlen and mos_tune.
  - Gate 5 PASS. Heldout expanded within-10 % 199 → 203/388. mosfrac identical; long identity identical (L97).
  - The real-data cost check runs with the codec build.
- drplaseeds (DRPLA 300×, 10 fresh seeds × dist −4..+6, 110 sweeps): exact R95 66, R96 73, R97 73, EH 62. Wrong PASS 0 in every arm.
  - The deepedge "regression" was a 3-seed draw; 5a11a3d is net +7 exact on DRPLA. DRPLA is closed.
  - PASS 13 → 10: three exact calls near the floor (GQ 15–20 → 12–14) at dist −4..−2. That is GQ softening, folded into the GQ calibration item.
- ws-5w f133595 merged (298a04c): own rANS Nx16 + tok3 CRAM 3.1 decoders, falling back to noodles per slice. Byte-identical; local CRAM 3.1 -t 8 19.8 → 13.8 s. Review fixes: bounded frequency tables, length checks, committed 3.1 fixture.
- ws-5z on CHM (sim, same node): 446 s vs EH 376 s (1.19×; was 1.85×), CPU −47 % vs EH, 3.2 GB. The sink sweep is 394 s and still re-reads containers (rchar about 42 GB); ws-5v is merging windows.
- ws-7s c7bd174 merged (R99 = 71bc726): read_guard floors a lone enclosing read more than one unit shorter than ≥ 3 others.
  - R98 (no minimum) lost SCA2 22/32: its short allele had 1 enclosing read in that draw.
  - R99 vs R96: 0 right PASS lost in every cell. Wrong removed: TBX1 (v4 tune) and the FXS mf3 s0002 chimera. Gate 5 PASS. Long identity identical. FECD3 25/38 stays a wrong PASS (R96 state).
  - `long_partial_floor` ships off: on, it fixes C9 rl1 s0000 and FXS mf3 s0005 but breaks 2 mosaic tests.
- Rejected: ws-7u `long_partial_floor` on (R100 5a2423c; R101 1ed9202 review fix).
  - R100 vs R99: 2 wrong removed (rlen C9 rl1 s0000, mosfrac FXS mf3 s0005) against 18 right lost and 4 gained.
  - The lost rows are exact homs in the mosaic sets (DM1 19/19, HTT 24/24: GQ 22–38 → 2–12) and HTT CCG hets in htccg. A somatic clone gives a hom one long partial, so the hom pays the 1e-4 floor.
  - grossedge (120 fresh 30× sweeps of both patterns) has 0 wrong PASS on R99, so both targets are rare draws (< ~5 %). The knob stays off; don't retry a count-gated hom floor.
- CHM CRAM, same node (rwspeed99): 298a04c (CAG sinks + own 3.1 codecs) calls identical to fc1493d; 449 vs 453 s wall (EH 374 s). HG002 BAM identical, 66 vs 63 s (EH 154 s). ws-5v e7bbde5 (3.0 skips capture; fill-end reads) is on CHM now.
- 30× GQ calibration (sim gqrel/encrows on R99, open sets, reseq2 arm):
  - The overconfident stratum is 30× × enclosable (long allele ≤ 127 bp at 2×151) × trinucleotide: GQ 15–19 7/37 wrong, GQ 20–24 1/37. Everything else (≥ 100×, unenclosed, motif ≥ 6) shows no excess.
  - Pre-registered rules, both rejected:
    - "a called enclosable allele has 0 enclosing reads": 6 wrong, 22 right.
    - "minimum enclosing support ≤ 1": 6 wrong, 40 right.
  - A flat shrink costs about 33 right for 7 wrong. No candidate meets the rule, so this tail is the information floor (single-draw hets with a sparsely enclosed long allele), recorded as a limit.
  - Part of the GC-rich rows (SOX3, PRTS_ARX) is ReSeq2 GC read damage (#129, about 4× real HG002); the sim is quantifying it.
- Gate 1 intermediate on tune (.817 vs EH .859) is closed. encgap R99 matched rows: EH 62 exact vs ours 59 of 81.
  - Our 4 EH-only misses are long alleles with 0 enclosing reads at 30× (±1–2; three already LowGQ) plus SOX3, the sim GC-damage row.
  - CJD_PRNP is an EH segment-convention row. Heldout shows the reverse (.873 vs .845). Seed noise; not a model gap.
- Enclosing recovery (sim encsurv2, v4 tune 30× enclosable): caller `enclosing` / truth reads = 0.994 (1996/2009); BAM exact-flank proxy 0.755.
  - Flank realignment rescues the missing reads, which confirms the 30× tail is an information floor.
  - Outliers: TBX1 0.70 and PRTS_ARX 0.82 (polyalanine GCN); ws-7v is on them.
  - Sim realism: exact 12 bp flanks on real HG002 30× 0.881 vs sim 0.850; no realism fix needed.
- ws-7v (no code): the TBX1 and PRTS_ARX enclosing undercount is legitimate.
  - Of 240 truth enclosing reads, 47 were not counted: 34 became spanning pairs, 11 were unmapped with no flank anchor, 1 partial, 1 absent.
  - Every lost read failed its flank anchor. The lost reads carry a median of 27–33 edits per 151 bp (counted reads: 0) and about 50 low-quality bases. They are not rejected for codon phase, MAPQ or duplicates.
  - Loosening `flank_max_err` would over-count in GC-rich low-complexity flanks. No fix.
- ws-5v merged (14568bc):
  - CRAM container reads stop at the planned container run (index next-offset) instead of a 4 MiB refill.
  - Own decoders and capture run only for CRAM ≥ 3.1; 40bd731 had cost CHM 3.0 +9 % wall in capture overhead.
  - CHM same node: sink-sweep rchar 41.7 → 17.3 GB, wall 519 → 507 s (EH 377 s); calls identical to 298a04c.
  - Decode CPU now dominates. ws-5u is writing an own rANS 4x8 decoder so 3.0 slices can use our path.
- gcab A/B (sim #129 prototype: GCN-tract crossing reads with ≥ 10 haplotype edits redrawn at HG002-like damage; 32 sweeps, same truth), R99 71bc726:
  - Both GC-rich ±1 wrong PASS calls turn right in B: PRTS_ARX 12/20 (A 12/19 PASS GQ22 → B 12/20 PASS GQ27) and SOX3 15/16 (A 15/15 GQ18 → B 15/16 GQ99).
  - TBX1 15/15 goes from LowGQ GQ8 to PASS GQ32. ZIC2, PRTS_ARX and SOX3 exact +1 each. Wrong PASS 2 → 0, right PASS +3, 0 lost. HTT excluded (partly healed).
  - So the GCN ±1 wrong-PASS tail on v4 is a simulator damage artefact (#129, about 3–5× real), not a caller defect. No caller change.
- Formal gcab A/B (sim #136 gcheal.py, 169 reads healed; HTT a true control), R99:
  - HTT: 0 changes in 8 rows.
  - GCN loci: wrong PASS 2 → 0, right PASS +1 (TBX1 15/15), 0 right lost, exact +2 (PRTS_ARX 12/20, SOX3 15/16). This confirms the prototype result.
- ws-5u merged (216ffad): own rANS 4x8 decoder; own block decode now applies to CRAM ≥ 3.0 (100 % of local 3.0 slices).
  - CHM same node, warm round: 471 → 438 s wall, 1355 → 1257 s user (−7 %); calls identical. EH: 378 s.
  - New finding: CPU/wall = 2.9 of 8 cores (EH 6.4). The sink sweep (387 s wall, 1086 CPU-s) scales poorly, so parallelism, not decode, is the remaining lever.
- ws-5t merged (f724fb5).
  - Cause of 2.9/8 cores: fixed ceil(jobs/readers) blocks per 500 kb window, so with 8 readers only 5 worked; CRAM was also capped at 4 readers.
  - Now readers take jobs from a shared counter, results are re-sorted by job, and CRAM opens one reader per thread.
  - Same node, warm: CHM CRAM 414 → 372 s (EH 375; first time at or below EH), RSS 3.28 → 3.19 GB. HG002 BAM 116 → 104 s (EH 288; slower node). Calls identical.

## 2026-11-19: v5 benchmark (sim, GC heal by default per the user) becomes the rung reference

- v5 = v4 design on fresh seeds, plus gcheal on sweeps whose tract overlaps a GC run (389 of 618 reseq2 sweeps per set). v4 stays frozen.
- R99 (71bc726) baseline:
  - Tune (open):
    - gate 1 PASS: intermediate .845 vs EH .817; normal .862 vs EH .874;
    - missed pathogenic 8/265 (EH 44/263); false pathogenic 2/333;
    - beyond 5× 82/104 (EH 9/114); very long 61/82 (EH 7/90);
    - PASS 377: 375 right, 2 wrong. Both wrong are ±1 at the GQ floor (FXS 24/41 → 42 GQ15, GLS 21/40 → 39 GQ18).
  - Heldout (sealed, pooled):
    - gate 1 PASS: .845 vs .831, .851 vs .851;
    - status .958 (EH .877); missed pathogenic 7/265; gate 5 ok 330/388;
    - PASS 377: 374 right, 3 wrong.
- v4's 7 ±1 wrong PASS on tune drop to 2 on v5. The GCN rows are gone, which confirms they were simulator artefacts.
- Process correction (sim audit): the ws-5t cluster timing used c8bdecc, but the merge brought in f724fb5 (review fixes: +121/−77 in harvest). The sim is running a byte-identity sweep of 6b7e751 against R99 on all of v5 tune+heldout. New rule: time and identity-check the exact SHA that is merged.
- Identity PASS (sim): 6b7e751 (merged ws-5v + ws-5u + ws-5t) vs R99 on all of v5, both arms, caller and pack: tune 4136/4136 files identical, heldout 4136/4136. The speed merges change no output.
- ws-5s merged (exact SHA 0d89bd2).
  - CRAM reference cache: one entry per contig, idle contigs evicted oldest-first past 256 Mbp, serialized loads.
  - Removed after review: an in-use wait (rayon deadlock risk) and a failed fetch that kept its contig held.
  - Real CHM CRAM, same node: peak RSS 3.28 → 2.72 GB (−17 %; local sets showed −25 to −40 %); locus-fetch hwm delta 2.7 → 1.8 GB. Wall unchanged within noise (the node was shared with the sim thread-count check).
  - Sim thread-count check: -t 2/4/16 identical to -t 8. Peak RSS t2 2.38, t4 2.51, t16 3.10 GB; -t 16 wall 274 s vs EH 375 s at 8.
  - HG002 BAM unchanged (1.83 GB). The remaining memory is per-thread decoders and the read hold (`RawReadRecord`, about 660 B/read).
- Long reads, L99 vs all competitors (sim lrcmp, shared rows): first on exact in every open set.
  - lr2n 484 vs treat 429; lr2o 481 vs 420; lrx 210 vs trgt 146; lrfd 61 vs 46; lrxs 51 vs 22.
  - Only 16 rows where a competitor is exact and we are not, all ±1 and LowGQ (0 PASS). One pattern: adjacent-allele hets (41/42, 2/3) collapse to hom at GQ 9.
  - No long-read gap.
- v5 tune GC undersizing: caller paired_irr is 15–60 % of the BAM-retained in-repeat pairs at GCN loci (500 units), against about 100 % at AT/plain loci.
  - ws-7w traces rejection reason × read damage. The sim builds v5.1 (gcheal now also covers stutter molecules; v5.0 frozen). v5 rungs are on hold until then.
- ws-5r bfd8a16 (ReadBag: packed per-locus read hold), same node, warm, calls identical:
  - HG002 BAM peak RSS 1.90 → 1.59 GB, wall 62 vs 62 s (EH 151 s, 0.40 GB).
  - CHM CRAM 2.79 → 2.35 GB, wall 371 → 362 s (EH 374 s).
  - Merge pending the sim's v5.0 identity sweep.
- ws-7w 4aafc6c (GC IRR pool: all-codon purity, per-locus motif pairs, pool label = canonical_motifs[0]):
  - Real HG002 and CHM, full rw2k catalogue: calls identical to 66699b8, so no leak to FMR1/FRAXE in normal genomes.
  - Local full-packs: TBX1 500 217 → 277, HOXA13-I 218 → 243.
  - Pending: the sim leak103 test (≈ 50 expansions, full packs) and the R103 PASS audit.
- Merged ws-5r (bfd8a16, sim identv5 4136/4136) and ws-7w (4aafc6c) as integration e21190b; check.sh full passes on the merged head.
  - R103 (4aafc6c) vs R99: 0 PASS flips in 17 cells; v4 gate 5 tune 320 → 325, heldout 326 → 330; 0 normal inflation; real HG002/CHM rw2k identical.
  - Leak test: 1 extra pooled pair on an already-phantom FRAXE call.
  - GC 500-unit alleles: PHOX2B 255 → 438, TBX1 217 → 277, ZFHX3 313 → 368, HOXD13 349 → 393.
  - Pending: the sim identity of e21190b vs it4R103, then R103 on v5.1.
- Open:
  - SCA8 length model overshoots (+80–110 at 500, pre-existing; counted pairs ≤ truth);
  - FOXL2 pairs map to GC sites missing from the sinks;
  - HOXA13 multi-pack sharing;
  - phantom genotypes from pooled pairs at loci with zero own reads (NoReads no-call is a user decision).

## 2026-11-19: v5.1 (stutter-aware GC heal) + R103 = e21190b is the new rung baseline

- v5.1 vs v5.0 (R99): PASS unchanged; 70 LowGQ long rows changed (TBX1 500 222 → 257). The stutter damage was real but minor.
- e21190b identity vs it4R103 (4aafc6c): v4 tune 4136/4136, heldout 4136/4136, mbranch 384/384, gcab A/B 112/112.
- R103 on v5.1 vs R99:
  - gates 1/2 PASS; 0 PASS flips (tune 215/0, heldout 217/2 both);
  - gate 5 tune 324 → 333/388 (very_long 61 → 66, beyond_5x 80 → 83), heldout 331 → 338;
  - 0 normal inflation; L103 long identical.
- Correction (sim): v5 tune's 2 wrong PASS (FXS 24/41 → 42, GLS 21/40 → 39, GQ 15–18) are on the native LONG-read arm. Short reads are 215/0.
- Open: SCA8 length overshoot (ws-7x), NoReads no-call (ws-7y, user chose no-call), rescue_guard re-measure (rwguard), FOXL2 sink gap, GC very_long still about 45 % short, long-read ±1 at GQ 15–18.
- ws-7x (no code): the SCA8 overshoot is a simulator in-repeat coverage bias, not the caller.
  - Manifest fragments fully in-tract vs uniform placement: SCA8 1.35–1.37, FRDA 1.27, HOXA13 1.09, BPES 0.96, NOP56 0.83, TBX1 0.83. The bias is motif-specific and not monotone in GC.
  - The caller's expected pairs at truth match uniform placement within ~5 %; its length is where expected = counted. Asked the sim to check per-motif in-repeat/flank depth on real HG002.
  - Side notes, not fixed: GC ratio uses the first motif (CTA), not the expanding one; decoy-mapped pairs can reach 20 bp into the flank vs the 4 bp model allowance.
- Unenclosed-allele GQ rule rejected again, on clean v5.1 + v5.0 native data (377 PASS: 2 wrong, 375 right).
  - Flagged wrong / right: (a) 2 / 118; (b) het long-unenclosed 2 / 102; (c) plus GQ < 25: 2 / 21.
  - The 2 wrong PASS (native FXS 24/41 → 42, GLS 21/40 → 39) are the 30× sparse-draw floor. Don't retry.
- Fragment-end realism (sim startbias, HG002 30×): read starts in-tract vs flank, real vs sim. GC < .5: 1.28 vs 1.44; .5–.7: 0.86 vs 1.03; ≥ .85: 0.91 vs 1.19.
  - The sim puts 15–30 % more fragment ends inside repeats. Real AT-rich tracts also over-start, and real GC-rich tracts under-start.
  - Caller takeaway, pending CHM replication: real in-repeat depth ≈ 0.9 × flank, and sim-calibrated length is slightly optimistic. The sim fix is a ReSeq2 fragment-end correction.
- ws-5p 18c0135: the sink generator adds mixed-codon degenerate tracts (hg38 +1702 rows, about 68 kb; existing rows identical). 3 of 4 FOXL2 landing sites are covered.
  - Locally 11 sets byte-identical, sweep cost within noise.
  - FOXL2 pool 1 → 39 pairs, but paired_irr 17 → 18: a label mismatch (pool AGC, FOXL2 weights under CCG). SOX3 363 → 412, TBX1 325 → 364.
  - ws-7v2 unifies degenerate-family pool labels on top.
- ws-7z 026b4a5: per-sample in-repeat depth (eta), redesigned so an expansion can't inflate its own motif's eta (short tracts, pool-pure and soft-clipped reads excluded, locus windows excluded). Default off.
  - Synthetic expansion test: 7.67 → 1.0. Locally no tracts survive (eta 1.0).
  - Real HG002/CHM run rweta and sim cells pending.
- R104 (NoReads, min 2 own reads) on v5.1: 0 changes. R105 = f60c90f (+ rescue_guard default on, user decision; real-data identical, 15–20 % faster) is in rung. The sim's low-depth cell is pending for the NoReads single-read risk.
- Rejected (not merged): ws-7z per-sample eta over short sink tracts (026b4a5). Real HG002/CHM estimates vs sim startbias at disease loci:
  - GC < .5: 0.91/0.93 vs 1.28/1.50 (wrong direction); .5–.7: 0.84/0.87 vs 0.86/0.98; ≥ .85: 1.00/1.02 vs 0.91/0.94.
  - Dinucleotide/AGG tracts read 0.46–0.64 (likely MAPQ loss), which inflated pool-only giant calls (CHM TG 780 → 933) and flipped an HG002 GQ 0 call.
  - Short reference tracts don't measure the in-repeat start density of long expansions (locus selection). If retried, estimate from the catalogue's own reference-length loci pooled by GC bin (the startbias method), with error bars.
- User decision (via sim): gcthin is the v5.2 default. v5.2 = v5.1 + GC ≥ 0.85 tract fragment-end thinning (tune + sealed heldout), with R103 = e21190b as the baseline; rungs are judged on v5.2 from now on.
- R108 = 82160d6 is the merge candidate: R105 (NoReads min 2 own reads + rescue_guard on) + ws-5p/ws-7v2 c9b31cc (mixed-codon GC sinks; one pool label per degenerate unit family, with every member-motif locus weighing under its families).
  - It supersedes R107, which leaked HTT/TBP pairs.
  - Sim battery running on v5.1/v5.2, leak108 and the low-depth cell (5–8×, 28 configs).
- Merged R108 (82160d6).
  - vs R103: 0 PASS flips on v5.1 and v5.2 tune+heldout; gate 5 v5.1 tune 333 → 346, heldout 338 → 346, v5.2 tune 315 → 320, heldout 317 → 325; v5.2 tune missed_path 11 → 10.
  - Low-depth cell (5–8×): the only NoReads row is a wrong GQ 0 RFC1 call. R105 vs R104 is identical on v4, all cells and v5.1.
  - Real HG002/CHM full catalogue: 1 GQ change, 1 filtered pool-only call, no new expansion; RSS HG002 1.87 → 1.39 GB, CHM 2.74 → 2.20 GB.
  - Open must-fix (ws-7y2): a FOXL2 500 carrier gets a filtered HOXA13-I 322/322 GQ 0 phantom from family-pooled pairs plus 3 mismapped "anchored" reads; HOXA13 sample → FRAXE 40/45.
- Merged R109 (669b27b): own-evidence anchors and partials need ≥ 20 bp non-repeat flank (knob sink_gate.no_reads.min_unique_anchor_bp).
  - v5.1/v5.2, low-depth and v4 + 16 cells: 0 call changes.
  - leak109: the HOXA13-I 322/322 (FOXL2 sample) and FRAXE 40/45 (HOXA13 sample) phantoms become NoReads. FOXL2 500 193 → 242, HOXA13-I 267 → 290.
  - Real data: HG002 chr13 6/237 → 6/6 PASS; CHM chr7 16/280 → 16/16 PASS and chr19 12/281 → 12/12 PASS. Two filtered pool-only giants grow (HG002 chr19 375 → 543, CHM chr13 232 → 416).
- Open:
  - pool-only giant calls at normal loci still absorb pooled pairs (filtered, GQ ≤ 3);
  - HOXA13-I/II/III spill-over between adjacent packs.
- Merged ws-5o (abe10e0) as a29d0f5: the CRAM reference cache trims finished contigs to budget after each fetch and never evicts the newest (the review found newest-contig reload churn in 347c573).
  - v5.2 tune+heldout byte-identical; CHM CRAM -t 2/4/16 identical to R108 -t 8.
  - Same node t8: HG002 1.43 → 1.39 GB, CHM 2.24 → 2.17 GB, wall unchanged. Local sliced CRAMs showed −15 to −27 %; on WGS the read hold dominates.
- NA12878 confirms the v5.2 GC calibration (tract/flank starts at GC ≥ .85: HG002 0.91, CHM 0.94, NA12878 0.92, v5.2 0.96). AT/mid bins vary ±0.15 between real samples.
- Real-data truth (GIAB TR v1.0.1 Tier1 for HG002; CHM1/CHM13 syndip STR truth set v1): false giant filtered calls at normal loci, e.g. HG002 chr19 ATCC 11/12 → 11/543, CHM chr1 TCT → 963. Rescoring R92b/R103/R109 vs EH (rwscore2).
- Long cell (sim, $C/tralala-long, 408 sweeps, v5.2 processing), R108:
  - missed_path 0/174; PASS 128/1 (the wrong one is FRDA ±1 at GQ 21); beyond_5x 41/54 vs EH 12/66.
  - 5 false_path rows: FRDA gaagga_nonpathogenic (65 GAAGGA ≈ 130 GAA), called 84–122 GAA units, filtered GQ 3–4. Cause: the pack's class weight is 0 (maintainer decision #54), so the call is reported in GAA units and lands in the pathogenic GAA band.
  - Not an eta effect; raise with the user (#54).
- gc_bins eta (ws-7z2) defaults to AT-only [1.35, 1.0, 1.0, 1.0]. Mid (0.93) and GC (0.95) are within ~1–1.4 SE of 1.0 on 3 real samples, so they are not applied. Acceptance uses the pure AT very_long rows.
- Real-data rescore (rwscore2; GIAB TR v1.0.1 Tier1 HG002, syndip STR truth v1 CHM), exact / within1:
  - HG002 n = 1828: EH 1610/1737, R92b 1624/1722, R103 1626/1725, R109 1627/1726.
  - CHM n = 2000: EH 1800/1922, R92b 1823/1904, R103 1824/1907, R109 1826/1909.
  - We beat EH on exact (89.0 vs 88.1 %, 91.3 vs 90.0 %) and trail on within1 by 11–13, mostly at 4–6-mers. Recent merges are small steady gains.
- User decision: the FRDA GAAGGA class becomes detectable (nonzero prior); its band comes from the class label; the count is reported in class units. This supersedes #54 for this class (ws-7f).
- R110 = b1a8b7b + gc_bins (AT-only eta 1.35), default off. Locally only AT motifs move (FRDA 500 681 → 539). The sim battery is pending.
- Rejected (shelved, not merged): R110 gc_bins eta (b1a8b7b, AT-only 1.35).
  - Long cell R109 → R110: AT very_long gets worse (FRDA 500 mean |err| 57 → 92, SCA10 300 17 → 54, RFC1 down 20 %). The uniform length model already sizes AT very_long near truth on average; the earlier FRDA 681 / SCA8 overshoots were single-sweep noise.
  - Bug seen: eta also hit mid-GC CAG loci (SCA2 500 437 → 362, DRPLA, SCA1), so the bin assignment didn't use the expanding motif's GC.
  - No real truth with sized AT expansions exists. Don't retry without one.
- ws-7f (FRDA GAAGGA, user decision): pack mode already calls the class benign in hexamer units, because weight 0 is floored to 1e-4 at compile.
  - The long-cell false_path rows came from catalogue mode (tralala_caller + TRGT), which has no classes.
  - The pack edit (weight 0.001, provenance) is output-neutral; it is made upstream in tralala-sim (packs are synced), not merged here.
  - Scoring proposal: class sweeps are judged on tralala_pack rows.
- Sim multi-locus cell (tralala-multi: 70 packs per BAM + 5 expansions, 4 seeds), R109. It shows family-pool leaks that one-locus cells can't:
  - SCA27B (GAA) inflated by the FRDA expansion (82/133 → 83/379, filtered);
  - HOXA13-I/II normal → 64/59 (filtered);
  - SPD1_HOXD13 15/15 → 15/16 PASS GQ99, a wrong PASS.
  - XYLT1 is a no-call in all seeds (to check). This is ws-7p's second acceptance set.

## 2026-11-19: ws-7p merged (R113); pool-leak stream (ws-8a)

- Merged ws-7p (d194652) as fe93f3b (OUTPUT-CHANGING). Knobs live under `sink_gate.no_reads`.
  - Rule 1: a read whose far-flank piece looks like repeat and differs from the reference flank in at least 6 of 20 bases no longer counts as enclosing, and is dropped.
  - Rule 2: in a het call, an allele that no enclosing read supports is replaced by the other allele. It applies only when at least 4 enclosing reads are expected for it and the other allele has at least 8. It is skipped for motif period < 3, lower bounds (open_bp or capture), mosaic alleles, and adjacent alleles when any read stutters. A swap caps GQ at 14, so a swap is never PASS.
  - Root cause of the class-A phantoms: the catalogue locus is the pure core of a longer interrupted repeat, and partial reads run on into the repeat-like flank. Only 2 of 10 were pool-driven. Class B: a repeat-like flank is placed at the wrong edge, which gives 0-unit enclosing reads.
  - rw2k (exact build, glibc), exact / within1:
    - HG002: R109 1627/1726 → 1637/1737 (EH 1610/1737);
    - CHM: R109 1826/1909 → 1833/1917 (EH 1800/1922);
    - zero right→wrong.
  - Sim battery (it4P7p6) against R109:
    - v5.2 tune/heldout, lowdepth, gcab: 0 changes;
    - long: 1 non-PASS LOST (FRDA lc3 19/34 → 19/19, GQ1);
    - multi: SPD1 15/16 GQ99 PASS → 15/15 GQ14 (filtered); wrong PASS 8 → 7.
  - Same-node timing: HG002 92 s (EH 291–309 s), CHM 320 s (EH 376 s); memory unchanged.
  - Review and referee loop:
    - The review of e48d33b found rule 2 collapsing lower bounds and keeping the het's GQ (fixed in f9acc7c).
    - The sim's multi2 caught SCA3 20/21 → 20/20 at GQ20 PASS: stutter put the reads at 19/20 and none at 21. Fixed in d194652.
    - The shift-tolerant slid test was rejected: it undid the class-B fixes.
- XYLT1 no-call in the sim is by design: on hg38/hg19 the locus is a patched build, and the catalogue exporter skips it for all callers.
- Sim multi cells extended: multi2 (12 seeds) plus -52 heal/thin variants, giving 16 configs. Leak baseline (R112):
  - HTT paired/truth 2.76 (16 of 16 configs > 1.3);
  - SCA27B inflated in 11 of 16;
  - HOXA13 in 1 of 16;
  - donors undersized: FOXL2 0.61, TBX1 0.53, FRDA 0.67.
- ws-8a (pool leak), 1a3f3a6:
  - HTT 0.98, HOXA13 fixed, FOXL2/TBX1 → 0.93/0.71, no PASS changes; sim ACCEPT as a partial.
  - Held anyway: the review found that clipped real anchors are dropped (sim: PRDM12/FRA7A/TBX1/SOX3 shrink by 1–13 units), plus an ANC-family risk for CAG loci with a CAA interruption.
  - SCA27B ← FRDA GAA is still open: the total is right but the split is arbitrary. It needs a length-aware split; SCA27B anchored is also about 2× truth.
- Merged ws-8a (d8d46e2) as dcf9f38 (R114, OUTPUT-CHANGING).
  - Root causes:
    - Since c9b31cc, every CAG locus also weighed under the CNG/ANC family labels, while core labelled its own reads by the single best motif. GCN mixes from FOXL2/TBX1 pooled under both labels, and HTT took about a third.
    - HOXA13 14→64 / 12→59 and the HG002 chr19 ATCC giant came from position-only anchors: other loci's repeat reads whose unique bases the aligner had soft-clipped.
  - Fixes:
    - one label rule (degenerate::mix_family) for pooled, local and anchored pure reads, and a locus weighs only under labels its own anchored reads carry;
    - orphan labels keep member-sum weights (ATXN2-with-CAA case);
    - an anchor is dropped only if its aligned bases are repeat-like and at least half the read is clipped;
    - pool_cap: a locus takes at most the pure pairs its unique anchored IRRs support (shares pool_only.enabled).
  - Sim (it4P8e) against R113:
    - multi 16 configs: HTT paired/truth 2.76 → 1.00 [0.58–1.38], long 0.97; HOXA13 0/16; FOXL2 0.61 → 0.94; TBX1 0.53 → 0.71; wrong PASS 7 = 7; exact 1865 → 1868.
    - v5.2/long/lowdepth/gcab: no PASS changes. A residual small shrink of polyAla expansions (TBX1/SOX3/RUNX2, 2–10 units, all LowGQ) is left for refinement.
  - rw2k exact/within1: HG002 1637/1737 (= R113), CHM 1833/1917 → 1834/1918; zero right→wrong.
    - The ATCC giants shrink (HG002 chr19 2172 → 188 bp, CHM chr13 1664 → 436 bp) but are still wrong.
    - CHM chr21 TG 1636 → 22 becomes exact.
  - Timing same node: HG002 50 s (EH 153 s), CHM 334–338 s (EH 378–381 s); memory unchanged.
  - The review caught dropped real clipped anchors (polyAla shrink) and the ANC orphan-label risk in 1a3f3a6; both were fixed in d8d46e2.
- SCA27B ← FRDA GAA is not identifiable (agent and referee agree with truth): both tracts are pure GAA and both long alleles sit at or above read-pair saturation. Spanning, flanking and enclosing reads number 0–5, anchored counts overlap (9–26 vs 9–20), and only the pooled count differs. The caller conserves the total but every split is a fixed point.
  - Decision: honest uncertainty (ws-8b PoolShared FILTER plus a CI up to "the whole pool"), judged on multi plus the new multi3 cell (FRDA/SCA27B varied both ways).
  - The ~2× anchored count against irrtruth is a definition difference (the caller accepts mates ≥ 85 % repeat), not a leak.
- R115 = 709f554 (fast-forward of int-r115): ws-9a a08edb8 and ws-8b fb74e6f on top of R114 (OUTPUT-CHANGING).
  - ws-9a (wrong PASS):
    - A compound-locus allele builds its consensus only from reads of its own length and count. DM2 had two 43-unit alleles at 130 and 134 bp averaged into 132/132.
    - A pack class sets the fit bar only for counts it can hold. FXS: `two_AGG` needs at least 21 units, which pulled a 19-unit read up to 21.
    - Amplicon counts start at the class floor.
    - The review caught the keyed restriction missing in motif_tally (RUNX2 run states) and the amplicon floor; both were fixed in a08edb8.
  - ws-8b PoolShared (default on, by user decision): when ≥ 2 loci have a long allele (> read length) sized by one pool label that supplies ≥ 0.5 of their pool pairs, and their own REPCI excludes the no-pool or whole-pool call, each gets FILTER PoolShared and CIs widened from own reads (local pairs kept) to the whole pool, for every allele past read length plus SUMCI. The point call is unchanged. Knobs: sink_gate.pool_shared.{enabled, min_label_frac}.
  - Sim (it4R115 vs R114):
    - multi caller wrong PASS 7 → 3, exact 1868 → 1872; pack wrong PASS 100 → 97;
    - DM2 multi2 ml6/ml9 → right PASS;
    - single-locus sets: 0 changes;
    - PoolShared: FOXL2/TBX1 56/56, SCA27B/FRDA 34, truth in CI 100 %, HTT 0, 0 PASS lost.
  - rw2k: calls identical to R114 (HG002 1637/1737, CHM 1834/1918); real data has no PoolShared holders.
  - Timing equal to R114 (HG002 55 s vs EH 171 s; CHM 350 s vs EH 372 s).
- ws-9b (efad64f, sim P11a ACCEPT, held for an MC fix):
  - RAI1 −1 was a consensus bug: `TTTTA TA` was decomposed as `T` + `TTTATA` and the loose base dropped. close_unit_gaps fixes it; multi wrong PASS 3 → 3, multi3 10 → 6.
  - But multi3/ml3 MC regressed to 21_0_0_0 against truth 18_1_2_0 (inconsistent with 98 bp); a fix is pending.
  - Thin ±1 hets (PHOX2B ml3 3/9 minor fragments, FAME1 ml7 3/7) are irreducible: true hets in the same cells sit at 2/8 and 2/6. Every rule tried (binomial cap, purity slip, stutter 1e-3/2e-3) fails "removed ≥ lost on every set". Their GQ (22, 34) sits in the true thin-het tail.
  - Calibration note for later: ±1 hets at GQ 20–39 are about 15 % wrong (2/13).
- Merged ws-9b (786f996) on R115 (R116, OUTPUT-CHANGING).
  - RAI1 mixed-unit consensus keeps the bases between units (close_unit_gaps).
  - MC falls back to a supporting read of the allele's exact length when the consensus counts miss bases. This fixes the efad64f MC regression: RAI1 multi3/ml3 21_0_0_0 → truth 18_1_2_0.
  - Sim (it4P11b vs R115):
    - multi exact 1872 → 1876, wrong PASS 3 = 3;
    - multi3 wrong PASS 10 → 6, exact 1417 → 1421;
    - single-locus sets 0 changes;
    - mccheck 2305 = 2305 exact compound alleles, with no MC drift.
  - rw2k: zero right→wrong; one HG002 TATT 36,48 → 37,48 is now bp-exact.
  - Timing: HG002 55–56 s (R115 58 s; EH 172 s), CHM 418–429 s (R115 441–472 s; EH 471–495 s) on a slower node.
- Backlog from the sim MC audit (58 % of compound alleles exact): same-length hets that differ in codon composition (PHOX2B, HOXA13-III, ARX, SOX3, ZIC2/3, PABPN1, HOXD13, RUNX2) report one MC. Fix idea: cluster enclosing reads by tract sequence when the length genotype is hom.
- CRAM speed (ws-5aa): the sweep on CHM CRAM is 87 % of wall time (306 s, 1624 s CPU) against 41 s / 239 s CPU on the HG002 BAM, for similar bytes read. The purity test needs only seq/qname/flags, so the plan is lazy decoding; same-sample BAM vs CRAM is measured first.
- User: memory is not a priority (commodity hardware is fine).
- R117 = 5e9c2a9 (fast-forward of int-r117): ws-10a 1a1e125 + review 73993cc on R116 (OUTPUT-CHANGING).
  - Root causes, from 51 rows where EH is within1 and R115 is not (25 HG002, 26 CHM; 28 are 2-mers; 50/51 pure reference):
    1. A spanning pair's repeat-side overhang that did not decompose into units still bounded the allele at raw−6 bp, so junk or flank-like ends claimed 100+ bp alleles (HG002 chr14 CCTT 20,132). Such ends now bound nothing; mixed-unit loci keep the old rule. 9 rows fixed.
    2. Satellite pure reads aligned 0.5–0.9 kb away counted as the locus's IRRs (HG002 chr19:6777234 44,188 → 44,48). A pure mate whose own alignment sits clear of the tract with fewer edits than its repeat-alignment edits is the satellite's (irr_robust.flank_mate_err_ratio 1.0). The review fix weighs indels once on both sides.
    3. Anchors slid into a flank-like tract (chr2:215980865) go to the flank realigner, never moved past the reference count.
  - rw2k exact/within1 (exact-SHA rescore):
    - HG002 1637/1737 → 1647/1750 (EH 1610/1737);
    - CHM 1834/1918 → 1841/1925 (EH 1800/1922);
    - zero right→wrong; we now lead EH on both samples and both metrics; false hets 102→93 (HG002), 44→40 (CHM).
  - Sim (it4R117b vs R116): 0 PASS changes on every set; non-PASS expansions mostly moved toward truth; gate 5 320 → 319; leak and PoolShared identical; multi/multi3 calls identical.
  - Timing (same node): HG002 48 s (EH 153 s), CHM 316 s (EH 375 s); memory unchanged.
  - The review added guard tests: an indel-bearing pure IRR stays the locus's; a true contraction keeps its count; a noisy CAG overhang still bounds.
  - Still open: CHM chr13:99464136 ATCC 24,436 (truth 24; pooled pairs dominate, and the clean signal is a ~1.1 kb anchor distance); 8 real 2-mer het → hom collapses (long-allele reads lost to Q11 flank ends and 4–7 bp flank indels).
- Queued after R117: ws-9c 4039154 (MC codon-het split, sim ACCEPT, MC-only); ws-5aa 6376b5a (lazy CRAM sweep decode, ~1.8× sweep speedup, byte-identical 36/36 + real CRAMs; review must-fixes pending: Unknown encoding skippable, untrusted capacity); ws-9d (GQ cap 15 + flag for called ±1 hets on ≤ 3 minor fragments; observed ~10 % wrong, 3/31, against ≤ 1 % nominal at GQ 20–39).
- R118 = R117 + ws-9c 4039154 (MC codon-het split, mc_split): sim MC exact 2710 → 3212 of 4365 alleles (+502), only `mc` changes (4475 rows column-identical otherwise). 22 false composition splits at ARX/HOXA13 (per-read decomposition noise); the second allele's ALT is still the shared consensus (ALT/MC wart, backlog). rw2k VCFs identical.
- R119 = R118 + ws-5aa e50c519 (lazy CRAM decode, byte-identical):
  - Same-sample HG002 BAM vs CRAM (R115): sweep 37 s vs 156–195 s (CRAM about 4× in the sweep).
  - Profile: per-record BAM conversion 27 % (reference rebuild 11.5 %); block decompression 24 % (rANS o1 on qualities, 79 % of file bytes); noodles decode 11 %; malloc 8 %.
  - Change: a light decoder (seq/name/flags/CIGAR/dx; quality and tag blocks never decompressed); kept records re-decoded by noodles; containers decoded in parallel (4); faster rANS 4x8 o1.
  - Review fixes: unknown encodings never skippable; leftover core bits fall back; untrusted record counts capped; committed CRAM fixtures.
  - Identity: sim 36/36 (BAM, CRAM 3.0/3.1); rw2k R119 vs R117 byte-identical on both samples.
  - Timing (same node): CHM CRAM 344 → 220 s (EH 373 s); HG002 BAM 53 s (EH 171 s); CRAM peak memory +0.25 GB.
- R120 = 20e0176 = R119 + ws-9d ea89fef (thin ±1 GQ cap):
  - Called ±1-unit hets with ≤ 3 minor enclosing fragments get GQ = min(GQ, PASS floor 15) and STR_FLAGS=THIN_PM1 (set on every such call, capped or not).
  - Evidence: these were 3/31 wrong (~10 %) at GQ < 40 vs ≤ 1 % nominal; a cap below the floor would lose about 12 right PASS hets for 2 wrong.
  - Sim: 0 PASS/call changes; only gq/str_flags move. rw2k: HG002 48 rows / CHM 31 rows changed, GQ and flag only.
- Sim expansion scorecard (R117 vs EH, expanded rows, short-read sims): band right 1471/1680 vs 1210/1638; missed pathogenic 30 vs 175; false pathogenic 33 (all non-PASS: 24 SCA27B pool-shared, 7 FRDA edge) vs 0; median |err| 0.12 vs 0.45; w10|CI 85 % vs 30 %; PASS on expanded rows 127 right / 1 wrong.
  - Weakest class: GC polyAla/GCN (0.15 median, 71 % w10|CI; single-locus 0.16 vs CAG 0.07); the point estimate is biased low while the CI covers the truth. Next stream: ws-11a.
- Real rw2k by motif bin (R117 vs EH, exact/within1):
  - HG002: 2-mer 840/909 vs 821/904; 4–6-mer 727/755 vs 712/748.
  - CHM: 2-mer 914/965 vs 894/968; 4–6-mer 854/874 vs 836/869.
  - We win 11 of 12 cells; the only loss is CHM 2-mer within1 (−3).
  - CHM data is older Illumina, mean Q24.5 with 17 % of bases < Q20 (HG002 NovaSeq Q34.7, 6 %), ~55× vs ~30×. Our flank anchoring drops low-quality long-allele reads (8 2-mer het → hom).

## Release v0.3.0 (2026-11-19) — main fast-forwarded to 0895a98

- Calls = R120 (20e0176); ws-11a GC tract efficiency merged OFF by default (user decision). Confirmation run rwspeed30: HG002 calls identical old vs new, 0895a98 49 s vs EH 153 s; CHM CRAM 217 s (round 1) vs EH ~378 s. Sim referee: column-identical to R120 on 4055 rows.
- Tag v0.3.0 on main; GitHub release published. Sim referee released as tralala-sim v0.4.0 (pins cells/seeds/tools in its docs/referee.md).
- Follow-ups: caller issues #57–#65; sim issues tralala-sim #154–#159.
- Housekeeping: all agent worktrees removed (dirty diffs archived off-repo), 296 merged branches deleted, 49 unmerged branches kept as local archive/* tags.

## R121 (2026-11-19): ws-12a/12b/12c merged to main at c18da9e

- **ws-12a** (C9 real-data fixes):
  - Capture-only open lower bound: partials past the kept allele keep an unenclosed allele as `lo-.`. Applies only with `--assay capture`; in WGS it made 4 TATC/TGGA right→wrong rw2k calls.
  - Censored long reads confirm a single-spanning-read allele.
  - `STR_ZYG` `indeterminate` renamed to `inconclusive`.
  - Review fixes: saturating split-merge CI sums.
- **ws-12b:** GC tract efficiency on by default (user decision; sim v5.3 real-GC curves, GCN error 0.23 → 0.16, no PASS or band change).
- **ws-12c:** `pass_gq.long_band_pass` on by default (user decision).
  - A band-certain long-read expansion skips LowGQ and WideCI.
  - Somatic calls are excluded, and `LOWER_BOUND_SIZE` flags censored-only sizes.
  - Sim deep test: 0 wrong-band PASS in 121 flips (Wilson upper bound 3.1 %).
- **WGS identity:** cca8215 and 918ba4f equal 0895a98 on HG002 and CHM, 0 changed rows (rwspeed32).
- **Timing:** HG002 59 s vs EH 195 s on a slower node; CHM CRAM 214 s vs EH 372 s.
- **Real diagnostic validation** (private data, aggregates only):
  - ONT adaptive-sampling C9orf72: 4/4 carriers affected, 3/3 controls unaffected.
  - Exome C9 carriers are detectable from ≥90 %-pure GGGGCC fragments at the MAPQ-0 sinks: 7–18 per carrier vs 0–2 in 206 non-ALS controls. The capture-mode pool rule is still to build.
- **Next:** ws-13 (capture specificity: no-call below 5 own reads, FAME1 class ambiguity, LowSupport STR_ZYG cap, EIF4A3 unit-k-mer IRR placement, censored-size estimator) is pending its sim battery and rwspeed33.
- **Curation:** STRchive #543 filed (EIF4A3 pathogenic motif is CGCA-20nt; the pack is correct).

## R122 (2026-11-19): ws-13 capture specificity merged to main

- **Contents:**
  - Capture no-call below 5 own reads; loci with paired IRRs bypass it.
  - Class-ambiguous allele caps `STR_ZYG` at `inconclusive` only when its best band changes zygosity.
  - LowSupport calls never claim affected, at_risk or carrier.
  - Censored-only long-read size estimator (d147fc8) with the `LOWER_BOUND_SIZE` flag.
  - EIF4A3 unit-k-mer anchored IRRs are placed relative to the mate's best branch coverage (1ff3fc3, ba236bb).
  - 355a3fb reverted: pack class/default lengths are placeholders, not biological limits.
- **Sim verdict (aa1c3ed vs ba236bb): ACCEPT.**
  - v5.2 tune, heldout and long: 0 calls changed (618/618/408 pairs).
  - Lowdepth, gcab and multi: unchanged.
  - STR_ZYG on lr2n, lr2o and panel: 0 changes in 1025.
- **Cumulative vs c18da9e:**
  - Multi pack exact 1870 → 1873; PASS-wrong 97 → 95.
  - exome3: EIF4A3 false carriers 31/40 → 0, with carriers 3/3. FAME1 false affected removed, HTT phantom capped.
  - 0 new wrong calls anywhere.
- **Accepted cost (user decision):** per WGS tune set, FAME3 1 and EIF4A3 A×N 4 move right → inconclusive. FAME class detection follows in ws-15.
- **WGS identity:** HG002 and CHM, 0 changed rows vs 0895a98 (rwspeed34). aa1c3ed differs from ba236bb only in clinical fields.
- **Next:**
  - ws-14: capture pool C9 detection and polyAla/FMR1 no_call.
  - ws-15: FAME1/3/8 motif-class detection; FAME1 benign long → affected is still wrong today.

## R123 (2026-11-20): ws-16 XYLT1 edge-literal closure merged to main

- **Root cause** (structural; the same on hg38 and T2T): DBQD2_XYLT1 ends in a 163 bp fixed `tail` literal.
  - No 150 bp read can enclose the locus, so 5'-anchored reads through the body gave only lower bounds.
  - A tail 7-mer equal to the 5' flank end created phantom short anchors, which gave 0-unit alleles.
- **Fix:**
  - A partial read that shows ≥ `min_anchor_bp` literal bases beyond what the repeat's units could explain closes the repeat and gives an exact count.
  - Counted literals (ATXN3 prefix) close nothing unless fully covered.
  - The matched literal window must occur once in the read tail (TBC1D7 periodic prefix).
  - Short read-end flank pieces inside a locus literal are no anchors.
  - The interim 100 bp floor was removed after the review exposed the PRNP-type undercount it hid.
- **Results:**
  - XYLT1 T2T normals: 3/4 unaffected (was 0/4); 16/400 → carrier; hg38 14/500 → carrier.
  - Real 210-exome all-pack A/B: 1 XYLT1 call (inconclusive → unaffected) plus TBC1D7 GQ/CI-only rows. No other call changed.
- **Sim verdict (11f57e1/cd46eed, it4P30m/a, it4P32m): ACCEPT.**
  - WGS battery 0 changes; lr2zyg 0; exome cells and FAME identical.
  - Multi PASS-wrong 95→97 comes only from TBC1D7 rows scored against the frozen pack's fixed CCGCTG prefix; the calls became exact.
  - PRNP/ATXN3/HTT: no row changes.
- **WGS identity:** HG002 and CHM, 0 changed rows vs 0895a98 (rwspeed39); timing unchanged.
- **Reviews:** two independent ponytail-reviews; the final verdict was ship (tests/comments fixed in cd46eed).
- **User decision:** merge approved.
- **Next:**
  - ws-17: TBC1D7 (CCGCTG)n is a common polymorphism (5-copy allele ~30% in 210 real exomes). The pack fix (sim 80fc629/dce060c) cuts real-data wrong sizes from 101/208 to 3/208; it ships with the next pack sync.
  - ws-14, ws-15, ws-18 are in referee rounds.

## R124 (2026-11-20): ws-15 motif-class calling (FAME1/3/8, SCA37, CANVAS_RFC1) merged to main

- **Problem on main:**
  - FAME/SCA37/RFC1 allele classes came from length;
  - benign long FAME TTTTA expansions were called affected (sim FP 11–14);
  - normals were 100% inconclusive;
  - RFC1 hets were inconclusive, and RFC1 (a) was affected on ONT with the shipping pack.
- **Fix:** motif-gated packs (a class motif the default lacks, and only `normal` ranges.bands) take allele classes from in-repeat motif runs:
  - **Run detection:** ≥5 units, either strand, any phase, 1 broken unit allowed on long reads, read over the repeat (padded 30 bp) plus adjacent clips. Evidence is distinct molecules (no dups), locus-tied (MAPQ>0 or mate in window).
  - **Dosage gate:** shown < 0.2 × the expected het count → MOSAIC_PATHOGENIC, inconclusive.
  - **Absence:** proven only with ≥5 expected molecules (max-flank layout).
  - **Past the default range:** default needs default-motif evidence (long reads) or no foreign repeat (short reads).
  - **Multi-motif classes** need reads holding every motif.
  - **Hom sharing:** two sequence-less alleles share a class only at hom dosage (1.5× het).
  - **Safe fallbacks:** LongUnresolved turns carrier/unaffected → inconclusive.
  - **Params:** `short.class_motif.*`, all validated.
- **Sim verdict (02b8668, it4P34m/a vs it4P30m/a): ACCEPT.**
  - WGS battery 7/7 with 0 changes; multi exact 1874/1876.
  - famescore fame–fame6 FN 0 / FP 0; fame7 RFC1 0 FP / 0 FN.
  - lr2n/lr2o +4 right each (RFC1).
  - v5.3/v5.4 tune: 8 rows inconclusive → right.
- **Real data:** 210-exome all-pack diff touches only FAME3 and CANVAS_RFC1 (inconclusive → unaffected).
- **WGS identity:** HG002 and CHM, 0 changed rows vs 0895a98 (rwspeed40).
- **Reviews:** four independent ponytail-reviews; every must-fix was resolved (rounds 2–7b).
- **User decision:** merge approved.
- **Process note:** sim pack-mode verdicts are judged on the repo-main packs from now on, with the frozen set kept for continuity. The old frozen pack set differs from main in 55 of 70 packs.

## R125 (2026-11-20): ws-18 long-read spanners past noisy repeat merged to main

- **Found on real ONT C9 carriers:** carrier 1's single fully spanning read (~1228u) was censored. A 1 kb end-piece speed screen failed on one noisy kilobase, although the whole >5 kb gap passed purity.
- **Fix:**
  - The overflow-gap screen needs only one passing end piece; the full-gap purity test is unchanged.
  - Spanning reads >12u past the normal call support the censored expansion (ALLR/ALIQR/SD) instead of being folded into the normal allele.
  - REPCN/REPCI stay censored-sized, and LOWER_BOUND_SIZE stays.
- **Real ONT (7 samples, aggregates):** carrier 1 gains ALLR 1228 for the expansion; carriers 2–4 and 3 controls are byte-identical; all 4 carriers are still affected.
- **Sim verdict (b6980e4, it4P36m/a vs it4P34m/a): PASS.**
  - WGS battery 0 changes; lr2zyg 0; FAME, tune and exome3 identical.
  - c9ont×4: REPCN/REPCI/STR_ZYG/FILTER identical.
  - The earlier HOLD (2 lr2o rows) was a referee harness bug: shipping and frozen rounds shared one output dir. It is fixed with pack-specific dirs.
- **Notes:**
  - The real-panel spanner rate is ~1–2 reads per ~2 kb carrier allele.
  - Censored lower bounds can be inflated by junk tails and fold-backs; that is ws-19, in review.
- **User decision:** merge approved.

## R126 (2026-11-20): ws-14 capture (exome) specificity and expansion evidence merged to main

- **Scope:** `--assay capture` only. WGS is byte-identical: rwspeed42 HG002 and CHM 0 changed rows, and the sim WGS battery is 0 changes.
- **Changes:**
  - Strict-purity pooled pairs credit C9-type dropout loci (POOL_ONLY).
  - Thin inconclusive capture calls become no_call ("not assessable") unless expansion evidence exists. Evidence is tract molecules above min(normal+2, smallest pathogenic min), or anchored IRRs past the population tail.
  - Evidence lifts the own-read bar; a single molecule does so only where a pmf exists.
- **Sim verdict (42f18c5, it4P38m/a): ACCEPT.**
  - exome3 controls: 0 wrong, 0 inconclusive (base 92–100% inconclusive at the polyAla/FMR1 loci).
  - Every carrier with ≥2 independent over-normal molecules is flagged. Lost carriers have 0 qualifying molecules.
  - exlongnorm: 0 wrong.
- **Real data (private, aggregates):**
  - C9 exome carriers 4/4 POOL_ONLY, controls 0/206.
  - Control flags ≤2.4% at every locus except NIPA1 3.9% (real (GCG)10, uncertain band) and the pre-existing TBP 6.3% / TCF4 13.1%.
- **Reviews:** four ponytail-reviews; every must-fix was resolved (rounds 2–7).
- **Known limits:**
  - margin 2 hides +1-unit carriers;
  - the PRTS/polyAla packs lack a pmf until the next pack sync;
  - L uses the 0.8×smallest-bin bound until the packs carry above/dropped band mass.
- **User decision:** merge approved. Squashed; history is on branch ws-14-capture-pool-history.

## R127 (2026-11-20): ws-19 long-read censored sizing merged to main

- **Problem:** censored long reads (reads that end inside the repeat) overstated expansions:
  - real ONT C9 carrier 1 was ≥1584 although its one spanner was 1228;
  - in the sim, 300u was called 505, 1500u 1537, and DM1 5/500 became 500/674 because the 5u normal was dropped as "stutter".
- **Fix:**
  - **Trimming:**
    - cut at fold-back strand switches (motif-aware, so RFC1 AAGGG and FAME1 TGAAA are covered; DM1 CTG/CAG collapses);
    - cut trailing junk (windows need repeat purity plus ≥8% motif 6-mers, or ≥0.9 tandem periodicity of a 1–12 bp unit, never a homopolymer);
    - drop leftovers under 150 bp.
  - **Stutter:** a smaller spanning cluster yields to a censored expansion only within max(5u, 5%) below the major.
  - **Censored-only REPCN** = the observed lower bound (CI low); gap_scale only widens CI high. This reverses ws-12e's "near truth" goal by design.
  - **Spanner floor:** expanded spanners raise the bound to the shortest spanner − 1 unit.
  - **Wording:** VCF header LOWER_BOUND_SIZE now says "lower bound (≥)".
- **Sim verdict (f79fdd8, it4P40m/a): ACCEPT.**
  - WGS battery 0 changes.
  - 117 ONT/HiFi samples: 0 censored REPCN above truth; LOWER_BOUND_SIZE kept.
  - Normal alleles recovered: DM1 5/500, somatic C9 12/409, haploid FMR1 590 (was 865).
- **Real ONT:** carrier 1 ≥1584 → ≥1374; all 4 carriers affected; controls unchanged.
- **WGS identity:** rwspeed44 HG002 and CHM, 0 changed rows.
- **Reviews:** two ponytail-reviews; every must-fix was resolved.
- **Known limits:**
  - the stutter boundary is inclusive (a real 25/30 can lose its 25 with ≥2 overshooting censored reads);
  - censored sizes saturate at ~200–400u for long GC-rich expansions, so they are minimums only.
- **User decision:** merge approved.
- **Next:** ws-21. Somatic DM1 HiFi (sim dm1somhifi): the normal allele is lost and the somatic spread is split into two expanded alleles (5/605 → 463/664).

## R128 (2026-11-20): ws-17 opt-in (weight-0) class gate merged to main

- **Problem:** a pack class with `"weight": 0` got only the 1e-4 branch-prior floor (−1.4 nats at weight 0.15) and competed on likelihood alone. TBC1D7 `pure_ccg` took the length of clipped `(CCGCTG)n` capture-artifact partials: real exomes 4/24–4/39 phantoms, sim thin 8× 4/7 and 4/14.
- **Change (short-read capture/WGS only):** an opt-in class is entertained only when ≥ `opt_in_class_min_reads` (serde, 1) reads show it. Shown by: enclosing reads it fits as well as their best decode (ties count: SCA1 `pure`/`pure_mutable_normal`), partials decoded on it, anchored or pooled IRRs of its motif. Motif-gated loci (FAME, SCA37, RFC1) skip it (ws-15 class_motif). Amplicon ungated by design.
- **Sim verdict (3023209, it4P44m vs it4P40m): ACCEPT.** v5.3/v5.4 tune 1 change in 609 rows each (FXS CLASS_UNRESOLVED drop; SCA1 sweep-0007 20/38 exact after r2). TBC1D7 thin 4/14 → 4/4; p/i byte-identical. Batteries, exome3, fame 1–7, lr2n/lr2o, panel: 0 changes. rwspeed48 HG002/CHM 0 changed rows.
- **Real data (private, aggregates):** 210 exomes × 70 loci, 66/14,700 rows change, 0 status changes (TBC1D7/TBP mosaic flags, DM2/FMR1 CLASS_UNRESOLVED drops, EIF4A3 phantom c_expanded label at 6 removed).
- **Rejected r3 (5696595):** counting partial ties too (review suggestion for a pure SCA1 partials-only case) changed nothing on the sca1pure100 cell but added a false MOSAIC_NORMAL (third allele 40, 0.235) on TBC1D7 4/30 sweep-0006. Deferred to ws-28 (partials-only purity evidence).
- **Not reproduced locally:** an end-to-end unit test of the capture phantom (artifact partials in the error-free harness never produce it). The sim thin cell is the guard.
- **Deferred:** ws-23 (chain start/end as hard decoder limits), ws-24 (adapter read-through clip: +5 real no-calls, cause open).
- **User decision:** merge approved.

## R129 (2026-11-20): ws-22 `tralala report` + opt-in read evidence + run provenance merged to main

- **What:** `call --read-evidence` (per-read kind, allele, units, flanks, strand, motif segments; pool_evidence for POOL_ONLY; capture expansion molecules), `call --json` provenance (UTC run times, command line, git commit, sha256 of reference .fai, reads index, each pack and the pack set, reads header hash; `--hash-inputs` for the full reads hash; SOURCE_DATE_EPOCH honoured), and `tralala report` (one offline HTML page for lab analysts: findings by severity and notes, classification wording, flag explanations, calls table, per-locus log-scale context chart with pack bands + gnomAD pmf + per-read dots, per-allele read pileups with zoom/show-all/linked highlight/keyboard, methods and limits, provenance; ~5 KB hand-written script, no network; A4 print).
- **Default output:** VCF/TSV byte-identical; JSON gains only `provenance`. Sim (round on 4e4135c, release-identical to cc1a228): ACCEPT, 0 changes on every cell (~120k rows). rwspeed53 HG002/CHM 0 changed rows.
- **Reviews:** two independent ponytail-reviews (export, renderer); all must-fixes resolved (compound/amplicon evidence, failed-decode labels, per-(allele,kind) cap, lower-bound/ridge display, path guard, empty-page error).
- **Real data (private):** rendered for 7 ONT and 4 exome C9 cases locally; 4/4 ONT positives Pathogenic range, 3/3 negatives Normal, 4/4 exome positives Inconclusive POOL_ONLY with pooled-pair evidence shown. No patient data left the machine.
- **Known limits:** spanning long-read allele assignment is rebuilt from the phase cluster or spread; paired IRRs are counts only (pool_evidence); assay unknown when auto-detected; HTML for a 47-locus exome ~1.2 MB.
- **User decision:** merge approved.

## R130 (2026-11-20): ws-22h report Analysis card merged to main

- Report opens with an "Analysis" card: sample, platform, reads at the loci (median/mean length, locus insert median; labelled not library-wide because repeat recruitment favours long reads and fragments), assay, scope ("targeted genotyping of N known repeat loci; not a genome-wide scan"), result coverage, reference build + .fai hash, caller version + commit, UTC run time. New collapsed "Loci analysed" table of all catalogue loci with thresholds and status.
- Provenance gains a `reads` object from a read-only `ReadBag::shapes()` accessor (no second pass). VCF/TSV untouched; rwspeed54 HG002/CHM 0 changed rows; sim: no round needed (report text + additive JSON).
- User request; merge under the R129 approval.

## R131 (2026-11-20): ws-20 capture pool fix, band-mass IRR tail, own-motif IRR rule, pack sync merged to main

- **What:** packs synced to tralala-sim e4633c6 (TBC1D7, SCA8, NOTCH2NLC length pmfs; OPDM_TBC1D7 CCG-pair rate 0.0007); capture IRR tail from the packs' band masses (artefact loci use the band max); capture pool floor and background follow the locus's counted expansion motifs (OUTPUT-CHANGING); in-repeat pairs show an opt-in class only in a motif no weighted class has.
- **Effect:** about 50 false TBC1D7 POOL_ONLY calls on real exomes removed (private cohort; aggregates only). Neutral CI/flag changes at DM1, SCA27B, SCA1, FXS and DM2, because the pool floor and background now follow counted motifs instead of every pack motif; no genotype changed there.
- **Checks:** sim ACCEPT (it4P51m); rwspeed58 on the rebased d55f312: HG002/CHM 0 changed rows; check.sh full green.
- **User decision:** merge approved.

## R132 (2026-11-20): ws-27 censored long-read expansion sized from spanners merged to main

- An expanded long-read allele with >=2 spanning reads is sized from them, not flagged LOWER_BOUND_SIZE (`long_censored.spanners_to_size`, default 2). RFC1 1200-unit sim rows: correct size and no lower-bound flag; every C9 ONT row keeps its flag.
- Sim ACCEPT (it4P52m); rwspeed56 0 changed rows; auto-merge approved by user on ACCEPT.

## R133 (2026-11-20): ws-26 somatic het refit merged to main (partial)

- Wide two-expanded long-read het splits are refit at each cluster's own spread (`long_phase_somatic_sd_ratio`, default 3.0). Sim somatic panel 8/12 pass (main 7/12; agreed bar 10/12); every changed row moves toward its read median; germline rows unchanged.
- Sim accepted as a partial fix (it4P53m); rwspeed57 0 changed rows; auto-merge approved by user on ACCEPT.
- **Open:** ws-26b for the remaining rows (HiFi a3, HiFi b0, ONT a0, ONT b3) and the sompanel2 spanontb-0000 shift.

## R134 (2026-11-20): ws-23 TBC1D7 prefix-as-repeat partial anchoring merged to main

- A flanking partial whose tail reads through an uncounted repeat's distinct unit (the TBC1D7 prefix) closes the count after `min_anchor_bp` instead of leaving it open; tail segment counting moved to `partial_tail.rs`. Sim T30/500 short allele 13 [13-39] -> 30 [30-30] (v5.3 and v5.4); real exomes 210/210 TBC1D7 calls unchanged (private cohort, aggregate).
- Sim ACCEPT (it4P55m vs it4P54m): 0 changes elsewhere (batteries, exome3, fame1-7, newcls, poolccg, all TBC1D7 cells, lr2n/lr2o/panel). rwspeed59 HG002/CHM 0 changed rows (fb9425f vs 01df4b8). check.sh full green.
- Open: tbcii sweep-0004 4/60 CI [40-54] misses 60; tbciiont ONT 4/4 called 5/5.
- User decision: merge approved.

## R135 (2026-11-21): ws-30 single-end in-repeat expectation merged to main

- Single-end in-repeat reads are now expected (positions = allele + pad - read length, `pure_pair_positions`) and scored for SE as for PE, so missing in-repeat reads bound a long allele. Before, SE likelihoods stayed flat to the grid end (~215 units).
- Sim ACCEPT (it4P57m): htt30 se150 17/40 long CI upper median 216 -> 57, point calls unchanged, 1/10 now (correctly) affected; se100 20/22 205 -> 33; sca1pure 32 SE rows changed, 0 point-call changes, 0 new affected, 4 rows inconclusive -> unaffected (all truly unaffected, truth inside CI). se200/pe150 and every battery: 0 changes. rwspeed61 HG002/CHM 0 changed rows.
- Gate re-scored with the sim: "affected >= 8/10 on se150 17/40" would require false confidence (no read past the CAG end in most sweeps).
- Found, separate: markdup flags reads whose 5' end is in the repeat (ws-32).
- User decision: merge approved; user also approved auto-merge for future sim-ACCEPT + clean rwspeed changes (defaults and conditional accepts still go to the user).

## R136 (2026-11-21): ws-31 MC at named-segment loci + own-motif distinctness merged to main

- Read-less consensus templates follow the pack's unit chain to a valid end unit; fixed-length segments keep their length only when the class has a free counted segment (r2 fix: FMR1 hprc_* all-fixed classes built every long-read template at 36 units). EIF4A3 c_expanded templates are decoded on their own class. An opt-in motif counts as own-motif IRR evidence only if its min Hamming distance to every default unit (both strands, all rotations) exceeds (1 - anchored_irr_min_purity) x motif length (EIF4A3 A vs C differ by 1 base). No new params.
- Sim ACCEPT (it4P58m): battery 0 changed (1874/1876 exact), tune 5 rows each (exact, totals identical), exome3/fame 0, all 19 v3 long-read cells 0 changed (haplrv3 FMR1 back to BASE), lr2n/lr2o/panel 0. mccheck mcset 5 -> 6/24: PRNP 65_0 -> 64_1 (R3 restored; truth 62_1), EIF4A3 0_1_13 -> 11_1_2 (truth 13_1_2). The >=18/24 gate was re-scored: remaining misses are total-size errors (ws-29).
- Condition: newcls sweep-0002 (truth 7/12, call 5/11) short CI 5-8 -> 5-5 excludes truth; ws-29 must restore truth-inside-CI there.
- rwspeed62 HG002/CHM 0 changed rows. r1 5a3d9f1 was HOLD (FMR1 AGG long-read regression).
- Auto-merge under the user's sim-ACCEPT + clean-rwspeed rule.

## R137 (2026-11-21): ws-26b pooled somatic refit spread + median sizing merged to main

- After ws-26's own-spread refit, if both long-read somatic clusters are still wider than `long_phase_somatic_sd_ratio` x tech sd, refit once with one pooled spread centred on each cluster's median (kept only if neither cluster comes out tight). Somatic clusters are sized at the true median (midpoint of the two middle reads). No new params.
- Sim ACCEPT (it4P63m): somhetv3 read-median gate 12/16 -> 14/16 alleles (hethifia/0003 249/637 -> 208/612; hetontb/0003 177/594 -> 188/597); sompanelv3 3 and sompanel2v3 4 rows move toward read medians (status unchanged); every other v3 cell, battery (1874/1876), tune, exome3, fame, newcls, lr2n/lr2o/panel: 0 changed. rwspeed67 HG002/CHM 0 changed rows. check.sh full green on the rebase.
- Independent ponytail-review: ship. Open: HiFi b0 / ONT a0 (overlapping 300/450 sd 100, no haplotags; not tuned for); review risk "pool when one spread is ~10x the other" -> sim adds a 200 sd 12 + 400 sd 100 somhet arm as follow-up.
- Auto-merge under the user's sim-ACCEPT + clean-rwspeed rule.

## R138 (2026-11-21): ws-33 r2 TBC1D7 ONT MAD-cap tech-noise floor merged to main

- In the long-read MAD cap, a read counts as "past" the robust spread only beyond max(robust_sd, `long_somatic_mad_cap` x tech unit sd), so tech-noise reads no longer inflate a tight cluster (tbciiont 7x4 + 5 + 10). Uses the existing `long_somatic_mad_cap`; no new params. The r1 long-read GQ lift was dropped (review found false-confidence cases; sim showed no PASS effect).
- Sim ACCEPT (it4P66m, BASE 22f3d5e): only tbc1d7i ONT changed: tbciiont s0000 5/5 -> 4/4, s0001 4/5 -> 4/4 (truth), flags cleared, PASS 11 -> 13, wrong PASS 0. All 19 v3 cells, misshet 0/4620, lr2n/lr2o 0/498, panel 0/25 unchanged.
- Charité rwspeed HG002 0 changed rows (long-read-only path; short-read HG002/CHM unaffected by construction). check.sh full green on 22f3d5e.
- Auto-merge under the user's sim-ACCEPT + clean-rwspeed rule.

## R139 (2026-11-21): ws-35 HTT TRGT-catalogue read counts counted once merged to main

- Resized compound calls (TRGT-catalogue HTT split into CAG/CCG segments) count each read once in the per-class TSV count fields; previously reads were double counted across segments. VCF output unchanged. No new params.
- Evidence: htt30 32/120 and sca1pure 6/28 HTT rows change count fields only; count/evidence mismatches 30 -> 0 and 6 -> 0; summed HTT counts 7449 -> 7195 (the duplicates). VCFs byte-identical.
- Sim ACCEPT on calls (it4P67t/e, 01cbdad; 78b5f5e is the identical patch rebased onto 9e4a5a0): htt30/sca1pure TRGT and EH mode 0 changed. rwspeed69bb BIH HG002 + CHM 0 changed rows (all rc=0; the first rwspeed69 run was invalidated by a shared output dir). Charité HG002 0. check.sh full green.
- Auto-merge under the user's sim-ACCEPT + clean-rwspeed rule.

## N140 (2026-11-21): ws-36 per-sample GC tract survival, PARKED (not merged)

- User decision (2026-11-21): estimate in-repeat GC survival per sample instead of the fixed `gc_dropout.tract_efficiency` 0.70. Built on branch ws-36 at cd7e76e (opt-in `gc_dropout.sample_tract`): it fits survival from proper-pair fragments within 1000 bp of 827 GC >= 0.85 hg38 sink tracts, shrinks toward 0.70, and falls back below `min_information`. check.sh full green.
- Real data: HG002 30x top knot 0.846 and CHM 0.799 (vs 0.70 constant), but 0 VCF lines change on rw2k or packs. Exomes: 0.16-0.24 from off-target windows (interval-only changes). Native sim cells ~1 raw, as expected.
- The gate was not met: ReSeq2 C9 13/125 and FRA2A 20/250 are not recovered, and poolccg is unchanged. The sim's in-tract loss (yield 0.19-0.44) is tract-specific thinning that reference fragments can't see, and those cells have no sink reads.
- Parked rather than merged: an off-by-default path that changes no gated output is maintenance cost with no effect. Revive it once a ReSeq2 cell with sink background or a real GC-rich expansion sample exists. Evidence and binaries: BIH ws36/ (simc, realc), bin2/tralala-caller-ws36c-cram sha256 7a675a7f...ab7ca4e.

## N141 (2026-11-21): ws-34 POOL_SHARED family grouping, PARKED (not merged)

- Goal: flag short-read loci whose in-repeat pairs share a pool with a degenerate family label (CCN with the CCG loci), e.g. NOTCH2NLC exp1 193 (truth 120) unflagged.
- r1 c953693: two-way family sharing. The review found order dependence across overlapping families (ANC/CCN/CNG) and that polyAla would take HTT's AGC bulk.
- r2 960538a: one-way sharing. Sim HOLD (it4P70): multi2-52 gives HD_HTT POOL_SHARED in 6/12 samples with polyAla (FOXL2/TBX1) pool-sized, REPCI upper bound about 265-395 -> 1000-1230; TBC1D7 ml12 44-65 -> 44-1238. NOTCH2NLC exp1 also lost its flag. Main battery 0 changed; point calls, GT and status unchanged everywhere.
- r3 was not possible: every polyAla pack declares an AGC-canonical unit (GCA/AGC/TGC), so the catalogue can't separate "NOTCH2NLC may own CCG pairs" from "polyAla may own HTT's AGC pairs". Separating them needs per-unit weights in the packs (ws-34b).
- Parked: every variant either adds false wide intervals on realistic multi-expansion samples or misses the target. The target call is already low-confidence (GQ 3, REPCI 46-. includes truth), so no confident wrong call is left on main.

## R142 (2026-11-21): ws-26c pooled refit when the wide somatic cluster wraps the tight one, merged to main

- In the long-read somatic refit, the own-spread fit could "wrap": the wide cluster took the tight allele's tails on both sides, the tight cluster shrank to the tech-sd floor, so ws-26b's "both wide" test failed and the sparse long allele was sized near its read minimum. A structural `wraps()` check (the wide cluster owns a read on the far side of the narrow cluster's 0.58-quantile centre) now also triggers the pooled refit. No new params.
- Sim ACCEPT (it4P69m on 1cbd492; r2 75ed778 adds tests and comments only): 2 of 6,510 long-read rows change. misshet somspreadhifi sweep-0004 204/413 -> 202/564 (read median 202/563); sompanel2v3 spanontb-0000 5/514 -> 5/525 (within gate). hetgate misshet 23/24 -> 24/24. Strict misshet HiFi/ONT 27/27 exact and PASS each. lr2n/lr2o/panel 0 changed.
- Independent review: two pinning tests added (stray far-side read: main 20/297, now 20/310 at the true median; mosaic nested on its parent: unchanged vs main). Charité rwspeed HG002 0 GT/REPCN/FILTER (long-read-only path). Tests 853/853 on the rebase.
- Auto-merge under the user's sim-ACCEPT + clean-rwspeed rule.

## N143 (2026-11-21): ws-40 ONT length-noise flag, PARKED (not merged)

- Sim misshet ontbias arm (opt-in long-read `length_bias`, ONT mean -0.002 / sd 0.004 per unit): 17/27 exact but 27/27 PASS. The PASS comes from `band_confident` (ws-12c), not GQ (already <= 3).
- ws-40 (5835e8e) adds `LongGqLengthNoise` (>= `length_noise_min_off_share` 0.25 of reads >= 2u off the midhinge) plus the switch `length_noise_blocks_band_pass`. Sim A/B against it4P69m:
  - Arm B (flag only): byte-identical calls, so cosmetic.
  - Arm A (blocks band PASS): ontbias strict-wrong PASS 10 -> 8, but 8 near-correct PASS lost on realistic v3 long ONT expansions (RFC1, SAMD12, DM1 x4, ATXN10; all within 0.1-1 % of truth) plus 1 exact ontbias row. Unbiased misshet 54/54, lr2n/lr2o/panel and the somatic cells unchanged.
- Parked: a spread cap can't tell ONT length noise on a correct 1000u+ allele from a hidden 1u het. Telling them apart needs a het-vs-hom likelihood test under a length-proportional noise model. That would also (correctly, for real ONT) stop PASSing 1u hets at 1000u, which the unbiased sim cell currently rewards. Clinically, 1-2u zygosity or size at 500-1000u expansions does not change the band, which is what the band PASS asserts (ws-12c).
- Follow-up if wanted: ws-40b, a het-vs-hom LR with tech length-proportional noise, gated on ontbias plus an unbiased cell re-scored against real-ONT resolvability.

## R144 (2026-11-21): ws-38 TRGT-catalogue HTT sizing + catalogue MC/REPCN convention merged to main

- (1) Inside a split compound segment, the existing slid-anchor check now tests every read shorter than the segment's reference tract (`compound.segment_slid_anchor_max_tract_frac` 1.0). This fixes HTT's CCG count from TRGT catalogues: the CCG left flank contains the CAG tract, and short reads starting in CAG slid the anchor 3 units into CCG.
- (2) New `catalog_mc` for TRGT-structure catalogue loci (TRGT, or a BED STRUC column; packs and EH untouched). USER DECISION 2026-11-21, default `nearest_motif` + REPCN `total` (TRGT convention): interruption units go to their nearest motif when d <= `max_unit_mismatches` (1) and 2d < unit length, spacers add nothing, and REPCN is the total length in units. SUMCI, BOTH_GE and MOSAIC_REPCN follow the REPCN shift. `first_motif` applies only to multi-group STRUCs. `pure` + `total` gives the pre-ws-38 output. Spanning reads in the lab report shift with their allele.
- Sim ACCEPT it4P72 (537f582) and it4P74 (a515ef3, byte-identical): battery, multi, multi52, multi2 and EH mode 0 changed. httmc htt30: CCG exact 0 -> 240/240, CAG 0 -> 223/240. sca1pure HTT: CCG 24/56 -> 41/42, CAG 19/56 -> 34/42. catdense spot 0 changed. Typical: REPCN +4 total units.
- rwspeed74 and rwspeed76 BIH HG002 + CHM 0 changed rows; Charité HG002 0. Independent review: one must-fix (spacers at 1-2 bp motifs) plus three should-fixes, all fixed in r2. check.sh full green on the stack.

## R145 (2026-11-21): ws-39 REPCI shows the interval that decided the status, merged to main

- USER DECISION 2026-11-21: REPCI, TSV `repci`, JSON and the HTML report show the 95 % HPD that set STR_BAND and STR_ZYG. `mark_lower_bound` no longer rewrites ci_lo; FILTER=LowerBound and the GQ cap carry the lower-bound fact. An open upper end '.' appears only when the HPD itself is open (`CalledAllele::OPEN_CI_HI`). The HTML shows "≥N (REPCN)", where N is the read-length bound in units. The header text notes the PoolShared widening and the no-reads open path.
- Sim ACCEPT it4P73 (6234439; r2 a7a6af1 is header, text and const only): 0 GT/REPCN/STR_BAND/STR_ZYG changes on fragwide, sinkbg, dupcap and gcreal. REPCI changes only on LowerBound rows, and no new WideCI. Truth in REPCI: fragwide 7 -> 9, sinkbg 6 -> 6, gcreal 45 -> 49, Charité c9wide 12 -> 8. The 4 lost are BASE C9 2/60 overcalls called affected whose deciding HPD never held truth, now shown honestly; ws-29 targets them.
- rwspeed75 BIH: HG002 1 and CHM 1 changed row, both LowerBound REPCI only (e.g. 4-4/5-. -> 4-4/34-52). Independent review: ship after the report text fix (done in r2). Combining it with ws-38 put genotype/mod.rs at 701 lines; fixed by making OPEN_CI_HI an associated const. check.sh full green on the stack (863 tests).
- Both merged under the user's sim-ACCEPT + clean-rwspeed rule, with the defaults decided by the user.

## R146 (2026-11-21): ws-29 part A, exact pure-pair geometry + junction routing (opt-in) merged to main

- p1: the short-read expectation of pure in-repeat pairs uses the classifier's unanchored flank band (`min_anchor_bp` - 1) and the missing +1 start position; a conservation test checks each fragment lands in exactly one class.
- p2/p3: sink pure reads whose end carries an exact locus flank junction can route their pair back to that locus as unplaced reads, but only to a locus of the read's own pure motif or degenerate family. OFF by default (`sink_gate.pure_irr.route_junctions` false). Key `junction_key_bp` 20 (floor `min_anchor_bp`). Why off: on real HG002 with the 2k catalogue a 10 bp key routed 38,745 pairs to 158 loci (2-5-mer and satellite tracts genome-wide, about 2/3 MAPQ > 0), giving about 40 false long alleles; 20 bp still routed 1,070 pairs to 31 loci (HSat AATGG and low-complexity flanks); and the classifier's unique-flank test rejects the C9 junction piece itself. Unindexed BAMs never route (ponytail note; ws-29b if routing is revived).
- Sim ACCEPT it4P78 (c3db31f = 13be5a3 rebased) vs BASE it4P77: stray aIRR+pIRR on catdense v1-v5 identical to BASE; PASS-wrong unchanged (rungref 97/3; 10/1,201); rungref exact +2; about 300 tune rows move REPCN (median |d| 3u) with flat accuracy; 2 status flips, both non-gating ReSeq2 GC-tract rows (v5.3 FRA2A, v5.4 t2t C9); fragwide C9 false affected 3 -> 1; Charité c9wide219 4 -> 3; all v3, misshet, lr2 0 changed.
- rwspeed77 (e5973ca = same code): HG002 7 and CHM 9 changed rows, 0 GT/FILTER; REPCN -0.2 to -3.6 % on 5 LowGQ;WideCI calls, ruled quality-level. Independent reviews: 5a04de7 ship (follow-ups done); 13be5a3 ship with doc fixes (done in 59e15dd). check.sh full green (871 tests).
- Still open on ws-29: the pure-pair pad (3748d85, held pending a CHM chr13 6/109 -> 6/422 trace) and its doc/sim-number mismatch. The 250u CCG overcall is mainly ws-42 (whole-pack vs single-pack, FRA2A +50-70u) and ws-36 (GC scope).
- Auto-merge under the user's sim-ACCEPT + clean-rwspeed rule.

## R147 (2026-11-21): ws-24 adapter clip on short-read partials merged to main

- Short-read partials that read through into sequencing adapter are cut where the adapter match overlaps the adapter-side soft clip, including when the aligner extended 1+ bp into it; an adapter in aligned bases cuts nothing. If the kept tail does not decode, a bare lower-bound partial (overhang 0) is kept only for tails >= `partial_min_tail_bp` (the same rule as its adapter-free twin), in its own module `fragment_bare.rs`.
- New serde `adapters` section (TruSeq `AGATCGGAAGAGC`/`GCTCTTCCGATCT`, Nextera `CTGTCTCTTATAC`/`AGATGTGTATAAGAGACAG`/`GTATAAGAGACAG`; these are the sequences repeat_mut trimmed before ws-24) shared by repeat_mut trimming and the partial clip. The literals 30 and 8.0 in `mean_units` are now `mut_default_units_per_hap` / `mut_short_min_units_per_hap`, defaults unchanged, origin commit 27803d0. Follow-up: the `clamp(6.0, 120.0)` bounds are still literals.
- 210 real exomes vs ef8c401: 0 new no-calls; 1 GT/REPCN (SBMA 23/23 -> 22/23, GQ 4; 21 bp real TruSeq in one tail); 1 false MOSAIC_PATHOGENIC removed (TBP); 16 GQ/CI only.
- Sim ACCEPT r2 it4P76, r3 it4P79 (vs it4P77), rebased ab07348 it4P81 (vs it4P78): 0 status changes, 0 new no-calls, rungref unchanged, catdense v1/v6 identical. rwspeed79 (7cf9c17): HG002 1 FILTER change, a correct reference call LowGQ -> PASS at a GIAB negative locus (GQ 13 -> 15); CHM 0 hard changes. Independent reviews: r1 and r2 findings all fixed in r3. check.sh full green (880 tests).
- Auto-merge under the user's sim-ACCEPT + clean-rwspeed rule.

## R148 (2026-11-21): ws-42 reference-placed pure reads leave the pure-pair pool, merged to main

- An isolated CCG expansion (FRA2A, FMR1) was sized 30-70u larger with the whole pack set than with its own pack. Background CCG/CCT codon-mix reads from reference GC-rich tracts (MAPQ 60, clean 151M at their own site) passed purity only under FMR1's CCN family label and were taken as unclaimed family pairs.
- Fix: a pure read leaves the pool when its alignment explains it with fewer edits (NM + soft clips) than a pure repeat of its motif or nearest family member, at MAPQ >= `sink_gate.pure_irr.placed_min_mapq` (5, = `elsewhere_min_mapq`), ratio `placed_edit_ratio` (1.0, = `irr_robust.flank_mate_err_ratio`; 0 disables). Real expansion reads are protected by their clip/indel cost past a reference tract shorter than the read (weaker for 100 bp reads at TBP/RUNX2/CNBP tracts). NM comes from BAM NM:i, CRAM light features, or, for fully decoded CRAM without NM, the reference (`BamRecord::reference_edits`). A purity-bound prefilter keeps the CPU cost at +3.4 % (HG002).
- Sim ACCEPT it4P84 vs it4P81: gcreal219 whole = single (FRA2A gcnone 137.5 -> 62.5; FMR1 109 -> 56.5, gcrealx 70.5 -> -3; C9 unchanged); 0 status/zygosity flips on the battery; rungref PASS-wrong 97/3 and passwrong 10/1,202 unchanged; catdense identical; 0 changes on v3, misshet, lr2 and the codon-mix/paralog cells (gcnwide, httala, poolccg incl. NOTCH2NLC, htt30, sca1pure). sinkbg 1 row (C9 2/61 -> 2/57, truth 60).
- KNOWN COST (follow-up ws-42b): AT-rich FAME pentanucleotide loci move, mostly smaller (fame3x 121 closer / 151 farther, median -12/-13u at SAMD12/RAI1, +11u at DAB1; tune 6/12). About 2 % at 500-800u, no status or PASS effect.
- rwspeedws42b: HG002 0 changed rows; CHM 3 LowGQ long alleles shrink (34/959 -> 34/775, 5/159 -> 5/155, 19/218 -> 19/207), GT/FILTER unchanged. Independent review findings 1-4 fixed in r2. check.sh full green (886 tests).
- Merged under the user's sim-ACCEPT + clean-rwspeed rule, with the FAME cost recorded and ws-42b opened.

## R149 (2026-11-22): ws-32 markdup re-judging of in-repeat duplicates merged to main

- markdup collapses different molecules parked at the same 5' end inside a repeat. Dup-flagged short-read templates whose 5' end lies in the tract are re-judged once per locus (`markdup::clear_false_dups`) against reads already counted on the same markdup key (unclipped 5' end + strand). A read is a PCR copy (stays dropped) if it matches within `markdup_copy_max_mismatch` (3; about 1.5 expected differences per pair, 93 % Poisson before the Q20 filter) at bases with Q >= `markdup_copy_min_base_q` (20), directly or after a whole-unit stutter shift of +-1..`markdup_copy_max_stutter_units` (1; +-1 is the dominant stutter product) for every motif length of the locus. A shifted comparison must overlap >= `min_anchor_bp` of flank (VNTR safety). Otherwise the read counts as a separate molecule. Fragments, the motif class call and the capture gate see the same reads; calibration keeps markdup's flags. STUTTER_HALF_WIDTH_UNITS and MAX_PHRED (93, SAM spec) are single sources. ponytail: the flank check assumes exact units (degenerate VNTR units can pass on repeat bases).
- Sim ACCEPT it4P85 (r5) and it4P87 (r6 586216b vs it4P84): rungref PASS-wrong 97 -> 95; 0 status flips; htt30 2 status changes, both corrections (se100 20/22 -> unaffected; se150 17/40 -> affected, CI 39-58 -> 40-40); dupcap 0 hard changes; dupclip dup30 +-1 toward truth; MUC1/CNBP no new het or mosaic; gcreal219 0; catdense identical.
- 210 exomes: CI-only changes (MUC1/AFF2/EIF4A3), 0 new no-calls; the HTT 20/28 MOSAIC_INTERMEDIATE seen in r3 is gone with the stutter rule. rwspeed83 vs main: 0 hard changes on HG002/CHM. Independent reviews r4 and r5: all findings fixed. check.sh full green.
- Auto-merge under the user's sim-ACCEPT + clean-rwspeed rule.

## R150 (2026-11-22): ws-28 partial-read class suggestion as an advisory flag, merged to main

- At short-read opt-in-class loci (SCA1 pure vs CAT-interrupted, FXS zero_AGG vs hprc AGG classes, EIF4A3), flanking partial reads vote on the allele class (`partial_class_min_llr` 1.5, `partial_class_min_reads` 4; provenance in params.rs). The emitted call is the vote-free solve and unchanged in every field. A second, voting solve runs only where a partial voted; where it labels an allele differently and either label is an opt-in class, the call gets the advisory STR_FLAG `PARTIAL_CLASS_<CLASS>` plus a per-flag header line and a lab-report line. Squashed from r1-r5: r2/r3 merged the two solves field by field and leaked status (mosaic, GQ, ridge, class_resolved), so r4 changed to the advisory-only design (coordinator decision; scope "class label only, status never moves").
- Sim ACCEPT it4P89 (r4) and it4P90 (r5 identity) vs it4P84: every record byte-identical after stripping the token. Flag recall on non-default truth: sca1pure 10/39 (95 % CI 0.13-0.41), FXS zero_AGG 40/71 (0.45-0.68), tune 5/45; false flags on default truth 0/4,931, 0/9,869, 1/566. (An initial HOLD came from two bugs in the sim's scorer, fixed in tralala-sim #230.)
- 210 exomes: only 2 EIF4A3 flags added. rwspeed84: 0 hard changes on HG002/CHM. Reviews: r3 and r4 findings all fixed. check.sh full green on the rebase onto R149 (897 tests).
- Auto-merge under the user's sim-ACCEPT + clean-rwspeed rule.

## R151 (2026-11-22): ws-42b reference-placement test only where a label could misroute a read, merged to main

- ws-42 also removed real FAME pentanucleotide expansion reads (SAMD12/RAI1 TTTTA/TTTCA junction reads aligned cleanly elsewhere at MAPQ 60; noisy TTTCA reads scored through SAMD12's own multi-unit table), shrinking FAME alleles (fame3x SAMD12 31 closer / 50 farther). The placement test now runs only for degenerate family labels (CCN) and for multi-unit canons also used by a single-motif locus (CCG under FRA2A). The single-motif set comes from the shipped packs (resources/single_motifs.txt, synced to packs/ by a test) plus the loaded loci, so it is scope-invariant.
- Sim ACCEPT it4P92 (a8c48c8) and it4P93s (a5f334e single-pack polyAla identical): fame3x FAME rows identical to pre-ws-42; tune 1 row farther (-21u); gcreal219 CCG gains kept, whole = single; PASS-wrong and catdense unchanged. rwspeedws42f: 0 GT/FILTER; CHM long alleles shrunk by ws-42 restored. Independent review: one scope leak, fixed in r2. check.sh full green on the rebase onto R150. Squashed from 5 commits.
- Auto-merge under the user's sim-ACCEPT + clean-rwspeed rule; this resolves the ws-42 known cost noted in R148.

## R152 (2026-11-22): ws-41 reference-checked junctions at short periodic repeats, merged to main

- HG002/CHM false hets at short periodic repeats came from reads over a nearby near-exact tandem copy anchoring as junction/IRR evidence at the locus. Junctions are now reference-checked, copy reads drop both anchors, and a read whose anchors were dropped as ambiguous gives no sizing evidence (no single, anchored or pure-pair IRR, no capture-report IRR row).
- Sim ACCEPT it4P88 (r3 8a6559f) and it4P99 (r5 69f6f4f vs it4P95): catdense v1/v5/v6 wrong PASS 64/70/33 -> 8/12/5, stray IRR 0 (r4's 24 fixed in r5), 0 status flips, passwrong 10 -> 9, closer/farther balanced, ghostaff 0. r6 7d170f2 (review fixes: capture evidence via is_bare, guard tests) has HG002/CHM calls byte-identical to r5.
- rwspeed vs ea27384: HG002 169 changed rows, wrong PASS 141 -> 141, false het 93 -> 93; CHM 183 changed rows, false het 40 -> 38, wrong PASS 115 -> 116. The one extra CHM wrong PASS is chr9_33981103 (truth 26,28, called 4,24 on main too; GQ 7 -> 15 crosses PASS), accepted as marginal by the referee in r4 and by the coordinator.
- Independent ponytail review of r5: capture-report leak and guard-test gaps, both fixed in r6; anchor-side guard (anc_h.ambiguous_end) still has no dedicated test. check.sh full green. Squashed from 6 commits.

## R153 (2026-11-22): ws-36b per-sample GC tract survival (WGS, no shrinkage), merged to main

- The top `tract_efficiency` knot (0.70) is estimated per sample from fragments near GC-rich reference sinks and applied at WGS loci only; capture/amplicon/Cas9, long reads, unindexed input and samples below `min_information` keep 0.70 (user decision 2026-11-22, memory gc-tract-efficiency-per-sample). Real 30x: HG002 Top 0.86 (I 400), CHM 0.81 (I 565).
- Sim ACCEPT it4P100 (e930168 = ws-36b alone vs it4P95): gcreal219 gcreal C9/FRA2A/FMR1 +23.5/+49/+44.5 -> +6.5/+13.5/+9.5, gcnone +39/+62.5/+56.5 -> +16/+18.5/+11 (residual over the limit, CIs include it), gcrealx report-only overcorrects (C9 -17.5, FMR1 -25.5); LB coverage 0.91 -> 0.96; capedge20 PASS (C9 N=180 +64 -> +17.5); battery/FAME 0 flips, passwrong 10/1202, no normal-GC long rows changed; c9wide219 = BASE. Low depth: the first lowdepth10/15 cells had too few sink windows (I 9-20) and no GC curve; lowdepthg10/15 with realistic background are being scored.
- rwspeed: HG002/CHM 0 changed rows (e930168 vs ea27384, daad862 vs 1110421). Cost: CHM user time +4.6 %, peak RSS 2.5 -> 3.1 GB.
- Independent review: 1-named contigs fell back silently, NaN at min_information 0, fetch with efficiency off, untested fit edges; all fixed in daad862. check.sh full green. Squashed from 3 commits.

## N154 (2026-11-22): ws-29 pad r3 parked

- Pad r3 (0c00880) plus ws-36b (it4P98) met gcreal219 but failed the battery closer >= farther gate (v5.3 95/163, fame3x 150/169): the pad pulls every long allele > 150u down by a median 5-7u, deepening existing undercalls (worst GLS/FGF14/NOP56/C9/FMR1, FAME RAI1/SAMD12/MARCHF6). ws-36b alone keeps most of the gain; the pad's extra 4-7u is not significant at n20. Follow-up ws-29c: a GC-conditioned pad applied only where pure-pair yield is GC-thinned (gate: gcnone C9/FRA2A within max(2u, 5 %), farband > 150u closer >= farther, LB not worse).

## N155 (2026-11-22): ws-43 r3 superlinear pool evidence cap parked

- 2d99186 (cap = min(1, 1.5 a/sat)^2 x longest allele's pairs) was byte-identical to its base on capedge20/tctpool and on the purpose-built straypool (FXN 20/20 beside FGF14 700: 0/400 wrong long calls already on BASE; 5/10 % mosaic arms identical) and lowdepth10/15 cells. No harm, no measured gain. The CHM chr13 ATCC knife-edge that motivated it stays open.

## R156 (2026-11-22): ws-42c reference-placement test for periodic single-motif reads, merged to main

- ws-42b's periodic exemption let interrupted GAA reference-tract reads (periodic AAG, NM 0) back into SCA27B_FGF14's pool on gcreal219 (truth = reference 50u; long median 311u, 163/180 > 100u, 16 filtered "affected"; missed by the referee's simulated-loci-only check, now caught by ghostaff every round). The exemption is gone, and labels a multi-unit locus pairs into a single-motif canon (FXN GAAGGA) are tested too; FAME canons stay untested.
- Sim ACCEPT it4P101 (871813f vs it4P102 = 1110421 BASE confirm, clean): FGF14 50u, max 57, 0 affected; ghostaff 0 new on 13 cells; FAME cells 0 changed; battery rungref 95/3, passwrong 9/1203, 0 flips; sinkbg C9 66 -> 63 (truth 60). Cost: tune v5.3/v5.4 10 real-GAA rows median -6u (3 closer / 6 farther): the removed pool had inflated true GAA expansions; the underlying real-GAA 250-521u undercall is ws-44.
- df5d635 (rebased on R153, review fixes: placement labels precomputed, exact early exit, scope-invariance test, doc) is byte-identical to 871813f on gcreal219 sweeps, HG002 and CHM. rwspeedws42cy vs 6292ed9: HG002 0, CHM 3 LowGQ long alleles (34/959 -> 34/775, 5/159 -> 5/154, 19/218 -> 19/207), 0 GT/FILTER. HG002 user time +7.6 % (clean same-node run); ws-42's purity pre-check (review item 3c) would recover most of it, open as a follow-up. Squashed from 2 commits; check.sh full green (921 tests).
- Next BASE confirm runs on this SHA's code (df5d635) with the gcreal219 FGF14 gate plus C9/FRA2A/FMR1 = it4P100 within CI (ws-36b x ws-42c interaction).

## N157 (2026-11-22): ws-44 tune real-GAA "undercall" closed, no caller bias

- Tune v5.3/v5.4 GAA 250-521u rows (signed -25u, surfaced by ws-42c) were diagnosed on all 110 tune BAMs with evidence dumps against the sim's fragment manifests: caller pure pairs = sim pairs (FGF14 1.009); each long call sits within 3-9u of the length its pair count implies; across 44 low-GC rows >= 700 bp sim / model expectation = 1.000, long rows -3.1 % +- 3.3 % (SE); FGF14 -38u (n 11) vs FXN +37u (n 8), i.e. Poisson draw noise (straypool FGF14 700 SD 78u = Poisson on ~85 pairs). v5.4 = v5.3 + gcthin with record-identical GAA BAMs, so every GAA row was double-counted. Tune has no reference-sink background, so ws-42c's -6u there is a cell artefact. Asked the referee to dedupe v5.3/v5.4 and to score GAA bias on a replicated cell.

## R158 (2026-11-22): ws-42d exact repeat-edit bounds before the placement DP, merged to main

- Pure performance: ws-42c's reference-placement test ran the repeat_edits DP on every pure mapped read under a placement label. Exact lower/upper bounds (lag-mismatch count, best-phase Hamming) now decide 78 % of HG002 placement tests without the DP, and the DP itself is ~2x faster (no modulo). Calls byte-identical: sim it4P105 identity ACCEPT (0 changed rows on gcreal219, gaarep, lowdepthg15, catdense v1/v5/v6, all FAME cells, tune, exome3; battery = BASE), HG002/CHM 0 changed rows. Sink-sweep CPU -11 % HG002 / -4 % CHM; total user time within node noise (base varied 11 % between its own rounds). Independent review: ship (one test gap, fixed). check.sh full green (923 tests). Squashed from 3 commits.
- HG002 benchmark reporting (user decision 2026-11-22, "report both"): cluster_v3/hg002strat.sh reports raw GIAB and a HiFi-checked stratum (loci where raw 48x HiFi tract lengths contradict GIAB set aside). Main df5d635: raw 1647 exact / 93 false het / 141 wrong PASS (EH 1610 / 109 / 217); HiFi-checked n 1475: 1449 / 18 / 17 (EH 1433 / 30 / 42). The 353 set-aside loci are not yet audited (the HiFi tract includes 6 bp flanks). chmstrat.sh: main 1843 / 38 / 116, EH 1800 / 72 / 199.

## R159 (2026-11-22): ws-46 half-unit tract-edge tie keeps the decomposed count, merged to main

- User decision 2026-11-22 (default change approved). A hom flank SNV that continues a 2-mer motif adds half a unit at the tract edge (e.g. G(TG)13 = 27 bp). The hard-junction count rounded the tie up to 14 while the flank realigner moved gated reads to 13, so reference-length TG/AC loci were called het N/N+1. `num::nearest_units` (exact half toward zero) is now used by `grid_count` and the realigner's `shadow_profile`; no new parameter.
- Sim ACCEPT it4P106 (a6b9bd6 vs it4P104): new cell tralala-tgedge2 (814 TG/AC rw2k loci at reference length with a half-unit flank SNV, sim `background_snps` #236): false het 813 -> 24, wrong PASS 670 -> 23 (left-flank SNV 801 -> 12; the 12 right-flank rows are unchanged and pre-existing, candidate ws-46b). Controls unchanged (tgedge2 no-SNV rows, tgedge 5 nonref / 2 PASS); battery = BASE, catdense = BASE, gcreal219/gaarep/fame/tune 0 changed, ghostaff 0.
- rwspeedws46 vs df5d635: HG002 37 changed rows, false het 93 -> 90, wrong PASS 141 -> 141 (4 right PASS gained; one new false het RW_pos_chr18_25989674 9/10 PASS that HiFi reads as het), exact 1647 -> 1650; HiFi-checked 18/17 -> 15/16. CHM 51 changed rows, false het 38 -> 35, wrong PASS 116 -> 113, exact 1843 -> 1846 (one regression RW_pos_chr17_45024288 11/11 -> 10/11). Speed unchanged. check.sh full green on main (925 tests) after allowing `strat` in _typos.toml.

## N160 (2026-11-22): ws-42e / ws-29c per-locus flank-budget pad parked

- ws-42e found the FXN 150-250u overcall (gaarep +20.5/+32.5) in the caller: FXN's own expanded-allele mates with 10-43 bp of flank map elsewhere at MAPQ 0-4 (18 bp reference tract, A-rich flanks keep them above purity 0.85), adding ~2.5 pool pairs per sweep; the model allows 9 bp (`min_anchor_bp - 1`). FGF14 (150 bp reference tract) keeps them as anchored IRRs. An oracle check against the sim's own uniform sampling showed no proportional model bias at FXN/FGF14 (1-2 %); FXN 350/500 drew 4-5 % low (seed set r2: +29/+28, so judge FXN on pooled 40 sweeps).
- ws-29c c5d1fed (pad = each side's flank purity budget, capped where the reference tract holds the mate): sim it4P108 HOLD. Gains: gaarep FXN 150/250 +10.5/+12, gcnone C9/FRA2A/FMR1 +7/+4/+7, capedge20 C9 180 +17.5 -> +9.5, straypool mosaic flagging 31 -> 113 / 36 -> 237, FGF14 byte-identical. Costs: battery long alleles > 150u ~10u shorter (v5.3 50 closer / 113 farther; fame3x 145/176), 6 status downgrades, gaarep C9 2/180 -8 -> -17.
- Follow-up diagnosis: the band is neutral on observations (identical observed classes with pad on/off); C9/FXN/NOP56 overhang mates do go to the pool (gaarep C9 39 pooled / 6 not), so the pad is physically right there. The pad exposes an undercall from GC survival: gaarep C9 2/180 observed 29.6 pure pairs vs model 33.3 with the pad, because the per-sample estimate (Top ~0.90, measured at GC >= 0.85 sinks) is applied to the GC-1.0 C9 tract where the sim keeps 0.82. At GLS the purity budget (25/43 bp) overstates the real reach (~19 bp, where bwa still places the read elsewhere). Order for a future round: (1) GC survival extrapolation to tract GC above the sinks' GC (with real-data evidence of the GC curve's top end), (2) pad with a per-locus reach observed from pool reads' soft clips / flank match. RW HG002/CHM c5d1fed: 0 GT/FILTER. ws-47 (C9 E[pairs] insert tail) parked: gaarep C9 2/60/120/180 = 0/+4/-8 at BASE, within limits.

## R161 (2026-11-22): ws-42f multi-mapped reference-tract reads leave the pool past a chance-piece margin, merged to main

- MAPQ < 5 pool reads were never placement-tested; reads of a reference GGAGAA-rich tract (chr4:~48.66 Mb, MAPQ 0, AS == XS) pooled under AAG (~1.2 pairs per gaarep sweep; FXN 19/150 ~+8u). Below `placed_min_mapq` a read now leaves only if NM + clips + `placed_tie_margin` (19 = `junction_key_bp` - 1) < `placed_edit_ratio` x pure-repeat edits (multi-placed expansion reads save 1-3 edits; the chr4 tract's 27-31). Plain MAPQ-0 testing removed 3 real pairs and was rejected.
- Sim ACCEPT it4P109 (d33074c vs it4P107): gaarep FXN 150/250/350/500 +20.5/+32.5/+18/+8 -> +13.5/+27.5/+16.5/0 (150/250 still over their limits: FXN residual open, see N160); FGF14 0/-3/-8.5/+2 -> -5.5/-6/-11.5/+2, within limits, slope +1.7 %/N CI [-5.9, 9.3]. Watch item: FGF14 150-350 -3 to -5.5u is the direction of the reviewer's risk (an interrupted real GAA expansion resembling the chr4 tract could drop at MAPQ 0); re-check at the next FGF14 change. Battery, catdense, tgedge/tgedge2, capedge20, straypool, gcreal219 = BASE; ghostaff 0.
- rwspeedws42f: HG002/CHM 0 changed rows (hg002strat raw 1650 / 90 / 141, HiFi-checked 1452 / 15 / 16; chmstrat 1846 / 35 / 113). Review: ship after a doc fix; the fast-path/DP decision test now draws MAPQ 0 or 60. check.sh full green (926). Squashed from 2 commits.
- FREEZE: this is the frozen main for the cycle's final BASE confirm and benchmarks.

## R162 (2026-11-22): ws-48 no-calls with reads are FILTER NotAssessable, merged to main (release candidate)

- User decision 2026-11-22: FILTER `NoReads` now means only "no reads of the locus's own" (case A; pooled pairs alone count as none). A no-call with reads is FILTER `NotAssessable` with STR_FLAGS `THIN_EVIDENCE` (case B, `sink_gate.no_reads` thin call) or `CAPTURE_POOL_EMPTY` (case C, `pool_only::capture_not_assessable` under --assay capture). JSON adds `no_call_reason` (`no_reads` keeps its meaning); the HTML report states why (case C: "Locus covered (N reads), but an expansion cannot be assessed with this capture assay; confirm with RP-PCR or long-read sequencing"). No genotype decision changes.
- Sim ACCEPT it4P111 (1d61206 vs it4P110): filtdiff on 29 cells GT/REPCN 0 changed; the only FILTER transition is NoReads -> NotAssessable (exome3 337, lowdepthg10 21, sinkbg capture 5, lowdepthg15 4); battery, ghostaff, tgedge2 identical. rwspeedws48 HG002/CHM 0 changed rows (no B/C locus on the WGS catalog). Private exomes (aggregates): 0 GT/REPCN changes; 4 full BAMs 52 of 84 former NoReads now NotAssessable (24 B, 28 C). Caller output is byte-identical across -t 2/-t 3 on a private full exome. check.sh full green (928).
- 587b170 + ws-48 = release candidate for caller v0.4.0 (tag waits on the user). Frozen-main benchmarks (R161/it4P110, EH 5.0 head-to-head) are in the cycle summary.

## N163 (2026-11-23): ws-36c GC tract-survival over-estimate diagnosed, parked (not merged)

- Cause: the estimator takes every fragment below GC `high_gc` (0.85) as fully surviving, but in the sink windows 92 % of those placements sit at GC 0.6-0.85, which the sim curve thins to ~0.894. The estimate reads 0.82/0.894 ~ 0.92 of truth. Replaying the caller's tally on manifest truth with no filters reads 0.871; the BAMs read 0.880. The MAPQ, duplicate and flag filters each move it by 0.01 at most, and skipping tract-overlapping fragments adds no bias. The current fit does see the GC slope: gaaslope - gaarep = -0.028 (SE 0.001) at it4P111m.
- Rejected: 0992109, a linear loss ramp from 0.6 to 0.85. The band then dominates, so the slope is lost (difference -0.003), and HG002/CHM Top swings to 1.00/0.68.
- Candidate: 6d6c9e2, new `sample_tract.low_gc` = 0.6 with the 0.6-0.85 band left out. It overcorrects in the sim: gaarep 0.713 vs 0.82, gaaslope 0.678 vs ~0.78. It keeps the slope (-0.035, SE 0.002), but information per sweep falls from 191 to 33. HG002 Top goes 0.864 -> 0.907 and CHM 0.808 -> 0.796. rwspeed HG002/CHM: 0 changed rows. check.sh full green (929).
- Suspected confound (unproven): the sim's background is only ~1 kb around each tract, so the covered-span edges set the comparison set. Asked the referee for a sinkbg variant with background over the full ±1000 bp windows; the leave-out will be re-scored there. Alternative: fit the sim-curve shape restricted to fragment lengths with high-GC placements (oracle 0.83), not implemented.

## N164 (2026-11-23): HG002 HiFi-checked stratum audited; v1 numbers overstated, superseded by hg002strat2

- Audit of the 353 loci v1 set aside (main 1d61206 VCFs vs EH 5.0):
  - (a) 188: 171 HiFi anchor failures where the tract can't be measured (the 12 bp flank marker's first match lands in a repetitive flank, giving impossible lengths such as -6 bp or 4.6 kb); 11 where robust HiFi agrees with GIAB; 6 real 6 bp flank-convention cases.
  - (b) 47 likely GIAB errors.
  - (c) 49 ambiguous; 25 of these are stutter-split long hets that v1 called hom.
  - (d) 69 one-unit differences, 36 of them GIAB hom vs a clean HiFi het.
  - The 6 bp convention scores both callers the same (0 / 3 / 6). v1 wrongly set aside 231 loci (a1 + a2 + c) holding 53 tralala and 90 EH wrong PASS.
- cluster_v3/hg002strat2.py is the new HiFi check:
  - a read counts only if both flank markers occur exactly once in it;
  - stutter-tolerant genotype: het if the second allele holds >= 30 % of reads, hom if <= 12 %, at least 15 reads;
  - a locus is set aside only when HiFi is confident and contradicts GIAB.
  - selfcheck ok. Raw scoring is unchanged.
- Main e07f97a (= 1d61206 calls), exact / false het / wrong PASS:

| | tralala | EH 5.0 | n |
|---|---|---|---|
| raw | 1650 / 90 / 141 | 1610 / 109 / 217 | |
| HiFi-checked v2 | 1606 / 43 / 69 | 1570 / 62 / 132 | 1703; 125 set aside |
| v1 (R158-R162 numbers) | 1452 / 15 / 16 | 1433 / 30 / 42 | |

- v1 is superseded: its HiFi-checked figures understated both callers' errors and shrank the tralala-EH gap (wrong PASS -26 under v1 vs -63 under v2). Report raw + v2 from now on.
- Limits: the strict unique-marker rule keeps 13 plausible loci with repeated markers in scoring against GIAB (errs toward raw). chmstrat was not audited.

## R165 (2026-11-23): ws-46b junction one unit inside a periodic flank run moves back, merged to main

- The 12 remaining tgedge2 right-flank false hets sit at 5 loci where a dinucleotide flank run follows the tract (TG|AG, AC|TC). The flank SNV turns the run's first unit into the motif: `(TG)14(AG)13` becomes `(TG)15(AG)12`, a whole extra unit rather than half. The 20 bp refine window and boundary probe fit one unit late inside the run.
- Fix in `fragment_anchor_refine.rs`: a junction move must also lower errors over the read's flank bases up to `FLANK_PROBE_BP`. A junction that matches exactly at 20 bp but not at the full length moves back by whole units. Both sides go through the shared function; no new knob.
- Sim ACCEPT it4P112 (5efee8d vs it4P111):
  - battery unchanged, PASS-wrong 95/3, exact 1876/1878, flips {};
  - gaarep, gcreal219 and lowdepthg medians identical;
  - tgedge2 false het 24 -> 22, wrong PASS 23 -> 21;
  - gqdiff over 47 cell x tag sets: GT/REPCN changed in 2 tgedge2 rows, both fixes. GQ drops land only on wrong tgedge2 calls; the compound and interrupted cells show 0 GQ moves.
- rwspeedws46b vs e07f97a:
  - HG002: 7 changed rows, GQ only (raw 1650 / 90 / 141).
  - CHM: 7 changed rows; chr6_93359854 goes 6/15 -> 6/13 and is now exact; wrong PASS 113 -> 112; chr22_26240067 GQ 99 -> 15, still PASS.
  - Speed unchanged. check.sh full green (929).
- Left open (ws-46c): about 10 rows where reads end inside the adjacent run and can't tell 14 from 15 (+SNV). They need a soft per-read count likelihood in the realigner, not a junction rule.

## R166 (2026-11-23): ws-46c reads ending inside a periodic flank run count softly, merged to main

- User decision 2026-11-23: merge with the new default on (`flank_realign.soft_run_count` = true).
- What changed: an enclosing read that ends inside a periodic flank run cannot tell k units from k±1 plus a flank SNV. It now contributes the mean of both counts' stutter weights. The SNV is paid once per locus, not once per read, so the reads that see past the run decide.
- Gate: the soft count applies only when at least one unambiguous enclosing read at the locus has the other count, which protects real compound repeats. Single-motif loci only. New module `run_soft.rs`.
- Sim ACCEPT it4P114 (f68c1d4 vs it4P112):
  - battery unchanged, PASS-wrong 95/3, flips {};
  - tgedge2 SNV rows: false het 22 -> 7, wrong PASS 21 -> 8; 15 GT changes, all nonref -> ref;
  - gqdiff over 50 cell x tag sets: 0 GT/GQ moves in every compound, interrupted and capture cell, including misshet's one-unit-apart hets.
- rwspeedws46c vs 87c8dea:
  - HG002 raw 1650 / 90 / 141 -> 1651 / 89 / 141; HiFi v2 1606 / 43 / 69 -> 1607 / 42 / 69.
  - CHM wrong PASS 112 -> 110; two GT moves to LowGQ.
  - Speed unchanged. check.sh full green (931).

## R167 (2026-11-24): ws-36c per-sample GC survival curve + pure-pair pad + ws-49 anchored GC, merged to main

- User decision 2026-11-24: merge with the default `sample_tract.top_slope_ratio` = 1.0 (flat above `top_slope_gc` 0.875). 0.875 is documented as the HG002 PCR-free point fit.
  - Whole-genome capped ratio of survival at 0.90-0.95 over 0.85-0.90: HG002 0.810 [0.642, 1.105], CHM 1.016 [0.763, 1.368]. Both CIs contain 1.0.
  - The ratio isn't identifiable per sample from the sinks (HG002 has 31 fragments at >= 0.9).
- Estimator (tract_survival.rs):
  - knee + ramp + free-top fit (knee grid 0.40-0.85, Newton), with span-edge fragments dropped;
  - tract-overlapping fragments now counted. Skipping them was the 362 vs 1117 n gap and read survival high: HG002 0.85-0.9 0.943 -> 0.825.
  - Top applied relative to the flank's own GC on the fitted curve.
  - Parallel tally (per-window Rayon, ordered join).
- Pad: the pure-pair expectation uses the pool's own admission reach per side. That reach is the purity budget at the tract-end phase, capped by the reference tract: C9 [41,30], FMR1 [32,43], FRA2A [49,43], FXN [43,35], FGF14 [9,9]. It applies only at WGS loci that use the sample curve (`sink_gate.pure_irr.flank_pad_needs_sample_curve`); fallback-knot loci keep the 9 bp band. This removes the c5d1fed tune-cell cost.
- ws-49: anchored in-repeat reads get the sample curve's survival at their own fragment GC (`gc_dropout.anchored_tract_efficiency`). This fixes the FMR1 low-depth undercall; fmr1pow, 120 sweeps per arm, shows FMR1 15x unbiased.
- Sim ACCEPT it4P117 (0352c15 vs it4P114) at the default ratio:
  - battery and tune cells (v5.3/v5.4/fame3x) have 0 changed rows;
  - gaarep FXN, all 6 configs move down by about 18u, mean +13.6 -> -3.4. g150/g250 +13.5/+27.5 -> +6.5/+9; g500 -7.5 -> -27.5 is not significant;
  - gcfam 1/6 OVER, against 2/6 at BASE (FMR1 gcchm -18 -> -6);
  - capstep: all PASS (C9 h10/h15 FAIL -> PASS);
  - gcchm2, the flat-top CHM cell: 1.0 is near-balanced, while 0.875 over-corrects (16/17 configs positive);
  - Charité c9wide219 identical to BASE, LB 13/14.
- rwspeedws36cf: HG002 11 / CHM 13 changed rows, all GQ/CI with no GT or FILTER change; hg002strat2 and chmstrat identical; wall +2-4 %. check.sh full green (939).
- Open:
  - a standing C9 10x long-cap undercall (caps 140-180, -11 to -31), which predates this change;
  - the d700 mosaic flags gained with the ungated pad (r5) are back to BASE under the pad gate;
  - the sim's flat-0.82 cells (gcreal219, lowdepthg) are report-only.

## N168 (2026-11-24): C9 10x long-cap undercall is the top-slope trade-off, not a bug

- c9pow: C9 10x cap140/160/180, 60 paired sweeps per arm, main 1573e35 at the default ratio 1.0. Median error:

| arm | median [95 % CI] |
|---|---|
| gcnone | -5.5 [-9, +0.5] |
| gcchm2 (flat top) | -5 [-16, +4.5] |
| gchg2 (sloped top, HG002 point estimate 0.865) | -16.5 [-24.5, -9.5] |

  - The gchg2 - gcnone paired difference is -7.5 [-11, -3].
  - At ratio 0.875, gchg2 goes to -4.5 while gcnone and gcchm2 go to +8 / +8.5. No constant ratio fits all three; this is the R167 decision.
- Ruled out: depth tempering, the LB path, the length prior, ws-43 (never merged) and anchored-GC Jensen bias.
- Leftover independent of GC: in-repeat fragments expected about 7 % high and about 4 % missed, about -5u total, inside the limit.
- Referee asked to gate the low-depth and C9 long rows on the flat-top and no-GC arms, and report the sloped-top arms with their expected bias.

## R169 (2026-11-24): phantom short allele fix (hg2err r2) merged; version 0.5.0; FREEZE

- HG002 error triage, 80 loci (42 false het / 69 wrong PASS on the HiFi v2 stratum):
  - 27 look like truth or scorer artefacts: HiFi alignments agree with the call, EH makes the identical call, and 11 have the truth indel 6-30 bp past the 5 bp pad.
  - The remainder are mostly off by 1-2 units, spread over several classes; 2-mers are 40/80.
  - Top caller-only class: phantom short allele. A read ending about 50 bp into a lookalike periodic flank let the 64 bp probe fit at the tract start, so it counted 0 units (chr17_16258069 (AG)16 called 0,34 PASS).
- Fix d79aa42 (`fragment_anchor_overflow.rs`, `fragment_anchor.rs`):
  - A 64 bp probe hit that the motif tiles about as well is dropped (`hit_fits_repeat`, as the 20 bp rescue already did).
  - That side then takes the longest read end of at least 20 bp that exactly matches the flank's first bases. Pure-motif pieces are refused, and periodic pieces need the read's mapping to agree within 30 bp.
  - r1 (c036d41) left those reads partial, and their lower bounds opened a +1 allele (catdense +11 wrong PASS, it4P118 HOLD).
- Sim ACCEPT it4P119 (d79aa42 vs it4P117):
  - guard=0;
  - gqdiff over 28 cells: 0 GT/GQ moves outside catdense;
  - catgt: 3 changes, all wrong -> right, 0 right -> wrong.
- Real data, exact / false het / wrong PASS:

| | before | after |
|---|---|---|
| HG002 raw | 1651 / 89 / 141 | 1652 / 88 / 138 |
| HG002 HiFi v2 | 1607 / 42 / 69 | 1608 / 41 / 66 |
| CHM | 1847 / 35 / 110 | 1849 / 35 / 108 |

  Speed unchanged.
- Version 0.5.0. The version tests now read CARGO_PKG_VERSION, not a literal. check.sh full green (940).
- FREEZE: it4P119 is the freeze BASE. The v0.5.0 tag waits on the user.

- 2026-11-24: tag v0.5.0 on 2e8232c (user decision), pushed. Cycle summary published as a private doc.

## N170 (2026-11-24): HG002 scorer v3 (alignment-based HiFi check)

- cluster_v3/hg002strat3.py:
  - Each HiFi read's genotype input is its net CIGAR length change inside the tract padded by P = 30 bp (primary reads, MAPQ >= 20, window covered + 10 bp), genotyped with v2's stutter-tolerant rule.
  - A locus is set aside only if the alignment genotype is confident and contradicts GIAB, and v2 either agrees (79 loci) or has fewer than 15 usable reads (43 loci). 122 set aside in total.
  - P = 30 covers every truth indel up to 29 bp outside the interval. tralala's numbers are flat from P 30 to 50, and pads of 40 or more pick up unrelated flank indels.
  - Concordance with v2: 1340 / 1424 genotypes where both are confident. selfcheck ok.
- HG002, exact / false het / wrong PASS, main 2e8232c vs EH 5.0:

| | tralala | EH 5.0 | tralala - EH |
|---|---|---|---|
| raw | 1652 / 88 / 138 | 1610 / 109 / 217 | +42 / -21 / -79 |
| v2 | 1608 / 41 / 66 | 1570 / 62 / 132 | +38 / -21 / -66 |
| v3 | 1640 / 23 / 44 | 1597 / 42 / 108 | +43 / -19 / -64 |

- About a third of the v2-stratum error was truth or scorer error, and it hit both callers alike, so the gap between them is unchanged.
- Real tralala error is about 15-20 false het and 30-40 wrong PASS (v3 is an upper bound). Report raw + v3 from now on; v2 stays for continuity.

## N171 (2026-11-24): HG002 confirmed errors read-checked; real caller error ~7-8 loci; c6a06d1 parked

- v3 errors on d79aa42: 57 loci (23 false het / 44 wrong PASS). At 32 of them the HiFi alignment genotype agrees with GIAB; each was checked against the HiFi and Illumina read sequences.
- Classes:
  - 15 scorer convention: tralala's count equals the pure run in the HiFi reads, while GIAB/v3 count the net indel within 30 bp, so a flank SNV or indel 1-14 bp away shifts it. EH makes the same call at 11.
  - 4 HiFi ambiguous.
  - 5 already LowGQ.
  - About 7-8 real caller errors over 5 mechanisms:
    - lookalike-flank probe tie, 2-3 loci;
    - far-flank scoring of partial reads (paralog tails), 1;
    - tract-end SNV trim, 1;
    - long-allele dropout, 1;
    - data, 1.
- chr17_16258069 is fixed by d79aa42 (34,34 PASS).
- c6a06d1, a probe end-tie rule, changes no score: chr15 40,48 -> 28,40, because partial-read far-flank scoring takes over. Parked, not merged.
- Next lead: principled far-flank scoring of partial reads. The tail should match the flank within the probe's error budget, or be scored against random sequence as well as the repeat. `partial_far_flank_max_bp` = 64 fixes chr7 (HG002 v3 wrong PASS 44 -> 40) but costs CHM (-2 exact / +1 false het), so it is not usable as is.
- Reporting: v3 errors overstate real error by about half; add a HiFi haplotype-run check before calling a v3 error real.

## R172 (2026-11-24): memory, packed read hold + GC tally before the harvest, merged to main

- 001d5b4:
  - Held reads store sequence and qualities at 2 or 4 bits when a read uses at most 4 or 16 distinct values (lossless; exact-size storage avoids heap fragmentation).
  - The GC tract-survival tally runs before the harvest, so its CRAM reader and reference are freed before any read is held. That was the +0.6 GB from ws-36b.
- rwspeedmem, -t 8, same node:

| | peak RSS | wall |
|---|---|---|
| HG002 BAM | 1.39 -> 1.17 GB (-16 %) | 54.5 -> 55.6 s |
| CHM CRAM | 3.08 -> 2.38 GB (-23 %) | 218.9 -> 220.2 s |

  EH is 0.40 GB on both.
- Identity:
  - Sim it4P120: 75 cells (including the long-read cells and the 5 restored c/n/w cells) with 0 GT/REPCN, FILTER and GQ changes; -t 2/16 identical to -t 4.
  - HG002/CHM rwspeed: 0 changed rows.
  - 13 private samples (7 ONT): byte-identical VCF and JSON.
- check.sh full green.

## R173 (2026-11-24): memory round 2 + far-flank homolog gate, merged to main

- mem2 (728a4c5, 4cd40e6, 5cfae1a = b0ee9db rebased):
  - CRAM siblings share one .crai, and the light sink-sweep decode reads only each slice's reference span;
  - sparse contigs are split into one fetch run per reader (GC tally peak 1.39 -> 0.7 GB);
  - read bags grow by 1/4 instead of doubling.
  - CHM CRAM peak RSS 2.29-2.41 -> 2.20 GB at -t 8, wall within 3 %. HG002 is flat.
  - Identity: sim it4P122 is 0 changes over all standing cells; CHM CRAM output is identical at -t 2/8/16; HG002/CHM have 0 changed rows.
  - What's left is about 740 MB of whole-contig reference at contig boundaries (noodles copies each contig while caching it). Getting below that means writing our own decoder for kept reads; not attempted.
- far-flank (fc3e74b, 9b72f9b = 1f2fd0a rebased; user decision 2026-11-24, default on):
  - A partial read's far-end tail is flattened (equal weight for every allele) only when it fits a diverged homolog flank better than this locus's far flank by more than `partial_far_homolog_margin` = 10 nats.
  - In the read data, paralog reads beat the locus by 11-26 nats and genuine messy reads by at most 9.5.
  - Every other read scores bit for bit as before.
  - An earlier ungated prior capped clean reads at about 21-27 nats, which inflated GQ; no setting of it worked on both samples, so it was dropped.
- Sim ACCEPT it4P121:
  - every long-allele cell is identical (gaarep, gcfam/c2, lowdepthd/h with capstep, capedge20, the fame battery, misshet), MW z 0.00;
  - changes are confined to catdense/tgedge plus one exome3 row: 1 wrong -> right, and 5 wrong -> wrong at RW_neg_chr1_27489453, all LowGQ;
  - net on the sim: +1 wrong PASS and -1 right PASS in about 96k rows.
- Real data vs d79aa42:
  - HG002 raw 1652/138 -> 1654/134 (exact / wrong PASS); v3 wrong PASS 44 -> 40; chr7_69088306 fixed.
  - CHM wrong PASS 108 -> 106.
  - Speed neutral. check.sh full green (944).
- Follow-up: chr1_27489453, a genuine read beats the margin. Options: a larger margin, or require the homolog to sit on a different contig or region.

## N174 (2026-11-24): ONT panel sizing (ontbal) and bridging pairs (bridge) parked with diagnoses

- ontbal f7abed8 (not merged):
  - The per-sample flank net ins-del estimator works. It is gated, so balanced samples stay bit-identical (HG002/CHM 0 rows; panelcens2 WGS arm identical).
  - Scaling the unit count by (1+net) overshoots: panelcens2 panel arm goes from -1..-3 to +1..+2.
  - In bases, the sim's in-repeat reads are short by about the full flank rate. In units only about 60 % survives, because the decomposition absorbs scattered 1-bp deletions.
  - The decision in #16 (fdd3432) found real HG002 ONT repeats unbiased despite deletion-prone flanks. Real panel flanks (7 private samples, local aggregates) give net -0.13 to -0.47 %.
  - Open question for the referee: is the in-repeat bias real on real panel reads? If yes, redo the correction in base space; if no, it is a sim fix.
- bridge (not merged):
  - The phantom 0/14 left at chr1_27489453 after 10a5b89 is a catdense v1-v5 artefact. Reads exist only within +-500 bp, so the flank-pair insert estimate (+-1500 bp window) collapses past about 480 bp, and long bridging pairs then favour short alleles (+19.9 nats at 0 vs 14). catdense6 (+-2.5 kb) is clean.
  - bc6b1ae drops pairs anchored a tandem copy away. It is principled, but HG002 v3 wrong PASS goes 40 -> 41 (chr11_120328917 becomes PASS) with no sim gain. Parked.
  - A read-window-aware insert tail (prototype in ~/work/tmp/bridge/proto.diff) changes 94 % of catdense rows and creates phantom long alleles. A modelling decision; relevant to capture data with truncated windows.

- 2026-11-24 (N174 follow-up): referee measured real repeats unbiased (HG002 ONT 60-150 bp interiors -0.007 % [-0.13, +0.20] against flank -0.26 %; real panel STRs +0.11 %). The real deletion excess sits in homopolymers; the sim spread it uniformly. The fix is sim-side (repeat_del_rate). ontbal f7abed8 is dropped, not merged; the caller needs nothing.

## N175 (2026-11-24): ONT one-unit het class, fix 6b990bd rejected by real HG002 ONT

- Mechanism: the long-read phase het test fits two clusters with ONT's fixed spread (0.6 units or more). Reads one unit apart then split about half and half, so the close-minor stutter veto (cutoff 0.30) runs on soft weights. The OPMD 10/11 case (11x10 + 20x11, 35 % minor) scored 0.23 and was vetoed.
- 6b990bd: on ONT, the tight-cluster rescore uses a hard nearest-centre split, and the cutoff becomes `long_het_close_minor_share`.
  - lrp exact 371 -> 375, with 0 new false hets in the sim.
  - Every other long-read set and HG002/CHM short reads byte-identical.
- Rejected on real HG002 ONT (R10.4.1, 43x, rw2k): 7 loci hom -> het at PASS, of which 3 are correct and 4 are false hets by GIAB TR v1.0.1. Real dinucleotide one-unit stutter at hom loci reaches a 27-38 % minor share, the same as true hets. The sim shows about 5 % (max 18 %), so it understates real ONT stutter.
- Right design (not built): a per-sample, per-period +-1 stutter rate from a pre-pass over clearly hom loci, then a binomial test against it. Calibrate on real ONT and on a re-simulated lrp with realistic stutter.

## R176 (2026-11-24): chr1 tandem-copy read check + long-read short minority allele, merged to main

- User decision 2026-11-24: merge on the clean sim logs; the referee's formal verdicts for it4P123/it4P124 were still pending.
- 10a5b89 -> 5bdd3e9 (tandem copy):
  - Each read side names its copy by its own bases past the junction, not by anchor length, so 18-19 bp anchors on a nearby tandem copy no longer enclose at this locus (RW_neg_chr1_27489453, Y(AC)18 X(AC)21 XGT(AC)14 X).
  - it4P123: guard=0.
    - catdense: 5 wrong PASS -> LowGQ and 2 wrong -> right; 1 right -> wrong, LowGQ both times (catdense3).
    - Long-read cells: 0 changes.
  - HG002/CHM: one GQ/FILTER row each, scores identical.
- de3e605 -> aab86e8 (short minority):
  - `small_allele_is_distinct` now also accepts a minority of 2 reads or fewer at no more than half the major allele (the same ratio knob) as the short allele. Before, a real 2-read short allele was folded in, giving a false homozygous expansion.
  - lrp exact 371 -> 373: EP400 30/106 and ATXN7 11/30 recovered, both LowSupport.
  - it4P124: guard=0, 0 changes in catdense/tgedge and the long-read v3 cells.
  - HG002/CHM: 0 rows.
- check.sh full green on the stacked main.

- 2026-11-24: referee formal ACCEPT for it4P123 (10a5b89) and it4P124 (de3e605); no revert needed. BASE = it4P123 + it4P124 = main aab86e8. de3e605 real-data check: PureTarget 1380 rows, HG002 HiFi and ONT 63 rows each, 0 GT/FILTER changes.

- 2026-11-24: wrap-up. Open caller items filed as #66 (ONT one-unit het stutter model), #67 (insert window from read positions) and #68 (remaining HG002 error classes); #56/#63 updated. Sim items left to the referee to file in the sim repo.
