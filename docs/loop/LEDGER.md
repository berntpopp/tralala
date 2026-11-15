# Improvement-loop ledger (append-only)

Method: `docs/prompts/improvement-loop.md`. Scope and gates: `docs/specs/2026-11-15-v0.2.0-design.md` §1.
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
| iter-000 result | 2026-11-15 | baseline scored | – | G1 FAIL 0.614/0.642; G3 FAIL 0.074 vs 0.026 (pack 0.065 vs 0.022); G4 FAIL 118/132 | baseline frozen | harness 3551b45; docs/loop/iter-000/ |
- 2026-11-15: new hypotheses from iter-000: L5 (1-unit long-read hets collapse to hom: 11/14 gate-4 failures), L6 (long-read GQ calibration: GQ≥99 wrong 35% HiFi / 25% ONT).
- 2026-11-15: PR 4 3′-error fixture (`crates/tralala-core/tests/short_3prime_tests.rs`) rebuilt from scratch; the research-pass 8/34 set was not saved in either repo. On it v0.1.0 scores 22/26 exact (all misses homozygotes with a spurious longer allele, GQ 4–7); arm A alone fixes all four; the partial floor (B) alone fixes none.
- 2026-11-15: D1's quality-aware far-flank anchor deferred to a follow-up arm: `N` is a mismatch in both `hamming_mismatches` and the SIMD Myers kernels, so it needs kernel + parity-test work, and the soft floor already saturates the local fixture. Run it only if iter-001 shows residual 3′-error misses.
- 2026-11-15: arms committed as a cumulative ladder (A–G) so each rung is one caller run and the competitors are reused.
- 2026-11-15: PR 5 dense pileup (`c289cb1`, branch `pr5-dense-pileup`, worktree agent): byte-identical VCF/JSON/TSV on 24 local comparisons; `populate_flank_snv_calls` ~650 → ~75 ms on 500 synthetic reads. Pending /ponytail-review and cluster cost measurement.
