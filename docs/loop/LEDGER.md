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
- 2026-11-15: iter-000 submitted by the sim session (~750 CPU-h): build 31189586; tuning tralala short 31189992, lr2 31189993, lr3 31189994; held-out sim 31189587, calls 31190476/7, 31190478–81; twin60 31191154/5; HG002 spike-in EH 31191447, tralala 31191448. Seeds: tuning 20261113; held-out 20261115 + salt h7k2. Harness f887d58; frozen sim d18bc1f.
- 2026-11-15: gate 4 "clean (no-error) case" interpreted as: pack-mode arm, every allele fully spanned, error- and stutter-free reads, all 71 packs, hg38, short + HiFi (`gate4-clean`). Not the `normal` stratum. Flag to maintainer.
- 2026-11-15: MUC1 resolved by the sim against Saei 2023 Table S3: `ins25bp` start 31 is correct, the caller's `ins25bp_saei` (start 30) was an orientation off-by-one and is dropped; dupC allows all 12 C7-tract units incl. W (sim 9c86ad9).
- 2026-11-15: PR 5 arms L1 (symmetric model; reproduced ONT 60→61), L2 (one stray read gave 30/68 at GQ 99, four junk slices 30/50), L3a (5 skewed mosaic reads called 61, lower median 55), L3b (spread fields). After a fold under the floor, GQ stays the phasing GQ; check GQ calibration on the cluster.
- 2026-11-15: L6 first attempt (cap GQ at 20 when the close-het veto overrides the BIC) dropped before commit: the test case never reached the veto (BIC chose hom itself at GQ 54), so no evidence the cap matters. Revisit with iter-002 GQ calibration after L1/L5.
