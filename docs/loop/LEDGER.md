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
