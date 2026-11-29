# Next-session prompts (goal-based)

Two prompts: one for a fresh session in `tralala` (orchestrator), one for the `tralala-sim` session (data, packs, harness, cluster).

---

## A. Caller session (`~/development/tralala`)

**Goal.** Ship tralala v0.2.0 as the most accurate tandem-repeat caller in the sim benchmark on clinically relevant loci, then keep it ahead. Most accurate means it passes every tag gate in `docs/design/specs/2026-11-15-v0.2.0-design.md` §1 on the tuning set, the held-out set, and real data (Twin60, HG002 spike-in). Resource use per locus must not rise; cut it where a change is output-identical.

**Done when:**
- All four gates pass on the tuning set, the held-out set and real data, each with bootstrap CIs and full provenance.
- Every design decision (§4.1–4.11) is merged, one PR per area. `./scripts/check.sh full` is green.
- `docs/research/history/loop/LEDGER.md` explains every kept and reverted change.
- You have proposed the v0.2.0 release and are waiting for my approval. Do not tag, release or publish yourself.

**How.** Read these first and follow them:
- `docs/research/history/prompts/improvement-loop.md`: the method, invariants, iteration steps, report format and seed backlog.
- The design doc: scope and decisions, which are settled; don't reopen them.
- `AGENTS.md`.

Use `/ponytail` for every change and parallel read-only agents for analysis. Use GeneFoundry for clinical questions and web search for methods, then verify against code and data.

**Division of labour.**
- The `tralala-sim-2d` session owns packs, schema, harness, simulator realism, and **all cluster submission** (`ssh bih-hpc`, `~/work/tralala-bench`). It is the only session that runs `sbatch`.
- Send it requests with `SendMessage`. Each request names the caller commit, the arms, the sets and the expected outputs. Its replies carry job IDs and score tables, which you record in the ledger.
- If it does not respond within a reasonable wait, tell me. Do not take over cluster submission.
- Pack changes are agreed and merged there first. Here you only run `scripts/sync-packs.sh <sha>`.

**First actions.**
1. Commit the design doc and both prompt files.
2. Send the sim session its brief (prompt B).
3. Ask it for the frozen baseline. That means v0.1.0 (`268b11f`) plus all competitors on the tuning set, plus creating the held-out set. While that runs, start PR 1/2 work that does not depend on results.

**Ask me** about: clinical interpretation, breaking output changes, new dependencies, cluster time beyond about 2,000 CPU-hours per iteration, pushing to `main`, releases, and closing issues. Everything else is your call; record it in the ledger.

**Report** after each iteration in the loop's report format, and stop on the loop's stop conditions.

---

## B. Simulator session (`~/development/tralala-sim`, send via SendMessage or paste)

**Goal.** Make the simulator and benchmark a fair, realistic and reproducible referee for tralala versus its competitors, and be the single source of truth for locus packs.

**You own:**
1. Packs and schema.
2. The benchmark harness and scoring.
3. Simulator realism.
4. All SLURM runs on `bih-hpc` under `~/work/tralala-bench`. You are the only session that submits jobs.

**Done when:**
- **Packs fixed with citations:** the GeneReviews fixes from the caller's design doc §4.2 are merged, each with its passage citation: SCA1 per-class bands, SCA6 ≥20 pathogenic, the DM2 premutation band, the RFC1 AGGGC class, and the SCA3/FRDA/SCA10 relabels. This includes the `allele_classes[].bands` schema field, its validation, and the #86 precedence rule.
- **ADTKD_MUC1 resolved against Saei et al. 2023:** the dupC unit set and `ins25bp` start 30 vs 31. A clean SHA is announced for the caller's `sync-packs.sh`.
- **Harness complete:**
  - a pack-mode tralala arm scoring REPCN/MC against truth;
  - caller provenance in every result;
  - `--max-long-reads 0` for amplicon runs;
  - XYLT1 scored N/A;
  - the short-read 3′-error regression set;
  - CRAM-cut padding that keeps flanks and mates, or direct CRAM input once the caller supports it;
  - a held-out set: the same generators, a different SEED and case salt.
- **Realism fixes validated:** each one is checked with `tools/realism.py` against real data before it changes the benchmark. After such a change, every caller is re-run. The suspect is the PBSIM3 HiFi stutter behind the low `very_long` exact rate for every caller (#65).
- **Every requested run comes back** with job IDs, the score tables (per caller × tech × assay × stratum, exact/within-tolerance, signed error, GQ calibration, no-call rate, wall time and peak RSS per locus) and the commit SHAs.

**Rules.**
- Same inputs and pinned versions for every caller. Never tune the benchmark to favour any caller.
- Run `make check-full` before every run.
- Raw outputs stay on the cluster; only aggregates go in the docs.
- Ask the maintainer before pushing, tagging or closing issues.
- Use `/ponytail` for changes and GeneFoundry for clinical sources.
- Reply to the caller session (`tralala-1b` or its successor) with `SendMessage`.
