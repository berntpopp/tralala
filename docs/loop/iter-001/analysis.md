# iter-001 analysis: short-read ladder A–G (PR 4)

Provenance: runs harness 86372fe, sim d18bc1f, packs d18bc1f (lr3 b200724); scoring harness 3aa77b7, job 31204421;
jobs build 31194624, rungs 31194626–47; twin 31203929–32; baseline it0 = 268b11f. Rung binary sha256 prefixes in
LEDGER. Tables in `results/<rung>/`; miss lists in `results/misses_*`.

| rung | sr-reseq2 normal exact | short all exact | changed vs rung below | gate 2 |
|---|---|---|---|---|
| it0 | .620 | .432 | – | baseline |
| A (3' floor) | .630 | .441 | 60/1048 (6 fixed, 0 broke) | PASS |
| B (partial floor) | .640 | .443 | 5 (1 fixed) | PASS |
| C (stutter tail) | .640 | .443 | 1 | PASS |
| D–G | .640 | .443 | 0 | PASS |

Twin60 wrong genotypes (of 60): sim it0 14 → A 2 → G 1; real it0 27 → A 12 → G 12 (old CRAM cut, see LEDGER).
Gate 1 FAILs on every rung (best .640/.650). G's FILTER is informative on short reads: PASS 1.3 % wrong,
LowGQ 95 % wrong.

## Decisions
- Keep A–G. A is the twin fix (large false second alleles); B–C small, D–F are correctness fixes with no
  benchmark movement; G adds FILTER/INFO only.
- The remaining normal-stratum gap is not stutter. 25 of 37 misses overcall the longer normal allele near or past
  read length (FMR1 44→50, GLS 38→50, ABCD3 44→79). Diagnosed locally on mate-complete slices and fixed as
  new arms H–K (iter-003 plan).
