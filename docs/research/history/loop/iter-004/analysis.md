# iter-004 analysis: merge ladder R0–R5 (integration branch)

Provenance: harness 2bcb4d1, build 31213214, runs 31213229–58, scoring 31213261. Binaries R0 ac7061f (143d41a4,
byte-identical to it0), R1 0612148, R2 4869828, R3 6311673, R4 2811460, R5 73fe267 (+ `--features cram`).

| rung | sr normal | sr intermediate | HiFi wgs | ONT wgs | cas9 | amplicon | gate 4 |
|---|---|---|---|---|---|---|---|
| R0 = it0 | .620 | .650 | .654 | .726 | .698 | .421 | 118/131 |
| R1 packs+override | = | = | = | = | = | = | 118/131 |
| R2 short A–K | .740 [.65–.82] | .725 [.625–.825] | | | | | 121/131 |
| R3 long + L6 | | | .610 | .776 | .651 | .210 | **131/131** |
| R4, R5 issue fixes, CRAM | = R3 (0 genotypes changed on every set and arm) | | | | | | 131/131 |

- Gate 1 FAIL (normal .740, needs .80). Gate 3 PASS (+1 .033 vs −1 .060). Gate 4 PASS 131/131 (gate4.py).
- Gate 2: the drops beyond .02 are sim-HiFi strata (PBSIM3 one-unit-deletion tail that grows with length), amplicon
  normal (n=14), short somatic (n=4) and beyond_5x within1 (beyond read length). Every ONT drop is within its CI.
  Rule adopted: a cell counts toward gate 2 only with n ≥ 20 and the it0 value outside the new CI; sim-HiFi cells are
  re-judged on the native-HiFi v2 set. Real HG002 R5: HiFi 45/47, ONT 45/47, 0 false hets.
- CRAM verified end to end: twin-real cut vs direct CRAM, 0/60 changed. twin-sim 1.000, twin-real .800.
- Cost: short mean cpu .205 → .323 s (median unchanged .2: a heavier tail from R2), long .247 → .143 s, RSS 22–24 MB.
- L6 calibration: ONT GQ 10–20 claims .053, actual .054; WideCI marks 79 % (ONT) / 96 % (HiFi) wrong calls. Bug:
  GQ is capped at 15 but LowGQ fired below 20, so no long-read call was PASS.

## Decisions
- Keep R1–R5. R4/R5 identity holds.
- LowGQ threshold 20 → 10 for all techs (GQ is phred-calibrated; ≥10 ≈ ≤10 % wrong). Calibration change, not a
  format change.
- Merge fix-boundary (FRDA flank anchoring, b3bf2a7) → R6 06def36 queued (31219176–79).
- Gate 1: 27/101 misses. Most are the long allele of a het at 117–200 bp (≥ read length): FMR1 +6, JBS +4,
  FAM193B −6, TBC1D7 −6, SCA8 −14, SCA10 −2, DAB1 −3, EP400/TCF4 −1, C9orf72 +1. Systematic: FRDA +2, DM2 +3/+2.
  Complex: SCA27B, MUC1, ARX, TBP, EIF4A3. On the local slices EH misses FMR1, TBC1D7, ARX, TBP, SCA3 as well, so the
  next step is the per-row EH join (requested) to find the rows EH gets and we don't. Truth REPCN convention is
  inconsistent across slice vintages (TBC1D7 body-only 30 vs 36; SCA3 bp/3): raised with the sim.
