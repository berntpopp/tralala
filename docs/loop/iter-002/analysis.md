# iter-002 analysis: long-read ladder P, L1–L5 (PR 5)

Provenance as iter-001 (jobs 31194648–69). Tables in `results/<rung>/`.

| rung | lr2 HiFi wgs | lr2 ONT wgs | lr2 cas9 | lr3 amplicon | gate 2 | gate 3 | gate 4 |
|---|---|---|---|---|---|---|---|
| it0 / P | .654 | .726 | .698 | .421 | – / PASS | FAIL | 118/131 |
| L1 | .498 | .784 | .492 | .079 | FAIL (−.643 amplicon normal) | PASS | 118/131 |
| L2–L4 | .498–.500 | .790 | .492 | .079 | FAIL | PASS | 118/131 |
| L5 | .516 | .792 | .508 | .079 | FAIL | PASS | 126/131 |

P is output-identical (0/1063 lr2 genotypes changed; VCF bytes identical) and cuts cas9 RSS ~39 → 27 MB.
L1 moved every long-read call down about one unit: ONT +1 bias fixed (+1 .091 → .016) but HiFi over-corrected
(−1 .034 → .135) and amplicon collapsed. L5 fixed 8 gate-4 HiFi 1-unit hets, 0 broke. Long-read GQ stays
miscalibrated (HiFi GQ≥99 wrong .347–.539) and no long-read FILTER ever fires.

## Decisions
- Keep P.
- Revert L1. It changed two things at once (symmetric kernel, no beta scaling). Split: arm L1a keeps beta and
  only drops the split normal; L5's error-free 13/14 test needs it. Branch `pr5-long-v2` = P, L2, L3a, L3b, L4, L1a, L5.
- L2–L4 and L5 are re-scored on the new base in iter-003: their iter-002 deltas were measured on top of L1.
- The sim session is re-checking simulated HiFi length bias (realism, 31204443) before any HiFi-specific change.
- Long-read GQ calibration and FILTER (L6) are next once the base is settled.
