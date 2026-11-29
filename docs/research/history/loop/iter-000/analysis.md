# iter-000 analysis: frozen baseline (v0.1.0, 268b11f)

Provenance: caller 268b11f; harness 3551b45 (scoring; f887d58 at submission); frozen sim d18bc1f
(amplicons and twin60 on b200724 packs); seeds tuning 20261113, held-out 20261115 + salt h7k2,
gate4-clean 20261116. Jobs: see LEDGER. ~96 CPU-h. Aggregates in this folder (from the sim session).
From now on every iteration scores with `--baseline` = this folder's `short.tsv` / `long.tsv`.

## Gates
| gate | verdict | value |
|---|---|---|
| 1 short normal / intermediate exact ≥ 0.80 | FAIL | 0.614 [0.515–0.703] / 0.642 [0.531–0.741] (EH 0.871 / 0.840) |
| 2 no stratum −0.02 | n/a | baseline |
| 3 long +1 < 2× −1 (both arms) | FAIL | catalog arm 0.074 vs 0.026; pack arm 0.065 vs 0.022 |
| 4 pack REPCN == truth on clean cases | FAIL | 118/132 (10 short-read genotypes not coverable, listed) |

## What the baseline says
- **Gate 4: 11 of 14 failures are error-free HiFi hets one unit apart called homozygous** (DM1 13/14→14/14,
  FRAXE, PRDM12, GIPC1, FAM193B, SCA10, SCA6, EP400, CSTB, PRNP). New hypothesis L5: long-read phasing
  cannot split a 1-unit het without flank SNVs. Short-read failures: FAME1 21/21→21/26, FAME8 21/20→21/35,
  FRDA 8/27→8/24 (spurious/shifted second allele: arms A/E territory). XYLT1 HiFi no-call.
- **Long-read GQ is miscalibrated**: GQ ≥ 99 calls wrong 34.7% (HiFi, n=545) and 24.6% (ONT, n=439).
  Short-read GQ is honest. Not a gate, but a clinical-trust problem; new hypothesis L6 after L1/L2/L5.
- ONT expanded: signed error +10 (pack) / +22 (catalog arm) — the gate-3 driver; L1 targets it.
- Real data reproduce the short-read gap: Twin60 real 0.55 [0.42–0.67] vs EH 0.81, signed error +2.67;
  HG002 spike normal 0.62 vs EH 0.85.
- Standing: short 2nd behind EH; HiFi WGS top/tied; ONT 3rd (TREAT, LongTR ahead); Cas9 top/tied;
  amplicon top on normal.
- Sim realism flag (sim side): every long caller scores higher on ONT than HiFi, the reverse of real
  data → PBSIM3 HiFi model (#65). Frozen sets unchanged until tools/realism.py validates a fix.
