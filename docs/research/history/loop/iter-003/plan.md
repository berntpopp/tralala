# iter-003: short arms H–K and the rebased long ladder — pre-registered 2026-11-15

Same frozen sets as iter-001/002 (seeds, harness inputs); gate 2 vs it0 = 268b11f.

## Short ladder (branch `pr4-short-accuracy`, base G 1ef184c)
| arm | commit | change | predicted | must not move | kill if |
|---|---|---|---|---|---|
| H | cff89a8 | read-calibrated bp for mixed unit-length branches | gate4 FAME1/FAME8 exact; multi-motif loci normal up | uniform-motif loci (geometry untouched) | any uniform-motif genotype changes |
| I | f1effc3 | off-window mates anchored on either strand | gate4 FRDA 8/27; GAA/expanded loci with mismapped reads | loci without far mates | normal exact drops outside CI |
| J | 819bafd | anchored-IRR needs only its repeat bp in the allele | normal/intermediate exact up (25/37 G misses are long-normal overcalls) | beyond_2x+ sizing (IRR still informative) | beyond_2x within-10 % drops outside CI |
| K | 6f502cf | adaptive insert KDE | normal exact up, GQ up; twin-real up | cpu_s/RSS per locus | any stratum −0.02, or cpu_s up > 10 % |

Gate 1 target ≥ 0.80 normal/intermediate. Local slices: G 9/19 → K 16/19.

## Long ladder (branch `pr5-long-v2`)
P c289cb1 → L2 c7362d2 → L3a 2a7091d → L3b 17435c0 → L4 9fcb41f → L1a 70dd24a → L5 fa22690.
L2–L4 re-measured without L1. L1a (symmetric kernel, beta kept) predicted: HiFi/ONT +1 share down, no −1 shift,
amplicon not below P; kill if any stratum −0.02 vs it0. L5 predicted gate4 126/131 or better.

Sets: short tuning + gate4-clean for H–K; twin-sim + twin-real (new mate-keeping cut a775a04) for it0, G, K;
lr2 + lr3 + gate4-clean for every long rung. Estimate ~120 CPU-h.
