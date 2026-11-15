# iter-001: short-read accuracy ladder (PR 4, design §4.5) — pre-registered 2026-11-15

Data: the iter-000 tuning set exactly (same BAMs, seeds, packs, competitor results reused).
Only the tralala binary differs. Each rung is cumulative on branch `pr4-short-accuracy`; a
rung's effect is its delta against the rung below (bootstrap CI over genotypes, 1,000 resamples).

| arm | commit | change | target stratum / metric | predicted | must not move | kill if |
|---|---|---|---|---|---|---|
| base | 268b11f | v0.1.0 | – | – | – | – |
| A | dddef60 | soft floor ε=0.05 on spanning pairs | short `normal`/`intermediate` exact; hom-call rate | up, mostly homozygotes that lost a spurious longer 2nd allele (local 3′ set: 22→26/26) | beyond-read-length within-tol; all long-read strata | normal+intermediate exact not up outside CI, or any expansion stratum −0.02 |
| B | 244874f | same floor on flanking partials | none expected on normal | ≈0 (local: no effect) | beyond-read-length / IRR expansions (partials give the lower bound) | any expansion stratum drops outside CI |
| C | 1663d83 | stutter decay ρ(1−ρ)^(k−1), ρ=0.85 | ±1-unit errors, esp. PCR/amplicon | small up; signed error toward 0 | PCR-free normal exact | ±1 error share rises |
| D | 8caece7 | periodic mate merge uses sequence overlap | alleles near 2× read length with overlapping mates | small up | everything else | any stratum drops outside CI |
| E | e34bb67 | paired-IRR gate drops spanning-pair clause | normal loci with paralogous/stray IRRs (false expansions) | up; fewer false expansions (local: 12 stray pairs flip 20/20) | expansions between read length and insert size | any expansion stratum −0.02 |
| F | 42eed9c | amplicon het rule uniform (no ln 2) | amplicon het/hom balance | small; fewer false hets | amplicon expansions | amplicon exact drops outside CI |
| G | 1ef184c | FILTER=LowSupport | genotypes identical to F; report LowSupport precision (share wrong) | ≥50% of flagged calls wrong; <5% of correct calls flagged | all genotype metrics (must be bit-identical to F apart from FILTER) | genotypes differ from F, or precision <50% |

Gate targets: gate 1 (short normal + intermediate exact ≥ 0.80); gate 2 (no stratum −0.02 vs v0.1.0).
Not in this iteration: the quality-aware far-flank anchor (D1 second half). Run as its own arm only if
rung A/B leaves residual 3′-error misses on the cluster (see ledger).
