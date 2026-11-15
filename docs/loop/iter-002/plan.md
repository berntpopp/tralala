# iter-002: long-read accuracy ladder (PR 5, design §4.6) — pre-registered 2026-11-15

Data: the iter-000 long-read tuning sets (lr2 WGS+Cas9, lr3 amplicon) exactly; competitors reused.
Cumulative rungs on branch `pr5-dense-pileup`; each rung's effect is its delta against the rung below.

| arm | commit | change | target / metric | predicted | must not move | kill if |
|---|---|---|---|---|---|---|
| base | 268b11f | v0.1.0 | – | – | – | – |
| P | c289cb1 | dense flank-SNV pileup | cpu_s per long-read locus | −50% or more (local: 9× on the function) | every call (bit-identical VCF/TSV) | any call differs, or RSS per locus rises |
| L1 | 4efbc53 | symmetric unit model, no beta scaling | gate 3: share of +1 vs −1 errors; signed error | +1/−1 ratio from ~3.6 to < 2; signed error → 0; exact up on HiFi/ONT | short-read (untouched); very_long within-tol | ratio not < 2, or any stratum −0.02 |
| L2 | 897b0df | support floor max(2,1%)≤10 + spanning purity gate | false hets from 1–few stray reads (the +38 ONT outlier) | fewer false hets; ONT exact up | true low-fraction hets on deep amplicon (floor capped at 10) | amplicon het recall drops outside CI |
| L3a | 695eaef | somatic path from 4 reads (was 8) | mosaic / very_long signed error | bias toward lower median shrinks (~0.42σ) | germline normal | normal exact drops outside CI |
| L3b | 7def2b6 | FORMAT ALLR/ALIQR/SD | none (output only) | genotypes bit-identical to L3a | everything | any genotype differs |

Gate targets: gate 3 (+1 share < 2× −1 share), gate 2 (no stratum −0.02 vs v0.1.0).
Reference (sim dry run, 27803d0 binary): +1 0.076 vs −1 0.021.
Not yet: §4.6.4 candidate scoring (only if gate 2/3 fail after this), §4.6.5 assay-dependent read cap.
