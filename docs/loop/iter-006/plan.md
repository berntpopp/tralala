# iter-006 plan: Wave 1 pre-registration (2026-11-15)

Baseline for every arm: the Wave 0 merge (output-neutral) on top of `485dad8`, called
**B1** below. Scoring is the sim's cluster scoring, with 1,000-resample bootstrap CIs on
tuning, plus gate-level held-out numbers only. Each arm is one commit on a cumulative ladder.

Protected for every arm:
- gate 4 131/131;
- twin59 .895;
- real HG002 long 46/47 (pad 15);
- short normal ≥ .830 tuning / .810 held-out.

An arm is kept only if its target moves outside the bootstrap CI and no protected stratum
drops beyond its CI.

## WS-1D-a: long-read very_long regression (lr2n native HiFi)
- **Hypothesis:** a short-read-oriented change between it3L7 (cf3e2ab) and it4R5 (73fe267) leaks into the long-read sizing path.
  - First drop: dddef60 (8 → 7/10 local; JBS/NAXE +1 unit).
  - Second, larger drop: bisect pending.
  - Symptom on HEAD: the long allele is overcalled +7 % to +76 % at GQ 1 with LowGQ;WideCI, while the short allele is right.
- **Target:** lr2n wgs very_long exact .48 → ≥ .85 (L7 .92), within1 → ≥ .95.
- **Protected:** lr2n normal/expanded (≥ .968), lr3n amplicon, real HG002 long, all short strata unchanged. The fix belongs to the long path only.
- **Kill:** if very_long gains less than .20, or any protected stratum drops; then report the bisected commit and revert that hunk instead.

## WS-1C-a: CAG shared-pool deconvolution with sinks (#25, #40)
- **Hypothesis:** with `--irr-sinks`, TCF4's 72 bp tract collects about 84 % of all CAG IRR pairs. Today partition_pool_by_weights splits them by anchored-IRR weights, and refine_shared_locus_weight gives every motif the same weight (#40), so SCA3 and GLS receive TCF4's pairs.
  - R19s: SCA3 0/5 and GLS 3/7 better/worse.
- **Change:** proportional per-motif weights (#40), plus a locus with zero anchored IRRs for a motif receives none of that motif's pool (the paper's rule, made probabilistic).
- **Target:** R19s CAG loci better/worse ratio ≥ 2:1, with SCA3 and GLS no longer worse; DM1/TCF4 gains kept.
- **Protected:** R19s GAA/CGG gains (SCA27B 19/1, DM1 7/1), twin59, gate 1.
- **Kill:** any loss of the 3 R19s new exacts, or CAG still net worse.

## WS-1B-a: unmapped bin scanned unconditionally (#50 interaction, sr-mm2 arm)
- **Hypothesis:** minimap2 leaves 12.8 % of in-repeat reads unmapped (SCA27B 80 %, FRDA 74 %). The harvest scans the unmapped bin only when it holds at most 250k reads or a soft-clip flag is set.
- **Target:** sr-mm2 beyond_2x/5x for SCA27B and FRDA; bwa sets unchanged (0 unmapped there).
- **Protected:** cost on sr/diverse ≤ EH (.088 s mean); bwa arm byte-identical.
- **Kill:** cost above EH, or any bwa-arm change.

## WS-1A-a: #32 premutation → at_risk (maintainer decision)
- **Change:** severity 2 counts in `n_risk`.
- **Target:** STR_ZYG for FMR1 30/95 → at_risk; DM1, DM2, FXS, FRAXE, JBS and FAM193B STR_ZYG as specified. No genotype change.
- **Kill:** any genotype change, or STR_ZYG change outside premutation-band packs.

## WS-1A-b: GLS dominant risk (maintainer decision; pack in sim PR #101)
- **Target:** GLS het ≥ 100 units → STR_ZYG at_risk; biallelic ≥ 680 → affected; normal unchanged. Scored on the new GLS cells (het 100/150/200/300) and the GLS 150 + TCF4 90 co-expansion cell.
- **Blocked on:** the maintainer confirming #101 in the sim session.

## WS-0B (output-neutral validation): #36, #49, #31 schema, #33 overlap match
- #33 changes which catalogue lines a pack overrides. It is output-changing only for catalogues with C9ORF72 or coordinate IDs; benchmark catalogues use pack IDs, so the expectation is no benchmark change. Verify on the slices and the sim's gate-4 set.
