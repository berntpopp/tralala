# iter-000: frozen baseline (no hypotheses)

- Caller: `268b11f` (v0.1.0, binary `tralala`). Competitors at the sim's pinned versions/flags.
- Sets: tuning (`diverse` ReSeq2 HG002-NovaSeq-PCRfree + `lr-diverse`), held-out (new SEED + case salt, sealed), Twin60 CHM1–CHM13, HG002 spike-in.
- Packs: sim packs pre-PR1, pack SHA recorded per row.
- Outputs: per caller × tech × assay × stratum exact / within-tol, signed error, GQ calibration, no-call rate, wall/RSS per locus, 1,000-resample bootstrap CIs; the four §1 gate values (gate 4 N/A until the pack-mode arm exists).
- Budget: ≤ ~2,000 CPU-h; the sim session estimates before submitting.
- Purpose: every later arm is compared against this, on the same data.
