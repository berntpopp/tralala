# iter-005 plan: per-segment genotyping of motif-switch catalogue loci

## Why
In the R9 EH join, most of the remaining rows EH gets and we miss are catalogue loci whose STRUC switches motif
without a literal: DM2 `(CAGG)n(CAGA)n(CA)n` (2 rows), SCA8 `(CTA)n(CTG)n` (1), FAME8 `(TTTTA)n(TA)n(TTA)n(TTTCA)n` (1).
EH genotypes each repeat segment; reads that cross a motif boundary pin the segment before it exactly, even when
the whole allele is longer than a read. Our 1-D total-length model only sees "allele ≥ overhang".

## Evidence (local mate-complete reseq2 slices, debug dump of per-read `segment_counts`)
- DM2 truth: hap1 CAGG 18 (with one CAGC), CAGA 8, CA 18; hap2 CAGG 24, CAGA 10, CA 20.
  - Right-anchored partials show `[_, 8, 18]` and `[_, 10, 20]`: CA and CAGA are complete because the next motif is seen.
  - One read shows `[17, 8, 18]`, i.e. all three segments, which also phases them.
  - Left partials show CAGG `26`, `17`, `18`.
- SCA8 truth: hap1 CTA 7 + CTG 32; hap2 CTA 14 + CTG 50 (150 bp).
  - Left partials `[14, k>0]` pin CTA 14.
  - Right partials `[5, 32]` pin CTG 32 and phase it with a short CTA.
  - CTG 50 is never complete in a 150 bp read, so that allele stays bounded (EH misses it too: 49).

## Design (catalogue loci only, `pack_gene == None`; packs keep their counted-segment model)
1. Keep per-read `segment_counts` and the anchored side for partials (`FlankingPartialFrag` gains `segments` and `side`). Enclosing reads already carry `best_decomp.segment_counts`.
2. Complete-segment observations:
   - enclosing → every segment;
   - left partial ending in segment k → segments 0..k−1;
   - right partial starting in segment j → segments j+1..;
   - require purity ≥ 0.85 and ≥ 1 unit of the following motif seen.
3. Per segment, the candidate alleles are counts supported by ≥ 2 reads (±0), with at most 2 per segment (diploid).
4. Haplotype pair: enumerate segment-value combinations (≤ 2^S each) and pick the pair explaining the most reads.
   - A read is consistent with a haplotype if its complete segments match and its open segment is ≤ the haplotype's.
   - Reads with ≥ 2 complete segments phase; with none, fall back to sorted pairing and cap GQ (as split.rs does).
5. Replace the 1-D call only when every segment of both haplotypes is pinned (else keep the 1-D call, which is still right for the never-complete-segment case, e.g. SCA8's CTG 50). Total = Σ count × unit bp (+ fixed bp).
6. Risks:
   - FMR1 `(CGG)n(AGG)n` is interrupted, not contiguous; its "segments" are not blocks. Gate on segments being contiguous runs in ≥ 80 % of observations, or skip loci whose motifs share ≥ 2/3 bases with the neighbour.
   - Gate 4 is pack mode, so it is unaffected.
7. Tests:
   - synthetic DM2-like 3-segment het, all segments < 130 bp → exact;
   - SCA8-like with a never-complete segment → unchanged;
   - FMR1-like interrupted → unchanged.

## Other open items
- C9orf72 ×3: near-tie at 144 vs 150 bp (posterior .36/.40). No principled evidence found; leave.
- FAME8 reseq2 (96/102 bp, same unit count) needs a bp-resolution grid for mixed-unit catalogue loci (d1780e0 tried and reverted).
- PR 7 naming + release proposal after the gates pass on tuning, held-out and real data.
