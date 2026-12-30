# VCF formats (`4.2` and `4.5`)

`tralala call` writes `VCFv4.2` by default. Use `--vcf-format 4.5` for GA4GH `VCFv4.5` tandem-repeat records.

```bash
# Default VCFv4.2
tralala call -r sample.bam -f ref.fa -p packs/ -o out.vcf

# GA4GH VCFv4.5 (<CNV:TR> symbolic alleles)
tralala call -r sample.bam -f ref.fa -p packs/ --vcf-format 4.5 -o out.v45.vcf
tralala call -r sample.bam -f ref.fa -p packs/ --vcf-format ga4gh -o out.v45.vcf
```

Accepted values for `--vcf-format` (case-insensitive):

| Value | Output specification | Symbolic ALT |
| --- | --- | --- |
| `4.2`, `v4.2` *(default)* | `VCFv4.2` | `<STRn>` (or resolved sequence when available) |
| `4.5`, `v4.5`, `ga4gh` | GA4GH `VCFv4.5` (Section 5.7) | `<CNV:TR>` |

## How `VCFv4.5` records are encoded

Records follow Section 5.7 of the `VCFv4.5` specification. They keep the tralala annotations and the `<VNTRMUT>`
records. Per-sample annotations that `VCFv4.2` writes to `INFO`, such as `CLASS`, `STR_BAND`, `STR_ZYG`,
`STR_FLAGS`, and `VMUT_STATUS`, are in `FORMAT` instead. For their meaning, see
[output fields](../reference/output-fields.md).

### Header and coordinates

- `##fileformat=VCFv4.5`
- `##ALT=<ID=CNV:TR,Description="Tandem repeat determined based on DNA abundance">`
- `POS` is the 1-based padding base immediately preceding the repeat, `REF` is that single base, and `INFO/END`
  is the 1-based inclusive end of the reference repeat.

### Standard GA4GH `INFO` fields

Present on every record with a `<CNV:TR>` allele, except `RUB`, which is written only when it applies. When
`ALT=.` (homozygous reference, haploid reference, or no call), only `END` is present:

| Key | `Number` | `Type` | Meaning |
| --- | --- | --- | --- |
| `END` | `1` | `Integer` | 1-based inclusive end of the reference repeat |
| `SVLEN` | `A` | `Integer` | Length of the **reference** repeat allele in bp (`1` for a 0-bp novel insertion) |
| `CN` | `A` | `Float` | Allele-specific copy number (`allele_bp / ref_repeat_bp`) |
| `RN` | `A` | `Integer` | Number of repeat sequences describing each `<CNV:TR>` `ALT` allele (`>= 1`) |
| `RUS` | `.` | `String` | IUPAC repeat unit sequence per repeat sequence (STRs: all motifs `<= 20` bp) |
| `RUL` | `.` | `Integer` | Repeat unit length per repeat sequence (VNTRs: any motif `> 20` bp; mutually exclusive with `RUS`) |
| `RUC` | `.` | `Float` | Repeat unit count per repeat sequence (`len == sum(RN)`) |
| `RB` | `.` | `Integer` | Repeat bases per repeat sequence (`len == sum(RN)`) |
| `RUB` | `.` | `Integer` | Length of each repeat unit in bp (`len == sum(RUC)`). Written only when every `ALT` allele has a resolved sequence and the unit lengths differ. If a repeat sequence is not a whole number of units, its bases are spread evenly over its units, so these lengths are not measured per unit |
| `CIRUC` | `.` | `Float` | Interval around `RUC`, as two offsets: `ci_lo - ruc` (`<= 0`) and `ci_hi - ruc` (`>= 0`). `.` if unbounded (`LowerBound`) or the motif is not counted. `len == 2 * sum(RN)` |
| `CIRB` | `.` | `Integer` | Signed confidence-interval offsets around `RB` in bp (`len == 2 * sum(RN)`) |

### `GT` and `FORMAT`

- An allele is `0` if its length, class, and (when resolved) sequence match the reference. If all alleles are
  `0`, `ALT=.`.
- Each distinct non-reference allele gets one `<CNV:TR>` entry: `0/1` and `1/1` have one, `1/2` has two,
  `1/2/3` has three.
- Alleles with the same `REPCN` but a different `CLASS` or motif count stay separate, for example `AAAAG` and
  `AAGGG` at `CANVAS_RFC1` (`1/2`).
- The repeat record has these `FORMAT` keys, in this order:

  ```text
  GT:CN:AL:MC:REPCN:REPCI:GQ:FT:AP:SOM_SD:METH:FS:ALLR:ALIQR:SD:CLASS:STR_BAND:STR_ZYG:STR_FLAGS:BIALLELIC_RIDGE:SUMCN:SUMCI:BOTH_GE:CAPTURE_LB:MOSAIC_REPCN:MOSAIC_FRAC:HEMI_RATIO:HEMI_P:FS_VAR
  ```

- `FORMAT/CN` (`Number=1,Type=Float`) is the overall sample copy number `sum(allele_bp) / ref_repeat_bp`: for
  example `2.0` for diploid hom-ref, `1.0` for haploid ref, and `.` for no-calls or partially resolved `./1`
  genotypes.
- `FORMAT/FT` repeats the record's `FILTER` value, so the filter of each sample survives a merge.
- In `FORMAT` values, `:` is written as `_`, for example `novel_AAGGG` for the class `novel:AAGGG`.

To merge samples, see [run-level limits](known-limits.md#run-level-limits).
