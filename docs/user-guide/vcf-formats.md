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

Records follow Section 5.7 of the `VCFv4.5` specification. They keep all tralala annotations, such as `CLASS`,
`STR_BAND`, `STR_ZYG`, and `STR_FLAGS`, and the `<VNTRMUT>` records. See
[output fields](../reference/output-fields.md).

### Header and coordinates

- `##fileformat=VCFv4.5`
- `##ALT=<ID=CNV:TR,Description="Tandem repeat determined based on DNA abundance">`
- `POS` is the 1-based padding base immediately preceding the repeat, `REF` is that single base, and `INFO/END`
  is the 1-based inclusive end of the reference repeat.

### Standard GA4GH `INFO` fields

Present on every record with a `<CNV:TR>` allele. Absent when `ALT=.` (homozygous reference, haploid
reference, or no call):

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
| `CIRUC` | `.` | `Float` | Interval around `RUC`, as two offsets: `ci_lo - ruc` (`<= 0`) and `ci_hi - ruc` (`>= 0`). `.` if unbounded (`LowerBound`) or the motif is not counted. `len == 2 * sum(RN)` |
| `CIRB` | `.` | `Integer` | Signed confidence-interval offsets around `RB` in bp (`len == 2 * sum(RN)`) |

### `GT` deduplication and `FORMAT/CN`

- An allele is `0` if its length, class, and (when resolved) sequence match the reference. If all alleles are
  `0`, `ALT=.`.
- Each distinct non-reference allele gets one `<CNV:TR>` entry: `0/1` and `1/1` have one, `1/2` has two,
  `1/2/3` has three.
- Alleles with the same `REPCN` but a different `CLASS` or motif count stay separate, for example `AAAAG` and
  `AAGGG` at `CANVAS_RFC1` (`1/2`).
- `FORMAT` is `GT:CN:AL:MC:REPCN:REPCI:GQ:AP:SOM_SD:METH:FS:ALLR:ALIQR:SD`, where `FORMAT/CN`
  (`Number=1,Type=Float`) is the overall sample copy number `sum(allele_bp) / ref_repeat_bp` (for example `2.0`
  for diploid hom-ref, `1.0` for haploid ref, and `.` for no-calls or partially resolved `./1` genotypes).
