# VCF formats (`4.2` and `4.5`)

`tralala call` writes `VCFv4.2` by default and supports opt-in GA4GH `VCFv4.5` tandem-repeat
output via `--vcf-format`.

```bash
# Default VCFv4.2 (byte-identical to earlier releases)
tralala call -r sample.bam -f ref.fa -p packs/ -o out.vcf

# Opt-in GA4GH VCFv4.5 (<CNV:TR> symbolic alleles)
tralala call -r sample.bam -f ref.fa -p packs/ --vcf-format 4.5 -o out.v45.vcf
tralala call -r sample.bam -f ref.fa -p packs/ --vcf-format ga4gh -o out.v45.vcf
```

Accepted values for `--vcf-format` (case-insensitive):

| Value | Output specification | Symbolic ALT |
| --- | --- | --- |
| `4.2`, `v4.2` *(default)* | `VCFv4.2` | `<STRn>` (or resolved sequence when available) |
| `4.5`, `v4.5`, `ga4gh` | GA4GH `VCFv4.5` (Section 5.7) | `<CNV:TR>` |

## How `VCFv4.5` records are encoded

`VCFv4.5` follows the official `hts-specs` `VCFv4.5` Section 5.7 tandem-repeat specification
while preserving all `tralala` clinical annotations (`TRID`, `MOTIFS`, `STRUC`, `CLASS`,
`STR_BAND`, `STR_ZYG`, `STR_FLAGS`, `MOSAIC_REPCN`, `MOSAIC_FRAC`, `FS_VAR`, and sibling
`<VNTRMUT>` records for coding VNTR frameshifts such as `ADTKD_MUC1` and `MODY8_CEL`).

### Header and coordinates

- `##fileformat=VCFv4.5`
- `##ALT=<ID=CNV:TR,Description="Tandem repeat determined based on DNA abundance">`
- `POS` is the 1-based padding base immediately preceding the repeat, `REF` is that single base,
  and `INFO/END` is the 1-based inclusive end of the reference repeat.
- Because `VCFv4.5` only uses `<CNV:TR>` (and `<VNTRMUT>`), header emission requires no
  pre-scan of calls and streams in `O(1)` memory.

### Standard GA4GH `INFO` fields

Emitted on every record with at least one `<CNV:TR>` `ALT` allele (omitted on hom-ref `0/0`,
haploid `0`, and no-call `./.` records where `ALT=.`):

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
| `CIRUC` | `.` | `Float` | Signed confidence-interval offsets around `RUC`: `[ci_lo - ruc, ci_hi - ruc]` (`<= 0`, `>= 0`, or `.` for unbounded `LowerBound` / uncounted sub-motifs; `len == 2 * sum(RN)`) |
| `CIRB` | `.` | `Integer` | Signed confidence-interval offsets around `RB` in bp (`len == 2 * sum(RN)`) |

### `GT` deduplication and `FORMAT/CN`

- Alleles matching the reference repeat length, sequence (when resolved), and default class map
  to genotype index `0`. Hom-ref (`0/0`, haploid `0`) emits `ALT=.`.
- Distinct non-reference alleles each get their own `<CNV:TR>` entry in `ALT` (`1/1` uses one
  `<CNV:TR>`, `0/1` uses one `<CNV:TR>`, `1/2` uses `<CNV:TR>,<CNV:TR>`, triploid `1/2/3` uses
  three `<CNV:TR>` entries). Alleles with equal `REPCN` but distinct resolved `CLASS` or motif
  counts (for example `CANVAS_RFC1` `AAAAG` vs `AAGGG`) remain distinct (`1/2`).
- `FORMAT` is `GT:CN:AL:MC:REPCN:REPCI:GQ:AP:SOM_SD:METH:FS:ALLR:ALIQR:SD`, where
  `FORMAT/CN` (`Number=1,Type=Float`) is the overall sample copy number
  `sum(allele_bp) / ref_repeat_bp` (for example `2.0` for diploid hom-ref, `1.0` for haploid
  ref, and `.` for no-calls or partially resolved `./1` genotypes).
