# The review page (`tralala report`)

`tralala report` turns the JSON of one `call` run into one self-contained HTML page for review. The page needs
no network and no other files, so it can be archived or sent as is.

## Make the page

```bash
tralala call -r sample.bam -f ref.fa -p packs/ -o out.vcf --json out.json --read-evidence
tralala report --json out.json -p packs/ -o review.html
```

- `--json` is the `call --json` output.
- `-p` is the pack directory or pack file of the `call` run. When `-p` is omitted, `report` falls back to
  `$TRALALA_PACKS`. The page takes disease names and size ranges from the packs; loci without a pack there
  are shown without that information. If a pack differs from the one the calls were made with (by its
  SHA-256), or is missing, the page and stderr say so.
- `-o` is the HTML file to write (`-` for stdout).
- `--read-evidence` on `call` adds per-read evidence to the JSON. Without it the page has no read plots.
- `--title` sets the page title (default: the sample name). `--date` sets the date shown in the header (default:
  none). `--max-reads-per-allele N` sets how many pileup rows each allele shows (default 16); the rest sit behind
  a "Show all" button.

`report` reads the JSON of its own `schema`, and older JSON without one. An older JSON does not carry the VCF
`FILTER` values; the page then says "Filters not recorded", and a locus it shows as normal may be filtered in
the VCF.

## Before you share the page

The page and the JSON name the sample, the reads' sample tag (`SM`), the command line and the full path of every
input file. Any of these can identify a person. To leave them out:

- call with an alias: `tralala call -s CASE_17 ...` sets the sample name in every output. Without `-s` the sample
  name is the `SM` tag itself or, for reads without one, their file name;
- make the page with `--redact`: it drops the `SM` tags, the command line, and the names of the reads, catalogue
  and model-parameter files. Packs and the reference index keep their file name, unless it contains a name of the
  reads (upper and lower case count as the same). So do not name these files after a person. The sample name stays
  only when `call -s` set it to something else than an `SM` tag or a file name of the reads; otherwise, and for
  JSON of older versions, the page shows `(redacted)`. `--title` is shown as given.

`--redact` does not change the JSON, so do not send the JSON along. The repeat sizes themselves are genetic data.

## What the page shows

| Section | Contents |
| --- | --- |
| Analysis | What was analysed: sample, scope, how many loci were assessed, reference and its SHA-256, caller version, run time, technology and assay |
| Findings, Notes | Findings: loci classified other than normal, `<VNTRMUT>` records with a `detected` mutation, and length-assessable unbanded VNTR loci with an `inconclusive` `<VNTRMUT>` evaluation (clean `PASS` `not_detected` length-assessable VNTRs collapse into Normal loci). Without any, how many loci are normal and how many could not be assessed. Notes: normal loci that carry a flag or fail a VCF `FILTER` (`Normal (filtered)`), `not_assessable` short-read VNTR loci with `inconclusive` or `not_detected` `<VNTRMUT>`, and other loci that cannot be assessed. Catalogue loci without a pack are counted, not listed |
| Calls | Each assessed locus that is not plainly normal: genotype, repeat counts with intervals, band and status, flags, post-pass repeat `structure` (when sequence-resolved for short motifs), mosaic and somatic indicators (`MOSAIC_REPCN` / `MOSAIC_FRAC`, `SOM_SD`), `<VNTRMUT>` mutation details and depth when applicable, CpG methylation (`METH`, displayed as measured, not interpreted — no clinical threshold is applied), a context chart, and the read pileups per allele |
| Normal loci | Loci classified normal, without flags and with `FILTER=PASS`, one closed line each |
| Loci analysed | Every locus of the run, with its pack's disease and ranges |
| Reading the plots | How to read the charts and pileups |
| Flags in this report | A plain-language glossary of each flag and failing filter that occurs |
| Methods and limits | How the calls were made and what they cannot show |
| Provenance | The `call` run's record (versions, inputs, packs) and the page's own |

The page is written for lab analysts. The read evidence is the primary thing to review; the band and status
summarise it.

`--hash-inputs` on `call` adds the full-file SHA-256 of the reads to the JSON provenance, which the page then
shows. It reads every input file in full, so it takes longer.
