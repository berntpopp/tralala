# The review page (`tralala report`)

`tralala report` turns the JSON of one `call` run into one self-contained HTML page for review. The page needs
no network and no other files, so it can be archived or sent as is.

## Make the page

```bash
tralala call -r sample.bam -f ref.fa -p packs/ -o out.vcf --json out.json --read-evidence
tralala report --json out.json -p packs/ -o review.html
```

- `--json` is the `call --json` output.
- `-p` is the pack directory or pack file of the `call` run. Without it, `report` uses the
  [default packs](catalogues-and-packs.md#using-packs). Disease names and size ranges come from these packs. If
  a pack is missing or differs from the one used by `call`, the page and stderr say so.
- `-o` is the HTML file to write (`-` for stdout).
- `--read-evidence` on `call` adds per-read evidence to the JSON. Without it the page has no read plots.
- `--title` sets the page title (default: the sample name). `--date` sets the date shown in the header (default:
  none). `--max-reads-per-allele N` sets how many pileup rows each allele shows (default 16); the rest sit behind
  a "Show all" button.

`report` also reads older JSON that has no `schema` field. That JSON has no `FILTER` values, so the page says
"Filters not recorded". **Check the VCF:** a locus shown as normal may be filtered there.

## Before you share the page

The page and the JSON contain the sample name, the `SM` tag, the command line, and all input paths. Any of
these can identify a person. Before sharing:

1. Run `call` with an alias, such as `-s CASE_17`. Otherwise the sample name is the `SM` tag or the file name
   of the reads.
2. Run `report` with `--redact`. It removes `SM` tags, the command line, and the names of the read, catalog,
   and model-parameter files.
3. Do not put a person's name in pack or reference file names. `--redact` keeps these unless they contain a
   name of the reads (case is ignored).
4. Check `--title`. It is shown as given.
5. Do not send the JSON. `--redact` does not change it.

With `--redact`, the sample name shows as `(redacted)` unless `call -s` set a real alias. It is always
redacted for JSON from older versions. Repeat sizes are genetic data and stay on the page.

## What the page shows

| Section | Contents |
| --- | --- |
| Analysis | What was analyzed: sample, scope, how many loci were assessed, reference and its SHA-256, caller version, run time, technology, and assay |
| Findings | Loci outside the normal range, detected `<VNTRMUT>` mutations, and `inconclusive` VNTRs without bands whose length can be assessed. If there are none: how many loci are normal and how many could not be assessed |
| Notes | Normal loci with a flag or a failed filter (`Normal (filtered)`), short-read VNTRs whose length cannot be assessed (whether `<VNTRMUT>` is `not_detected` or `inconclusive`), and other loci that cannot be assessed. Catalog loci without a pack are counted, not listed |
| Calls | For each assessed locus that is not plainly normal: genotype, repeat counts and intervals, band, status, flags, a context chart, and read pileups. Where available: repeat `structure`, mosaic and somatic values, `<VNTRMUT>` details, and CpG methylation (as measured, with no clinical threshold) |
| Normal loci | Loci classified normal, without flags and with `FILTER=PASS`, one closed line each |
| Loci analyzed | Every locus of the run, with its pack's disease and ranges |
| Reading the plots | How to read the charts and pileups |
| Flags in this report | A plain-language glossary of each flag and failing filter that occurs |
| Methods and limits | How the calls were made and what they cannot show |
| Provenance | The `call` run's record (versions, inputs, packs) and the page's own |

The page is for lab analysts. Review the read evidence first; the band and status only summarize it.

To show the SHA-256 of the read files, run `call` with `--hash-inputs`. This takes longer because it reads
every file in full.
