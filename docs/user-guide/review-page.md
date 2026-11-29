# The review page (`tralala report`)

`tralala report` turns the JSON of one `call` run into one self-contained HTML page for review. The page needs
no network and no other files, so it can be archived or sent as is.

## Make the page

```bash
tralala call -r sample.bam -f ref.fa -p packs/ -o out.vcf --json out.json --read-evidence
tralala report --json out.json -p packs/ -o review.html
```

- `--json` is the `call --json` output.
- `-p` is the pack directory (`<locus_id>/pack.json`). The page takes disease names, bands and attribution
  from it. Loci without a pack there are shown without that information.
- `-o` is the HTML file to write.
- `--read-evidence` on `call` adds per-read evidence to the JSON. Without it the page has no read plots.
- `--title` sets the page title (default: the sample name). `--date` sets the date shown in the header (default:
  none). `--max-reads-per-allele N` sets how many pileup rows each allele shows (default 16); the rest sit behind
  a "Show all" button.

## What the page shows

| Section | Contents |
| --- | --- |
| Analysis | What was analysed: sample, scope, how many loci were assessed, reference and its SHA-256, caller version, run time, technology and assay |
| Calls | Each assessed locus that is not plainly normal: genotype, repeat counts with intervals, band and status, flags, a context chart, and the read pileups per allele |
| Normal loci | Plainly normal loci, one closed line each |
| Loci analysed | Every locus of the run, with its pack's disease and ranges |
| Reading the plots | How to read the charts and pileups |
| Flags in this report | A plain-language glossary of each flag that occurs |
| Methods and limits | How the calls were made and what they cannot show |
| Provenance | The `call` run's record (versions, inputs, packs and their attribution) and the page's own |

The page is written for lab analysts. The read evidence is the primary thing to review; the band and status
summarise it.

`--hash-inputs` on `call` adds the full-file SHA-256 of the reads to the JSON provenance, which the page then
shows. It reads every input file in full, so it takes longer.
