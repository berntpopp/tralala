# CLI reference

This page shows the output of `tralala --help` and `tralala <subcommand> --help` (v0.10.0), with notes on what
the help leaves out.

## `tralala`

```text
tralala 0.10.0

USAGE:
    tralala <SUBCOMMAND> [OPTIONS]

SUBCOMMANDS:
    call               Genotype tandem repeats from BAM or FASTQ into VCFv4.2 / JSON / TSV
    profile            Profile library insert distribution and catalog-free IRR counts (alias: calibrate)
    validate-catalog   Validate locus packs or TRGT / ExpansionHunter / BED catalogs (alias: catalog)
    sinks              List reference tracts of catalogue motifs where in-repeat pairs misalign (for call --irr-sinks)
    report             Render an offline HTML review page from call --json output and the locus packs
    trio               Analyze Mendelian consistency, CIs, and <VNTRMUT> transmission across a trio
    version            Print version information

OPTIONS:
    -h, --help         Print help information
    -V, --version      Print version information
```

## `tralala call`

```text
tralala 0.10.0

USAGE:
    tralala call (-r <BAM> | --fastq <FQ> [--fastq2 <FQ2>]) -f <FASTA> (-p <PACKS> | -c <CATALOG>) [OPTIONS]

OPTIONS:
    -r, --reads <BAM>             Input BAM/CRAM (indexed, stream, or '-' for stdin); repeat to pool one sample's runs
        --fastq <FQ>              Input single-end / long-read or R1 FASTQ (.fq / .fq.gz)
        --fastq2 <FQ2>            Optional paired-end R2 FASTQ (.fq / .fq.gz)
    -f, --reference <FASTA>       Indexed reference FASTA (.fa + .fai)
    -p, --packs <PATH>            Locus pack JSON file or directory of packs [env: TRALALA_PACKS]
    -c, --catalog <FILE>          External repeat catalog (TRGT, ExpansionHunter JSON, or BED)
        --catalog-format <FMT>    auto | pack | trgt | eh | bed [default: auto]
    -b, --build <BUILD>           Genome build key for packs [default: hg38]
        --sex <KARYOTYPE>         auto | XX | XY | X0 | XXY | XYY | XXX | female | male [default: auto]
        --tech <MODE>             auto | sr | hifi | ont | clr [default: auto]
        --assay <MODE>            auto | wgs | amplicon | capture | cas9 [default: auto]
        --pcr <MODE>              auto | pcr_free | pcr [default: auto]
    -s, --sample <NAME>           Sample name in every output [default: the reads' SM, else the file's name]
    -o, --vcf <FILE>              Output VCF file ('-' or omit for stdout)
        --vcf-format <FMT>        4.2 | 4.5 | ga4gh [default: 4.2]
        --json <FILE>             Write structured JSON diagnostic report ('-' for stdout)
        --tsv <FILE>              Write per-locus summary TSV table ('-' for stdout)
    -t, --threads <N>             Worker threads [default: 1; at most 64 or the number of cores]
        --max-long-reads <N>      Per-locus long-read cap, strided by read name; 0 = no cap [default: 500 WGS, 10000 amplicon/Cas9]
        --model-params <JSON>     Short-read model parameter overrides (JSON object; omitted keys keep defaults)
        --irr-sinks <BED>         Reference sink tracts from `tralala sinks`: fetch in-repeat pairs aligned there
                                  [default: bundled sinks of the build detected from chr1's length (hg38, hg19, T2T);
                                  used for indexed BAM/CRAM only; `long` (5th column) tracts by long reads only]
        --no-irr-sinks            Fetch no reference sink tracts, bundled default included
        --read-evidence           Add per-read evidence (kind, allele, units, flanks, motif segments) to --json
        --hash-inputs             Add the full-file SHA-256 of the reads to the --json provenance (reads them all)
    -h, --help                    Print help
```

Notes:

- At most one of the VCF, `--json`, and `--tsv` outputs can go to stdout (`-`). With `--json -` or `--tsv -`,
  give the VCF a file with `-o`.
- Output paths are checked before the run starts. It is an error if a path cannot be written, is also an input
  (even through a link), or is used for two outputs.
- Files are written beside their target and renamed once all are complete, so a failed run leaves earlier files
  unchanged. An overwritten file keeps its owner and permissions.
- Some targets are written directly, so a run that fails while writing can leave them incomplete: devices and
  pipes (`/dev/stdout`, `/dev/null`, a FIFO), files with several hard links (every name shows the new content),
  and files whose owner or directory does not allow a replacement.
- An output path that ends in `/` is an error, even if that directory does not exist.
- Only `-r` can be repeated. Giving any other option twice is an error.
- With packs, the reference and alignments must match the `-b` build
  ([catalogs and packs](../user-guide/catalogues-and-packs.md#the-genome-build)).
- `--sample` cannot be empty or contain tabs, line breaks, or control characters.
- `--catalog-format` needs `-c`; `--read-evidence` and `--hash-inputs` need `--json`.
- `-r` and `--fastq` cannot be combined. Stdin (`-r -`) cannot be pooled with other `-r` inputs.
- `-p` and `-c` can be combined; a pack replaces the catalog lines for its locus
  ([catalogs and packs](../user-guide/catalogues-and-packs.md#packs-and-a-catalog-together)).
- If you give no `-p` or other locus source (`-c`, or `--all-motifs-up-to` in `sinks`), `call`,
  `validate-catalog`, `sinks`, and `report` read the packs path from `TRALALA_PACKS`. If that is unset or empty,
  they use `../share/tralala/packs` relative to the directory of the `tralala` binary, if it exists.
- `--vcf-format 4.2` (default) writes VCFv4.2; `4.5` or `ga4gh` writes GA4GH VCFv4.5 (`<CNV:TR>`). See
  [VCF formats](../user-guide/vcf-formats.md).
- These options also accept aliases. Values are not case-sensitive.

  | Option | Aliases |
  | --- | --- |
  | `--sex` | `f`, `m`, `xo` |
  | `--tech` | `short`, `illumina` (`sr`); `ccs` (`hifi`); `nanopore` (`ont`) |
  | `--assay` | `amp` (`amplicon`); `wes` (`capture`); `puretarget` (`cas9`) |
  | `--pcr` | `pcr-free`, `pcrfree` (`pcr_free`) |
  | `--catalog-format` | `expansionhunter` (`eh`) |

- `--assay capture` is never chosen by `auto`; set it for exomes and capture panels
  ([short reads](../user-guide/short-reads.md#read-technology-assay-and-pcr)).
- `--threads` must be at least 1. A value above both 64 and the number of cores is lowered, with a warning.
  The thread count does not change the output.
- `--model-params` takes a JSON file; see [model parameters](model-parameters.md).

## `tralala report`

```text
tralala 0.10.0

USAGE:
    tralala report --json <CALL_JSON> --packs <PATH> -o <HTML> [OPTIONS]

Renders one self-contained offline HTML review page from `tralala call --json` output.
Read plots need `call --read-evidence`.

OPTIONS:
        --json <FILE>                 `tralala call --json` output
    -p, --packs <PATH>                Locus packs of the call run: a directory or one pack file [env: TRALALA_PACKS]
    -o, --out <FILE>                  Output HTML file
        --title <TEXT>                Page title [default: the sample name]
        --date <TEXT>                 Date shown in the header [default: none]
        --max-reads-per-allele <N>    Pileup rows per allele [default: 16]
        --redact                      Leave out the reads' names (file and SM tag), the command line and all directories;
                                      the sample name stays only if `call -s` set it; packs and the reference
                                      index keep their file names, unless these repeat a name of the reads
    -h, --help                        Print help
```

`-o -` writes the page to stdout. See [the review page](../user-guide/review-page.md).

## `tralala trio`

```text
tralala 0.10.0

USAGE:
    tralala trio --proband <JSON> --mother <JSON> --father <JSON> [-p <PACKS>] [--tsv <TSV>]

Analyzes Mendelian consistency, lower-bound CIs, sex-chromosome inheritance,
parental mosaicism, motif-class transitions, and <VNTRMUT> transmission across
a proband/mother/father trio from `tralala call --json` outputs.

OPTIONS:
        --proband <JSON>     Proband `tralala call --json` file
        --mother <JSON>      Mother `tralala call --json` file
        --father <JSON>      Father `tralala call --json` file
    -p, --packs <PATH>       Optional locus pack directory or JSON file for gene metadata
        --tsv <FILE>         Output TSV path ('-' or omit for stdout)
    -o, --out <FILE>         Alias for --tsv
    -h, --help               Print help
```

Writes a 16-column TSV table (stdout when `--tsv` / `-o` is omitted or `-`) with one row per locus:
`locus_id`, `chrom`, `pos`, `chrom_class`, `gene`, `proband_gt`, `proband_ci`, `mother_gt`, `mother_ci`,
`father_gt`, `father_ci`, `verdict`, `parent_of_origin`, `delta_units`, `vntrmut_transmission`, `flags`.

- `verdict` reports the Mendelian consistency status: `CONCORDANT`, `SIZE_SHIFT_EXCEEDS_CI`,
  `UNRESOLVABLE_BOUND`, `UNRESOLVABLE_SEX`, `POSSIBLE_NULL_OR_DROPOUT`, `PARENTAL_MOSAIC_TRANSMISSION`,
  `CLASS_TRANSITION`, `LOW_QUALITY`, `MISSING_CALL`, or `NOT_APPLICABLE`.
- `vntrmut_transmission` reports `<VNTRMUT>` inheritance: `not_evaluated`, `CONCORDANT_ABSENT`,
  `MATERNAL_TRANSMISSION`, `PATERNAL_TRANSMISSION`, `BIPARENTAL_TRANSMISSION`, `NOT_TRANSMITTED`,
  `PROBAND_ONLY_VMUT`, `UNRESOLVABLE_PARENTAL_VMUT`, or `INCONCLUSIVE`.

## `tralala sinks`

```text
tralala 0.10.0

USAGE:
    tralala sinks -f <FASTA> (-p <PACKS> | -c <CATALOG> | --all-motifs-up-to <K>) [--min-bp <N>]
                  [--max-per-motif <N>]... [--long-min-bp <N>] [--long-max-per-motif <N>]
                  [--mixed-max-per-motif <N>] [--catalog-format <FMT>] [-b <BUILD>] [-o <BED>]

Lists the --max-per-motif longest pure reference tracts of each catalogue motif (default 32, each at
least --min-bp, default 30). bwa parks in-repeat read pairs of an expanded allele on the longest tracts of
the motif with MAPQ 0, even when none is a read long (hg38 CAG: TCF4's 72 bp tract takes 84 %). Pass
the BED to `tralala call --irr-sinks` to fetch them. --max-per-motif <MOTIF>=<N> (repeatable) sets
the cap of one motif (any rotation or strand), e.g. AGC=160.

Also lists, with a 5th column `long`, the --long-max-per-motif longest degenerate tracts dominated by
each motif (default 8, each at least --long-min-bp, default 150): minimap2 parks a short-flank amplicon
of an expanded allele there (hg38 DM2 CCTG: chr17:81809119-81809788). Only long-read harvests use them.

Then lists the --mixed-max-per-motif longest mixed-unit tracts (default 32 per label, each at least
--min-bp; <MOTIF>=<N> as for --max-per-motif) of each degenerate class: a locus whose units differ at one position (FOXL2 AGC CGC GGC TGC:
NGC). Each unit in phase matches the class (mismatched bases >= 20 bp apart), no unit fills 80 % of
it, and the row is labelled with its most frequent canonical unit. bwa scatters in-repeat pairs of a
mixed-codon (GCN)n allele over such tracts (hg38 FOXL2: chr17:28043078-28043122).

--all-motifs-up-to <K> adds every canonical motif of 1 to K bp (K <= 8; rotations and reverse
complements are one motif) to the catalogue's, so motifs outside the packs get sink tracts too.

-b, --build <BUILD> is the genome build key the packs are read on (default hg38); --catalog-format is
auto | pack | trgt | eh | bed (default auto).
```

`-o` writes the BED (stdout when omitted). Pass it to `call --irr-sinks`. See
[short reads](../user-guide/short-reads.md#in-repeat-pairs-parked-elsewhere-sink-tracts).

## `tralala validate-catalog` (alias `catalog`)

```text
tralala 0.10.0

USAGE:
    tralala validate-catalog (-p <PACKS> | -c <CATALOG>) [-f <FASTA>] [-b <BUILD>] [-o <TSV>]

OPTIONS:
    -p, --packs <PATH>          Locus pack JSON file or directory of packs [env: TRALALA_PACKS]
    -c, --catalog <FILE>        External repeat catalog (TRGT, ExpansionHunter JSON, or BED)
        --catalog-format <FMT>  auto | pack | trgt | eh | bed [default: auto]
    -b, --build <BUILD>         Genome build key for packs [default: hg38]
    -f, --reference <FASTA>     Indexed reference FASTA: also check the build and every locus against it
    -o, --out <TSV>             Output TSV file ('-' or omit for stdout)
    -h, --help                  Print help
```

With `-f`, it also checks that the reference matches build `-b` and contains each locus. The TSV has one row
per locus: `locus_id`, `chrom`, `start0`, `end`, `branches`, `variants`, `motifs`, `struc`.

## `tralala profile` (alias `calibrate`)

```text
tralala 0.10.0

USAGE:
    tralala profile -r <BAM> [-o <TSV>]

OPTIONS:
    -r, --reads <BAM>   Input BAM file ('-' for stdin)
    -o, --out <TSV>     Output TSV file ('-' or omit for stdout)
    -h, --help          Print help
```

Writes `#`-prefixed sample lines (`#sample`, `#inferred_sex`, `#primary_reads`, `#paired_reads`,
`#duplicate_reads`, `#mean_read_len`, `#insert_mean`, `#insert_sd`), then a table of in-repeat read (IRR)
counts per canonical motif, counted without a catalog: `canonical_motif`, `single_irr_reads`,
`paired_irr_fragments`, `anchored_irr_fragments`.

## `tralala version`

Prints the version (`tralala 0.10.0`). `tralala -V` does the same.
