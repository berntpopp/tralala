//! The `--help` texts.

pub(crate) const TOP_HELP: &str = "\
USAGE:
    tralala <SUBCOMMAND> [OPTIONS]

SUBCOMMANDS:
    call               Genotype tandem repeats from BAM or FASTQ into VCF (v4.2 / v4.5) / JSON / TSV
    profile            Profile library insert distribution and catalog-free IRR counts (alias: calibrate)
    validate-catalog   Validate locus packs or TRGT / ExpansionHunter / BED catalogs (alias: catalog)
    sinks              List reference tracts of catalogue motifs where in-repeat pairs misalign (for call --irr-sinks)
    report             Render an offline HTML review page from call --json output and the locus packs
    trio               Analyze Mendelian consistency, CIs, and <VNTRMUT> transmission across a trio
    version            Print version information

OPTIONS:
    -h, --help         Print help information
    -V, --version      Print version information";

pub(crate) const CALL_HELP: &str = "\
USAGE:
    tralala call (-r <BAM> | --fastq <FQ> [--fastq2 <FQ2>]) -f <FASTA> (-p <PACKS> | -c <CATALOG>) [OPTIONS]

OPTIONS:
    -r, --reads <BAM>             Input BAM/CRAM (indexed, stream, or '-' for stdin); repeat to pool one sample's runs
        --fastq <FQ>              Input single-end / long-read or R1 FASTQ (.fq / .fq.gz)
        --fastq2 <FQ2>            Optional paired-end R2 FASTQ (.fq / .fq.gz)
    -f, --reference <FASTA>       Indexed reference FASTA (.fa + .fai)
    -p, --packs <PATH>            Locus pack JSON file or directory of packs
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
    -h, --help                    Print help";

pub(crate) const PROFILE_HELP: &str = "\
USAGE:
    tralala profile -r <BAM> [-o <TSV>]

OPTIONS:
    -r, --reads <BAM>   Input BAM file ('-' for stdin)
    -o, --out <TSV>     Output TSV file ('-' or omit for stdout)
    -h, --help          Print help";

pub(crate) const VALIDATE_HELP: &str = "\
USAGE:
    tralala validate-catalog (-p <PACKS> | -c <CATALOG>) [-f <FASTA>] [-b <BUILD>] [-o <TSV>]

OPTIONS:
    -p, --packs <PATH>          Locus pack JSON file or directory of packs
    -c, --catalog <FILE>        External repeat catalog (TRGT, ExpansionHunter JSON, or BED)
        --catalog-format <FMT>  auto | pack | trgt | eh | bed [default: auto]
    -b, --build <BUILD>         Genome build key for packs [default: hg38]
    -f, --reference <FASTA>     Indexed reference FASTA: also check the build and every locus against it
    -o, --out <TSV>             Output TSV file ('-' or omit for stdout)
    -h, --help                  Print help";

pub(crate) const SINKS_HELP: &str = "\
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
";
