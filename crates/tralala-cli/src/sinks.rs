//! Default reference sink tracts for `call`: bundled per build, picked by the FASTA's chr1 length.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::io::{self, Write};
use std::path::Path;

use tralala_core::catalog::LocusSpec;
use tralala_core::genotype::{AssayMode, ShortModelParams};
use tralala_io::fasta::IndexedFasta;
use tralala_io::harvest::{
    SinkTract,
    ref_sinks::{
        all_canonical_motifs, degenerate_motif, find_degenerate_tracts, find_period_tracts,
        find_pure_tracts, keep_longest_per_motif, parse_sink_bed, write_sink_bed,
    },
    resolve_fasta_contig_name,
};

use crate::catalog::load_combined_catalog;
use crate::cli::SinksArgs;
use crate::output::{prepare_single, write_single};
use crate::run::open_reference;

/// `(build, chr1 length, sink BED from scripts/gen-sinks.sh)`; a header-only BED means no sinks.
const BUNDLED: [(&str, u64, &str); 3] = [
    (
        "hg38",
        248_956_422,
        include_str!("../resources/sinks/hg38.bed"),
    ),
    (
        "hg19",
        249_250_621,
        include_str!("../resources/sinks/hg19.bed"),
    ),
    (
        "t2t",
        248_387_328,
        include_str!("../resources/sinks/t2t.bed"),
    ),
];

/// The bundled build whose chr1 (or `1`) is `chr1_len` long.
pub(crate) fn detect_build(chr1_len: Option<u64>) -> Option<&'static str> {
    let len = chr1_len?;
    BUNDLED.iter().find(|b| b.1 == len).map(|b| b.0)
}

/// Sink tracts and their `##tralala_sinks=` label: an `off` reason (`--no-irr-sinks`, FASTQ input)
/// beats `--irr-sinks` (`file:<basename>`), which beats the detected build's bundled BED
/// (`bundled:<build>`, or `none:<build>` / `none:unknown-build` without one).
pub(crate) fn select_irr_sinks(
    off: Option<&str>,
    path: Option<&Path>,
    chr1_len: Option<u64>,
) -> Result<(Vec<SinkTract>, String), String> {
    if let Some(reason) = off {
        return Ok((Vec::new(), reason.to_owned()));
    }
    if let Some(p) = path {
        // The label goes into a one-line VCF header.
        if p.as_os_str().as_encoded_bytes().contains(&b'\n') {
            return Err("--irr-sinks path must not contain a newline".to_owned());
        }
        let text = fs::read_to_string(p)
            .map_err(|e| format!("cannot read --irr-sinks '{}': {e}", p.display()))?;
        let t = parse_sink_bed(&text)
            .map_err(|e| format!("invalid --irr-sinks '{}': {e}", p.display()))?;
        let name = p.file_name().unwrap_or(p.as_os_str()).to_string_lossy();
        return Ok((t, format!("file:{name}")));
    }
    let Some(build) = detect_build(chr1_len) else {
        return Ok((Vec::new(), "none:unknown-build".to_owned()));
    };
    let bed = BUNDLED.iter().find(|b| b.0 == build).map_or("", |b| b.2);
    let t = parse_sink_bed(bed).map_err(|e| format!("bundled {build} sinks: {e}"))?;
    let label = if t.is_empty() { "none" } else { "bundled" };
    Ok((t, format!("{label}:{build}")))
}

/// Drops the `long` tracts when the off-target reads they recruit could not be used: an
/// explicit `--assay wgs|capture`, or `long_off_target_reads` off (auto keeps them: the assay
/// is detected per locus after harvest).
pub(crate) fn drop_unused_long_tracts(
    sinks: &mut Vec<SinkTract>,
    assay: AssayMode,
    p: &ShortModelParams,
) {
    if !p.long_off_target_reads || matches!(assay, AssayMode::Wgs | AssayMode::Capture) {
        sinks.retain(|t| !t.long_read);
    }
}

/// Final label once harvest has run: selected sinks the harvest could not use are reported as
/// `off:long-read` (long-read tech skips them) or `off:stream` (stdin or unindexed `BAM` streams
/// every read anyway). Notes the sinks actually fetched on stderr.
pub(crate) fn harvested_label(
    label: String,
    n_tracts: usize,
    used: bool,
    long_read: bool,
) -> String {
    if n_tracts == 0 {
        return label;
    }
    if !used {
        return if long_read {
            "off:long-read"
        } else {
            "off:stream"
        }
        .to_owned();
    }
    let _ = writeln!(
        io::stderr().lock(),
        "tralala: note: fetched in-repeat pairs from {n_tracts} reference sink tracts ({label}); --no-irr-sinks disables"
    );
    label
}

/// `p` with its top `tract_efficiency` knot set from the sample's `GC`-rich fragments near the
/// sinks (`gc_dropout.sample_tract`, ws-36) and the `##tralala_tract_survival=` header value;
/// unchanged (`None`) when off, there are no sinks, the input is long reads or has no region
/// index, or the assay is set to capture/amplicon. The estimate applies at `WGS` loci only (user
/// decision 2026-11-22); with too little evidence the constant stays, and the header says so.
pub(crate) fn sample_tract_survival(
    args: &crate::cli::CallArgs,
    fasta: &IndexedFasta,
    sinks: &[SinkTract],
    p: &ShortModelParams,
) -> Result<(ShortModelParams, Option<String>), String> {
    let st = &p.gc_dropout.sample_tract;
    // An explicit capture/amplicon assay keeps the constant: no fetch.
    let wgs_possible = matches!(args.assay, AssayMode::Auto | AssayMode::Wgs);
    let Some(path) = args
        .bam
        .as_deref()
        .filter(|_| st.enabled && p.gc_dropout.tract_efficiency_enabled && wgs_possible)
        .filter(|_| !sinks.is_empty())
    else {
        return Ok((*p, None));
    };
    let reference = args.reference.as_path();
    let cfg = (st, p.sink_fetch_window_bp, p.io_merge_gap_bytes);
    let paths = crate::run::read_paths(args);
    let tally = tralala_io::harvest::frag_gc::sample_fragment_gc(
        (&paths, reference),
        args.tech,
        fasta,
        sinks,
        cfg,
    )
    .map_err(|e| format!("GC-rich fragment fetch failed on '{}': {e}", path.display()))?;
    let Some(t) = tally else {
        return Ok((*p, None));
    };
    let prior = p.gc_dropout.tract_efficiency.last().map_or(1.0, |k| k[1]);
    let fit = t.fit(st);
    let est = tralala_core::genotype::tract_survival::FragGcTally::survival(&fit, prior, st);
    let mut out = *p;
    out.gc_dropout.sample_survival = est;
    out.gc_dropout.sample_curve = est.map(|_| (fit.knee, fit.ramp));
    // The top knot `WGS` loci use; capture/amplicon loci keep the constant.
    let wgs = out.gc_dropout.for_assay(AssayMode::Wgs);
    let top = wgs.tract_efficiency.last().map_or(1.0, |k| k[1]);
    let source = if est.is_some() { "sample" } else { "default" };
    let label = format!(
        "<Top={top:.4},Source={source},Knee={:.2},Ramp={:.4},Observed={:.1},Expected={:.1},Information={:.1},Fragments={},Windows={}>",
        fit.knee,
        fit.ramp,
        fit.observed.max(0.0),
        fit.expected.max(0.0),
        fit.information.max(0.0),
        t.fragments.len(),
        t.windows
    );
    let _ = writeln!(
        io::stderr().lock(),
        "tralala: note: tract GC survival {label}"
    );
    Ok((out, Some(label)))
}

/// The build of the reference, from its chromosome 1 length under any usual contig name.
pub(crate) fn reference_build(fasta: &IndexedFasta) -> Option<&'static str> {
    detect_build(resolve_fasta_contig_name(fasta, "chr1").and_then(|c| fasta.contig_len(c)))
}

/// The catalogue's canonical motifs, sorted (what `tralala sinks` scans for).
pub(crate) fn catalogue_motifs(loci: &[LocusSpec]) -> BTreeSet<Vec<u8>> {
    loci.iter()
        .flat_map(|l| l.canonical_motifs.iter().cloned())
        .collect()
}

/// IUPAC classes of the catalogue loci whose units differ at one position (`(GCN)n`: `CNG`).
pub(crate) fn catalogue_degenerate_motifs(loci: &[LocusSpec]) -> BTreeSet<Vec<u8>> {
    loci.iter()
        .filter_map(|l| degenerate_motif(&l.motifs_ref_oriented))
        .collect()
}

/// `sinks`: writes [`sinks_bed`].
pub(crate) fn run_sinks<W: Write>(args: &SinksArgs, stdout_sink: &mut W) -> Result<(), String> {
    let inputs = [
        Some(&args.reference),
        args.packs.as_ref(),
        args.catalog.as_ref(),
    ];
    let out = prepare_single(
        ("--reference, --packs or --catalog", &inputs),
        args.out.as_deref(),
        "BED",
    )?;
    let bed = sinks_bed(args)?;
    write_single(out, stdout_sink, |w| {
        w.write_all(bed.as_bytes()).map_err(|e| e.to_string())
    })
}

/// Scans every reference contig for pure tracts of the catalogue's motifs (and with
/// `--all-motifs-up-to`, of every short motif), and for mixed-unit tracts of its degenerate
/// classes.
fn sinks_bed(args: &SinksArgs) -> Result<String, String> {
    let mut wanted = all_canonical_motifs(args.all_motifs_up_to.unwrap_or(0));
    let mut classes = BTreeSet::new();
    if args.packs.is_some() || args.catalog.is_some() {
        let (p, c) = (args.packs.as_deref(), args.catalog.as_deref());
        let loci = load_combined_catalog(p, c, args.catalog_format, &args.build)?.loci;
        wanted.extend(catalogue_motifs(&loci));
        classes = catalogue_degenerate_motifs(&loci);
    }
    let fasta = open_reference(&args.reference)?;
    let (mut tracts, mut long_tracts, mut mixed) = (Vec::new(), Vec::new(), Vec::new());
    for chrom in fasta.contig_names() {
        let len = fasta.contig_len(chrom).unwrap_or(0);
        let seq = fasta
            .fetch_slice(chrom, 0, len)
            .map_err(|e| format!("FASTA fetch {chrom}: {e}"))?;
        let to_tract = |long_read| {
            move |(start0, end, motif)| SinkTract {
                chrom: chrom.clone(),
                start0,
                end,
                motif,
                long_read,
            }
        };
        tracts.extend(
            find_pure_tracts(&seq, &wanted, args.min_bp)
                .into_iter()
                .map(to_tract(false)),
        );
        long_tracts.extend(
            find_period_tracts(&seq, &wanted, args.long_min_bp)
                .into_iter()
                .map(to_tract(true)),
        );
        mixed.extend(
            find_degenerate_tracts(&seq, &classes, &wanted, args.min_bp)
                .into_iter()
                .map(to_tract(false)),
        );
    }
    let motifs: Vec<_> = wanted
        .union(&classes)
        .map(|m| String::from_utf8_lossy(m))
        .collect();
    let mut bed = format!("#motifs\t{}\n", motifs.join(","));
    let none = BTreeMap::new();
    for (t, n, per) in [
        (tracts, args.max_per_motif, &args.motif_max),
        (long_tracts, args.long_max_per_motif, &none),
        (mixed, args.mixed_max_per_motif, &args.mixed_motif_max),
    ] {
        bed.push_str(&write_sink_bed(&keep_longest_per_motif(t, n, per)));
    }
    Ok(bed)
}

#[cfg(test)]
mod tests {
    use super::{
        AssayMode, BUNDLED, ShortModelParams, detect_build, drop_unused_long_tracts,
        select_irr_sinks,
    };
    use crate::cli::CatalogFormat;
    use std::path::Path;
    use tralala_io::harvest::ref_sinks::all_canonical_motifs;

    #[test]
    fn detects_build_from_chr1_length() {
        assert_eq!(detect_build(Some(248_956_422)), Some("hg38"));
        assert_eq!(detect_build(Some(249_250_621)), Some("hg19"));
        assert_eq!(detect_build(Some(248_387_328)), Some("t2t"));
        assert_eq!(detect_build(Some(20_076)), None);
        assert_eq!(detect_build(None), None);
    }

    /// Long-read tracts serve only the amplicon/Cas9 long-read model: an explicit WGS or
    /// capture assay, or the knob off, fetches none of them.
    #[test]
    fn long_tracts_kept_only_where_the_amplicon_model_may_use_them() -> Result<(), String> {
        let (all, _) = select_irr_sinks(None, None, Some(248_956_422))?;
        let n_long = all.iter().filter(|t| t.long_read).count();
        assert!(n_long > 0);
        let p = ShortModelParams::default();
        for (assay, keep) in [
            (AssayMode::Auto, true),
            (AssayMode::Amplicon, true),
            (AssayMode::Cas9, true),
            (AssayMode::Wgs, false),
            (AssayMode::Capture, false),
        ] {
            let mut t = all.clone();
            drop_unused_long_tracts(&mut t, assay, &p);
            assert_eq!(
                t.len(),
                all.len() - if keep { 0 } else { n_long },
                "{assay:?}"
            );
        }
        let mut t = all.clone();
        let off = ShortModelParams {
            long_off_target_reads: false,
            ..p
        };
        drop_unused_long_tracts(&mut t, AssayMode::Amplicon, &off);
        assert_eq!(t.len(), all.len() - n_long);
        Ok(())
    }

    /// `--no-irr-sinks` beats `--irr-sinks`, which beats the bundled default.
    #[test]
    fn flag_precedence_and_labels() -> Result<(), String> {
        let hg38 = Some(248_956_422);
        let (t, label) = select_irr_sinks(None, None, hg38)?;
        assert_eq!(label, "bundled:hg38");
        assert!(t.len() > 100);
        let (t, label) = select_irr_sinks(Some("off"), None, hg38)?;
        assert_eq!(t, Vec::new());
        assert_eq!(label, "off");
        let (t, label) = select_irr_sinks(None, None, Some(1))?;
        assert_eq!(t, Vec::new());
        assert_eq!(label, "none:unknown-build");
        let err = select_irr_sinks(None, Some(Path::new("/nonexistent/s.bed")), hg38);
        assert!(err.is_err_and(|e| e.contains("--irr-sinks")));
        let err = select_irr_sinks(None, Some(Path::new("a\nb.bed")), hg38);
        assert!(err.is_err_and(|e| e.contains("newline")));
        let dir = std::env::temp_dir().join(format!("tralala_sinks_{}", std::process::id()));
        std::fs::create_dir_all(&dir).map_err(|e| e.to_string())?;
        let bed = dir.join("s.bed");
        std::fs::write(&bed, "chr1\t10\t100\tGAA\n").map_err(|e| e.to_string())?;
        let (t, label) = select_irr_sinks(None, Some(&bed), hg38)?;
        assert_eq!((t.len(), label.as_str()), (1, "file:s.bed"));
        let _ = std::fs::remove_dir_all(&dir);
        Ok(())
    }

    /// A bundled BED lists the longest tracts of the packs' canonical motifs and mixed-unit
    /// tracts of their degenerate classes (`CNG` for `(GCN)n`; plus every motif
    /// up to K bp when its header has `--all-motifs-up-to K`), so it is stale exactly when that
    /// set changes, or when it predates the `long` (long-read) tracts: regenerate with
    /// `scripts/gen-sinks.sh <build> <fasta>`.
    #[test]
    fn bundled_sinks_match_the_packs_motif_set() -> Result<(), Box<dyn std::error::Error>> {
        let packs = Path::new(concat!(env!("CARGO_MANIFEST_DIR"), "/../../packs"));
        for (build, _, bed) in BUNDLED {
            let loci = crate::catalog::load_combined_catalog(
                Some(packs),
                None,
                CatalogFormat::Auto,
                build,
            )?
            .loci;
            let header = bed.lines().next().unwrap_or_default();
            let all_k = header
                .split_once(" --all-motifs-up-to ")
                .and_then(|(_, k)| k.split(' ').next()?.parse().ok());
            let mut motifs = all_canonical_motifs(all_k.unwrap_or(0));
            motifs.extend(super::catalogue_motifs(&loci));
            motifs.extend(super::catalogue_degenerate_motifs(&loci));
            let want = crate::provenance::sha256_hex(motifs_text(&motifs).as_bytes());
            assert!(
                header.contains(&format!("motifs_sha256={want} ")),
                "{build}.bed is stale (packs motifs_sha256={want}): run scripts/gen-sinks.sh {build} <fasta>"
            );
            assert!(
                header.contains(" --long-min-bp ") && bed.lines().any(|l| l.ends_with("\tlong")),
                "{build}.bed has no long-read tracts: run scripts/gen-sinks.sh {build} <fasta>"
            );
        }
        Ok(())
    }

    /// One canonical motif per line, sorted, each newline-terminated (as `gen-sinks.sh` hashes it).
    fn motifs_text(motifs: &std::collections::BTreeSet<Vec<u8>>) -> String {
        motifs.iter().fold(String::new(), |mut s, m| {
            s.push_str(&String::from_utf8_lossy(m));
            s.push('\n');
            s
        })
    }
}
