//! The commands that only look at their input: `profile` and `validate-catalog`.

use std::io::Write;

use tralala_core::catalog::{LocusSpec, opposite_strand_note};
use tralala_core::genotype::TechMode;
use tralala_io::harvest::{profile_bam_file, resolve_locus_and_context, write_profile_tsv};

use crate::build_check::BuildCheck;
use crate::catalog::{load_combined_catalog, warn_opposite_strands};
use crate::cli::{ProfileArgs, ValidateCatalogArgs};
use crate::output::{prepare_single, write_single};
use crate::run::{open_reference, print_notes};

/// `profile`: the in-repeat read counts of one `BAM`.
pub(crate) fn run_profile<W: Write>(args: &ProfileArgs, stdout_sink: &mut W) -> Result<(), String> {
    let out = prepare_single(("--reads", &[Some(&args.bam)]), args.out.as_deref(), "TSV")?;
    let prof = profile_bam_file(&args.bam)
        .map_err(|e| format!("BAM profiling failed on '{}': {e}", args.bam.display()))?;
    print_notes(&prof.notes);
    write_single(out, stdout_sink, |mut w| {
        write_profile_tsv(&mut w, &prof).map_err(|e| e.to_string())
    })
}

/// `validate-catalog`: compiles the loci and, with `-f`, checks them against the reference.
pub(crate) fn run_validate_catalog<W: Write>(
    args: &ValidateCatalogArgs,
    stdout_sink: &mut W,
) -> Result<(), String> {
    let inputs = [
        args.reference.as_ref(),
        args.packs.as_ref(),
        args.catalog.as_ref(),
    ];
    let out = prepare_single(
        ("--reference, --packs or --catalog", &inputs),
        args.out.as_deref(),
        "TSV",
    )?;
    let catalog = load_combined_catalog(
        args.packs.as_deref(),
        args.catalog.as_deref(),
        args.catalog_format,
        &args.build,
    )?;
    if let Some(path) = &args.reference {
        let fasta = open_reference(path)?;
        let check = BuildCheck {
            build: &args.build,
            reference: path,
            fasta: &fasta,
            headers: &[],
        };
        check.run(&catalog)?;
        let mut strands = Vec::new();
        for loc in &catalog.loci {
            let (loc, ctx) = resolve_locus_and_context(loc, &fasta, TechMode::ShortRead)
                .map_err(|e| format!("reference validation failed for locus '{}': {e}", loc.id))?;
            strands.extend(opposite_strand_note(&loc, &ctx));
        }
        warn_opposite_strands(strands.into_iter());
    }
    write_single(out, stdout_sink, |w| {
        write_catalog_summary(w, &catalog.loci)
    })
}

fn write_catalog_summary(writer: &mut dyn Write, loci: &[LocusSpec]) -> Result<(), String> {
    writeln!(
        writer,
        "locus_id\tchrom\tstart0\tend\tbranches\tvariants\tmotifs\tstruc"
    )
    .map_err(|e| e.to_string())?;
    for loc in loci {
        let motifs = loc
            .motifs_ref_oriented
            .iter()
            .map(|m| String::from_utf8_lossy(m).into_owned())
            .collect::<Vec<_>>()
            .join(",");
        writeln!(
            writer,
            "{}\t{}\t{}\t{}\t{}\t{}\t{motifs}\t{}",
            loc.id,
            loc.chrom,
            loc.start0,
            loc.end,
            loc.branches.len(),
            loc.variants.len(),
            loc.struc_summary,
        )
        .map_err(|e| e.to_string())?;
    }
    Ok(())
}
