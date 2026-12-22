use super::*;
use crate::catalog::{parse_bed_catalog, parse_trgt_catalog};

/// The advice for a catalogue `line` over a tract of `tract` at `chr1:100`.
fn note(line: &LocusSpec, tract: &[u8]) -> Result<Option<String>, crate::error::CoreError> {
    let window = [&b"T".repeat(100)[..], tract, &b"G".repeat(100)].concat();
    let ctx = LocusRefContext::from_window(line, 0, &window)?;
    Ok(opposite_strand_note(line, &ctx))
}

#[test]
fn only_a_motif_the_reference_reads_backwards_is_noted() -> Result<(), crate::error::CoreError> {
    let bed = |motif: &str, strand: &str| {
        let line = format!("chr1\t100\t160\tL\t{motif}\t{strand}\n");
        parse_bed_catalog(&line).map(|mut l| l.remove(0))
    };
    let (cag, ctg) = (b"CAG".repeat(20), b"CTG".repeat(20));
    // A `-` line that already gives the + strand motif is right as it is.
    for (motif, strand, tract, noted) in [
        ("CAG", "+", &cag, false),
        ("CAG", "-", &cag, false),
        ("GCA", "-", &cag, false),
        ("CTG", "-", &cag, true),
        ("CTG", ".", &cag, true),
        ("CAG", "-", &ctg, true),
        // Both strands of an AT or a GCN repeat read alike.
        ("AT", "-", &b"AT".repeat(30), false),
        ("GCN", "-", &cag, false),
        // No repeat of either strand: a wrong place, not a wrong strand.
        ("CTG", "-", &b"GATTACATTC".repeat(6), false),
    ] {
        let text = note(&bed(motif, strand)?, tract)?;
        assert_eq!(text.is_some(), noted, "{motif} {strand}: {text:?}");
    }
    // An interrupted tract still counts; the advice gives the motif to write.
    let mut tract = cag;
    tract[30] = b'T';
    let text = note(&bed("CTG", "-")?, &tract)?.unwrap_or_default();
    assert!(
        text.contains("locus 'L' (chr1:100-160)") && text.contains("write CAG"),
        "{text}"
    );
    let compound =
        parse_trgt_catalog("chr1\t100\t160\tID=T;MOTIFS=CAG,CCG;STRUC=(CAG)n(CCG)n\n")?.remove(0);
    let tract = [b"CAG".repeat(10), b"CCG".repeat(10)].concat();
    assert_eq!(note(&compound, &tract)?, None);
    Ok(())
}

/// Long units differ from copy to copy, and are too long to compare base by base in every
/// rotation: their pieces tell the strand.
#[test]
fn a_long_unit_with_changed_copies_is_noted() -> Result<(), crate::error::CoreError> {
    let mut rng = crate::rng::RngStream::new(3, "STRAND");
    let unit: Vec<u8> = (0..2_000)
        .map(|_| b"ACGT"[usize::try_from(rng.next_u64() % 4).unwrap_or(0)])
        .collect();
    let mut tract = unit.repeat(3);
    for at in (500..tract.len()).step_by(1_000) {
        tract[at] = crate::seq::complement_base(tract[at]);
    }
    for (motif, noted) in [(unit.clone(), false), (revcomp_bytes(&unit), true)] {
        let motif = String::from_utf8_lossy(&motif).into_owned();
        let line = format!("chr1\t100\t6100\tL\t{motif}\n");
        let locus = parse_bed_catalog(&line)?.remove(0);
        assert_eq!(note(&locus, &tract)?.is_some(), noted);
    }
    Ok(())
}
