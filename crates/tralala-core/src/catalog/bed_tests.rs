use super::*;

fn parse(cols: &str) -> Result<(String, Vec<String>), CoreError> {
    let line = format!("chr4\t100\t160\t{}\n", cols.replace(' ', "\t"));
    let locus = parse_bed_catalog(&line)?.remove(0);
    let motifs = (locus.motifs_ref_oriented.iter())
        .map(|m| String::from_utf8_lossy(m).into_owned())
        .collect();
    Ok((locus.id, motifs))
}

/// The rule of `docs/user-guide/catalogues-and-packs.md`, one row per kind of column pair.
#[test]
fn name_and_motif_columns() -> Result<(), Box<dyn std::error::Error>> {
    let gcn = ["GCA", "GCC", "GCG", "GCT"];
    let cases: [(&str, &str, &[&str]); 15] = [
        // The documented order: name, then motif.
        ("HTT CAG", "HTT", &["CAG"]),
        ("FXN GAA", "FXN", &["GAA"]),
        ("PHOX2B GCN", "PHOX2B", &gcn),
        ("RFC1 AAAAG,AAGGG", "RFC1", &["AAAAG", "AAGGG"]),
        // Both strict ACGT: still the documented order, whatever the gene spells.
        ("CAT CAG", "CAT", &["CAG"]),
        ("GAA CTG", "GAA", &["CTG"]),
        // The motif first, then a name made of IUPAC codes.
        ("CAG HTT", "HTT", &["CAG"]),
        ("CAG AR", "AR", &["CAG"]),
        ("CAG DMD", "DMD", &["CAG"]),
        ("CCCCGCCCCGCG CSTB", "CSTB", &["CCCCGCCCCGCG"]),
        ("GAA FXN", "FXN", &["GAA"]),
        // A list, or a structure, is no name.
        ("CAT GCN,CAG", "CAT", &["GCA", "GCC", "GCG", "GCT", "CAG"]),
        ("GAA (GCN)n", "GAA", &gcn),
        // A score names nothing.
        ("0 CAG", "chr4_100_160", &["CAG"]),
        ("CAG .", "chr4_100_160", &["CAG"]),
    ];
    for (cols, id, motifs) in cases {
        let want: Vec<String> = motifs.iter().map(|m| (*m).to_owned()).collect();
        assert_eq!(parse(cols)?, (id.to_owned(), want), "{cols}");
    }
    Ok(())
}

/// `TTN` is a gene and an IUPAC motif: either guess could genotype the wrong motif.
#[test]
fn undecidable_name_and_motif_columns_are_refused() {
    for cols in ["CAG TTN", "GAA GCN", "CAT GAN"] {
        let msg = parse(cols).map_or_else(|e| e.to_string(), |ok| format!("accepted {ok:?}"));
        let c5 = cols.split(' ').nth(1).unwrap_or_default();
        assert!(
            msg.contains("BED line 1: columns 4") && msg.contains(&format!("'({c5})n'")),
            "{cols}: {msg}"
        );
    }
}
