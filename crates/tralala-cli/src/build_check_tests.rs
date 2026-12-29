use std::fmt::Write as _;
use std::os::unix::fs::FileExt as _;
use std::path::PathBuf;

use serde_json::Value;
use tralala_core::rng::RngStream;

use super::*;
use crate::catalog::load_combined_catalog;
use crate::cli::CatalogFormat;

const HG19_CHR1: u64 = 249_250_621;
const HG38_CHR1: u64 = 248_956_422;

fn packs_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../packs")
}

fn random_seq(len: usize, tag: &str) -> Vec<u8> {
    let mut rng = RngStream::new(7, tag);
    (0..len)
        .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap()])
        .collect()
}

/// The reference allele a pack documents for `build`, on the reference strand: its `structure`
/// text, `(CAG)19 CAACAG (CCG)7`, words being sequence or unit symbols.
fn documented_allele(pack: &Value, build: &str) -> Option<Vec<u8>> {
    let text = pack["builds"][build]["reference_allele"]["structure"].as_str()?;
    let mut out = Vec::new();
    for word in text.replace('|', " ").split_whitespace() {
        let (unit, n) = word.strip_prefix('(').map_or((word, 1), |rest| {
            let (u, n) = rest.split_once(')').unwrap();
            (u, n.parse().unwrap())
        });
        let seq = pack["units"][unit].as_str().unwrap_or(unit);
        if !seq.bytes().all(|b| b"ACGT".contains(&b)) {
            return None;
        }
        out.extend(seq.as_bytes().repeat(n));
    }
    let minus = pack["unit_orientation"] == "gene" && pack["identity"]["strand"] == "-";
    let reverse = pack["builds"][build]["reverse"].as_bool() == Some(true);
    Some(if minus == reverse {
        out
    } else {
        revcomp_bytes(&out)
    })
}

/// A `ref.fa` in a directory of its own, removed on drop.
struct Reference(PathBuf);

impl Drop for Reference {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(self.0.parent().unwrap());
    }
}

/// A reference without content except at `spots`, `(contig, start0, sequence)`; contigs of
/// `contig_lens` (the file is sparse).
fn sparse_reference(
    name: &str,
    contig_lens: &[(&str, u64)],
    spots: &[(String, u64, Vec<u8>)],
) -> Reference {
    let dir = std::env::temp_dir().join(format!("tralala_build_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let fa = dir.join("ref.fa");
    let file = std::fs::File::create(&fa).unwrap();
    let (mut fai, mut offset) = (String::new(), 0_u64);
    for (contig, len) in contig_lens {
        let header = format!(">{contig}\n");
        file.write_all_at(header.as_bytes(), offset).unwrap();
        offset += header.len() as u64;
        let _ = writeln!(fai, "{contig}\t{len}\t{offset}\t{len}\t{}", len + 1);
        for (_, start0, seq) in spots.iter().filter(|s| s.0 == *contig) {
            file.write_all_at(seq, offset + start0).unwrap();
        }
        file.write_all_at(b"\n", offset + len).unwrap();
        offset += len + 1;
    }
    file.set_len(offset).unwrap();
    std::fs::write(dir.join("ref.fa.fai"), fai).unwrap();
    Reference(fa)
}

/// The packs `ids` read on `build`.
fn catalog_of(ids: &[&str], build: &str) -> LoadedCatalog {
    let mut all = LoadedCatalog {
        loci: Vec::new(),
        sources: Vec::new(),
    };
    for id in ids {
        let path = packs_dir().join(id).join("pack.json");
        let c = load_combined_catalog(Some(&path), None, CatalogFormat::Auto, build).unwrap();
        all.loci.extend(c.loci);
        all.sources.extend(c.sources);
    }
    all
}

fn check(fa: &Reference, catalog: &LoadedCatalog, build: &str) -> Result<(), String> {
    mismatched(fa, catalog, build).map(|_| ())
}

fn mismatched(
    Reference(fa): &Reference,
    catalog: &LoadedCatalog,
    build: &str,
) -> Result<Vec<String>, String> {
    let fasta = IndexedFasta::open(fa).unwrap();
    let check = BuildCheck {
        build,
        reference: fa,
        fasta: &fasta,
        headers: &[],
    };
    check.run(catalog)
}

const IDS: [&str; 3] = ["HD_HTT", "SCA1_ATXN1", "SCA3_ATXN3"];
const CONTIGS: [(&str, u64); 3] = [
    ("chr4", 190_000_000),
    ("chr6", 170_000_000),
    ("chr14", 107_000_000),
];

/// What an hg19 reference holds at the coordinates of [`IDS`] on both builds.
fn hg19_spots() -> Vec<(String, u64, Vec<u8>)> {
    let (hg19, hg38) = (catalog_of(&IDS, "hg19"), catalog_of(&IDS, "hg38"));
    let mut spots = Vec::new();
    for (i, l) in hg38.loci.iter().enumerate() {
        let len = usize::try_from(l.end - l.start0).unwrap();
        spots.push((l.chrom.clone(), l.start0, random_seq(len, &l.id)));
        let text = std::fs::read_to_string(&hg19.sources[i].path).unwrap();
        let pack = serde_json::from_str(&text).unwrap();
        let on19 = &hg19.loci[i];
        let allele = documented_allele(&pack, "hg19").unwrap();
        spots.push((on19.chrom.clone(), on19.start0, allele));
    }
    spots
}

/// No shipped pack may reject its own build: every documented reference allele passes, and
/// unrelated sequence does not (the few GC-rich degenerate packs excepted).
#[test]
fn every_documented_reference_allele_of_the_packs_passes_on_every_build() {
    let (mut alleles, mut random_ok) = (0, 0);
    for dir in std::fs::read_dir(packs_dir()).unwrap() {
        let path = dir.unwrap().path().join("pack.json");
        let Ok(text) = std::fs::read_to_string(&path) else {
            continue;
        };
        let pack: Value = serde_json::from_str(&text).unwrap();
        for build in pack["builds"].as_object().unwrap().keys() {
            let Some(allele) = documented_allele(&pack, build) else {
                continue;
            };
            let l = load_pack_json(&text, build).unwrap();
            if !l.patches.is_empty() {
                continue;
            }
            let share = tract_share(&l, &allele).unwrap();
            assert!(share > MIN_TRACT_SHARE + 0.1, "{} {build}: {share}", l.id);
            alleles += 1;
            let other = random_seq(allele.len(), &l.id);
            random_ok += usize::from(tract_share(&l, &other).unwrap() >= MIN_TRACT_SHARE);
        }
    }
    assert!(alleles > 200, "only {alleles} alleles checked");
    assert!(20 * random_ok < alleles, "{random_ok} of {alleles} random");
}

#[test]
fn another_build_by_chr1_length_stops_the_run_and_names_the_flag() {
    let spots = hg19_spots();
    let contigs = |chr1| [&[("1", chr1)], &CONTIGS[..]].concat();
    let fa = sparse_reference("chr1", &contigs(HG19_CHR1), &spots);
    let err = check(&fa, &catalog_of(&IDS, "hg38"), "hg38").unwrap_err();
    assert!(
        err.contains("is hg19") && err.contains("build hg38") && err.contains("pass -b hg19"),
        "{err}"
    );
    check(&fa, &catalog_of(&IDS, "hg19"), "hg19").unwrap();
    // The build is confirmed: odd sequence is a warning at one or two loci, and an error when
    // none of several loci holds its repeat.
    let fa = sparse_reference("chr1b", &contigs(HG38_CHR1), &spots);
    let odd = mismatched(&fa, &catalog_of(&IDS[..2], "hg38"), "hg38").unwrap();
    assert_eq!(odd, IDS[..2]);
    let err = check(&fa, &catalog_of(&IDS, "hg38"), "hg38").unwrap_err();
    assert!(err.contains("none of the 3 pack loci"), "{err}");
}

#[test]
fn another_build_without_chr1_is_found_by_the_sequence_at_the_loci() {
    let fa = sparse_reference("seq", &CONTIGS, &hg19_spots());
    check(&fa, &catalog_of(&IDS, "hg19"), "hg19").unwrap();
    let err = check(&fa, &catalog_of(&IDS, "hg38"), "hg38").unwrap_err();
    assert!(
        err.contains("3 of 3 pack loci") && err.contains("HD_HTT") && err.contains("pass -b hg19"),
        "{err}"
    );
}

#[test]
fn a_minority_of_odd_loci_a_masked_tract_or_a_plain_catalogue_never_stops_a_run() {
    let mut spots = hg19_spots();
    // One of three loci replaced by unrelated sequence.
    let last = spots.last_mut().unwrap();
    last.2 = random_seq(last.2.len(), "odd");
    let fa = sparse_reference("odd", &CONTIGS, &spots);
    check(&fa, &catalog_of(&IDS, "hg19"), "hg19").unwrap();
    let empty = sparse_reference("masked", &CONTIGS, &[]);
    check(&empty, &catalog_of(&IDS, "hg38"), "hg38").unwrap();
    let mut lines = catalog_of(&IDS, "hg38");
    for l in &mut lines.loci {
        l.pack_gene = None;
    }
    let hg19 = sparse_reference("cat", &[("chr1", HG19_CHR1)], &[]);
    check(&hg19, &lines, "hg38").unwrap();
}

#[test]
fn build_names_have_aliases_and_custom_keys_are_not_judged_by_length() {
    for (key, build) in [
        ("GRCh38", Some("hg38")),
        ("b37", Some("hg19")),
        ("T2T", Some("t2t")),
        ("mm39", None),
    ] {
        assert_eq!(known_build(key), build, "{key}");
    }
}

/// An unaligned `BAM` header with one contig.
fn header_of(contig: &str, len: u64) -> BamHeader {
    let mut raw = b"BAM\x01".to_vec();
    let (name_len, len) = (contig.len() + 1, u32::try_from(len).unwrap());
    for n in [0, 1, u32::try_from(name_len).unwrap()] {
        raw.extend(n.to_le_bytes());
    }
    raw.extend(contig.bytes().chain([0]));
    raw.extend(len.to_le_bytes());
    BamHeader::read_from(&mut raw.as_slice()).unwrap()
}

/// The reads' own build counts where the reference has no chr1 and no sequence to judge by.
#[test]
fn reads_on_another_build_stop_the_run() {
    let Reference(fa) = &sparse_reference("header", &CONTIGS, &[]);
    let fasta = IndexedFasta::open(fa).unwrap();
    let catalog = catalog_of(&IDS, "hg38");
    let run = |header: &BamHeader| {
        BuildCheck {
            build: "hg38",
            reference: fa,
            fasta: &fasta,
            headers: &[header],
        }
        .run(&catalog)
    };
    for contig in ["chr1", "1"] {
        let err = run(&header_of(contig, HG19_CHR1)).unwrap_err();
        assert!(
            err.contains("the alignment header is hg19") && err.contains("pass -b hg19"),
            "{err}"
        );
        run(&header_of(contig, HG38_CHR1)).unwrap();
    }
}
