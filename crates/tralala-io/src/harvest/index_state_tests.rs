//! What a harvest does without a usable index: a missing one is noted and the file read in one
//! pass, a damaged one is an error.

use super::neighbour_tests::{Fixture, locus, pure_pairs};
use super::*;
use tralala_core::catalog::parse_trgt_catalog;

fn harvest_file(fx: &Fixture, bam: &Path, bed: &str) -> Result<HarvestedDataset, IoError> {
    let raw = parse_trgt_catalog(bed).unwrap();
    let sweep = SinkSweep::new(&[], &ShortModelParams::default(), AssayMode::Auto);
    let tech = (TechMode::ShortRead, AssayMode::Auto);
    harvest_bam_loci(bam, &fx.fasta, &raw, tech, sweep)
}

#[test]
fn a_missing_index_is_noted_and_a_damaged_one_refused() {
    let fx = Fixture::new("index_state");
    let recs = pure_pairs(b"CAG", 3, (20_500, 20_800));
    let bam = fx.dir.join("reads.bam");
    std::fs::write(&bam, fx.bam_bytes(&recs)).unwrap();
    let bed = locus("c0", 20_000, &["CAG"]);

    let ds = harvest_file(&fx, &bam, &bed).unwrap();
    assert_eq!(ds.locus_reads[0].len(), 6);
    assert_eq!(ds.notes.len(), 1, "{:?}", ds.notes);
    assert!(ds.notes[0].contains("reads.bam' has no .bai or .csi index"));
    let profile = profile_bam_file(&bam).unwrap();
    assert!(profile.notes[0].contains("inferred_sex is the XX default"));

    let ext_of = [
        ("bam.bai", &b"BAI\x01\x02\x00"[..]),
        ("bam.bai", b""),
        ("csi", b"junk"),
    ];
    for (ext, bytes) in ext_of {
        let index = bam.with_extension(ext);
        std::fs::write(&index, bytes).unwrap();
        for e in [
            harvest_file(&fx, &bam, &bed).map(|_| ()).unwrap_err(),
            profile_bam_file(&bam).map(|_| ()).unwrap_err(),
        ] {
            let msg = e.to_string();
            assert!(matches!(e, IoError::InvalidIndex(_)), "{msg}");
            assert!(msg.contains("samtools index"), "{msg}");
            assert!(msg.contains(&index.display().to_string()), "{msg}");
        }
        std::fs::remove_file(&index).unwrap();
    }
}

#[test]
fn loci_on_contigs_the_header_lacks_are_noted() {
    let fx = Fixture::new("absent_contig");
    let header = BamHeader::read_from(&mut fx.header_bytes.as_slice()).unwrap();
    let bed = |chroms: &[&str]| {
        let lines: Vec<String> = chroms.iter().map(|c| locus(c, 20_000, &["CAG"])).collect();
        parse_trgt_catalog(&lines.concat()).unwrap()
    };
    assert_eq!(absent_contigs_note(&header, &bed(&["c0", "c1"])), None);
    let note = absent_contigs_note(&header, &bed(&["c0", "c7", "c8"])).unwrap();
    assert!(note.starts_with("2 of 3 loci"), "{note}");
    assert!(note.contains("(c7, c8)"), "{note}");
}
