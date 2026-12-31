//! Deterministic `RngStream` invariant and mutation fuzz tests for `StreamedBedCatalog`.

use std::fs;
use std::path::{Path, PathBuf};

use tralala_core::catalog::{SexInferenceParams, parse_bed_catalog, parse_trgt_catalog};
use tralala_core::rng::RngStream;
use tralala_io::fasta::IndexedFasta;

use super::*;

struct TempDir(PathBuf);

impl TempDir {
    fn new(tag: &str) -> Self {
        let dir =
            std::env::temp_dir().join(format!("tralala_bed_stream_{tag}_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        Self(dir)
    }

    fn path(&self) -> &Path {
        &self.0
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn write_test_fasta(dir: &Path) -> IndexedFasta {
    let fa = dir.join("ref.fa");
    let fai = dir.join("ref.fa.fai");
    let seq = "ACGT".repeat(250);
    let mut fasta_body = String::new();
    let mut index_body = String::new();
    let mut offset = 0_usize;
    for name in ["chr1", "chr2", "chrX", "chrY"] {
        let hdr = format!(">{name}\n");
        fasta_body.push_str(&hdr);
        offset += hdr.len();
        let _ = writeln!(
            index_body,
            "{name}\t{}\t{offset}\t{}\t{}",
            seq.len(),
            seq.len(),
            seq.len() + 1
        );
        fasta_body.push_str(&seq);
        fasta_body.push('\n');
        offset += seq.len() + 1;
    }
    fs::write(&fa, fasta_body).unwrap();
    fs::write(&fai, index_body).unwrap();
    IndexedFasta::open(&fa).unwrap()
}

fn gen_trgt_text(rng: &mut RngStream, n_loci: usize) -> String {
    let chroms = ["chr2", "chr1", "chrX", "chrUn_alt", "chrZ_extra"];
    let motifs = ["CAG", "AAGGG", "CTG", "GAA", "CCG"];
    let mut text = String::from("# synthetic TRGT catalog\n");
    for i in 0..n_loci {
        let chrom = chroms[usize::try_from(rng.below(chroms.len() as u64)).unwrap()];
        let start = 10 + rng.below(40) * 10;
        let end = start + 12 + rng.below(24);
        let motif = motifs[usize::try_from(rng.below(motifs.len() as u64)).unwrap()];
        let nl = if i % 7 == 0 { "\r\n" } else { "\n" };
        let _ = write!(
            text,
            "{chrom}\t{start}\t{end}\tID=LOC_{i};MOTIFS={motif};STRUC=({motif})n{nl}"
        );
        if i % 9 == 0 {
            text.push_str("# interleaved comment\n\n");
        }
    }
    text
}

fn gen_bed_text(rng: &mut RngStream, n_loci: usize) -> String {
    let chroms = ["chrY", "chr1", "chrX", "chr2", "chrExtra"];
    let motifs = ["AT", "CAG", "GGAA", "TTTCC"];
    let mut text = String::from("track name=test\nbrowser position chr1:1-100\n");
    for i in 0..n_loci {
        let chrom = chroms[usize::try_from(rng.below(chroms.len() as u64)).unwrap()];
        let start = rng.below(20) * 5;
        let end = start + 12 + rng.below(18);
        let motif = motifs[usize::try_from(rng.below(motifs.len() as u64)).unwrap()];
        let sep = if i % 4 == 0 { " " } else { "\t" };
        let _ = write!(
            text,
            "{chrom}{sep}{start}{sep}{end}{sep}{motif}{sep}BED_{i}"
        );
        if i + 1 < n_loci {
            text.push('\n');
        }
    }
    text
}

fn drain_ids(cat: &mut StreamedBedCatalog, batch_size: usize, fasta: &IndexedFasta) -> Vec<String> {
    let mut out = Vec::new();
    while let Some(chunk) = cat.next_batch(batch_size, fasta).unwrap() {
        out.extend(chunk.into_iter().map(|l| l.id));
    }
    out
}

#[test]
fn streamed_bed_and_trgt_match_full_parse_across_batch_sizes_and_rng_orders() {
    let dir = TempDir::new("equiv");
    let fasta = write_test_fasta(dir.path());
    let mut rng = RngStream::new(0x4245_4401, "W0_2_BED_STREAM_EQUIV");

    for (case_idx, is_trgt) in [(0, true), (1, true), (2, false), (3, false)] {
        let text = if is_trgt {
            gen_trgt_text(&mut rng, 45)
        } else {
            gen_bed_text(&mut rng, 45)
        };
        let path = dir.path().join(format!("cat_{case_idx}.bed"));
        fs::write(&path, &text).unwrap();

        let mut expected = if is_trgt {
            parse_trgt_catalog(&text).unwrap()
        } else {
            parse_bed_catalog(&text).unwrap()
        };
        expected.sort_by(|a, b| locus_sort_key(a, &fasta).cmp(&locus_sort_key(b, &fasta)));
        let want_ids: Vec<String> = expected.iter().map(|l| l.id.clone()).collect();

        for batch_size in [1_usize, 3, 11, 128] {
            let mut cat = StreamedBedCatalog::try_open(&path, CatalogFormat::Auto, &fasta)
                .unwrap()
                .unwrap();
            assert_eq!(cat.total_loci, want_ids.len());
            let probe = cat
                .select_probe_loci(
                    &SexInferenceParams::default(),
                    (batch_size == 1).then_some(48),
                )
                .unwrap();
            assert_ne!(probe.len(), 0);
            assert!(
                cat.absent_contigs_note(|c| fasta.fai().contig_index(c).is_some())
                    .is_some()
            );
            assert_eq!(drain_ids(&mut cat, batch_size, &fasta), want_ids);
        }
    }
}

#[test]
fn duplicate_ids_and_non_bed_inputs_are_handled_cleanly() {
    let dir = TempDir::new("edges");
    let fasta = write_test_fasta(dir.path());

    // Duplicate ID must error deterministically.
    let dup = dir.path().join("dup.bed");
    fs::write(
        &dup,
        "chr1\t10\t22\tID=SAME;MOTIFS=CAG;STRUC=(CAG)n\nchr2\t30\t42\tID=SAME;MOTIFS=CTG;STRUC=(CTG)n\n",
    )
    .unwrap();
    let err = StreamedBedCatalog::try_open(&dup, CatalogFormat::Auto, &fasta)
        .err()
        .unwrap();
    assert!(err.contains("duplicate locus ID"), "{err}");

    // Gzip header rejected cleanly; JSON falls back to Ok(None); empty catalog errors.
    let gz = dir.path().join("cat.bed.gz");
    fs::write(&gz, [0x1f_u8, 0x8b, 0x08, 0x00, 0x00]).unwrap();
    assert!(StreamedBedCatalog::try_open(&gz, CatalogFormat::Auto, &fasta).is_err());

    let json = dir.path().join("cat.json");
    fs::write(&json, r#"[{"LocusId":"X"}]"#).unwrap();
    assert!(
        StreamedBedCatalog::try_open(&json, CatalogFormat::Auto, &fasta)
            .unwrap()
            .is_none()
    );

    let empty = dir.path().join("empty.bed");
    fs::write(&empty, "# only comments\n\n").unwrap();
    assert!(StreamedBedCatalog::try_open(&empty, CatalogFormat::Auto, &fasta).is_err());
}

fn mutate_bed_bytes(rng: &mut RngStream, base: &[u8]) -> Vec<u8> {
    let mut out = base.to_vec();
    let ops = 1 + usize::try_from(rng.below(4)).unwrap();
    for _ in 0..ops {
        match rng.below(5) {
            0 if !out.is_empty() => {
                let i = usize::try_from(rng.below(out.len() as u64)).unwrap();
                out[i] ^= 1 << u8::try_from(rng.below(8)).unwrap();
            }
            1 if !out.is_empty() => {
                let i = usize::try_from(rng.below(out.len() as u64)).unwrap();
                let choices = [
                    b'\t', b'\n', b'\r', b' ', b'#', b'=', b';', b'0', b'-', 0xff,
                ];
                out[i] = choices[usize::try_from(rng.below(choices.len() as u64)).unwrap()];
            }
            2 if out.len() > 1 => {
                let n = usize::try_from(rng.below(out.len() as u64)).unwrap();
                out.truncate(n);
            }
            3 if out.len() < 512 => {
                out.extend_from_slice(b"\nchr1\t10\t22\tCAG\tDUP_X");
            }
            _ if out.len() < 512 => {
                out.push(u8::try_from(rng.below(256)).unwrap());
            }
            _ => {}
        }
    }
    out
}

#[test]
fn deterministic_rngstream_bed_stream_mutation_fuzz_never_panics() {
    let dir = TempDir::new("fuzz");
    let fasta = write_test_fasta(dir.path());
    let mut rng = RngStream::new(0x4245_4402, "W0_2_BED_STREAM_FUZZ");
    let seeds: [&[u8]; 3] = [
        b"chr1\t10\t22\tID=A;MOTIFS=CAG;STRUC=(CAG)n\nchr2\t30\t45\tID=B;MOTIFS=CTG;STRUC=(CTG)n\n",
        b"chr1 10 22 CAG L1\nchrX 50 70 AAGGG L2\n",
        b"# header\nchr1\t0\t12\tAC\tL0\n",
    ];
    let path = dir.path().join("mut.bed");
    for iter in 0..300_usize {
        let data = if iter % 4 == 0 {
            let n = usize::try_from(rng.below(128)).unwrap();
            (0..n)
                .map(|_| u8::try_from(rng.below(256)).unwrap())
                .collect()
        } else {
            mutate_bed_bytes(&mut rng, seeds[iter % seeds.len()])
        };
        fs::write(&path, &data).unwrap();
        let req = match iter % 3 {
            0 => CatalogFormat::Auto,
            1 => CatalogFormat::Bed,
            _ => CatalogFormat::Trgt,
        };
        if let Ok(Some(mut cat)) = StreamedBedCatalog::try_open(&path, req, &fasta) {
            let _ = cat.select_probe_loci(
                &SexInferenceParams::default(),
                (iter % 2 == 0).then_some(48),
            );
            while let Ok(Some(_)) = cat.next_batch(4, &fasta) {}
        }
    }
}
