//! TDD tests for shared `Arc<[u8]>` coalesced `<= 4 MiB` FASTA contig slabs.

use std::error::Error;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};

use tralala_core::catalog::{CompiledSegment, parse_trgt_catalog};
use tralala_core::genotype::TechMode;
use tralala_io::fasta::{
    FASTA_SLAB_MAX_BP, FASTA_SLAB_MERGE_GAP_BP, IndexedFasta, plan_fasta_slabs,
};
use tralala_io::harvest::{resolve_loci_with_slabs, resolve_locus_and_context};

fn temp_dir(tag: &str) -> Result<PathBuf, Box<dyn Error>> {
    let dir = std::env::temp_dir().join(format!("tralala_slab_{tag}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir)?;
    Ok(dir)
}

fn write_fasta(dir: &Path, contigs: &[(&str, &[u8])]) -> Result<IndexedFasta, Box<dyn Error>> {
    let fa = dir.join("ref.fa");
    let fai = dir.join("ref.fa.fai");
    let mut fa_bytes = Vec::new();
    let mut fai_text = String::new();
    for &(name, seq) in contigs {
        fa_bytes.extend_from_slice(b">");
        fa_bytes.extend_from_slice(name.as_bytes());
        fa_bytes.push(b'\n');
        let offset = fa_bytes.len();
        for chunk in seq.chunks(80) {
            fa_bytes.extend_from_slice(chunk);
            fa_bytes.push(b'\n');
        }
        let _ = writeln!(fai_text, "{name}\t{}\t{offset}\t80\t81", seq.len());
    }
    std::fs::write(&fa, &fa_bytes)?;
    std::fs::write(&fai, &fai_text)?;
    Ok(IndexedFasta::open(&fa)?)
}

#[test]
fn plan_fasta_slabs_merges_within_4mb_and_splits_across_gaps_and_contigs() {
    let max = FASTA_SLAB_MAX_BP;
    let gap = FASTA_SLAB_MERGE_GAP_BP;
    let reqs = vec![
        // Unsorted across contigs 1 and 0.
        (0, 1, 1_000, 5_000),
        (1, 0, 200_000, 240_000),
        (2, 0, 10_000, 50_000),
        // Within gap of locus 2 (50_000 + gap) -> merges with 2 & 1 into one slab.
        (3, 0, 50_000 + gap, 210_000),
        // Far past gap on contig 0 -> separate slab.
        (4, 0, 240_000 + gap + 1, 280_000 + gap + 1),
        // Exceeding 4 MiB total span from locus 4 -> separate slab.
        (5, 0, 240_000 + gap + max, 280_000 + gap + max),
    ];
    let plans = plan_fasta_slabs(&reqs);
    assert_eq!(plans.len(), 4);
    assert_eq!(
        (plans[0].contig_idx, plans[0].start0, plans[0].end0),
        (0, 10_000, 240_000)
    );
    assert_eq!(plans[0].members.len(), 3);
    assert_eq!(
        (plans[1].contig_idx, plans[1].start0, plans[1].end0),
        (0, 240_000 + gap + 1, 280_000 + gap + 1)
    );
    assert_eq!(plans[2].contig_idx, 0);
    assert_eq!(plans[3].contig_idx, 1);

    // A single window wider than 4 MiB stays intact as its own slab.
    let huge = plan_fasta_slabs(&[(0, 0, 0, max + 10_000)]);
    assert_eq!(huge.len(), 1);
    assert_eq!(huge[0].end0 - huge[0].start0, max + 10_000);
}

#[test]
fn resolve_loci_with_slabs_shares_arc_and_matches_single_locus_byte_for_byte()
-> Result<(), Box<dyn Error>> {
    let dir = temp_dir("share")?;
    let unit_a = b"acgtCAGtNnacgt";
    let mut c1 = Vec::with_capacity(300_000);
    while c1.len() < 300_000 {
        c1.extend_from_slice(unit_a);
    }
    c1.truncate(300_000);
    let mut c2 = Vec::with_capacity(60_000);
    while c2.len() < 60_000 {
        c2.extend_from_slice(b"ttggCCaa");
    }
    c2.truncate(60_000);
    let fasta = write_fasta(&dir, &[("chr1", &c1), ("chr2", &c2)])?;

    let bed = concat!(
        "chr2\t25000\t25030\tID=L_C2;MOTIFS=CC;STRUC=(CC)n\n",
        "1\t250000\t250030\tID=L_FAR;MOTIFS=CAG;STRUC=(CAG)n\n",
        "chr1\t22000\t22030\tID=L_NEAR_B;MOTIFS=CAG;STRUC=(CAG)n\n",
        "1\t21000\t21030\tID=L_NEAR_A;MOTIFS=CAG;STRUC=(CAG)n\n",
    );
    let mut raw = parse_trgt_catalog(bed)?;
    raw[3].branches[0]
        .segments
        .push(CompiledSegment::ReferenceGap {
            start0: 21_030,
            end: 21_050,
            resolved_seq: Vec::new(),
            id: "gap".to_owned(),
        });

    let (specs, ctxs) = resolve_loci_with_slabs(&raw, &fasta, TechMode::ShortRead)?;
    assert_eq!(specs.len(), 4);
    assert_eq!(ctxs.len(), 4);

    // L_NEAR_B (idx 2) and L_NEAR_A (idx 3) are 1 kb apart on chr1 -> share one Arc slab.
    assert!(ctxs[2].ref_window.shares_slab(&ctxs[3].ref_window));
    // L_FAR (idx 1) is > 128 KiB away on chr1 -> distinct slab.
    assert!(!ctxs[1].ref_window.shares_slab(&ctxs[3].ref_window));
    // L_C2 (idx 0) is on chr2 -> distinct slab.
    assert!(!ctxs[0].ref_window.shares_slab(&ctxs[3].ref_window));

    for (i, raw_loc) in raw.iter().enumerate() {
        let (ref_spec, ref_ctx) = resolve_locus_and_context(raw_loc, &fasta, TechMode::ShortRead)?;
        assert_eq!(specs[i], ref_spec, "spec mismatch at {i}");
        assert_eq!(ctxs[i], ref_ctx, "ctx mismatch at {i}");
    }
    let _ = std::fs::remove_dir_all(&dir);
    Ok(())
}
