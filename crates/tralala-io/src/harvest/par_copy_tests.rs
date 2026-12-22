use std::fs::{self, File};
use std::os::unix::fs::FileExt;

use tralala_core::catalog::{ChromClass, Karyotype, parse_trgt_catalog};
use tralala_core::genotype::TechMode;

use crate::fasta::IndexedFasta;
use crate::harvest::resolve_locus_and_context;

const X38: u64 = 156_040_895;
const Y38: u64 = 57_227_415;
const PAR1: (u64, u64) = (10_000, 2_781_479);
const PAR2_Y: (u64, u64) = (56_887_902, 57_217_415);

/// The classes of a `PAR1`, a `PAR2` and an ordinary locus on chrX, and (with a chrY) of a
/// `PAR1` locus there. The `FASTA` is a sparse file (holes read as `N`); chrY is `y_len` long
/// and has bases at `filled`.
fn classes(name: &str, y: Option<(u64, &[(u64, u64)])>) -> [Option<ChromClass>; 4] {
    let dir = std::env::temp_dir().join(format!("tralala_ypar_{name}_{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let fa = dir.join("r.fa");
    let file = File::create(&fa).unwrap();
    file.write_all_at(b">chrX\n", 0).unwrap();
    let mut fai = format!("chrX\t{X38}\t6\t{X38}\t{}\n", X38 + 1);
    let y_at = 6 + X38 + 1;
    let mut size = y_at;
    if let Some((len, filled)) = y {
        file.write_all_at(b"\n>Y\n", y_at - 1).unwrap();
        let line = format!("Y\t{len}\t{}\t{len}\t{}\n", y_at + 3, len + 1);
        fai.push_str(&line);
        for &(s, e) in filled {
            let bases = b"ACGT".repeat(usize::try_from((e - s).div_euclid(4)).unwrap());
            file.write_all_at(&bases, y_at + 3 + s).unwrap();
        }
        size = y_at + 3 + len;
    }
    file.set_len(size).unwrap();
    fs::write(dir.join("r.fa.fai"), fai).unwrap();
    let fasta = IndexedFasta::open(&fa).unwrap();
    let class = |chrom: &str, at: u64| {
        let line = format!("{chrom}\t{at}\t{}\tID=L;MOTIFS=CAG;STRUC=(CAG)n\n", at + 60);
        let locus = parse_trgt_catalog(&line).unwrap().remove(0);
        let resolved = resolve_locus_and_context(&locus, &fasta, TechMode::Auto).unwrap();
        resolved.0.chrom_class
    };
    let out = [
        Some(class("chrX", 1_000_000)),
        Some(class("chrX", 155_800_000)),
        Some(class("chrX", 60_000_000)),
        y.map(|_| class("chrY", 1_000_000)),
    ];
    fs::remove_dir_all(&dir).unwrap();
    out
}

/// `(copies in XX, copies in XY)` of each class.
fn copies(classes: [Option<ChromClass>; 4]) -> [Option<(usize, usize)>; 4] {
    let n = |c: ChromClass, sex| c.ploidy_for_sex(sex);
    classes.map(|c| c.map(|c| (n(c, Karyotype::Xx), n(c, Karyotype::Xy))))
}

#[test]
fn a_masked_or_absent_chry_leaves_both_copies_to_chrx() {
    use ChromClass::{Par, ParY, X};
    // Sequence between the regions, and a mask that stops 100 bp short of either end.
    let male_only = (PAR1.1 - 100, PAR1.1 + 100_000);
    let masked = classes("masked", Some((Y38, &[(PAR1.0, PAR1.0 + 100), male_only])));
    assert_eq!(masked, [Some(Par), Some(Par), Some(X), Some(ParY)]);
    let want = [Some((2, 2)), Some((2, 2)), Some((2, 1)), Some((0, 0))];
    assert_eq!(copies(masked), want);
    let absent = classes("absent", None);
    assert_eq!(absent, [Some(Par), Some(Par), Some(X), None]);
}

#[test]
fn an_unmasked_chry_keeps_the_copies_apart() {
    use ChromClass::{Par, SplitParX, SplitParY, X};
    let whole = classes("whole", Some((Y38, &[PAR1, PAR2_Y])));
    assert_eq!(
        whole,
        [Some(SplitParX), Some(SplitParX), Some(X), Some(SplitParY)]
    );
    let want = [Some((2, 1)), Some((2, 1)), Some((2, 1)), Some((0, 1))];
    assert_eq!(copies(whole), want);
    // Each region by itself: here only PAR1 is there, with half of it a gap.
    let gap = classes("gap", Some((Y38, &[(1_500_000, PAR1.1)])));
    assert_eq!(gap[..2], [Some(SplitParX), Some(Par)]);
    // Bases only around the locus.
    let here = classes("here", Some((Y38, &[(997_000, 1_003_000)])));
    assert_eq!(here[0], Some(SplitParX));
    assert_eq!(here[3], Some(SplitParY));
    // The regions of an unknown chrY cannot be looked up; its own loci stay as they are.
    let unknown = classes("unknown", Some((50_000_000, &[])));
    let y = ChromClass::Y;
    assert_eq!(
        unknown,
        [Some(SplitParX), Some(SplitParX), Some(X), Some(y)]
    );
}
