//! Expected copies of a locus: chromosome class, sample karyotype and the pseudoautosomal
//! regions, chrX loci that a male has two copies of (#13).

use serde::{Deserialize, Serialize};

/// Sex-chromosome / mitochondrial ploidy class of a locus.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum ChromClass {
    /// Autosomal chromosome (`P = 2` for all karyotypes).
    Autosome,
    /// X chromosome (`P` equals X copy count).
    X,
    /// Y chromosome (`P` equals Y copy count).
    Y,
    /// Pseudoautosomal region of the X chromosome, whose record stands for both copies (`P`
    /// equals the X plus Y copy count; [`Self::in_contig`]).
    Par,
    /// Pseudoautosomal region of the Y chromosome (`P = 0`): its copies are called on X.
    ParY,
    /// Mitochondrial genome (`P = 1` effective germline copy class).
    Mt,
}

/// Sample sex-chromosome karyotype supporting euploid and sex-chromosomal aneuploidies.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum Karyotype {
    /// `46,XX` (`X=2, Y=0`).
    Xx,
    /// `46,XY` (`X=1, Y=1`).
    Xy,
    /// `45,X` Turner (`X=1, Y=0`).
    X0,
    /// `47,XXY` Klinefelter (`X=2, Y=1`).
    Xxy,
    /// `47,XYY` (`X=1, Y=2`).
    Xyy,
    /// `47,XXX` (`X=3, Y=0`).
    Xxx,
}

impl Karyotype {
    /// Upper-case label (`"XX"`, `"XY"`, `"X0"`, `"XXY"`, `"XYY"`, `"XXX"`).
    #[must_use]
    pub const fn label(self) -> &'static str {
        match self {
            Self::Xx => "XX",
            Self::Xy => "XY",
            Self::X0 => "X0",
            Self::Xxy => "XXY",
            Self::Xyy => "XYY",
            Self::Xxx => "XXX",
        }
    }

    /// `(X, Y)` chromosome copies.
    #[must_use]
    pub const fn copies(self) -> (usize, usize) {
        match self {
            Self::Xx => (2, 0),
            Self::Xy => (1, 1),
            Self::X0 => (1, 0),
            Self::Xxy => (2, 1),
            Self::Xyy => (1, 2),
            Self::Xxx => (3, 0),
        }
    }
}

impl ChromClass {
    /// Infers `ChromClass` from a chromosome/contig name (e.g. `"chrX"`, `"Y"`, `"chrM"`, `"NC_000023.11"`).
    #[must_use]
    pub fn from_chrom_name(chrom: &str) -> Self {
        match super::contig::canonical_human_contig_id(chrom) {
            Some(23) => Self::X,
            Some(24) => Self::Y,
            Some(25) => Self::Mt,
            _ => Self::Autosome,
        }
    }

    /// Expected locus copy number `P` (`0..=3`) for a given sample `sex` karyotype.
    #[must_use]
    pub const fn ploidy_for_sex(self, sex: Karyotype) -> usize {
        match self {
            Self::Autosome => 2,
            Self::Mt => 1,
            Self::X => sex.copies().0,
            Self::Y => sex.copies().1,
            Self::Par => sex.copies().0 + sex.copies().1,
            Self::ParY => 0,
        }
    }
}

/// Length of a sex chromosome in one assembly, which names the assembly, and its two
/// pseudoautosomal regions there (0-based half-open).
type SexContig = (u64, [(u64, u64); 2]);

/// chrX of `GRCh37`, `GRCh38` and `T2T-CHM13v2.0`. Sources, here and in [`CHR_Y`]: the Genome
/// Reference Consortium's PAR tables for `GRCh37` and `GRCh38` (`NCBI` assembly pages
/// `GCF_000001405.13` and `.26`, 1-based there), and the T2T consortium's `chm13v2.0_PAR.bed`
/// (whose chrY is `HG002`'s).
const CHR_X: [SexContig; 3] = [
    (
        155_270_560,
        [(60_000, 2_699_520), (154_931_043, 155_260_560)],
    ),
    (
        156_040_895,
        [(10_000, 2_781_479), (155_701_382, 156_030_895)],
    ),
    (154_259_566, [(0, 2_394_410), (153_925_834, 154_259_566)]),
];

/// chrY of the assemblies of [`CHR_X`].
const CHR_Y: [SexContig; 3] = [
    (59_373_566, [(10_000, 2_649_520), (59_034_049, 59_363_566)]),
    (57_227_415, [(10_000, 2_781_479), (56_887_902, 57_217_415)]),
    (62_460_029, [(0, 2_458_320), (62_122_809, 62_460_029)]),
];

impl ChromClass {
    /// The class of a locus at `[start0, end)` of a contig `contig_len` long: [`Self::Par`] or
    /// [`Self::ParY`] for a chrX or chrY locus inside a pseudoautosomal region of the assembly
    /// with that contig length, else `self` (also on any other assembly).
    ///
    /// The two copies are one record on chrX. Reference sets for alignment mask the chrY copy,
    /// so every read is there; where it is not masked, aligners split the reads between both.
    #[must_use]
    pub fn in_contig(self, (start0, end): (u64, u64), contig_len: u64) -> Self {
        let (table, in_par) = match self {
            Self::X => (&CHR_X, Self::Par),
            Self::Y => (&CHR_Y, Self::ParY),
            _ => return self,
        };
        let inside = |b: &SexContig| b.1.iter().any(|&(s, e)| s <= start0 && end <= e);
        if table.iter().any(|b| b.0 == contig_len && inside(b)) {
            in_par
        } else {
            self
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::catalog::Karyotype;

    const X: [u64; 3] = [155_270_560, 156_040_895, 154_259_566];
    const Y: [u64; 3] = [59_373_566, 57_227_415, 62_460_029];

    fn class(chrom: &str, at: (u64, u64), len: u64) -> ChromClass {
        ChromClass::from_chrom_name(chrom).in_contig(at, len)
    }

    #[test]
    fn par_copies_are_called_once_on_chrx() {
        use Karyotype::{X0, Xx, Xxx, Xxy, Xy, Xyy};
        let copies = [(Xx, 2), (Xy, 2), (X0, 1), (Xxy, 3), (Xyy, 3), (Xxx, 3)];
        for len in X {
            let par1 = class("chrX", (1_000_000, 1_000_060), len);
            let par2 = class("NC_000023.11", (len - 20_060, len - 20_000), len);
            for (sex, n) in copies {
                assert_eq!(par1.ploidy_for_sex(sex), n, "PAR1 {} {len}", sex.label());
                assert_eq!(par2.ploidy_for_sex(sex), n, "PAR2 {} {len}", sex.label());
            }
        }
        for len in Y {
            let par = class("Y", (1_000_000, 1_000_060), len);
            assert_eq!(copies.map(|(sex, _)| par.ploidy_for_sex(sex)), [0; 6]);
        }
    }

    #[test]
    fn loci_outside_a_known_par_keep_their_class() {
        for (chrom, at, len, want) in [
            ("chrX", (67_545_316, 67_545_385), X[1], ChromClass::X),
            // Across the PAR1 boundary: not all of it recombines.
            ("chrX", (2_781_450, 2_781_510), X[1], ChromClass::X),
            // In PAR1 on GRCh38, past it on CHM13.
            ("chrX", (2_500_000, 2_500_060), X[1], ChromClass::Par),
            ("chrX", (2_500_000, 2_500_060), X[2], ChromClass::X),
            // An assembly this table does not know, or a window.
            ("chrX", (1_000_000, 1_000_060), 150_000_000, ChromClass::X),
            ("chrY", (1_000_000, 1_000_060), 5_000_000, ChromClass::Y),
            ("chrY", (20_000_000, 20_000_060), Y[1], ChromClass::Y),
            ("chr1", (1_000_000, 1_000_060), X[1], ChromClass::Autosome),
        ] {
            assert_eq!(class(chrom, at, len), want, "{chrom} {at:?} {len}");
        }
    }
}
