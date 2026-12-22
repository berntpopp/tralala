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
    /// Pseudoautosomal region of the X chromosome in a reference without the chrY copy: every
    /// read is there, and the record stands for both (`P` equals the X plus Y copy count;
    /// [`Self::with_par_copy`]).
    Par,
    /// Masked pseudoautosomal region of the Y chromosome (`P = 0`): its copies are called on X.
    ParY,
    /// Pseudoautosomal region of the X chromosome beside a chrY copy in the reference (`P` as
    /// [`Self::X`]): reads of either copy can lie on both, so its call is never certain.
    SplitParX,
    /// As [`Self::SplitParX`], on the Y chromosome (`P` as [`Self::Y`]).
    SplitParY,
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
            Self::X | Self::SplitParX => sex.copies().0,
            Self::Y | Self::SplitParY => sex.copies().1,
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
    /// Whether a locus at `[start0, end)` of a contig `contig_len` long lies in a
    /// pseudoautosomal region: `Some(0)` in `PAR1`, `Some(1)` in `PAR2`. `None` outside, off the
    /// sex chromosomes and on an assembly these tables do not know.
    #[must_use]
    pub fn par_index(self, (start0, end): (u64, u64), contig_len: u64) -> Option<usize> {
        let regions = self.par_regions(contig_len)?;
        regions.iter().position(|&(s, e)| s <= start0 && end <= e)
    }

    /// `PAR1` and `PAR2` (0-based half-open) of this sex chromosome, `contig_len` long.
    #[must_use]
    pub fn par_regions(self, contig_len: u64) -> Option<[(u64, u64); 2]> {
        let table = match self {
            Self::X => &CHR_X,
            Self::Y => &CHR_Y,
            _ => return None,
        };
        table.iter().find(|b| b.0 == contig_len).map(|b| b.1)
    }

    /// The class of an [`Self::X`] or [`Self::Y`] locus in a pseudoautosomal region.
    ///
    /// Only without the chrY copy in the reference (`y_copy` false: masked, or no chrY) do all
    /// reads lie on chrX, which then stands for both. With it, aligners place a read on either.
    #[must_use]
    pub const fn with_par_copy(self, y_copy: bool) -> Self {
        match (self, y_copy) {
            (Self::X, false) => Self::Par,
            (Self::Y, false) => Self::ParY,
            (Self::X, true) => Self::SplitParX,
            (Self::Y, true) => Self::SplitParY,
            _ => self,
        }
    }

    /// Whether the reads of this locus can also lie on the other sex chromosome.
    #[must_use]
    pub const fn is_split_par(self) -> bool {
        matches!(self, Self::SplitParX | Self::SplitParY)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::catalog::Karyotype;

    const X: [u64; 3] = [155_270_560, 156_040_895, 154_259_566];
    const Y: [u64; 3] = [59_373_566, 57_227_415, 62_460_029];

    /// The class in a reference with a masked chrY copy.
    fn class(chrom: &str, at: (u64, u64), len: u64) -> ChromClass {
        let class = ChromClass::from_chrom_name(chrom);
        (class.par_index(at, len)).map_or(class, |_| class.with_par_copy(false))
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

    /// Beside a chrY copy each record has the copies of its own chromosome.
    #[test]
    fn an_unmasked_copy_keeps_one_record_per_chromosome() {
        use Karyotype::{X0, Xx, Xxx, Xxy, Xy, Xyy};
        for class in [ChromClass::X, ChromClass::Y] {
            let split = class.with_par_copy(true);
            assert!(split.is_split_par() && !class.is_split_par());
            for sex in [Xx, Xy, X0, Xxy, Xyy, Xxx] {
                assert_eq!(split.ploidy_for_sex(sex), class.ploidy_for_sex(sex));
            }
        }
        assert_eq!(
            ChromClass::Autosome.with_par_copy(true),
            ChromClass::Autosome
        );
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
