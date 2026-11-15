//! `BamRecord` to OS-free `RawReadRecord` conversion, karyotype inference, and `FASTA` context loading.

use tralala_core::catalog::{CompiledSegment, GenomicInterval, Karyotype, LocusSpec};
use tralala_core::genotype::{LocusRefContext, RawReadRecord, TechMode};
use tralala_core::num::u64_to_f64;

use crate::bai::BamIndex;
use crate::bam::{BamHeader, BamRecord, CigarKind, CigarOp};
use crate::error::IoError;
use crate::fasta::IndexedFasta;

const DEFAULT_MISSING_QUAL: u8 = 30;
const SHORT_FLANK_MAX_BP: u64 = 3_000;
const LONG_FLANK_DEFAULT_BP: u64 = 20_000;
/// Phasing reads +/-20 kb (`FLANK_PILEUP_RADIUS_BP`); larger pack values only cost memory.
const LONG_FLANK_MAX_BP: u64 = 50_000;
const MIN_WGS_AUTO_READ_DENSITY: f64 = 1e-4;

fn leading_soft_clip(cigar: &[CigarOp]) -> u32 {
    for &op in cigar {
        match op.kind() {
            CigarKind::HardClip | CigarKind::Pad => {}
            CigarKind::SoftClip => return op.len(),
            _ => return 0,
        }
    }
    0
}

fn trailing_soft_clip(cigar: &[CigarOp]) -> u32 {
    for &op in cigar.iter().rev() {
        match op.kind() {
            CigarKind::HardClip | CigarKind::Pad => {}
            CigarKind::SoftClip => return op.len(),
            _ => return 0,
        }
    }
    0
}

fn sanitize_qual_bytes(raw_qual: &[u8], seq_len: usize) -> Vec<u8> {
    if raw_qual.len() != seq_len || raw_qual.first() == Some(&0xFF) {
        return vec![DEFAULT_MISSING_QUAL; seq_len];
    }
    raw_qual
        .iter()
        .map(|&q| if q > 93 { DEFAULT_MISSING_QUAL } else { q })
        .collect()
}

/// Converts a decoded [`BamRecord`] into a clean-room [`RawReadRecord`] (`Opus I10`).
///
/// Never inspects simulator `tll:` read-name prefixes; `qname` is retained solely for
/// mate pairing, deterministic tie-breaking, and strict 7-field `Casava` optical coordinates.
#[must_use]
pub fn bam_record_to_raw(rec: &BamRecord) -> RawReadRecord {
    let pos0 = i64::from(rec.pos0);
    let end0 = if rec.ref_id < 0 || rec.pos0 < 0 {
        -1
    } else {
        i64::try_from(rec.reference_end0()).unwrap_or(pos0 + 1)
    };
    let illumina_coords = rec.illumina_coords().map(|fc| {
        (
            u32::from(fc.lane),
            fc.tile,
            i64::from(fc.x),
            i64::from(fc.y),
        )
    });

    RawReadRecord {
        qname: rec.qname.clone(),
        seq: rec.seq.clone(),
        qual: sanitize_qual_bytes(&rec.qual, rec.seq.len()),
        ref_id: rec.ref_id,
        pos0,
        end0,
        mapq: rec.mapq,
        flag: rec.flag,
        next_ref_id: rec.next_ref_id,
        next_pos0: i64::from(rec.next_pos0),
        tlen: rec.tlen,
        hp: rec.hp,
        rq: rec.rq,
        cpg_meth: rec.mean_cpg_methylation,
        has_sa: rec.has_sa,
        lead_soft_clip: leading_soft_clip(&rec.cigar),
        trail_soft_clip: trailing_soft_clip(&rec.cigar),
        cigar_ops: rec.cigar.iter().map(|op| op.raw()).collect(),
        illumina_coords,
    }
}

/// Maps human contig aliases (`chr1..22,X,Y,M/MT`, `1..22,X,Y,MT`, `NC_000001..24,NC_012920`)
/// onto canonical IDs (`1..=22` autosomes, `23` `X`, `24` `Y`, `25` `MT`).
#[must_use]
pub fn canonical_human_contig_id(name: &str) -> Option<u8> {
    let base = name.split('.').next().unwrap_or(name);
    if let Some(nc_num) = base
        .strip_prefix("NC_")
        .or_else(|| base.strip_prefix("nc_"))
    {
        return match nc_num.parse::<u32>().ok()? {
            n @ 1..=22 => u8::try_from(n).ok(),
            23 => Some(23),
            24 => Some(24),
            12_920 => Some(25),
            _ => None,
        };
    }
    let stripped = name
        .strip_prefix("chr")
        .or_else(|| name.strip_prefix("CHR"))
        .unwrap_or(name);
    if stripped.eq_ignore_ascii_case("X") {
        return Some(23);
    }
    if stripped.eq_ignore_ascii_case("Y") {
        return Some(24);
    }
    if stripped.eq_ignore_ascii_case("M") || stripped.eq_ignore_ascii_case("MT") {
        return Some(25);
    }
    if !stripped.starts_with('0')
        && let Ok(num) = stripped.parse::<u8>()
        && (1..=22).contains(&num)
    {
        return Some(num);
    }
    None
}

/// Resolves `chrom` against `fasta` (exact match first, then canonical human contig alias).
#[must_use]
pub fn resolve_fasta_contig_name<'a>(fasta: &'a IndexedFasta, chrom: &str) -> Option<&'a str> {
    if fasta.contig_len(chrom).is_some() {
        return fasta
            .contig_names()
            .iter()
            .find(|c| c.as_str() == chrom)
            .map(String::as_str);
    }
    let cid = canonical_human_contig_id(chrom)?;
    fasta
        .contig_names()
        .iter()
        .find(|c| canonical_human_contig_id(c) == Some(cid))
        .map(String::as_str)
}

/// Resolves `chrom` against a `BAM` header (exact match first, then canonical human contig alias).
#[must_use]
pub fn resolve_bam_contig_id(header: &BamHeader, chrom: &str) -> Option<usize> {
    if let Some(id) = header.contig_id(chrom) {
        return Some(id);
    }
    let cid = canonical_human_contig_id(chrom)?;
    header
        .contigs()
        .iter()
        .position(|c| canonical_human_contig_id(&c.name) == Some(cid))
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum ContigRole {
    Autosome,
    ChrX,
    ChrY,
    Other,
}

fn classify_contig_name(name: &str) -> ContigRole {
    match canonical_human_contig_id(name) {
        Some(1..=22) => ContigRole::Autosome,
        Some(23) => ContigRole::ChrX,
        Some(24) => ContigRole::ChrY,
        _ => ContigRole::Other,
    }
}

/// Maps [`BamHeader::platform_hint`] (`"ont"`, `"hifi"`, `"pacbio"`, `"sr"`) to [`TechMode`].
#[must_use]
pub fn platform_hint_from_header(header: &BamHeader) -> Option<TechMode> {
    match header.platform_hint()? {
        "ont" => Some(TechMode::Ont),
        "hifi" => Some(TechMode::HiFi),
        "pacbio" => Some(TechMode::Clr),
        "sr" => Some(TechMode::ShortRead),
        _ => None,
    }
}

fn karyotype_from_sex_ratios(
    auto_bp: u64,
    auto_reads: u64,
    x_pair: (u64, u64),
    y_pair: (u64, u64),
) -> (Karyotype, bool) {
    if auto_bp == 0 || auto_reads < 50 {
        return (Karyotype::Xx, true);
    }
    let (x_bp, x_reads) = x_pair;
    let (y_bp, y_reads) = y_pair;
    if x_reads == 0 && y_reads == 0 {
        return (Karyotype::Xx, true);
    }
    let auto_dens = u64_to_f64(auto_reads) / u64_to_f64(auto_bp);
    if auto_dens < MIN_WGS_AUTO_READ_DENSITY {
        return (Karyotype::Xx, true);
    }
    let x_copies = if x_bp > 0 {
        2.0 * (u64_to_f64(x_reads) / u64_to_f64(x_bp)) / auto_dens
    } else {
        2.0
    };
    let y_copies = if y_bp > 0 {
        2.0 * (u64_to_f64(y_reads) / u64_to_f64(y_bp)) / auto_dens
    } else {
        0.0
    };
    let karyotype = if y_copies >= 0.35 {
        if y_copies >= 1.45 {
            Karyotype::Xyy
        } else if x_copies >= 1.45 {
            Karyotype::Xxy
        } else {
            Karyotype::Xy
        }
    } else if x_copies < 1.35 {
        Karyotype::X0
    } else if x_copies >= 2.55 {
        Karyotype::Xxx
    } else {
        Karyotype::Xx
    };
    (karyotype, false)
}

/// Infers `(karyotype, was_fallback)` from `.bai`/`.csi` per-contig mapped read counts,
/// returning `(Karyotype::Xx, true)` on sparse panels, window simulations, or single-contig `BAM`s.
#[must_use]
pub fn infer_sex_from_index_with_status(header: &BamHeader, index: &BamIndex) -> (Karyotype, bool) {
    let mut auto_bp = 0_u64;
    let mut auto_reads = 0_u64;
    let mut x_bp = 0_u64;
    let mut x_reads = 0_u64;
    let mut y_bp = 0_u64;
    let mut y_reads = 0_u64;

    for (ref_id, contig) in header.contigs().iter().enumerate() {
        let Some(meta) = index.ref_metadata(ref_id) else {
            continue;
        };
        if meta.mapped_count == 0 {
            continue;
        }
        match classify_contig_name(&contig.name) {
            ContigRole::Autosome => {
                auto_bp += contig.len;
                auto_reads += meta.mapped_count;
            }
            ContigRole::ChrX => {
                x_bp += contig.len;
                x_reads += meta.mapped_count;
            }
            ContigRole::ChrY => {
                y_bp += contig.len;
                y_reads += meta.mapped_count;
            }
            ContigRole::Other => {}
        }
    }
    karyotype_from_sex_ratios(auto_bp, auto_reads, (x_bp, x_reads), (y_bp, y_reads))
}

/// Infers sample sex karyotype from `.bai`/`.csi` per-contig mapped read counts (`Opus` sex ploidy),
/// falling back cleanly to [`Karyotype::Xx`] on region-only or single-contig `BAM`s.
#[must_use]
pub fn infer_sex_from_index(header: &BamHeader, index: &BamIndex) -> Karyotype {
    infer_sex_from_index_with_status(header, index).0
}

/// Renames paralogs to `FASTA` contig names, rejecting unknown contigs and out-of-bounds spans.
fn resolve_paralogs(fasta: &IndexedFasta, paralogs: &mut [GenomicInterval]) -> Result<(), IoError> {
    for par in paralogs {
        let pc = resolve_fasta_contig_name(fasta, &par.chrom)
            .ok_or_else(|| IoError::MissingContig(par.chrom.clone()))?;
        let contig_len = fasta
            .contig_len(pc)
            .ok_or_else(|| IoError::MissingContig(par.chrom.clone()))?;
        if par.end > contig_len || par.start0 >= par.end {
            return Err(IoError::RangeOutOfBounds {
                contig: pc.to_owned(),
                start0: par.start0,
                end: par.end,
                contig_len,
            });
        }
        par.chrom = pc.to_owned();
    }
    Ok(())
}

/// Resolves any unpopulated `ReferenceGap` segments in `locus` and extracts its clamped
/// reference flank window [`LocusRefContext`] via `pread` on `fasta`.
pub fn resolve_locus_and_context(
    locus: &LocusSpec,
    fasta: &IndexedFasta,
    tech_hint: TechMode,
) -> Result<(LocusSpec, LocusRefContext), IoError> {
    let fa_chrom = resolve_fasta_contig_name(fasta, &locus.chrom)
        .ok_or_else(|| IoError::MissingContig(locus.chrom.clone()))?
        .to_owned();
    let contig_len = fasta
        .contig_len(&fa_chrom)
        .ok_or_else(|| IoError::MissingContig(locus.chrom.clone()))?;
    if locus.end > contig_len {
        return Err(IoError::RangeOutOfBounds {
            contig: fa_chrom,
            start0: locus.start0,
            end: locus.end,
            contig_len,
        });
    }

    let mut resolved = locus.clone();
    resolved.chrom = fa_chrom;
    resolve_paralogs(fasta, &mut resolved.paralogs)?;
    for branch in &mut resolved.branches {
        for seg in &mut branch.segments {
            if let CompiledSegment::ReferenceGap {
                start0,
                end,
                resolved_seq,
                ..
            } = seg
                && resolved_seq.is_empty()
                && *start0 < *end
            {
                *resolved_seq = fasta.fetch_slice(&resolved.chrom, *start0, *end)?;
            }
        }
    }

    let target_flank = match tech_hint {
        TechMode::ShortRead => resolved.flank_bp.clamp(1_000, SHORT_FLANK_MAX_BP),
        TechMode::Auto | TechMode::HiFi | TechMode::Ont | TechMode::Clr => resolved
            .flank_bp
            .clamp(LONG_FLANK_DEFAULT_BP, LONG_FLANK_MAX_BP),
    };
    let win_start0 = resolved.start0.saturating_sub(target_flank);
    let win_end0 = resolved.end.saturating_add(target_flank).min(contig_len);
    let ref_window = fasta.fetch_slice(&resolved.chrom, win_start0, win_end0)?;
    let ref_ctx = LocusRefContext::from_window(&resolved, win_start0, &ref_window)?;
    Ok((resolved, ref_ctx))
}

#[cfg(test)]
mod tests {
    use tralala_core::catalog::parse_trgt_catalog;

    use super::*;

    #[test]
    fn paralogs_on_unknown_contigs_or_past_contig_end_are_rejected() {
        let dir = std::env::temp_dir().join(format!("tralala_par_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("par.fa");
        let seq = b"CAG".repeat(100);
        std::fs::write(&fa, [b">chr1\n".as_slice(), &seq, b"\n"].concat()).unwrap();
        std::fs::write(dir.join("par.fa.fai"), "chr1\t300\t6\t300\t301\n").unwrap();
        let fasta = IndexedFasta::open(&fa).unwrap();
        let mut locus = parse_trgt_catalog("chr1\t100\t130\tID=L;MOTIFS=CAG;STRUC=(CAG)n\n")
            .unwrap()
            .remove(0);
        let paralog = |chrom: &str, start0, end| GenomicInterval {
            chrom: chrom.to_owned(),
            start0,
            end,
            note: None,
        };

        locus.paralogs = vec![paralog("1", 200, 250)];
        let (resolved, _) = resolve_locus_and_context(&locus, &fasta, TechMode::ShortRead).unwrap();
        assert_eq!(resolved.paralogs[0].chrom, "chr1");

        locus.paralogs = vec![paralog("chr9", 200, 250)];
        let res = resolve_locus_and_context(&locus, &fasta, TechMode::ShortRead);
        assert!(matches!(res, Err(IoError::MissingContig(_))), "{res:?}");
        locus.paralogs = vec![paralog("chr1", 250, 400)];
        let res = resolve_locus_and_context(&locus, &fasta, TechMode::ShortRead);
        assert!(
            matches!(res, Err(IoError::RangeOutOfBounds { .. })),
            "{res:?}"
        );
        let _ = std::fs::remove_dir_all(&dir);
    }
}
