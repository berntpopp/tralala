//! `BamRecord` to OS-free `RawReadRecord` conversion, karyotype inference, and `FASTA` context loading.

use std::sync::Arc;

use rayon::prelude::*;
pub use tralala_core::catalog::canonical_human_contig_id;
use tralala_core::catalog::{
    CompiledSegment, GenomicInterval, Karyotype, LocusSpec, SexInferenceParams,
};
use tralala_core::genotype::{
    HeldRead, LocusRefContext, MAX_PHRED, RawReadRecord, RefWindow, TechMode,
};
use tralala_core::num::u64_to_f64;

use crate::bai::BamIndex;
use crate::bam::{BamHeader, BamRecord, CigarKind, CigarOp};
use crate::error::IoError;
use crate::fasta::{IndexedFasta, plan_fasta_slabs};
use crate::harvest::par_copy;

const DEFAULT_MISSING_QUAL: u8 = 30;
const SHORT_FLANK_MAX_BP: u64 = 3_000;
const LONG_FLANK_DEFAULT_BP: u64 = 20_000;
/// Phasing reads +/-20 kb (`FLANK_PILEUP_RADIUS_BP`); larger pack values only cost memory.
const LONG_FLANK_MAX_BP: u64 = 50_000;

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
        .map(|&q| {
            if q > MAX_PHRED {
                DEFAULT_MISSING_QUAL
            } else {
                q
            }
        })
        .collect()
}

/// Packs a decoded [`BamRecord`] directly into a [`HeldRead`] without intermediate
/// [`RawReadRecord`] `Vec` allocations; byte-identical (`PartialEq`) to
/// `HeldRead::new(bam_record_to_raw(rec))`.
#[must_use]
pub fn bam_record_to_held(rec: &BamRecord) -> HeldRead {
    let pos0 = i64::from(rec.pos0);
    let end0 = if rec.ref_id < 0 || rec.pos0 < 0 {
        -1
    } else {
        i64::try_from(rec.reference_end0()).unwrap_or(pos0 + 1)
    };
    HeldRead::from_slices(
        (&rec.qname, &rec.seq, &rec.qual, true),
        (
            rec.ref_id,
            pos0,
            end0,
            rec.next_ref_id,
            i64::from(rec.next_pos0),
            rec.tlen,
        ),
        (
            rec.flag,
            rec.mapq,
            rec.has_sa,
            false,
            leading_soft_clip(&rec.cigar),
            trailing_soft_clip(&rec.cigar),
        ),
        (rec.hp, rec.rq, rec.mean_cpg_methylation),
        rec.cigar.iter().map(|op| op.raw()),
    )
    .with_phase_set(rec.ps)
}

/// Converts a decoded [`BamRecord`] into a [`RawReadRecord`].
///
/// Never inspects simulator `tll:` read-name prefixes; `qname` is retained solely for
/// mate pairing and deterministic tie-breaking.
#[must_use]
pub fn bam_record_to_raw(rec: &BamRecord) -> RawReadRecord {
    let pos0 = i64::from(rec.pos0);
    let end0 = if rec.ref_id < 0 || rec.pos0 < 0 {
        -1
    } else {
        i64::try_from(rec.reference_end0()).unwrap_or(pos0 + 1)
    };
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
        off_target: false,
    }
}

/// Resolves `chrom` against `fasta` (exact match first, then canonical human contig alias).
#[must_use]
pub fn resolve_fasta_contig_name<'a>(fasta: &'a IndexedFasta, chrom: &str) -> Option<&'a str> {
    if let Some(rec) = fasta.fai().record(chrom) {
        return Some(rec.name.as_str());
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

/// Reads per bp of a `(bp, reads)` count, `0` on an empty contig.
fn density((bp, reads): (u64, u64)) -> f64 {
    if bp == 0 {
        0.0
    } else {
        u64_to_f64(reads) / u64_to_f64(bp)
    }
}

/// Summed `(bp, reads)` over `chr1..22`.
fn pooled(autosomes: &[(u64, u64); 22]) -> (u64, u64) {
    autosomes
        .iter()
        .fold((0, 0), |(b, r), &(cb, cr)| (b + cb, r + cr))
}

/// `true` when `chr1..22` coverage looks whole-genome: every autosome has reads, densities agree
/// within `max_autosome_density_ratio`, and the pooled density clears the sparse-`BAM` floor.
fn autosomes_look_wgs(autosomes: &[(u64, u64); 22], p: &SexInferenceParams) -> bool {
    let (lo, hi) = autosomes
        .iter()
        .fold((f64::INFINITY, 0.0_f64), |(lo, hi), &c| {
            (lo.min(density(c)), hi.max(density(c)))
        });
    let pool = pooled(autosomes);
    pool.1 >= p.min_autosome_reads
        && density(pool) >= p.min_autosome_read_density
        && lo > 0.0
        && hi <= p.max_autosome_density_ratio * lo
}

fn karyotype_from_copies(x_copies: f64, y_copies: f64, p: &SexInferenceParams) -> Karyotype {
    if y_copies >= p.y_present_copies {
        if y_copies >= p.y_gain_copies {
            Karyotype::Xyy
        } else if x_copies >= p.x_gain_with_y_copies {
            Karyotype::Xxy
        } else {
            Karyotype::Xy
        }
    } else if x_copies < p.x_loss_copies {
        Karyotype::X0
    } else if x_copies >= p.x_gain_copies {
        Karyotype::Xxx
    } else {
        Karyotype::Xx
    }
}

/// Per-contig `(bp, mapped_reads)` index counts of `chr1..22`, `X` and `Y` (`--sex auto` input).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SexIndexCounts {
    /// `chr1..22`, in order.
    pub autosomes: [(u64, u64); 22],
    /// `chrX`.
    pub x: (u64, u64),
    /// `chrY`.
    pub y: (u64, u64),
}

impl SexIndexCounts {
    /// Infers `(karyotype, was_fallback)` under `p`: `(Karyotype::Xx, true)` unless coverage is
    /// whole-genome-like.
    #[must_use]
    pub fn infer(&self, p: &SexInferenceParams) -> (Karyotype, bool) {
        let (autosomes, x, y) = (&self.autosomes, self.x, self.y);
        if !autosomes_look_wgs(autosomes, p) || (x.1 == 0 && y.1 == 0) {
            return (Karyotype::Xx, true);
        }
        let auto_dens = density(pooled(autosomes));
        // No `X` reads at all (e.g. `X` absent from the index) keeps the diploid default.
        let x_copies = if x.1 > 0 {
            2.0 * density(x) / auto_dens
        } else {
            2.0
        };
        let y_copies = 2.0 * density(y) / auto_dens;
        (karyotype_from_copies(x_copies, y_copies, p), false)
    }

    /// `(X, Y)` reads per bp over pooled `chr1..22` (`0.5, ~0.5` male, `1.0, 0.0` female);
    /// `None` without autosome reads.
    #[must_use]
    pub fn auto_ratios(&self) -> Option<(f64, f64)> {
        let auto_dens = density(pooled(&self.autosomes));
        (auto_dens > 0.0).then(|| (density(self.x) / auto_dens, density(self.y) / auto_dens))
    }
}

/// Sums `.bai`/`.csi` per-contig mapped read counts onto `chr1..22`, `X`, `Y` (aliases resolved).
#[must_use]
pub fn sex_index_counts(header: &BamHeader, index: &BamIndex) -> SexIndexCounts {
    let mut c = SexIndexCounts {
        autosomes: [(0, 0); 22],
        x: (0, 0),
        y: (0, 0),
    };
    for (ref_id, contig) in header.contigs().iter().enumerate() {
        let reads = index.ref_metadata(ref_id).map_or(0, |m| m.mapped_count);
        let slot = match canonical_human_contig_id(&contig.name) {
            Some(n @ 1..=22) => &mut c.autosomes[usize::from(n - 1)],
            Some(23) => &mut c.x,
            Some(24) => &mut c.y,
            _ => continue,
        };
        slot.0 += contig.len;
        slot.1 += reads;
    }
    c
}

/// Infers `(karyotype, was_fallback)` from `.bai`/`.csi` per-contig mapped read counts with the
/// default [`SexInferenceParams`], returning `(Karyotype::Xx, true)` unless coverage is
/// whole-genome-like (panels, WES, window simulations, and single-contig `BAM`s fall back).
#[must_use]
pub fn infer_sex_from_index_with_status(header: &BamHeader, index: &BamIndex) -> (Karyotype, bool) {
    sex_index_counts(header, index).infer(&SexInferenceParams::default())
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

fn target_flank_bp(locus: &LocusSpec, tech_hint: TechMode) -> u64 {
    match tech_hint {
        TechMode::ShortRead => locus.flank_bp.clamp(1_000, SHORT_FLANK_MAX_BP),
        TechMode::Auto | TechMode::HiFi | TechMode::Ont | TechMode::Clr => locus
            .flank_bp
            .clamp(LONG_FLANK_DEFAULT_BP, LONG_FLANK_MAX_BP),
    }
}

/// Resolves contig name, bounds, `chrom_class`, paralogs, and reference window bounds for one locus.
fn resolve_locus_meta(
    locus: &LocusSpec,
    fasta: &IndexedFasta,
    tech_hint: TechMode,
) -> Result<(LocusSpec, usize, u64, u64), IoError> {
    let fa_chrom = resolve_fasta_contig_name(fasta, &locus.chrom)
        .ok_or_else(|| IoError::MissingContig(locus.chrom.clone()))?
        .to_owned();
    let contig_idx = fasta
        .fai()
        .contig_index(&fa_chrom)
        .ok_or_else(|| IoError::MissingContig(locus.chrom.clone()))?;
    let contig_len = fasta.fai().records()[contig_idx].len;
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
    let span = (locus.start0, locus.end);
    resolved.chrom_class = par_copy::chrom_class(fasta, locus.chrom_class, span, contig_len)?;
    resolve_paralogs(fasta, &mut resolved.paralogs)?;
    let flank = target_flank_bp(&resolved, tech_hint);
    let win_start0 = resolved.start0.saturating_sub(flank);
    let win_end0 = resolved.end.saturating_add(flank).min(contig_len);
    Ok((resolved, contig_idx, win_start0, win_end0))
}

/// Populates any empty `ReferenceGap` segments, slicing from `ref_window` when covered.
fn resolve_gaps_from_window(
    resolved: &mut LocusSpec,
    fasta: &IndexedFasta,
    win_start0: u64,
    ref_window: &RefWindow,
) -> Result<(), IoError> {
    let win_end0 = win_start0 + (ref_window.len() as u64);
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
                if *start0 >= win_start0 && *end <= win_end0 {
                    let s = usize::try_from(*start0 - win_start0).unwrap_or(0);
                    let e = usize::try_from(*end - win_start0).unwrap_or(0);
                    *resolved_seq = ref_window[s..e].to_vec();
                } else {
                    *resolved_seq = fasta.fetch_slice(&resolved.chrom, *start0, *end)?;
                }
            }
        }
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
    let (mut resolved, contig_idx, win_start0, win_end0) =
        resolve_locus_meta(locus, fasta, tech_hint)?;
    let slab = fasta.fetch_shared_slice_by_idx(contig_idx, win_start0, win_end0)?;
    let len = slab.len();
    let ref_window = RefWindow::from_shared(slab, 0, len);
    resolve_gaps_from_window(&mut resolved, fasta, win_start0, &ref_window)?;
    let ref_ctx = LocusRefContext::from_shared_window(&resolved, win_start0, ref_window)?;
    Ok((resolved, ref_ctx))
}

/// Resolves every locus in `raw_loci` using coalesced `<= 4 MiB` shared `Arc<[u8]>` contig slabs,
/// preserving exact input locus order and eliminating redundant per-locus `pread`s and copies.
pub fn resolve_loci_with_slabs(
    raw_loci: &[LocusSpec],
    fasta: &IndexedFasta,
    tech_hint: TechMode,
) -> Result<(Vec<LocusSpec>, Vec<LocusRefContext>), IoError> {
    let metas: Vec<_> = raw_loci
        .par_iter()
        .map(|spec| resolve_locus_meta(spec, fasta, tech_hint))
        .collect();
    let mut specs = Vec::with_capacity(raw_loci.len());
    let mut reqs = Vec::with_capacity(raw_loci.len());
    for (idx, meta) in metas.into_iter().enumerate() {
        let (spec, cid, ws, we) = meta?;
        specs.push(spec);
        reqs.push((idx, cid, ws, we));
    }
    let plans = plan_fasta_slabs(&reqs);
    let fetched: Vec<Result<Arc<[u8]>, IoError>> = plans
        .par_iter()
        .map(|p| fasta.fetch_shared_slice_by_idx(p.contig_idx, p.start0, p.end0))
        .collect();
    let mut ref_contexts: Vec<Option<LocusRefContext>> = vec![None; raw_loci.len()];
    for (plan, slab_res) in plans.into_iter().zip(fetched) {
        let slab = slab_res?;
        for (idx, ws, we) in plan.members {
            let off_s = usize::try_from(ws - plan.start0).unwrap_or(0);
            let off_e = usize::try_from(we - plan.start0).unwrap_or(slab.len());
            let rw = RefWindow::from_shared(Arc::clone(&slab), off_s, off_e);
            resolve_gaps_from_window(&mut specs[idx], fasta, ws, &rw)?;
            ref_contexts[idx] = Some(LocusRefContext::from_shared_window(&specs[idx], ws, rw)?);
        }
    }
    let contexts: Result<Vec<LocusRefContext>, IoError> = ref_contexts
        .into_iter()
        .map(|c| c.ok_or_else(|| IoError::InvalidFasta("missing locus slab context".to_owned())))
        .collect();
    Ok((specs, contexts?))
}

/// Rejects a `BAM` aligned to another build than the `FASTA` (e.g. hg19 `chrM` vs `GRCh37` `MT`),
/// which name aliasing alone would silently pair, shifting every coordinate. Checks both primary
/// locus contigs and paralog contigs in O(1) per unique contig name.
pub(crate) fn check_bam_contig_lengths(
    header: &BamHeader,
    loci: &[LocusSpec],
    fasta: &IndexedFasta,
) -> Result<(), IoError> {
    let mut checked = rustc_hash::FxHashSet::default();
    for chrom in loci.iter().flat_map(|loc| {
        std::iter::once(loc.chrom.as_str()).chain(loc.paralogs.iter().map(|p| p.chrom.as_str()))
    }) {
        if !checked.insert(chrom) {
            continue;
        }
        let Some(ref_id) = resolve_bam_contig_id(header, chrom) else {
            continue;
        };
        let bam_len = header.contigs()[ref_id].len;
        if let Some(fasta_len) = fasta.contig_len(chrom)
            && fasta_len != bam_len
        {
            return Err(IoError::ContigLengthMismatch {
                contig: chrom.to_owned(),
                fasta_len,
                bam_len,
            });
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use crate::bam::{BamContig, encode_bam_header};
    use tralala_core::catalog::parse_trgt_catalog;

    use super::*;

    #[test]
    fn check_bam_contig_lengths_catches_paralog_mismatch() -> Result<(), Box<dyn std::error::Error>>
    {
        let dir = std::env::temp_dir().join(format!("tralala_parlen_{}", std::process::id()));
        std::fs::create_dir_all(&dir)?;
        let fa = dir.join("r.fa");
        let seq = b"ACGT".repeat(100);
        std::fs::write(
            &fa,
            [b">chr1\n".as_slice(), &seq, b"\n>chr2\n", &seq, b"\n"].concat(),
        )?;
        std::fs::write(
            dir.join("r.fa.fai"),
            "chr1\t400\t6\t400\t401\nchr2\t400\t413\t400\t401\n",
        )?;
        let fasta = IndexedFasta::open(&fa)?;
        let mut buf = Vec::new();
        encode_bam_header(
            &mut buf,
            "@HD\tVN:1.6\n",
            &[
                BamContig {
                    name: "chr1".to_owned(),
                    len: 400,
                },
                BamContig {
                    name: "chr2".to_owned(),
                    len: 500,
                },
            ],
        )?;
        let hdr = BamHeader::read_from(&mut buf.as_slice())?;
        let mut loc = parse_trgt_catalog("chr1\t10\t40\tID=L;MOTIFS=CAG;STRUC=(CAG)n\n")?.remove(0);
        assert!(check_bam_contig_lengths(&hdr, std::slice::from_ref(&loc), &fasta).is_ok());
        loc.paralogs.push(GenomicInterval {
            chrom: "chr2".to_owned(),
            start0: 10,
            end: 40,
            note: None,
        });
        assert!(matches!(
            check_bam_contig_lengths(&hdr, &[loc], &fasta),
            Err(IoError::ContigLengthMismatch { ref contig, fasta_len: 400, bam_len: 500 })
                if contig == "chr2"
        ));
        let _ = std::fs::remove_dir_all(&dir);
        Ok(())
    }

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

    /// #13: only the contig length tells the assembly, so only here can a chrX locus be known
    /// to be pseudoautosomal. The index claims `CHM13`'s chrX over the file's first 40 kb.
    #[test]
    fn pseudoautosomal_loci_are_told_by_the_contig_length() {
        use tralala_core::catalog::Karyotype;
        let dir = std::env::temp_dir().join(format!("tralala_psx_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        for (len, copies) in [(154_259_566_u64, 2), (40_000, 1)] {
            let fa = dir.join(format!("{len}.fa"));
            let seq = b"CAGT".repeat(10_000);
            std::fs::write(&fa, [b">chrX\n".as_slice(), &seq, b"\n"].concat()).unwrap();
            let fai = format!("chrX\t{len}\t6\t{len}\t{}\n", len + 1);
            std::fs::write(dir.join(format!("{len}.fa.fai")), fai).unwrap();
            let fasta = IndexedFasta::open(&fa).unwrap();
            let locus = parse_trgt_catalog("X\t12000\t12060\tID=L;MOTIFS=CAG;STRUC=(CAG)n\n")
                .unwrap()
                .remove(0);
            let (locus, _) = resolve_locus_and_context(&locus, &fasta, TechMode::Auto).unwrap();
            assert_eq!(locus.ploidy_for_sex(Karyotype::Xy), copies, "{len}");
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }

    fn random_qual(rng: &mut tralala_core::rng::RngStream, len: usize) -> Vec<u8> {
        match rng.below(5) {
            0 => vec![0xFF; len],
            1 => Vec::new(),
            2 => vec![30; len.saturating_sub(1)],
            3 => (0..len)
                .map(|_| u8::try_from(rng.below(120)).unwrap_or(30))
                .collect(),
            _ => {
                let k = rng.below(4) + 1;
                (0..len)
                    .map(|_| u8::try_from(10 + rng.below(k) * 7).unwrap_or(20))
                    .collect()
            }
        }
    }

    fn random_bam_record(rng: &mut tralala_core::rng::RngStream, i: u32) -> BamRecord {
        const ALPHABETS: [&[u8]; 6] = [b"A", b"AC", b"CAG", b"ACGT", b"ACGTN", b""];
        const KINDS: [CigarKind; 5] = [
            CigarKind::Match,
            CigarKind::Ins,
            CigarKind::Del,
            CigarKind::SoftClip,
            CigarKind::HardClip,
        ];
        let alpha = ALPHABETS[usize::try_from(rng.below(6)).unwrap_or(0)];
        let len = if alpha.is_empty() {
            0
        } else {
            usize::try_from(rng.below(65)).unwrap_or(0)
        };
        let seq: Vec<u8> = (0..len)
            .map(|_| alpha[usize::try_from(rng.below(alpha.len() as u64)).unwrap_or(0)])
            .collect();
        let qual = random_qual(rng, len);
        let cigar = (0..usize::try_from(rng.below(4)).unwrap_or(0))
            .map(|_| {
                let kind = KINDS[usize::try_from(rng.below(5)).unwrap_or(0)];
                CigarOp::new(kind, u32::try_from(rng.below(30) + 1).unwrap_or(1)).unwrap()
            })
            .collect();
        let unmapped = rng.below(10) == 0;
        BamRecord {
            ref_id: if unmapped { -1 } else { 0 },
            pos0: if unmapped {
                -1
            } else {
                i32::try_from(rng.below(100_000)).unwrap_or(0)
            },
            mapq: u8::try_from(rng.below(61)).unwrap_or(60),
            flag: if unmapped {
                0x4
            } else {
                0x10 * u16::from(rng.below(2) == 1)
            },
            next_ref_id: if rng.below(2) == 0 { -1 } else { 0 },
            next_pos0: i32::try_from(rng.below(100_000)).unwrap_or(0),
            tlen: i32::try_from(rng.below(1000)).unwrap_or(0) - 500,
            qname: format!("r{i}").into_bytes(),
            cigar,
            seq,
            qual,
            hp: (rng.below(3) != 0).then(|| u8::try_from(rng.below(2) + 1).unwrap_or(1)),
            rq: (rng.below(3) == 0).then_some(0.99_f32),
            mean_cpg_methylation: (rng.below(3) == 0).then_some(0.75_f32),
            has_sa: rng.below(4) == 0,
            ..BamRecord::default()
        }
    }

    #[test]
    fn held_from_slices_matches_bam_record_to_raw_across_10k_reads() {
        let mut rng = tralala_core::rng::RngStream::new(0x5033_u64, "held_from_slices_10k");
        for i in 0..10_000_u32 {
            let rec = random_bam_record(&mut rng, i);
            assert_eq!(
                bam_record_to_held(&rec),
                HeldRead::new(bam_record_to_raw(&rec)),
                "mismatch on read {i}"
            );
        }
    }
}
