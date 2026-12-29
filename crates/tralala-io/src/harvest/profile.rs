//! Catalog-free `BAM` library calibration and genome-wide `IRR` profiler (`tralala profile` / `calibrate`).

use std::collections::BTreeMap;
use std::io::{Read, Write};
use std::path::Path;

use rustc_hash::FxHashMap;
use tralala_core::catalog::Karyotype;
use tralala_core::num::{u64_to_f64, usize_to_f64};
use tralala_core::seq::canonical_motif;

use crate::bam::{BamIndexedReader, BamRecord, BamStreamReader};
use crate::error::IoError;
use crate::harvest::bam_convert::infer_sex_from_index;
use crate::harvest::pending::{PassAt, PendingMates, SortedPass, eviction_note};

const DENOVO_IRR_MIN_LEN: usize = 50;
const DENOVO_IRR_MIN_PURITY: f64 = 0.88;

/// Summary metrics and catalog-free `IRR` motif tallies produced by [`profile_bam_file`].
#[derive(Debug, Clone)]
pub struct BamIrrProfile {
    /// Sample identifier (`@RG SM:` or file stem).
    pub sample_name: String,
    /// Auto-inferred sex karyotype (`XX` fallback on sparse/single-contig `BAM`s).
    pub inferred_sex: Karyotype,
    /// Total primary non-QC-fail reads scanned.
    pub primary_reads: u64,
    /// Primary reads carrying `0x1` paired flag.
    pub paired_reads: u64,
    /// Primary reads carrying `0x400` duplicate flag.
    pub duplicate_reads: u64,
    /// Mean primary read length in bp.
    pub mean_read_len: f64,
    /// Mean positive `FR` template length (`TLEN`) in bp.
    pub insert_mean: f64,
    /// Standard deviation of positive `FR` template length (`TLEN`) in bp.
    pub insert_sd: f64,
    /// Per-canonical-motif `(single_irr_reads, paired_irr_fragments, anchored_irr_fragments)`.
    pub motif_counts: BTreeMap<String, (u64, u64, u64)>,
    /// What the user should know of the run (`stderr`, not the `TSV`).
    pub notes: Vec<String>,
}

fn detect_denovo_canonical_motif(seq: &[u8]) -> Option<Vec<u8>> {
    if seq.len() < DENOVO_IRR_MIN_LEN {
        return None;
    }
    let n = seq.len();
    for period in 1..=6 {
        let mut matches = 0_usize;
        for i in period..n {
            let a = seq[i];
            if a != b'N' && a == seq[i - period] {
                matches += 1;
            }
        }
        let purity = usize_to_f64(matches) / usize_to_f64(n - period);
        if purity >= DENOVO_IRR_MIN_PURITY
            && let Some(seed) = most_frequent_kmer(seq, period)
        {
            return Some(canonical_motif(seed));
        }
    }
    None
}

/// Most frequent `N`-free `k`-mer (ties -> lexicographically smallest), so an off-frame
/// leading base cannot pick the wrong rotation family.
fn most_frequent_kmer(seq: &[u8], k: usize) -> Option<&[u8]> {
    let mut counts: FxHashMap<&[u8], usize> = FxHashMap::default();
    for w in seq.windows(k).filter(|w| !w.contains(&b'N')) {
        *counts.entry(w).or_default() += 1;
    }
    counts
        .into_iter()
        .max_by(|a, b| a.1.cmp(&b.1).then_with(|| b.0.cmp(a.0)))
        .map(|(w, _)| w)
}

#[derive(Default)]
struct InsertRunningStats {
    count: u64,
    mean: f64,
    m2: f64,
}

impl InsertRunningStats {
    fn push(&mut self, val: f64) {
        self.count += 1;
        let delta = val - self.mean;
        self.mean += delta / u64_to_f64(self.count);
        let delta2 = val - self.mean;
        self.m2 += delta * delta2;
    }

    fn sd(&self) -> f64 {
        if self.count < 2 {
            50.0
        } else {
            (self.m2 / u64_to_f64(self.count - 1)).max(1.0).sqrt()
        }
    }
}

struct PendingMateInfo {
    is_mapped_hq: bool,
    motif: Option<Vec<u8>>,
}

#[derive(Default)]
struct ProfileAccum {
    primary_reads: u64,
    paired_reads: u64,
    duplicate_reads: u64,
    total_read_bp: u64,
    ins_stats: InsertRunningStats,
    pending: PendingMates<PendingMateInfo>,
    raw_motifs: BTreeMap<Vec<u8>, (u64, u64, u64)>,
}

impl ProfileAccum {
    fn observe_record(&mut self, rec: &BamRecord, pass: Option<PassAt>) {
        if (rec.flag & (0x100 | 0x200 | 0x800)) != 0 || rec.duplex_code() == Some(-1) {
            return;
        }
        self.primary_reads += 1;
        self.total_read_bp += rec.seq.len() as u64;
        let is_paired = (rec.flag & 0x1) != 0;
        if is_paired {
            self.paired_reads += 1;
        }
        if (rec.flag & 0x400) != 0 {
            self.duplicate_reads += 1;
            self.pending.remove(rec.qname.as_slice());
            return;
        }
        let is_unmapped = (rec.flag & 0x4) != 0;
        let mate_unmapped = (rec.flag & 0x8) != 0;
        if is_paired && !is_unmapped && !mate_unmapped && rec.tlen > 0 && rec.tlen <= 5_000 {
            self.ins_stats.push(f64::from(rec.tlen));
        }

        let motif = detect_denovo_canonical_motif(&rec.seq);
        if let Some(ref cm) = motif {
            self.raw_motifs.entry(cm.clone()).or_insert((0, 0, 0)).0 += 1;
        }
        if is_paired {
            let cur = PendingMateInfo {
                is_mapped_hq: !is_unmapped && rec.mapq >= 20,
                motif,
            };
            reconcile_profile_mate(
                (&rec.qname, pass),
                cur,
                &mut self.pending,
                &mut self.raw_motifs,
            );
        }
    }
}

fn profile_bam_stream<R: Read>(
    mut stream: BamStreamReader<R>,
    fallback_name: &str,
    inferred_sex: Karyotype,
) -> Result<BamIrrProfile, IoError> {
    let sample_name = stream
        .header()
        .sample_name()
        .map_or_else(|| fallback_name.to_owned(), str::to_owned);

    let mut acc = ProfileAccum::default();
    let mut rec = BamRecord::default();
    let mut pass = SortedPass::new(stream.header());
    while stream.read_record(&mut rec)? {
        let at = pass.advance(&rec);
        acc.observe_record(&rec, at);
    }

    let mean_read_len = if acc.primary_reads > 0 {
        u64_to_f64(acc.total_read_bp) / u64_to_f64(acc.primary_reads)
    } else {
        150.0
    };
    let insert_mean = if acc.ins_stats.count > 0 {
        acc.ins_stats.mean
    } else {
        400.0
    };
    let motif_counts = acc
        .raw_motifs
        .into_iter()
        .map(|(k, v)| (String::from_utf8_lossy(&k).into_owned(), v))
        .collect();

    Ok(BamIrrProfile {
        sample_name,
        inferred_sex,
        primary_reads: acc.primary_reads,
        paired_reads: acc.paired_reads,
        duplicate_reads: acc.duplicate_reads,
        mean_read_len,
        insert_mean,
        insert_sd: acc.ins_stats.sd(),
        motif_counts,
        notes: eviction_note(acc.pending.evicted()).into_iter().collect(),
    })
}

/// Scans `bam_path` sequentially (`'-'` for `stdin`) to compute library insert/read metrics and catalog-free `IRR` counts.
///
/// # Errors
/// No usable index among damaged ones (sex would be wrong), or an unreadable `BAM`.
pub fn profile_bam_file(bam_path: &Path) -> Result<BamIrrProfile, IoError> {
    if bam_path == Path::new("-") {
        let stdin = std::io::stdin();
        let stream = BamStreamReader::new(stdin.lock())?;
        return profile_bam_stream(stream, "stdin", Karyotype::Xx);
    }
    let (inferred_sex, note) = match BamIndexedReader::open(bam_path) {
        Ok(r) => {
            let note = r.index_note().map(str::to_owned);
            (infer_sex_from_index(r.header(), r.index()), note)
        }
        Err(IoError::MissingIndex(_)) => (Karyotype::Xx, Some(unindexed_note(bam_path))),
        Err(e) => return Err(e),
    };
    let stream = BamStreamReader::open(bam_path)?;
    let fallback_name = bam_path
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("sample");
    let mut profile = profile_bam_stream(stream, fallback_name, inferred_sex)?;
    profile.notes.extend(note);
    Ok(profile)
}

fn unindexed_note(bam_path: &Path) -> String {
    format!(
        "'{}' has no .bai or .csi index: inferred_sex is the XX default, not an inference",
        bam_path.display()
    )
}

fn reconcile_profile_mate(
    (qname, pass): (&[u8], Option<PassAt>),
    cur: PendingMateInfo,
    pending: &mut PendingMates<PendingMateInfo>,
    raw_motifs: &mut BTreeMap<Vec<u8>, (u64, u64, u64)>,
) {
    let Some(prev) = pending.remove(qname) else {
        if cur.motif.is_some() || cur.is_mapped_hq {
            pending.insert(qname, pass, cur);
        }
        return;
    };
    match (prev.motif, cur.motif) {
        (Some(m1), Some(m2)) if m1 == m2 => {
            raw_motifs.entry(m1).or_insert((0, 0, 0)).1 += 1;
        }
        (Some(m1), None) if cur.is_mapped_hq => {
            raw_motifs.entry(m1).or_insert((0, 0, 0)).2 += 1;
        }
        (None, Some(m2)) if prev.is_mapped_hq => {
            raw_motifs.entry(m2).or_insert((0, 0, 0)).2 += 1;
        }
        _ => {}
    }
}

/// Serializes a [`BamIrrProfile`] into deterministic header comments + per-motif `TSV` rows.
pub fn write_profile_tsv<W: Write>(writer: &mut W, prof: &BamIrrProfile) -> Result<(), IoError> {
    writeln!(writer, "#sample\t{}", prof.sample_name)?;
    writeln!(writer, "#inferred_sex\t{}", prof.inferred_sex.label())?;
    writeln!(writer, "#primary_reads\t{}", prof.primary_reads)?;
    writeln!(writer, "#paired_reads\t{}", prof.paired_reads)?;
    writeln!(writer, "#duplicate_reads\t{}", prof.duplicate_reads)?;
    writeln!(writer, "#mean_read_len\t{:.2}", prof.mean_read_len)?;
    writeln!(writer, "#insert_mean\t{:.2}", prof.insert_mean)?;
    writeln!(writer, "#insert_sd\t{:.2}", prof.insert_sd)?;
    writeln!(
        writer,
        "canonical_motif\tsingle_irr_reads\tpaired_irr_fragments\tanchored_irr_fragments"
    )?;
    for (motif, &(single, paired, anchored)) in &prof.motif_counts {
        writeln!(writer, "{motif}\t{single}\t{paired}\t{anchored}")?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::detect_denovo_canonical_motif;

    #[test]
    fn denovo_motif_ignores_a_leading_off_frame_base() {
        let mut read = b"T".to_vec();
        read.extend(b"CAG".repeat(20));
        assert_eq!(detect_denovo_canonical_motif(&read), Some(b"AGC".to_vec()));
        let mut n_lead = b"N".to_vec();
        n_lead.extend(b"CAG".repeat(20));
        assert_eq!(
            detect_denovo_canonical_motif(&n_lead),
            Some(b"AGC".to_vec())
        );
    }
}
