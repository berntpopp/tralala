//! A [`SampleProfile`] at rest between the passes of a run.
//!
//! One is held per locus of the catalogue. Unpacked it takes some 45 KB, nearly all of it insert
//! tables and a copy of the model parameters: gigabytes over 50,000 loci. Packed, the parameters
//! are shared between the loci that agree on them (they differ in a few fields at most), and only
//! the insert distribution is kept, which gives the other tables back bit for bit.

use std::sync::{Arc, Mutex, PoisonError};

use super::{AssayMode, InsertTables, PcrMode, SampleProfile, TechMode, cumulative_tables};
use crate::genotype::depth_temper::DepthTemperParams;
use crate::genotype::params::ShortModelParams;

/// The distinct model parameters of a batch of loci.
#[derive(Debug, Default)]
pub(crate) struct ParamPool(Mutex<Vec<Arc<ShortModelParams>>>);

impl ParamPool {
    /// Distinct values kept; a locus past them (none in practice) keeps its own copy.
    const MAX: usize = 32;

    /// Points `profile` at the pool's copy of its parameters, or adds them.
    pub(crate) fn share(&self, profile: &mut PackedProfile) {
        let mut pool = self.0.lock().unwrap_or_else(PoisonError::into_inner);
        if let Some(known) = pool.iter().find(|k| **k == profile.short_model) {
            profile.short_model = Arc::clone(known);
        } else if pool.len() < Self::MAX {
            pool.push(Arc::clone(&profile.short_model));
        }
    }
}

/// The fields of a [`SampleProfile`], the insert tables as the distribution alone.
#[derive(Debug, Clone)]
pub(crate) struct PackedProfile {
    pub(crate) assay: AssayMode,
    pub(crate) mean_read_len: f64,
    tech: TechMode,
    pcr: PcrMode,
    is_paired_end: bool,
    flank_depth: f64,
    rho: f64,
    dup_scale: f64,
    insert_mean: f64,
    insert_sd: f64,
    f99_insert: u64,
    max_insert: usize,
    gc_ratio: f64,
    gc_extrapolated: bool,
    tract_gc: Option<f64>,
    airr_flank_gc: Option<f64>,
    pure_pad_bp: [usize; 2],
    gc_profile_irr: bool,
    depth_tempered: Option<DepthTemperParams>,
    short_model: Arc<ShortModelParams>,
    pmf: Arc<[f64]>,
}

impl PackedProfile {
    pub(crate) fn new(p: &SampleProfile) -> Self {
        Self {
            assay: p.assay,
            mean_read_len: p.mean_read_len,
            tech: p.tech,
            pcr: p.pcr,
            is_paired_end: p.is_paired_end,
            flank_depth: p.flank_depth,
            rho: p.rho,
            dup_scale: p.dup_scale,
            insert_mean: p.insert_mean,
            insert_sd: p.insert_sd,
            f99_insert: p.f99_insert,
            max_insert: p.max_insert,
            gc_ratio: p.gc_ratio,
            gc_extrapolated: p.gc_extrapolated,
            tract_gc: p.tract_gc,
            airr_flank_gc: p.airr_flank_gc,
            pure_pad_bp: p.pure_pad_bp,
            gc_profile_irr: p.gc_profile_irr,
            depth_tempered: p.depth_tempered,
            short_model: Arc::new(p.short_model),
            pmf: p.insert.pmf.as_slice().into(),
        }
    }

    /// The profile as calibrated.
    pub(crate) fn unpack(&self) -> SampleProfile {
        let (cdf, first_moment) = cumulative_tables(&self.pmf);
        SampleProfile {
            assay: self.assay,
            mean_read_len: self.mean_read_len,
            tech: self.tech,
            pcr: self.pcr,
            is_paired_end: self.is_paired_end,
            flank_depth: self.flank_depth,
            rho: self.rho,
            dup_scale: self.dup_scale,
            insert_mean: self.insert_mean,
            insert_sd: self.insert_sd,
            f99_insert: self.f99_insert,
            max_insert: self.max_insert,
            gc_ratio: self.gc_ratio,
            gc_extrapolated: self.gc_extrapolated,
            tract_gc: self.tract_gc,
            airr_flank_gc: self.airr_flank_gc,
            pure_pad_bp: self.pure_pad_bp,
            gc_profile_irr: self.gc_profile_irr,
            depth_tempered: self.depth_tempered,
            short_model: *self.short_model,
            insert: Arc::new(InsertTables {
                pmf: self.pmf.to_vec(),
                cdf,
                first_moment,
            }),
        }
    }
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use super::{PackedProfile, ParamPool};
    use crate::catalog::parse_trgt_catalog;
    use crate::genotype::SampleProfile;
    use crate::genotype::types::{GenotypeConfig, LocusRefContext, RawReadRecord};

    /// Unpacking gives the profile back field for field, tables included, and loci of one run
    /// share their parameters.
    #[test]
    fn a_packed_profile_unpacks_unchanged() -> Result<(), Box<dyn std::error::Error>> {
        let locus =
            parse_trgt_catalog("chr1\t5000\t5030\tID=T;MOTIFS=CAG;STRUC=(CAG)n\n")?.remove(0);
        let window: Vec<u8> = (0..10_000_usize)
            .map(|i| b"ACGT"[(i * 7 + (i >> 2)) % 4])
            .collect();
        let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
        let reads: Vec<RawReadRecord> = (0..200_u16)
            .map(|k| RawReadRecord {
                seq: vec![b'A'; 150],
                pos0: i64::from(k) * 20,
                end0: i64::from(k) * 20 + 150,
                tlen: 300 + i32::from(k % 97),
                flag: 0x1 | 0x2 | 0x20 | 0x40,
                ..RawReadRecord::default()
            })
            .collect();
        let pool = ParamPool::default();
        let cfg = GenotypeConfig::default();
        let mut held = Vec::new();
        for n in [200, 90, 0] {
            let prof = SampleProfile::calibrate(&reads[..n], &locus, &ref_ctx, 2, &cfg);
            let mut packed = PackedProfile::new(&prof);
            pool.share(&mut packed);
            assert_eq!(packed.unpack(), prof, "{n} reads");
            held.push(packed);
        }
        assert!(Arc::ptr_eq(&held[0].short_model, &held[1].short_model));
        let mut other = held[0].unpack();
        other.short_model.min_anchor_bp += 1;
        let mut other = PackedProfile::new(&other);
        pool.share(&mut other);
        assert!(!Arc::ptr_eq(&held[0].short_model, &other.short_model));
        Ok(())
    }
}
