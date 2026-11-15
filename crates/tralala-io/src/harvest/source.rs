//! Indexed alignment input as the harvest paths need it: `BAM` + `BAI`/`CSI`, or `CRAM` + `CRAI`.

use tralala_core::catalog::Karyotype;

use crate::bam::{BamHeader, BamIndexedReader, BamRecord};
use crate::error::IoError;
use crate::harvest::bam_convert::infer_sex_from_index_with_status;

/// Region fetch, unplaced sweep and index metadata over one indexed alignment file.
pub(crate) trait IndexedAlignments {
    fn header(&self) -> &BamHeader;
    fn fetch_intervals_by_id(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
    ) -> Result<Vec<BamRecord>, IoError>;
    fn for_each_unplaced<F>(&mut self, on_record: F) -> Result<u64, IoError>
    where
        F: FnMut(&BamRecord) -> Result<(), IoError>;
    /// Unplaced record count when the index records it.
    fn unplaced_count(&self) -> Option<u64>;
    /// Sex from index read counts; `(Xx, true)` (a fallback) when the index has none.
    fn index_sex(&self) -> (Karyotype, bool);
}

impl IndexedAlignments for BamIndexedReader {
    fn header(&self) -> &BamHeader {
        Self::header(self)
    }
    fn fetch_intervals_by_id(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
    ) -> Result<Vec<BamRecord>, IoError> {
        Self::fetch_intervals_by_id(self, ref_id, intervals)
    }
    fn for_each_unplaced<F>(&mut self, on_record: F) -> Result<u64, IoError>
    where
        F: FnMut(&BamRecord) -> Result<(), IoError>,
    {
        Self::for_each_unplaced(self, on_record)
    }
    fn unplaced_count(&self) -> Option<u64> {
        self.index().unplaced_count()
    }
    fn index_sex(&self) -> (Karyotype, bool) {
        infer_sex_from_index_with_status(self.header(), self.index())
    }
}

#[cfg(feature = "cram")]
impl IndexedAlignments for crate::cram::CramIndexedReader {
    fn header(&self) -> &BamHeader {
        Self::header(self)
    }
    fn fetch_intervals_by_id(
        &mut self,
        ref_id: usize,
        intervals: &[(u64, u64)],
    ) -> Result<Vec<BamRecord>, IoError> {
        Self::fetch_intervals_by_id(self, ref_id, intervals)
    }
    fn for_each_unplaced<F>(&mut self, on_record: F) -> Result<u64, IoError>
    where
        F: FnMut(&BamRecord) -> Result<(), IoError>,
    {
        Self::for_each_unplaced(self, on_record)
    }
    fn unplaced_count(&self) -> Option<u64> {
        None
    }
    fn index_sex(&self) -> (Karyotype, bool) {
        (Karyotype::Xx, true)
    }
}
