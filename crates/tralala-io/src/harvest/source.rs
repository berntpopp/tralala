//! Indexed alignment input as the harvest paths need it: `BAM` + `BAI`/`CSI`, or `CRAM` + `CRAI`.

use crate::bam::{BamHeader, BamIndexedReader, BamRecord};
use crate::error::IoError;
use crate::harvest::bam_convert::{SexIndexCounts, sex_index_counts};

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
    /// Per-contig index read counts for sex inference; `None` when the index has none.
    fn index_sex_counts(&self) -> Option<SexIndexCounts>;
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
    fn index_sex_counts(&self) -> Option<SexIndexCounts> {
        Some(sex_index_counts(self.header(), self.index()))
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
    fn index_sex_counts(&self) -> Option<SexIndexCounts> {
        None
    }
}
