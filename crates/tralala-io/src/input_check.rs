//! Checks of alignment files that warrant a warning, not an error (as `htslib` warns): an index
//! older than its file, and a file without its end marker. The caller prints them.

use std::fs::File;
use std::io::{Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};
use std::time::{SystemTime, UNIX_EPOCH};

use crate::bgzf::BGZF_EOF_BLOCK;

/// The end-of-file container of `CRAM` 3.x (specification §9).
const CRAM3_EOF: [u8; 38] = [
    0x0f, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0x00, 0x00, 0x00,
    0x00, 0x01, 0x00, 0x05, 0xbd, 0xd9, 0x4f, 0x00, 0x01, 0x00, 0x06, 0x06, 0x01, 0x00, 0x01, 0x00,
    0x01, 0x00, 0xee, 0x63, 0x01, 0x4b,
];
/// The end-of-file container of `CRAM` 2.1.
const CRAM21_EOF: [u8; 30] = [
    0x0b, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0x00, 0x00, 0x00,
    0x00, 0x01, 0x00, 0x00, 0x01, 0x00, 0x06, 0x06, 0x01, 0x00, 0x01, 0x00, 0x01, 0x00,
];

/// Warnings about the indexed `BAM` or `CRAM` at `path` (none for `-`, a file without an index or
/// one that cannot be read: opening it reports that).
///
/// A missing end marker is no error: the file is most likely cut short, and re-indexing it then
/// hides that, but some writers never add the marker.
#[must_use]
pub fn file_warnings(path: &Path) -> Vec<String> {
    let Some(index) = index_of(path) else {
        return Vec::new();
    };
    let mut out = Vec::new();
    if modified_secs(&index)
        .zip(modified_secs(path))
        .is_some_and(|(i, f)| i < f)
    {
        out.push(format!(
            "the index '{}' is older than '{}': if the file changed since, reads are missed; re-index it (samtools index)",
            index.display(),
            path.display()
        ));
    }
    if has_end_marker(path) == Some(false) {
        out.push(format!(
            "'{}' has no end-of-file marker: it is probably truncated, and loci past its end get no reads; check it (samtools quickcheck)",
            path.display()
        ));
    }
    out
}

fn is_cram(path: &Path) -> bool {
    path.extension()
        .is_some_and(|e| e.eq_ignore_ascii_case("cram"))
}

/// The index file the readers open for `path`: of several, the first that is not damaged.
#[must_use]
pub fn index_of(path: &Path) -> Option<PathBuf> {
    if is_cram(path) {
        return index_files(path).pop();
    }
    crate::bai::index_path(path)
}

/// Every index file beside the `BAM` or `CRAM` at `path` that the readers would look at.
#[must_use]
pub fn index_files(path: &Path) -> Vec<PathBuf> {
    if is_cram(path) {
        let mut crai = path.as_os_str().to_owned();
        crai.push(".crai");
        let crai = PathBuf::from(crai);
        return crai.is_file().then_some(crai).into_iter().collect();
    }
    crate::bai::existing_indexes(path)
}

/// Modification time in whole seconds, as `htslib` compares it: a copy that keeps times may
/// drop their fractions.
fn modified_secs(path: &Path) -> Option<u64> {
    let time: SystemTime = std::fs::metadata(path).ok()?.modified().ok()?;
    Some(time.duration_since(UNIX_EPOCH).map_or(0, |d| d.as_secs()))
}

/// Whether the file ends with its format's end marker (`None`: unreadable or a format without).
fn has_end_marker(path: &Path) -> Option<bool> {
    let mut file = File::open(path).ok()?;
    if !is_cram(path) {
        return ends_with(&mut file, &BGZF_EOF_BLOCK);
    }
    let mut def = [0_u8; 6];
    file.read_exact(&mut def).ok()?;
    match def {
        [b'C', b'R', b'A', b'M', 3, _] => ends_with(&mut file, &CRAM3_EOF),
        [b'C', b'R', b'A', b'M', 2, 1] => ends_with(&mut file, &CRAM21_EOF),
        _ => None,
    }
}

fn ends_with(file: &mut File, marker: &[u8]) -> Option<bool> {
    let len = file.metadata().ok()?.len();
    let Some(at) = len.checked_sub(marker.len() as u64) else {
        return Some(false);
    };
    file.seek(SeekFrom::Start(at)).ok()?;
    let mut tail = vec![0_u8; marker.len()];
    file.read_exact(&mut tail).ok()?;
    Some(tail == marker)
}

#[cfg(test)]
mod tests {
    use std::time::Duration;

    use super::*;

    type TestResult = std::io::Result<()>;

    fn at(path: &Path, secs: u64, nanos: u32) -> TestResult {
        let f = File::options().append(true).open(path)?;
        f.set_modified(UNIX_EPOCH + Duration::new(secs, nanos))
    }

    /// `(warnings, dir)` of a copy of `data` named `name` with an index named `index`, written
    /// at whole second `file` and `idx`.
    fn warnings(
        (name, index): (&str, &str),
        data: &[u8],
        (file, idx): (u64, u64),
    ) -> std::io::Result<Vec<String>> {
        use std::sync::atomic::{AtomicU64, Ordering};
        static NEXT: AtomicU64 = AtomicU64::new(0);
        let id = NEXT.fetch_add(1, Ordering::Relaxed);
        let dir =
            std::env::temp_dir().join(format!("tralala_input_check_{}_{id}", std::process::id()));
        std::fs::create_dir_all(&dir)?;
        std::fs::write(dir.join(name), data)?;
        std::fs::write(dir.join(index), b"x")?;
        at(&dir.join(name), file, 900)?;
        at(&dir.join(index), idx, 100)?;
        let out = file_warnings(&dir.join(name));
        std::fs::remove_dir_all(&dir)?;
        Ok(out)
    }

    #[test]
    fn an_index_older_than_its_file_warns_and_an_equal_time_does_not() -> TestResult {
        let bam = [&b"payload"[..], &BGZF_EOF_BLOCK].concat();
        for index in ["a.bam.bai", "a.bai", "a.bam.csi", "a.csi"] {
            let stale = warnings(("a.bam", index), &bam, (2_000, 1_000))?;
            assert_eq!(stale.len(), 1, "{index}: {stale:?}");
            assert!(stale[0].contains("is older than"), "{stale:?}");
            assert!(stale[0].contains(index), "{stale:?}");
        }
        // Same second, whatever the fractions; and a newer index.
        for times in [(2_000, 2_000), (2_000, 3_000)] {
            let ok = warnings(("a.bam", "a.bam.bai"), &bam, times)?;
            assert_eq!(ok, Vec::<String>::new());
        }
        let cram = [&b"CRAM\x03\x00"[..], &CRAM3_EOF].concat();
        let stale = warnings(("a.cram", "a.cram.crai"), &cram, (2_000, 1_000))?;
        assert_eq!(stale.len(), 1, "{stale:?}");
        Ok(())
    }

    #[test]
    fn a_file_without_its_end_marker_warns() -> TestResult {
        for data in [&b"payload without a marker, long enough"[..], b"short"] {
            let w = warnings(("a.bam", "a.bam.bai"), data, (1, 1))?;
            assert_eq!(w.len(), 1, "{w:?}");
            assert!(w[0].contains("no end-of-file marker"), "{w:?}");
        }
        let cut = [&b"CRAM\x03\x01"[..], &[7; 60]].concat();
        let w = warnings(("a.cram", "a.cram.crai"), &cut, (1, 1))?;
        assert_eq!(w.len(), 1, "{w:?}");
        // 2.0 has no marker.
        let old = [&b"CRAM\x02\x00"[..], &[7; 60]].concat();
        let w = warnings(("a.cram", "a.cram.crai"), &old, (1, 1))?;
        assert_eq!(w, Vec::<String>::new());
        Ok(())
    }

    #[test]
    fn the_samtools_written_fixtures_have_their_end_marker() {
        let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/lazy");
        for name in ["v0.cram", "v1.cram", "reads.bam"] {
            assert_eq!(has_end_marker(&dir.join(name)), Some(true), "{name}");
        }
    }

    #[test]
    fn stdin_missing_and_unindexed_files_have_no_warnings() {
        for p in ["-", "/nonexistent/a.bam", "/nonexistent/a.cram"] {
            assert_eq!(file_warnings(Path::new(p)), Vec::<String>::new());
        }
    }
}
