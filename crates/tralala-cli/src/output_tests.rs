use std::os::unix::fs::{PermissionsExt as _, symlink};
use std::sync::atomic::{AtomicUsize, Ordering};

use super::*;

/// A fresh directory, removed on drop.
struct Dir(PathBuf);

impl Dir {
    fn new() -> Self {
        static N: AtomicUsize = AtomicUsize::new(0);
        let n = N.fetch_add(1, Ordering::Relaxed);
        let d = std::env::temp_dir().join(format!("tralala_out_{}_{n}", std::process::id()));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(&d).unwrap();
        Self(d)
    }

    fn file(&self, name: &str, text: &str) -> PathBuf {
        let p = self.0.join(name);
        fs::write(&p, text).unwrap();
        p
    }

    fn names(&self) -> Vec<String> {
        let mut v: Vec<String> = fs::read_dir(&self.0)
            .unwrap()
            .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
            .collect();
        v.sort();
        v
    }
}

impl Drop for Dir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn put(path: &Path, text: &str) -> Result<(), String> {
    write_single(
        Output::prepare("VCF", Some(path))?,
        &mut Vec::new(),
        |w: &mut dyn Write| w.write_all(text.as_bytes()).map_err(|e| e.to_string()),
    )
}

#[test]
fn an_output_that_is_an_input_or_another_output_is_refused_through_links_too() {
    let d = Dir::new();
    let bam = d.file("s.bam", "reads");
    let sym = d.0.join("sym.vcf");
    symlink("s.bam", &sym).unwrap();
    let hard = d.0.join("hard.vcf");
    fs::hard_link(&bam, &hard).unwrap();
    let dotted = d.0.join(".").join("s.bam");
    for out in [&bam, &sym, &hard, &dotted] {
        let err = check_distinct(&[("--reads", &bam)], &[("--vcf", out)]).unwrap_err();
        assert!(
            err.contains("--vcf") && err.contains("--reads input"),
            "{err}"
        );
    }
    // A pack in a given pack directory.
    let pack = d.file("pack.json", "{}");
    let err = check_distinct(&[("--packs", &d.0)], &[("--json", &pack)]).unwrap_err();
    assert!(err.contains("--packs input"), "{err}");
    // Neither exists yet: the same new file, once through a dangling link.
    let new = d.0.join("new.vcf");
    let dangling = d.0.join("dangling.json");
    symlink("new.vcf", &dangling).unwrap();
    for other in [&new, &dangling] {
        let err = check_distinct(&[], &[("--vcf", &new), ("--json", other)]).unwrap_err();
        assert!(err.contains("--json and --vcf both write"), "{err}");
    }
    let json = d.0.join("new.json");
    check_distinct(&[("--reads", &bam)], &[("--vcf", &new), ("--json", &json)]).unwrap();
}

#[test]
fn devices_may_be_shared_and_are_written_in_place() {
    let null = Path::new("/dev/null");
    check_distinct(
        &[("--reads", null)],
        &[("--vcf", null), ("--json", null), ("--tsv", null)],
    )
    .unwrap();
    put(null, "x").unwrap();
    assert!(!fs::metadata(null).unwrap().is_file());
    let full = put(Path::new("/dev/full"), "x");
    assert!(full.is_err(), "{full:?}");
}

#[test]
fn a_finished_file_replaces_the_target_and_keeps_its_permissions_and_links() {
    let d = Dir::new();
    let old = d.file("out.vcf", "old");
    fs::set_permissions(&old, fs::Permissions::from_mode(0o640)).unwrap();
    let link = d.0.join("link.vcf");
    symlink("out.vcf", &link).unwrap();
    put(&link, "new").unwrap();
    assert_eq!(fs::read_to_string(&old).unwrap(), "new");
    assert_eq!(
        fs::metadata(&old).unwrap().permissions().mode() & 0o777,
        0o640
    );
    assert!(fs::symlink_metadata(&link).unwrap().is_symlink());
    assert_eq!(d.names(), ["link.vcf", "out.vcf"]);
}

#[test]
fn a_failed_write_leaves_the_old_file_and_no_temporary_one() {
    let d = Dir::new();
    let old = d.file("out.vcf", "old");
    let failed = write_single(
        Output::prepare("VCF", Some(&old)).unwrap(),
        &mut Vec::new(),
        |w: &mut dyn Write| {
            let _ = w.write_all(b"half");
            let _ = w.flush();
            Err("stop".to_owned())
        },
    );
    assert_eq!(failed, Err("stop".to_owned()));
    assert_eq!(fs::read_to_string(&old).unwrap(), "old");
    assert_eq!(d.names(), ["out.vcf"]);
}

#[test]
fn an_unwritable_target_is_found_before_any_work() {
    let d = Dir::new();
    let missing = d.0.join("no/such/out.vcf");
    let err = Output::prepare("VCF", Some(&missing)).unwrap_err();
    assert!(err.contains("failed creating VCF") && err.contains("no/such/out.vcf"));
    let err = Output::prepare("JSON", Some(&d.0)).unwrap_err();
    assert!(err.contains("directory"), "{err}");
    Output::prepare("TSV", Some(&d.0.join("fine.tsv"))).unwrap();
    assert_eq!(d.names(), Vec::<String>::new(), "a check leaves nothing");
}

#[test]
fn a_long_file_name_still_gets_a_temporary_one() {
    let d = Dir::new();
    let long = d.0.join(format!("{}.vcf", "a".repeat(250)));
    put(&long, "x").unwrap();
    assert_eq!(fs::read_to_string(&long).unwrap(), "x");
}

#[test]
fn a_path_that_names_a_directory_is_never_written_as_a_file() {
    let d = Dir::new();
    let link = d.0.join("link");
    symlink("results/", &link).unwrap();
    for name in ["results/", "results/.", "link"] {
        // Joined as text: `Path` treats `results` and `results/` as equal.
        let given = PathBuf::from(format!("{}/{name}", d.0.display()));
        let err = Output::prepare("VCF", Some(&given)).unwrap_err();
        assert!(err.contains("directory"), "{name}: {err}");
    }
    assert_eq!(d.names(), ["link"]);
}

#[test]
fn every_name_of_a_hard_linked_target_shows_the_new_text() {
    let d = Dir::new();
    let old = d.file("out.vcf", "an older, longer text");
    let other = d.0.join("published.vcf");
    fs::hard_link(&old, &other).unwrap();
    put(&old, "new").unwrap();
    for p in [&old, &other] {
        assert_eq!(fs::read_to_string(p).unwrap(), "new");
    }
    assert_eq!(fs::metadata(&old).unwrap().nlink(), 2);
}

/// Only root can give a file away, so elsewhere there is nothing to check.
#[test]
fn an_overwritten_file_keeps_its_owner() {
    let d = Dir::new();
    let old = d.file("out.vcf", "old");
    fs::set_permissions(&old, fs::Permissions::from_mode(0o640)).unwrap();
    if std::os::unix::fs::chown(&old, Some(1234), Some(4321)).is_err() {
        return;
    }
    put(&old, "new").unwrap();
    let m = fs::metadata(&old).unwrap();
    assert_eq!((m.uid(), m.gid(), m.mode() & 0o777), (1234, 4321, 0o640));
    assert_eq!(fs::read_to_string(&old).unwrap(), "new");
}
