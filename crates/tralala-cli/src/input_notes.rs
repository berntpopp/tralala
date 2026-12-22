//! `call`'s warnings about its `--reads` inputs, on `stderr`.

use std::io::{self, Write as _};
use std::path::PathBuf;

use tralala_io::input_check::file_warnings;

/// Warns of a `--reads` file whose index is stale or whose end is missing.
pub(crate) fn warn_inputs(paths: &[PathBuf]) {
    let mut err = io::stderr().lock();
    for w in paths.iter().flat_map(|p| file_warnings(p)) {
        let _ = writeln!(err, "tralala: warning: {w}");
    }
}

/// Warns that the input's read groups name several samples: all their reads are one call set.
pub(crate) fn warn_samples(names: &[String], used: &str) {
    if names.len() > 1 {
        let _ = writeln!(
            io::stderr().lock(),
            "tralala: warning: the --reads header names {} samples (@RG SM: {}); their reads are called together as one sample, '{used}'",
            names.len(),
            names.join(", ")
        );
    }
}
