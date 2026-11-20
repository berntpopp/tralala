//! Embeds the git commit as `TRALALA_GIT_COMMIT` when built inside a git checkout; silent otherwise.
#![allow(
    clippy::print_stdout,
    reason = "cargo reads build-script directives from stdout"
)]

use std::process::Command;

/// Trimmed stdout of a successful `git` command.
fn git(args: &[&str]) -> Option<String> {
    let out = Command::new("git").args(args).output().ok()?;
    let text = String::from_utf8(out.stdout).ok()?;
    let text = text.trim();
    (out.status.success() && !text.is_empty()).then(|| text.to_owned())
}

fn main() {
    println!("cargo:rerun-if-changed=build.rs");
    let Some(commit) = git(&["rev-parse", "--short", "HEAD"]) else {
        return;
    };
    // Rebuild when HEAD moves: HEAD itself, and the branch ref it points to.
    let branch = git(&["symbolic-ref", "-q", "HEAD"]);
    let watched = [Some("HEAD".to_owned()), branch]
        .into_iter()
        .flatten()
        .filter_map(|r| git(&["rev-parse", "--git-path", &r]));
    for path in watched {
        println!("cargo:rerun-if-changed={path}");
    }
    println!("cargo:rustc-env=TRALALA_GIT_COMMIT={commit}");
}
