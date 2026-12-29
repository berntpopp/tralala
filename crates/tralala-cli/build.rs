//! Embeds the git commit as `TRALALA_GIT_COMMIT` when built inside a git checkout, with `-dirty`
//! when the crates' sources or manifests differ from that commit; silent otherwise.
#![allow(
    clippy::print_stdout,
    reason = "cargo reads build-script directives from stdout"
)]

use std::process::Command;

/// What the binary is built from, besides the locked dependencies: its git pathspecs.
const SOURCES: [&str; 5] = [
    ":(top,glob)crates/*/src/**",
    ":(top,glob)crates/*/Cargo.toml",
    ":(top,glob)crates/*/build.rs",
    ":(top)Cargo.toml",
    ":(top)Cargo.lock",
];

/// Trimmed stdout of a successful `git` command; `None` when it fails or prints nothing.
fn git(args: &[&str]) -> Option<String> {
    let out = Command::new("git").args(args).output().ok()?;
    let text = String::from_utf8(out.stdout).ok()?;
    let text = text.trim();
    (out.status.success() && !text.is_empty()).then(|| text.to_owned())
}

/// Reruns this script when a file under [`SOURCES`] changes: the build recompiles then anyway.
fn watch_sources() {
    let crates = std::fs::read_dir("..").into_iter().flatten().flatten();
    // A path that does not exist would rerun the script on every build.
    for path in crates.map(|c| c.path()).filter(|p| p.join("src").is_dir()) {
        println!("cargo:rerun-if-changed={}", path.join("src").display());
        println!(
            "cargo:rerun-if-changed={}",
            path.join("Cargo.toml").display()
        );
    }
    println!("cargo:rerun-if-changed=../../Cargo.toml");
    println!("cargo:rerun-if-changed=../../Cargo.lock");
}

fn main() {
    println!("cargo:rerun-if-changed=build.rs");
    let Some(commit) = git(&["rev-parse", "--short", "HEAD"]) else {
        return;
    };
    watch_sources();
    // Rebuild when HEAD moves: HEAD itself, and the branch ref it points to.
    let branch = git(&["symbolic-ref", "-q", "HEAD"]);
    let watched = [Some("HEAD".to_owned()), branch]
        .into_iter()
        .flatten()
        .filter_map(|r| git(&["rev-parse", "--git-path", &r]));
    for path in watched {
        println!("cargo:rerun-if-changed={path}");
    }
    let status = ["status", "--porcelain", "--untracked-files=no", "--"];
    let dirty = git(&[&status[..], &SOURCES[..]].concat()).map_or("", |_| "-dirty");
    println!("cargo:rustc-env=TRALALA_GIT_COMMIT={commit}{dirty}");
}
