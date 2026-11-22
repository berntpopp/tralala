//! Test fixtures: the shipped packs (`packs/`) as loci.

use tralala_core::catalog::{LocusSpec, load_pack_json};

fn dir() -> std::path::PathBuf {
    std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../packs")
}

/// The loci of the packs named `ids`.
pub(crate) fn packs(ids: &[&str]) -> Vec<LocusSpec> {
    let load = |id: &&str| {
        let json = std::fs::read_to_string(dir().join(id).join("pack.json")).ok()?;
        load_pack_json(&json, "hg38").ok()
    };
    ids.iter().filter_map(load).collect()
}

/// Every shipped pack's locus, in pack-name order.
pub(crate) fn full_packs() -> Vec<LocusSpec> {
    let mut ids: Vec<String> = (std::fs::read_dir(dir()).into_iter().flatten().flatten())
        .map(|e| e.file_name().to_string_lossy().into_owned())
        .collect();
    ids.sort();
    packs(&ids.iter().map(String::as_str).collect::<Vec<_>>())
}
