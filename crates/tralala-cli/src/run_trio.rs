//! Execution engine for `tralala trio`.

use std::collections::BTreeMap;
use std::fs;
use std::io::Write;
use std::path::Path;

use serde_json::Value;
use tralala_core::trio::{
    TrioCallDoc, TrioPackMeta, analyze_trio, parse_call_json, write_trio_tsv,
};

use crate::cli_trio::TrioArgs;
use crate::output::{prepare_single, write_single};

fn read_member_json(path: &Path, role: &str) -> Result<TrioCallDoc, String> {
    let text = fs::read_to_string(path)
        .map_err(|e| format!("failed reading {role} JSON '{}': {e}", path.display()))?;
    parse_call_json(&text)
        .map_err(|e| format!("invalid {role} call JSON '{}': {e}", path.display()))
}

fn load_pack_meta(path: &Path) -> Result<BTreeMap<String, TrioPackMeta>, String> {
    if !path.exists() {
        return Err(format!("packs path '{}' does not exist", path.display()));
    }
    let files = if path.is_file() {
        vec![path.to_path_buf()]
    } else {
        crate::catalog::pack_files(path)?
    };
    let mut out = BTreeMap::new();
    for file in files {
        let Ok(text) = fs::read_to_string(&file) else {
            continue;
        };
        let Ok(v) = serde_json::from_str::<Value>(&text) else {
            continue;
        };
        let Some(id) = v.get("id").and_then(Value::as_str) else {
            continue;
        };
        let gene = v
            .pointer("/identity/gene")
            .and_then(Value::as_str)
            .map(str::to_owned);
        out.insert(id.to_owned(), TrioPackMeta { gene });
    }
    Ok(out)
}

/// Runs `tralala trio` on proband/mother/father `call --json` files, writing `TSV` to `args.tsv`
/// or `stdout_sink`.
pub(crate) fn run<W: Write>(args: &TrioArgs, stdout_sink: &mut W) -> Result<(), String> {
    let out = prepare_single(
        (
            "--proband, --mother, --father, or --packs",
            &[
                Some(&args.proband),
                Some(&args.mother),
                Some(&args.father),
                args.packs.as_ref(),
            ],
        ),
        args.tsv.as_deref(),
        "trio",
    )?;
    let proband = read_member_json(&args.proband, "proband")?;
    let mother = read_member_json(&args.mother, "mother")?;
    let father = read_member_json(&args.father, "father")?;
    let packs = match &args.packs {
        Some(p) => load_pack_meta(p)?,
        None => BTreeMap::new(),
    };
    let rows = analyze_trio(&proband, &mother, &father, &packs);
    write_single(out, stdout_sink, |w| {
        write_trio_tsv(w, &rows).map_err(|e| e.to_string())
    })
}
