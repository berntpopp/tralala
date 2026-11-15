//! Default reference sink tracts for `call`: bundled per build, picked by the FASTA's chr1 length.

use std::fs;
use std::path::Path;

use tralala_io::harvest::{SinkTract, ref_sinks::parse_sink_bed};

/// `(build, chr1 length, sink BED from scripts/gen-sinks.sh)`; a header-only BED means no sinks.
const BUNDLED: [(&str, u64, &str); 3] = [
    (
        "hg38",
        248_956_422,
        include_str!("../resources/sinks/hg38.bed"),
    ),
    (
        "hg19",
        249_250_621,
        include_str!("../resources/sinks/hg19.bed"),
    ),
    (
        "t2t",
        248_387_328,
        include_str!("../resources/sinks/t2t.bed"),
    ),
];

/// The bundled build whose chr1 (or `1`) is `chr1_len` long.
pub(crate) fn detect_build(chr1_len: Option<u64>) -> Option<&'static str> {
    let len = chr1_len?;
    BUNDLED.iter().find(|b| b.1 == len).map(|b| b.0)
}

/// Sink tracts and their `##tralala_sinks=` label: `--no-irr-sinks` (`off`) beats
/// `--irr-sinks` (`file:<path>`), which beats the detected build's bundled BED
/// (`bundled:<build>`, or `none:<build>` / `none:unknown-build` without one).
pub(crate) fn select_irr_sinks(
    disabled: bool,
    path: Option<&Path>,
    chr1_len: Option<u64>,
) -> Result<(Vec<SinkTract>, String), String> {
    if disabled {
        return Ok((Vec::new(), "off".to_owned()));
    }
    if let Some(p) = path {
        let text = fs::read_to_string(p)
            .map_err(|e| format!("cannot read --irr-sinks '{}': {e}", p.display()))?;
        let t = parse_sink_bed(&text)
            .map_err(|e| format!("invalid --irr-sinks '{}': {e}", p.display()))?;
        return Ok((t, format!("file:{}", p.display())));
    }
    let Some(build) = detect_build(chr1_len) else {
        return Ok((Vec::new(), "none:unknown-build".to_owned()));
    };
    let bed = BUNDLED.iter().find(|b| b.0 == build).map_or("", |b| b.2);
    let t = parse_sink_bed(bed).map_err(|e| format!("bundled {build} sinks: {e}"))?;
    let label = if t.is_empty() { "none" } else { "bundled" };
    Ok((t, format!("{label}:{build}")))
}

#[cfg(test)]
mod tests {
    use super::{detect_build, select_irr_sinks};
    use std::path::Path;

    #[test]
    fn detects_build_from_chr1_length() {
        assert_eq!(detect_build(Some(248_956_422)), Some("hg38"));
        assert_eq!(detect_build(Some(249_250_621)), Some("hg19"));
        assert_eq!(detect_build(Some(248_387_328)), Some("t2t"));
        assert_eq!(detect_build(Some(20_076)), None);
        assert_eq!(detect_build(None), None);
    }

    /// `--no-irr-sinks` beats `--irr-sinks`, which beats the bundled default.
    #[test]
    fn flag_precedence_and_labels() -> Result<(), String> {
        let hg38 = Some(248_956_422);
        let (t, label) = select_irr_sinks(false, None, hg38)?;
        assert_eq!(label, "bundled:hg38");
        assert!(t.len() > 100);
        let (t, label) = select_irr_sinks(true, None, hg38)?;
        assert_eq!(t, Vec::new());
        assert_eq!(label, "off");
        let (t, label) = select_irr_sinks(false, None, Some(1))?;
        assert_eq!(t, Vec::new());
        assert_eq!(label, "none:unknown-build");
        let err = select_irr_sinks(false, Some(Path::new("/nonexistent/s.bed")), hg38);
        assert!(err.is_err_and(|e| e.contains("--irr-sinks")));
        let dir = std::env::temp_dir().join(format!("tralala_sinks_{}", std::process::id()));
        std::fs::create_dir_all(&dir).map_err(|e| e.to_string())?;
        let bed = dir.join("s.bed");
        std::fs::write(&bed, "chr1\t10\t100\tGAA\n").map_err(|e| e.to_string())?;
        let (t, label) = select_irr_sinks(false, Some(&bed), hg38)?;
        assert_eq!((t.len(), label), (1, format!("file:{}", bed.display())));
        let _ = std::fs::remove_dir_all(&dir);
        Ok(())
    }
}
