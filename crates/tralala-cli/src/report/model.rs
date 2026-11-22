//! Input model of `tralala report`: the `call --json` fields it reads and the pack subset.

use std::collections::BTreeMap;
use std::fs;
use std::path::{Component, Path};

use serde::Deserialize;
use serde_json::Value;

/// The `tralala call --json` document (only the fields the report reads).
#[derive(Debug, Default, Deserialize)]
pub(crate) struct CallJson {
    #[serde(default)]
    pub(crate) version: String,
    #[serde(default)]
    pub(crate) sample: String,
    /// The run record (`None` for runs before it was written).
    #[serde(default)]
    pub(crate) provenance: Option<crate::provenance::Provenance>,
    /// Required, so a `JSON` that is not a call report is an error rather than an empty page.
    pub(crate) loci: Vec<Locus>,
}

/// Motif length (bp) from which short reads cannot size a `VNTR` whose alleles are all lower bounds.
pub(crate) const SHORT_READ_VNTR_BP: usize = 20;

/// One locus record of `call --json`.
#[derive(Debug, Default, Deserialize)]
#[expect(
    clippy::struct_field_names,
    reason = "field names mirror the call --json keys"
)]
#[serde(default)]
pub(crate) struct Locus {
    pub(crate) locus_id: String,
    pub(crate) chrom: String,
    pub(crate) pos_1based: u64,
    pub(crate) end_1based: u64,
    pub(crate) motifs: Vec<String>,
    pub(crate) gq: u32,
    pub(crate) alleles: Vec<Allele>,
    pub(crate) read_counts: ReadCounts,
    pub(crate) pack_gene: Option<String>,
    pub(crate) str_band: Vec<Option<String>>,
    pub(crate) str_zyg: Option<String>,
    pub(crate) str_flags: Vec<String>,
    pub(crate) no_reads: Option<bool>,
    /// Why a no-call has no alleles: `no_reads`, `thin_evidence` or `capture_pool_empty` (ws-48).
    pub(crate) no_call_reason: Option<String>,
    pub(crate) biallelic_ridge: bool,
    pub(crate) both_alleles_ge: Option<u32>,
    pub(crate) capture_lower_bound: bool,
    /// Alleles longer than this many bp are read-length lower bounds (`FILTER=LowerBound`).
    pub(crate) lower_bound_bp: Option<u32>,
    pub(crate) low_support: bool,
    /// Pooled in-repeat pairs the pool gave this locus (count only, no per-read sizes).
    pub(crate) pool_evidence: Option<PoolEvidence>,
    /// Absent unless `call` ran with `--read-evidence`.
    pub(crate) read_evidence: Option<Vec<ReadEv>>,
}

/// `pool_evidence`: in-repeat pairs pooled into the locus, each at least `min_units` long.
#[derive(Debug, Default, Deserialize)]
#[serde(default)]
pub(crate) struct PoolEvidence {
    pub(crate) pairs: u32,
    pub(crate) motif: String,
    pub(crate) min_units: u32,
}

/// One called allele.
#[derive(Debug, Default, Deserialize)]
#[expect(
    clippy::struct_field_names,
    reason = "field names mirror the call --json keys"
)]
#[serde(default)]
pub(crate) struct Allele {
    pub(crate) repcn: u32,
    pub(crate) ci_lo: u32,
    /// `None` is an open upper bound.
    pub(crate) ci_hi: Option<u32>,
    pub(crate) allele_bp: u32,
    pub(crate) branch_id: String,
}

/// Per-class read counts.
#[derive(Debug, Default, Deserialize)]
#[serde(default)]
pub(crate) struct ReadCounts {
    pub(crate) enclosing: u32,
    pub(crate) spanning_pairs: u32,
    pub(crate) flanking_partial: u32,
    pub(crate) anchored_irr: u32,
    pub(crate) paired_irr: u32,
    pub(crate) censored_long: u32,
}

/// One read of `read_evidence`.
#[derive(Debug, Default, Deserialize)]
#[serde(default)]
pub(crate) struct ReadEv {
    pub(crate) kind: String,
    pub(crate) allele: Option<usize>,
    pub(crate) units: u32,
    pub(crate) flank_l: u32,
    pub(crate) flank_r: u32,
    pub(crate) strand: String,
    /// `[motif index or -1, bp]` runs of the repeat.
    pub(crate) segs: Vec<(i64, u32)>,
}

impl Locus {
    /// Reads enclosing the repeat (spanning).
    pub(crate) fn n_spanning(&self) -> u32 {
        self.read_counts.enclosing + self.read_counts.spanning_pairs
    }

    /// Reads or pairs ending inside the repeat.
    pub(crate) fn n_in_repeat(&self) -> u32 {
        let c = &self.read_counts;
        c.flanking_partial + c.anchored_irr + c.paired_irr + c.censored_long
    }

    /// A no-call without reads at the locus (a call `JSON` before ws-48 gives no reason).
    pub(crate) fn reads_absent(&self) -> bool {
        self.no_reads == Some(true)
            && self
                .no_call_reason
                .as_deref()
                .is_none_or(|r| r == "no_reads")
    }

    /// Reads of the locus's own: every class but the pooled in-repeat pairs.
    pub(crate) fn n_local(&self) -> u32 {
        self.n_spanning() + self.n_in_repeat() - self.read_counts.paired_irr
    }

    /// Whether allele `i` is a lower bound: a capture or both-alleles lower bound, an open CI,
    /// past `lower_bound_bp` (`FILTER=LowerBound`; its CI stays the deciding `HPD`, ws-39), or an
    /// allele at the longest size under `LOWER_BOUND_SIZE`.
    pub(crate) fn lower_bound(&self, i: usize) -> bool {
        let Some(a) = self.alleles.get(i) else {
            return false;
        };
        let longest = self.alleles.iter().map(|b| b.repcn).max();
        self.capture_lower_bound
            || self.both_alleles_ge.is_some()
            || a.ci_hi.is_none()
            || self.lower_bound_bp.is_some_and(|bp| a.allele_bp > bp)
            || (self.str_flags.iter().any(|f| f == "LOWER_BOUND_SIZE") && longest == Some(a.repcn))
    }

    /// `lower_bound_bp` in units for a `FILTER=LowerBound` allele `i`: the longest repeat the
    /// reads can show (ws-39). `None` off the bound, or when the motifs differ in length.
    pub(crate) fn read_bound_units(&self, i: usize) -> Option<u32> {
        let bp = self.lower_bound_bp?;
        let unit = self.motifs.first().map(String::len)?;
        let one_len = self.motifs.iter().all(|m| m.len() == unit);
        let past = self.alleles.get(i).is_some_and(|a| a.allele_bp > bp);
        let units = bp.checked_div(u32::try_from(unit).ok()?);
        units.filter(|_| one_len && past)
    }

    /// A short-read `VNTR` the reads cannot size: a motif of at least [`SHORT_READ_VNTR_BP`],
    /// every allele a lower bound, and no long-read (in-repeat censored) evidence.
    pub(crate) fn not_assessable(&self) -> bool {
        !self.alleles.is_empty()
            && self.motifs.iter().any(|m| m.len() >= SHORT_READ_VNTR_BP)
            && self.read_counts.censored_long == 0
            && (self.both_alleles_ge.is_some()
                || (0..self.alleles.len()).all(|i| self.lower_bound(i)))
    }

    /// `str_flags` plus the call-level flags of the `JSON` (and its `CAPTURE_LB` / `LowerBound`).
    pub(crate) fn flags(&self) -> Vec<String> {
        let mut f = self.str_flags.clone();
        if self.capture_lower_bound {
            f.push("CAPTURE_LB".to_owned());
        }
        let past = |bp: u32| self.alleles.iter().any(|a| a.allele_bp > bp);
        if self.lower_bound_bp.is_some_and(past) {
            f.push("LowerBound".to_owned());
        }
        if self.biallelic_ridge {
            f.push("BIALLELIC_RIDGE".to_owned());
        }
        if let Some(n) = self.both_alleles_ge {
            f.push(format!("BOTH_GE≥{n}"));
        }
        if self.low_support {
            f.push("LowSupport".to_owned());
        }
        f
    }
}

/// One clinical band of a pack.
#[derive(Debug, Clone)]
pub(crate) struct Band {
    pub(crate) label: String,
    pub(crate) min: u32,
    pub(crate) max: Option<u32>,
}

/// The pack fields the report reads.
#[derive(Debug, Default)]
pub(crate) struct Pack {
    pub(crate) gene: Option<String>,
    pub(crate) disease: Option<(String, String)>,
    pub(crate) bands: Vec<Band>,
    /// Population size distribution, ascending by size.
    pub(crate) pmf: Vec<(u32, f64)>,
    /// Source of `pmf`, e.g. `gnomAD v3.1`.
    pub(crate) pop_label: String,
    /// Allele class ids as the pack writes them (`default` first), e.g. `zero_AGG`.
    pub(crate) classes: Vec<String>,
}

/// Short name of the `pmf` source from `provenance`, e.g. `gnomad_r3 STR (v3.1; ...)` as `gnomAD v3.1`.
pub(crate) fn population_label(v: &Value) -> String {
    let Some(ds) = v
        .get("provenance")
        .and_then(|p| p.get("/segments/0/length"))
        .and_then(|p| p.pointer("/0/dataset"))
        .and_then(Value::as_str)
    else {
        return "population (pack)".to_owned();
    };
    let first = ds.split([' ', '_']).next().unwrap_or(ds);
    let name = if first.eq_ignore_ascii_case("gnomad") {
        "gnomAD"
    } else {
        first
    };
    let version = ds
        .split_once("(v")
        .map(|(_, rest)| rest.split([';', ')']).next().unwrap_or(rest));
    version.map_or_else(|| name.to_owned(), |ver| format!("{name} v{ver}"))
}

fn as_u32(v: &Value) -> Option<u32> {
    v.as_u64().and_then(|n| u32::try_from(n).ok())
}

impl Pack {
    fn from_value(v: &Value) -> Self {
        let text = |p: &str| v.pointer(p).and_then(Value::as_str).map(str::to_owned);
        let disease = text("/diseases/0/name")
            .map(|n| (n, text("/diseases/0/inheritance").unwrap_or_default()));
        let bands = v
            .pointer("/ranges/bands")
            .and_then(Value::as_array)
            .map_or_else(Vec::new, |bs| {
                bs.iter()
                    .filter_map(|b| {
                        Some(Band {
                            label: b.get("label")?.as_str()?.to_owned(),
                            min: b.get("min").and_then(as_u32).unwrap_or(0),
                            max: b.get("max").and_then(as_u32),
                        })
                    })
                    .collect()
            });
        let mut pmf: Vec<(u32, f64)> = v
            .pointer("/segments/0/length/pmf")
            .and_then(Value::as_object)
            .map_or_else(Vec::new, |m| {
                m.iter()
                    .filter_map(|(k, p)| Some((k.parse().ok()?, p.as_f64()?)))
                    .collect()
            });
        pmf.sort_by_key(|e| e.0);
        if pmf.iter().map(|e| e.1).sum::<f64>() <= 0.0 {
            pmf.clear(); // all-zero: no distribution, not a 0/0 share
        }
        Self {
            gene: text("/identity/gene"),
            disease,
            bands,
            pmf,
            pop_label: population_label(v),
            classes: std::iter::once(tralala_core::catalog::DEFAULT_BRANCH_ID.to_owned())
                .chain(
                    (v.pointer("/allele_classes")
                        .and_then(Value::as_array)
                        .into_iter()
                        .flatten())
                    .filter_map(|c| c.get("id")?.as_str().map(str::to_owned)),
                )
                .collect(),
        }
    }
}

/// Loads `<dir>/<locus_id>/pack.json` for each locus; a missing pack is skipped, an unreadable one is an error.
pub(crate) fn load_packs(dir: &Path, loci: &[Locus]) -> Result<BTreeMap<String, Pack>, String> {
    let mut out = BTreeMap::new();
    for l in loci {
        // Locus ids come from the input file: exactly one plain path component, never a walk out.
        let mut parts = Path::new(&l.locus_id).components();
        if !matches!(
            (parts.next(), parts.next()),
            (Some(Component::Normal(_)), None)
        ) {
            continue;
        }
        let path = dir.join(&l.locus_id).join("pack.json");
        if !path.is_file() {
            continue;
        }
        let text = fs::read_to_string(&path)
            .map_err(|e| format!("failed reading pack '{}': {e}", path.display()))?;
        let v: Value = serde_json::from_str(&text)
            .map_err(|e| format!("invalid pack '{}': {e}", path.display()))?;
        out.insert(l.locus_id.clone(), Pack::from_value(&v));
    }
    Ok(out)
}
