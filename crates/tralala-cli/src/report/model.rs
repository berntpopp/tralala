//! Input model of `tralala report`: the `call --json` fields it reads and the pack subset.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::{Component, Path};

use serde::Deserialize;
use serde_json::Value;

/// The `tralala call --json` document (only the fields the report reads).
#[derive(Debug, Default, Deserialize)]
pub(crate) struct CallJson {
    /// `None` before the `JSON` carried one.
    #[serde(default)]
    pub(crate) schema: Option<String>,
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

impl CallJson {
    /// Whether every locus carries its `VCF` `FILTER`.
    pub(crate) fn filters_recorded(&self) -> bool {
        self.loci.iter().all(|l| l.filter.is_some())
    }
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
    /// The `VCF` `FILTER` value (`None`: a `JSON` before it was written).
    pub(crate) filter: Option<String>,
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
    /// Intra-repeat `<VNTRMUT>` evaluation report (absent in legacy JSON; `frameshift` ignored).
    pub(crate) repeat_mut: Option<RepeatMut>,
    /// Counted units of minority (mosaic) components not in `GT`.
    pub(crate) mosaic_repcn: Vec<u32>,
    /// Estimated fraction of molecules per `mosaic_repcn` component.
    pub(crate) mosaic_frac: Vec<f64>,
}

/// Intra-repeat `<VNTRMUT>` report attached to a locus (`call --json` `repeat_mut`).
#[derive(Debug, Default, Deserialize)]
#[serde(default)]
pub(crate) struct RepeatMut {
    pub(crate) status: String,
    pub(crate) filters: Vec<String>,
    pub(crate) hap_depth: f64,
    pub(crate) wt_depth: u32,
    pub(crate) spanning_reads: u32,
    pub(crate) minor_hap_reads: Option<u32>,
    pub(crate) calls: Vec<RepeatMutCall>,
}

/// One called intra-repeat mutation inside [`RepeatMut::calls`].
#[derive(Debug, Default, Deserialize)]
#[serde(default)]
pub(crate) struct RepeatMutCall {
    pub(crate) canonical_name: String,
    pub(crate) catalog_id: Option<String>,
    pub(crate) tier: String,
    pub(crate) copy_state: u8,
    pub(crate) mut_count: u32,
    pub(crate) wt_count: u32,
    pub(crate) phred_qual: u32,
    pub(crate) is_pathogenic: bool,
}

/// Per-read unit-count spread of a long-read allele (`call --json` `alleles[].spread`).
#[derive(Debug, Default, Deserialize)]
#[serde(default)]
pub(crate) struct AlleleSpread {
    pub(crate) min: u32,
    pub(crate) q1: u32,
    pub(crate) q3: u32,
    pub(crate) max: u32,
    pub(crate) support: u32,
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
    pub(crate) somatic_sd: Option<f64>,
    pub(crate) cpg_meth: Option<f64>,
    pub(crate) spread: Option<AlleleSpread>,
    pub(crate) structure: Option<String>,
    pub(crate) longest_pure_run: Option<u32>,
    pub(crate) structure_strand: Option<String>,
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
        self.unassessed()
            && self
                .no_call_reason
                .as_deref()
                .is_none_or(|r| r == "no_reads")
    }

    /// A no-call that found nothing else: a repeat mutation detected without a size is a finding.
    pub(crate) fn unassessed(&self) -> bool {
        self.no_reads == Some(true) && !super::vntrmut::is_detected(self)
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
    /// Overridden (`false`) when `<VNTRMUT>` detected an intra-repeat mutation.
    pub(crate) fn not_assessable(&self) -> bool {
        if super::vntrmut::is_detected(self) {
            return false;
        }
        !self.alleles.is_empty()
            && self.motifs.iter().any(|m| m.len() >= SHORT_READ_VNTR_BP)
            && self.read_counts.censored_long == 0
            && (self.both_alleles_ge.is_some()
                || (0..self.alleles.len()).all(|i| self.lower_bound(i)))
    }

    /// The failing `FILTER` names of the record.
    pub(crate) fn failing_filters(&self) -> impl Iterator<Item = &str> {
        (self.filter.as_deref().unwrap_or_default())
            .split(';')
            .filter(|f| !matches!(*f, "" | "." | "PASS"))
    }

    /// A catalogue line without a locus pack: genotyped, never classified.
    pub(crate) fn unclassifiable(&self) -> bool {
        self.pack_gene.is_none() && self.str_zyg.is_none() && self.str_band.is_empty()
    }

    /// `str_flags`, the call-level flags of the `JSON` (and its `CAPTURE_LB` / `LowerBound`), and
    /// every failing `FILTER` that none of them stands for.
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
        if let Some(flag) = super::vntrmut::synthetic_flag(self) {
            f.push(flag.to_owned());
        }
        for name in self.failing_filters() {
            let flag = flag_of_filter(name);
            if !f.iter().any(|have| have == flag) {
                f.push(name.to_owned());
            }
        }
        f
    }
}

/// `FILTER` names whose reason a flag of another name already gives.
const FILTER_FLAGS: [(&str, &str); 6] = [
    ("ParUnresolved", "PAR_UNRESOLVED"),
    ("PoolOnly", "POOL_ONLY"),
    ("PoolShared", "POOL_SHARED"),
    ("ReferenceMismatch", "REFERENCE_MISMATCH"),
    ("SatelliteFlank", "SATELLITE_FLANK"),
    ("SumRidge", "BIALLELIC_RIDGE"),
];

/// The flag that gives the reason of `FILTER` `name`: itself when none has another name.
pub(crate) fn flag_of_filter(name: &str) -> &str {
    let same = FILTER_FLAGS.iter().find(|(filter, _)| *filter == name);
    same.map_or(name, |(_, flag)| flag)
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
    /// Digest of the pack file, to compare with the run's.
    pub(crate) sha256: String,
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
            sha256: String::new(),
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

/// The pack of each locus from `path`: `<path>/<locus_id>/pack.json`, else any pack file `call -p`
/// takes from there (or `path` itself) with that id. A missing pack is skipped, an unreadable one
/// is an error.
pub(crate) fn load_packs(path: &Path, loci: &[Locus]) -> Result<BTreeMap<String, Pack>, String> {
    if !path.exists() {
        return Err(format!("packs path '{}' does not exist", path.display()));
    }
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
        let file = path.join(&l.locus_id).join("pack.json");
        if file.is_file() {
            let (_, pack) = read_pack(&file)?;
            out.insert(l.locus_id.clone(), pack);
        }
    }
    let wanted: BTreeSet<&str> = (loci.iter())
        .map(|l| l.locus_id.as_str())
        .filter(|id| !out.contains_key(*id))
        .collect();
    if wanted.is_empty() {
        return Ok(out);
    }
    let files = if path.is_file() {
        vec![path.to_path_buf()]
    } else {
        // A directory without packs is a missing pack for every locus, noted by the report.
        crate::catalog::pack_files(path).unwrap_or_default()
    };
    for file in files {
        // By directory name above: only a file that names its id is matched here.
        let (id, pack) = match read_pack(&file) {
            Ok((Some(id), pack)) => (id, pack),
            Err(e) if path.is_file() => return Err(e),
            _ => continue,
        };
        if wanted.contains(id.as_str()) {
            out.insert(id, pack);
        }
    }
    Ok(out)
}

/// One pack file and the id it carries.
fn read_pack(path: &Path) -> Result<(Option<String>, Pack), String> {
    let text = fs::read_to_string(path)
        .map_err(|e| format!("failed reading pack '{}': {e}", path.display()))?;
    let v: Value = serde_json::from_str(&text)
        .map_err(|e| format!("invalid pack '{}': {e}", path.display()))?;
    let id = v.get("id").and_then(Value::as_str).map(str::to_owned);
    let pack = Pack {
        sha256: crate::provenance::sha256_hex(text.as_bytes()),
        ..Pack::from_value(&v)
    };
    Ok((id, pack))
}
