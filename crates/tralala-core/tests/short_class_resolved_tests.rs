//! Supra-read short-read alleles resolve their allele class from the branch posterior (#26).
//!
//! An allele longer than a read has no consensus sequence; its class must still count as
//! resolved when the in-repeat evidence puts nearly all posterior mass on one branch, or every
//! pack class (pathogenic ones included) competes for the worst band.

use std::{fs, path::PathBuf};

use tralala_core::catalog::{LocusSpec, load_pack_json};
use tralala_core::genotype::{
    GenotypeConfig, LocusCall, LocusRefContext, RawReadRecord, genotype_locus,
};
use tralala_core::rng::RngStream;

type TestResult = Result<(), Box<dyn std::error::Error>>;

const FLANK: usize = 2_000;
const READ_LEN: usize = 150;

fn random_seq(len: usize, rng: &mut RngStream) -> Vec<u8> {
    (0..len)
        .map(|_| b"ACGT"[usize::try_from(rng.below(4)).unwrap_or(0)])
        .collect()
}

fn read(seq: &[u8], pos0: i64, flag: u16, mate: (i64, i32)) -> RawReadRecord {
    let len = u32::try_from(seq.len()).unwrap_or(150);
    RawReadRecord {
        seq: seq.to_vec(),
        qual: vec![37; seq.len()],
        ref_id: 0,
        pos0,
        end0: pos0 + i64::from(len),
        mapq: 60,
        flag,
        next_ref_id: 0,
        next_pos0: mate.0,
        tlen: mate.1,
        cigar_ops: vec![len << 4],
        ..RawReadRecord::default()
    }
}

/// Error-free read pairs (insert 380–459 bp) over one haplotype; reads starting inside the
/// repeat are placed at the repeat start, as an aligner would.
fn tile(
    (left, right): (&[u8], &[u8]),
    (body, ref_len): (&[u8], usize),
    tag: &str,
    rng: &mut RngStream,
) -> Vec<RawReadRecord> {
    let hap = [left, body, right].concat();
    let rep = (FLANK, FLANK + body.len());
    let to_ref = |h: usize| {
        let r = if h < rep.0 {
            h
        } else if h >= rep.1 {
            h - rep.1 + FLANK + ref_len
        } else {
            rep.0
        };
        i64::try_from(r).unwrap_or(0)
    };
    let mut out = Vec::new();
    let mut h = 200_usize;
    while h + 460 < hap.len() - 200 {
        let ins = 380 + usize::try_from(rng.below(80)).unwrap_or(0);
        let r2s = h + ins - READ_LEN;
        let (p1, p2) = (to_ref(h), to_ref(r2s));
        let tlen = i32::try_from(p2 + 150 - p1).unwrap_or(400);
        let mut a = read(
            &hap[h..h + READ_LEN],
            p1,
            0x1 | 0x2 | 0x20 | 0x40,
            (p2, tlen),
        );
        let mut b = read(
            &hap[r2s..r2s + READ_LEN],
            p2,
            0x1 | 0x2 | 0x10 | 0x80,
            (p1, -tlen),
        );
        a.qname = format!("{tag}_{h}").into_bytes();
        b.qname.clone_from(&a.qname);
        out.extend([a, b]);
        h += 1 + usize::try_from(rng.below(12)).unwrap_or(0);
    }
    out
}

fn load_pack(name: &str) -> Result<LocusSpec, Box<dyn std::error::Error>> {
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../packs");
    let json = fs::read_to_string(dir.join(name).join("pack.json"))?;
    Ok(load_pack_json(&json, "hg38")?)
}

/// Pack locus moved onto a random-flank window whose reference body is `ref_units` of `unit`.
fn call_pack(
    pack: &str,
    unit: &[u8],
    units: (usize, usize),
) -> Result<LocusCall, Box<dyn std::error::Error>> {
    call_pack_bodies(pack, unit, (&unit.repeat(units.0), &unit.repeat(units.1)))
}

/// As [`call_pack`], with explicit haplotype repeat bodies.
fn call_pack_bodies(
    pack: &str,
    unit: &[u8],
    bodies: (&[u8], &[u8]),
) -> Result<LocusCall, Box<dyn std::error::Error>> {
    let mut locus = load_pack(pack)?;
    let ref_body = unit.repeat(usize::try_from(locus.end - locus.start0)?.div_ceil(unit.len()));
    let ref_len = ref_body.len();
    locus.start0 = FLANK as u64;
    locus.end = (FLANK + ref_len) as u64;
    let mut rng = RngStream::new(7, "CLS_FLANK");
    let (left, right) = (random_seq(FLANK, &mut rng), random_seq(FLANK, &mut rng));
    let window = [left.as_slice(), &ref_body, &right].concat();
    let ref_ctx = LocusRefContext::from_window(&locus, 0, &window)?;
    let mut rr = RngStream::new(7, "CLS_READS");
    let mut reads = tile((&left, &right), (bodies.0, ref_len), "h1", &mut rr);
    reads.extend(tile((&left, &right), (bodies.1, ref_len), "h2", &mut rr));
    Ok(genotype_locus(
        &locus,
        &ref_ctx,
        &reads,
        &GenotypeConfig::default(),
        None,
    ))
}

fn summary(c: &LocusCall) -> String {
    let cn: Vec<(u32, &str, bool)> = c
        .alleles
        .iter()
        .map(|a| (a.repcn, a.branch_id.as_str(), a.class_resolved))
        .collect();
    format!("{cn:?} {:?} {:?} {:?}", c.str_band, c.str_zyg, c.str_flags)
}

/// Issue #26: a benign `(AAAAG)150` expansion with `AAAAG`-only in-repeat reads resolves (the
/// reference branch and `AAAAG_exp` share a motif set), so no pathogenic class takes its band.
#[test]
fn rfc1_benign_aaaag_expansion_is_class_resolved() -> TestResult {
    let c = call_pack("CANVAS_RFC1", b"AAAAG", (11, 150))?;
    let s = summary(&c);
    assert!(c.alleles.iter().all(|a| a.class_resolved), "{s}");
    assert!(c.str_flags.is_empty(), "{s}");
    assert!(
        c.str_band
            .iter()
            .all(|b| b.as_deref() != Some("pathogenic")),
        "{s}"
    );
    assert!(
        !matches!(c.str_zyg.as_deref(), Some("affected" | "carrier")),
        "{s}"
    );
    Ok(())
}

/// SCA1 pure vs interrupted: a 50-unit supra-read allele stays conservative (the call ignores
/// partial class votes, ws-28 r4) while tails read past the default's interruption flag
/// `PARTIAL_CLASS_PURE`; tails through its `CAT`s (reference `ATG`) flag nothing.
#[test]
fn sca1_supra_read_allele_is_flagged_not_relabelled_by_partials() -> TestResult {
    let flagged = |c: &LocusCall| c.str_flags.iter().any(|f| f == "PARTIAL_CLASS_PURE");
    let c = call_pack("SCA1_ATXN1", b"CTG", (30, 50))?;
    let s = summary(&c);
    assert!(c.str_flags.iter().any(|f| f == "CLASS_UNRESOLVED"), "{s}");
    assert!(
        flagged(&c) && c.alleles.iter().all(|a| a.branch_id != "pure"),
        "{s}"
    );
    let cat = [b"CTG".repeat(14), b"ATG".to_vec(), b"CTG".repeat(20)].concat();
    let long = [cat.clone(), b"ATG".to_vec(), b"CTG".repeat(14)].concat();
    let c = call_pack_bodies("SCA1_ATXN1", b"CTG", (&b"CTG".repeat(30), &long))?;
    let s = summary(&c);
    assert!(
        !flagged(&c) && c.alleles.iter().all(|a| a.branch_id != "pure"),
        "{s}"
    );
    Ok(())
}

/// `SCA37_DAB1`'s `pathogenic_insertion` needs >= 58 + 31 + 60 units; a pure 30-unit normal
/// allele must not leave it posterior mass (the grid offered it at 30 units).
#[test]
fn sca37_pure_normal_allele_is_not_explained_by_insertion_class() -> TestResult {
    let c = call_pack("SCA37_DAB1", b"AAAAT", (18, 30))?;
    let s = summary(&c);
    assert!(c.alleles.iter().all(|a| a.class_resolved), "{s}");
    assert!(
        c.alleles
            .iter()
            .all(|a| a.branch_id != "pathogenic_insertion"),
        "{s}"
    );
    assert!(
        !matches!(c.str_zyg.as_deref(), Some("affected" | "carrier")),
        "{s}"
    );
    Ok(())
}

/// Control: a real 150-unit insertion allele (meeting every segment minimum) keeps its class.
#[test]
fn sca37_insertion_allele_meeting_minimums_is_called() -> TestResult {
    let ins = [
        b"AAAAT".repeat(59),
        b"GAAAT".repeat(31),
        b"AAAAT".repeat(60),
    ]
    .concat();
    let c = call_pack_bodies("SCA37_DAB1", b"AAAAT", (&b"AAAAT".repeat(18), &ins))?;
    let s = summary(&c);
    assert!(
        c.alleles
            .iter()
            .any(|a| a.branch_id == "pathogenic_insertion"),
        "{s}"
    );
    assert!(
        c.str_band
            .iter()
            .any(|b| b.as_deref() == Some("pathogenic")),
        "{s}"
    );
    Ok(())
}
