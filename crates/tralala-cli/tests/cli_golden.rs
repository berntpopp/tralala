//! Golden end-to-end calls: simulated BAMs through the real `tralala call`, compared with the
//! committed VCF and TSV in `tests/golden/`. Any change of a byte of them is an output change.
//!
//! Every locus is named after its truth (`TRUE_20_60`: alleles of 20 and 60 units), so a row, or a
//! diff of one, shows whether the call is right. The files record what the caller does today, wrong
//! calls included; they are not a statement that a row is right.
//!
//! After a deliberate output change, `TRALALA_BLESS=1 cargo test -p tralala-cli --test cli_golden`
//! rewrites the files; review their diff like code.

mod common;
mod golden_sim;

use std::ffi::OsString;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::process::Command;

use common::{TestResult, write_ref_fasta};
use golden_sim::reads::{Errors, HIFI, ILLUMINA, ONT, simulate};
use golden_sim::{Case, Sampling, bam::write_indexed_bam, revcomp, units};

type Res<T> = Result<T, Box<dyn std::error::Error>>;

/// A run's inputs on disk, in a directory of its own.
struct Run {
    name: &'static str,
    dir: PathBuf,
    args: Vec<String>,
}

impl Run {
    /// Writes the reference, the indexed BAM, the packs and the TRGT catalogue of `cases`.
    fn new(name: &'static str, cases: &[Case], errors: Errors, extra: &[&str]) -> Res<Self> {
        let dir =
            std::env::temp_dir().join(format!("tralala_golden_{name}_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let (mut seqs, mut records, mut bed) = (Vec::new(), Vec::new(), String::new());
        for (i, case) in cases.iter().enumerate() {
            let contig = case.contig(i);
            seqs.push((contig.clone(), case.ref_seq()));
            records.extend(simulate(case, i32::try_from(i)?, errors)?);
            if let Some(pack) = case.pack {
                write_moved_pack(&dir.join("packs"), pack, (case, &contig))?;
            } else {
                bed.push_str(&trgt_line(case, &contig));
            }
        }
        let contigs: Vec<_> = seqs.iter().map(|(n, s)| (n.as_str(), &s[..])).collect();
        write_ref_fasta(&dir, &contigs)?;
        let lengths: Vec<_> = seqs.iter().map(|(n, s)| (n.clone(), s.len())).collect();
        write_indexed_bam(&dir.join("reads.bam"), &lengths, records)?;
        let mut args: Vec<String> = extra.iter().map(|&a| a.to_owned()).collect();
        if dir.join("packs").exists() {
            args.extend(["-p".to_owned(), "packs".to_owned()]);
        }
        if !bed.is_empty() {
            std::fs::write(dir.join("loci.trgt.bed"), bed)?;
            args.extend(["-c".to_owned(), "loci.trgt.bed".to_owned()]);
        }
        Ok(Self { name, dir, args })
    }

    /// VCF and TSV of `tralala call` on `bam` with the run's arguments.
    fn call(&self, bam: &str, threads: &str) -> Res<(String, String)> {
        let out = Command::new(binary())
            .current_dir(&self.dir)
            .args(["call", "-r", bam, "-f", "ref.fa", "-t", threads])
            .args(["-o", "out.vcf", "--tsv", "out.tsv"])
            .args(&self.args)
            .output()?;
        assert!(
            out.status.success(),
            "{}: {}",
            self.name,
            String::from_utf8_lossy(&out.stderr)
        );
        Ok((
            std::fs::read_to_string(self.dir.join("out.vcf"))?,
            std::fs::read_to_string(self.dir.join("out.tsv"))?,
        ))
    }

    /// [`Self::call`] on the same BAM without its index.
    fn call_unindexed(&self) -> Res<(String, String)> {
        std::fs::copy(self.dir.join("reads.bam"), self.dir.join("unindexed.bam"))?;
        self.call("unindexed.bam", "1")
    }

    /// Calls the run, checks thread invariance and compares both tables with the golden files.
    fn check(&self) -> TestResult {
        let (vcf, tsv) = self.call("reads.bam", "1")?;
        assert_eq!(
            self.call("reads.bam", "4")?,
            (vcf.clone(), tsv.clone()),
            "{}: -t 4 differs from -t 1",
            self.name
        );
        // The TSV first: its rows are the easier ones to read in a failure.
        assert_golden(&format!("{}.tsv", self.name), &tsv)?;
        assert_golden(&format!("{}.vcf", self.name), &run_specific(&vcf))
    }
}

impl Drop for Run {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.dir);
    }
}

/// The binary under test: `TRALALA_GOLDEN_BIN` (an absolute path, e.g. a release build) or this
/// package's own.
fn binary() -> OsString {
    std::env::var_os("TRALALA_GOLDEN_BIN").unwrap_or_else(|| env!("CARGO_BIN_EXE_tralala").into())
}

/// `case`'s TRGT catalogue line: a CAG repeat, or HTT's structure for a tract that ends in it.
fn trgt_line(case: &Case, contig: &str) -> String {
    let (start, end) = case.interval();
    let what = if case.ref_tract.ends_with(&htt(0)) {
        "MOTIFS=CAG,CCG;STRUC=(CAG)nCAACAGCCGCCA(CCG)n"
    } else {
        "MOTIFS=CAG;STRUC=(CAG)n"
    };
    let id = case.id;
    format!("{contig}\t{start}\t{end}\tID={id};{what}\n")
}

/// Copies a shipped pack to `packs/<case>/`, named after the case and moved to its interval.
fn write_moved_pack(packs: &Path, pack: &str, (case, contig): (&Case, &str)) -> TestResult {
    let mut json: serde_json::Value = serde_json::from_str(&shipped_pack(pack)?)?;
    let (start, end) = case.interval();
    json["id"] = case.id.into();
    json["builds"] = serde_json::json!({
        "hg38": { "chrom": contig, "start0": start, "end": end }
    });
    let dir = packs.join(case.id);
    std::fs::create_dir_all(&dir)?;
    std::fs::write(dir.join("pack.json"), json.to_string())?;
    Ok(())
}

fn shipped_pack(id: &str) -> Res<String> {
    let packs = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../packs");
    Ok(std::fs::read_to_string(packs.join(id).join("pack.json"))?)
}

/// The VCF without its static definitions (they have a golden file of their own) and version.
fn run_specific(vcf: &str) -> String {
    let keep = |l: &&str| !is_definition(l) && !l.starts_with("##source=");
    vcf.split_inclusive('\n').filter(keep).collect()
}

fn is_definition(line: &str) -> bool {
    [
        "##INFO=",
        "##FORMAT=",
        "##FILTER=",
        "##ALT=<ID=CNV",
        "##ALT=<ID=VNTRMUT",
    ]
    .iter()
    .any(|p| line.starts_with(p))
}

/// Compares `got` with `tests/golden/<file>`; `TRALALA_BLESS=1` writes it first.
fn assert_golden(file: &str, got: &str) -> TestResult {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/golden")
        .join(file);
    if std::env::var_os("TRALALA_BLESS").is_some() {
        std::fs::write(&path, got)?;
    }
    let want = std::fs::read_to_string(&path)
        .map_err(|e| format!("{}: {e}; write it with TRALALA_BLESS=1", path.display()))?;
    let (w, g): (Vec<_>, Vec<_>) = (want.lines().collect(), got.lines().collect());
    let gone = w
        .iter()
        .filter(|l| !g.contains(l))
        .map(|l| format!("- {l}\n"));
    let new = g
        .iter()
        .filter(|l| !w.contains(l))
        .map(|l| format!("+ {l}\n"));
    let diff: String = gone.chain(new).collect();
    assert!(
        want == got,
        "output differs from tests/golden/{file}; if deliberate, re-bless with TRALALA_BLESS=1:\n{diff}"
    );
    Ok(())
}

/// A locus with `depth`-fold 2x150 bp WGS coverage of each allele.
fn wgs(id: &'static str, ref_tract: &[u8], alleles: &[Vec<u8>], depth: usize) -> Case {
    let reads = alleles.iter().map(|a| (a.clone(), Sampling::Wgs(depth)));
    Case::new(id, ref_tract, reads.collect())
}

/// A locus with `(allele, long reads across it, HP tag)`.
fn spanned(id: &'static str, ref_tract: &[u8], alleles: &[(Vec<u8>, usize, Option<u8>)]) -> Case {
    let reads = alleles
        .iter()
        .map(|(a, n, hp)| (a.clone(), Sampling::Spanning(*n, *hp)));
    Case::new(id, ref_tract, reads.collect())
}

fn cag(n: usize) -> Vec<u8> {
    units("CAG", n)
}

/// `(CAG)n CAA (CAG)4`: `n + 5` units.
fn cag_caa(n: usize) -> Vec<u8> {
    [cag(n), units("CAA", 1), cag(4)].concat()
}

/// `(CAG)n GTACTT (CAG)4`: `n + 6` units of 3 bp, two of them foreign.
fn cag_6bp(n: usize) -> Vec<u8> {
    [cag(n), b"GTACTT".to_vec(), cag(4)].concat()
}

/// HTT exon 1's repeat, `(CAG)n CAACAG CCGCCA (CCG)7`.
fn htt(n: usize) -> Vec<u8> {
    [cag(n), b"CAACAGCCGCCA".to_vec(), units("CCG", 7)].concat()
}

fn c9(n: usize) -> Vec<u8> {
    units("GGCCCC", n)
}

fn cstb(n: usize) -> Vec<u8> {
    units("CGCGGGGCGGGG", n)
}

/// `(CGG)10` and `n` times `AGG (CGG)9`: `10 + 10 n` units.
fn fmr1(n: usize) -> Vec<u8> {
    let block = [units("AGG", 1), units("CGG", 9)].concat();
    [units("CGG", 10), block.repeat(n)].concat()
}

#[test]
fn short_reads_wgs_catalogue() -> TestResult {
    let r = cag(18);
    let cases = [
        wgs("HOM_TRUE_20_20", &r, &[cag(20), cag(20)], 15),
        wgs("HET_TRUE_17_25", &r, &[cag(17), cag(25)], 15),
        wgs("HET_ONE_UNIT_TRUE_20_21", &r, &[cag(20), cag(21)], 15),
        wgs(
            "INTERRUPTED_CAA_TRUE_18_24",
            &cag_caa(12),
            &[cag_caa(13), cag_caa(19)],
            15,
        ),
        wgs(
            "INTERRUPTED_CAA_ONE_UNIT_TRUE_20_21",
            &cag_caa(12),
            &[cag_caa(15), cag_caa(16)],
            15,
        ),
        wgs(
            "INTERRUPTED_6BP_ONE_UNIT_45X_TRUE_20_21",
            &cag_6bp(12),
            &[cag_6bp(14), cag_6bp(15)],
            45,
        ),
        wgs(
            "EXPANSION_ANCHORED_IRR_TRUE_20_70",
            &r,
            &[cag(20), cag(70)],
            15,
        ),
        wgs(
            "EXPANSION_PAIRED_IRR_TRUE_20_250",
            &r,
            &[cag(20), cag(250)],
            15,
        ),
        wgs("ONE_COPY_X_TRUE_23", &r, &[cag(23)], 15).on_chr_x(),
    ];
    let run = Run::new("sr_wgs", &cases, ILLUMINA, &["--tech", "sr", "--sex", "XY"])?;
    run.check()?;

    let (vcf, tsv) = run.call("reads.bam", "1")?;
    let lines = vcf.split_inclusive('\n');
    let definitions: String = lines.filter(|l| is_definition(l)).collect();
    assert_golden("vcf_definitions.txt", &definitions)?;

    // The same reads without an index, then the same loci as a plain BED catalogue.
    assert_eq!(
        run.call_unindexed()?,
        (vcf.clone(), tsv),
        "unindexed differs"
    );
    let mut bed = String::new();
    for (i, c) in cases.iter().enumerate() {
        let (start, end) = c.interval();
        writeln!(bed, "{}\t{start}\t{end}\t{}\tCAG", c.contig(i), c.id)?;
    }
    std::fs::write(run.dir.join("loci.trgt.bed"), bed)?;
    assert_eq!(run.call("reads.bam", "1")?.0, vcf, "BED differs from TRGT");
    Ok(())
}

#[test]
fn short_reads_three_copies_of_chrx() -> TestResult {
    let args = ["--tech", "sr", "--sex", "XXX"];
    let three = |id, a, b, c, depth| wgs(id, &cag(18), &[cag(a), cag(b), cag(c)], depth).on_chr_x();
    // A run has one chrX contig, so one case.
    let case = three("XXX_TRUE_20_24_30", 20, 24, 30, 15);
    Run::new("sr_xxx", &[case], ILLUMINA, &args)?.check()?;
    let case = three("XXX_150X_TRUE_20_21_30", 20, 21, 30, 150);
    Run::new("sr_xxx_deep", &[case], ILLUMINA, &args)?.check()
}

#[test]
fn short_reads_amplicon() -> TestResult {
    let amplicon = |id, a, b| {
        let reads = [a, b].map(|n| (cag(n), Sampling::Amplicon(60)));
        Case::new(id, &cag(18), reads.to_vec())
    };
    let cases = [
        amplicon("AMPLICON_HOM_TRUE_20_20", 20, 20),
        amplicon("AMPLICON_HET_TRUE_17_23", 17, 23),
        amplicon("AMPLICON_ALLELE_LONGER_THAN_READ_TRUE_20_60", 20, 60),
    ];
    let args = ["--tech", "sr", "--assay", "amplicon", "--sex", "XX"];
    Run::new("sr_amplicon", &cases, ILLUMINA, &args)?.check()
}

#[test]
fn short_reads_packs() -> TestResult {
    let (htt_pack, c9_pack) = ("HD_HTT", "FTDALS1_C9orf72");
    let cases = [
        wgs("HTT_TRUE_17_19", &htt(19), &[htt(17), htt(19)], 15).with_pack(htt_pack),
        wgs("HTT_TRUE_17_45", &htt(19), &[htt(17), htt(45)], 15).with_pack(htt_pack),
        wgs("C9ORF72_TRUE_2_8", &c9(3), &[c9(2), c9(8)], 15).with_pack(c9_pack),
        wgs("C9ORF72_TRUE_2_300", &c9(3), &[c9(2), c9(300)], 15).with_pack(c9_pack),
        wgs("FMR1_ONE_COPY_TRUE_30", &fmr1(1), &[fmr1(2)], 15)
            .with_pack("FXS_FMR1")
            .on_chr_x(),
    ];
    let args = ["--tech", "sr", "--sex", "XY"];
    Run::new("sr_packs", &cases, ILLUMINA, &args)?.check()
}

/// The long-read loci, the same for HiFi and ONT.
fn long_cases() -> Vec<Case> {
    let r = cag(18);
    let het = |a, b| [(cag(a), 10, None), (cag(b), 10, None)];
    let phased = [(cag(20), 10, Some(1)), (cag(21), 10, Some(2))];
    let expanded = [(cag(20), 10, None), (cag(400), 6, None)];
    let mut cases = vec![
        spanned("HOM_TRUE_20_20", &r, &het(20, 20)),
        spanned("HET_TRUE_17_25", &r, &het(17, 25)),
        spanned("HET_ONE_UNIT_TRUE_20_21", &r, &het(20, 21)),
        spanned("HET_ONE_UNIT_HP_TRUE_20_21", &r, &phased),
        spanned("EXPANSION_SPANNED_TRUE_20_400", &r, &expanded),
        spanned(
            "HTT_CATALOGUE_ALL_UNITS_TRUE_39_39",
            &htt(19),
            &[(htt(28), 20, None)],
        ),
    ];
    cases.extend(long_htt_cases());
    cases.extend(long_censored_cases());
    cases
}

fn long_htt_cases() -> [Case; 4] {
    let case = |id, alleles: &[_]| spanned(id, &htt(19), alleles).with_pack("HD_HTT");
    let two = |(n_a, hp_a), (n_b, hp_b)| [(htt(17), n_a, hp_a), (htt(45), n_b, hp_b)];
    [
        case("HTT_TRUE_17_45", &two((10, None), (10, None))),
        case("HTT_8_AND_2_READS_TRUE_17_45", &two((8, None), (2, None))),
        case(
            "HTT_8_AND_2_READS_HP_TRUE_17_45",
            &two((8, Some(1)), (2, Some(2))),
        ),
        case(
            "HTT_ONLY_HP1_READS_TRUE_17_UNSEEN",
            &[(htt(17), 25, Some(1))],
        ),
    ]
}

/// Expansions no read crosses: some reads end inside them.
fn long_censored_cases() -> [Case; 3] {
    let c9_case = |id, spanning, censored| {
        let reads = vec![
            (c9(2), Sampling::Spanning(spanning, None)),
            (c9(900), Sampling::Censored(censored, 3_600)),
        ];
        Case::new(id, &c9(3), reads).with_pack("FTDALS1_C9orf72")
    };
    let tails = vec![(cstb(200), Sampling::Censored(4, 1_200))];
    [
        c9_case("C9ORF72_15_AND_5_CENSORED_TRUE_2_900", 15, 5),
        c9_case("C9ORF72_16_AND_3_CENSORED_TRUE_2_900", 16, 3),
        Case::new("CSTB_ONLY_4_CENSORED_TRUE_UNSEEN_200", &cstb(3), tails).with_pack("EPM1_CSTB"),
    ]
}

#[test]
fn long_reads_hifi() -> TestResult {
    let args = ["--tech", "hifi", "--sex", "XX"];
    Run::new("lr_hifi", &long_cases(), HIFI, &args)?.check()
}

#[test]
fn long_reads_ont() -> TestResult {
    let args = ["--tech", "ont", "--sex", "XX"];
    let run = Run::new("lr_ont", &long_cases(), ONT, &args)?;
    run.check()?;
    assert_eq!(
        run.call_unindexed()?,
        run.call("reads.bam", "1")?,
        "unindexed differs"
    );
    Ok(())
}

/// A MUC1 array on the reference strand: units `1`-`5`, `C`, `n` middle units, `6p`-`9`. The
/// first `X` from unit `dup_c` on (0-based, in coding order) gets an eighth `C`.
fn muc1(symbols: &serde_json::Value, n: usize, mut dup_c: Option<usize>) -> Res<Vec<u8>> {
    let middle = ["X", "A", "B", "X", "D", "E", "C", "X"].into_iter().cycle();
    let head = ["1", "2", "3", "4", "5", "C"].into_iter();
    let order = head.chain(middle.take(n)).chain(["6p", "7", "8", "9"]);
    let mut coding = String::new();
    for (i, symbol) in order.enumerate() {
        let unit = symbols[symbol].as_str().ok_or("unknown MUC1 unit")?;
        if symbol == "X" && dup_c.is_some_and(|at| i >= at) {
            coding.push_str(&unit.replacen("CCCCCCCA", "CCCCCCCCA", 1));
            dup_c = None;
        } else {
            coding.push_str(unit);
        }
    }
    Ok(revcomp(coding.as_bytes()))
}

#[test]
fn muc1_frameshift_mutation() -> TestResult {
    let id = "ADTKD_MUC1";
    let pack: serde_json::Value = serde_json::from_str(&shipped_pack(id)?)?;
    let array = |n, dup_c| muc1(&pack["units"], n, dup_c);
    let (short, wild, mutant) = (array(12, None)?, array(16, None)?, array(16, Some(14))?);
    let het = |b: &Vec<u8>| [(short.clone(), 20, None), (b.clone(), 20, None)];
    // Every read ends 500 bp into the 1,561 bp array, before the mutated unit.
    let partial = vec![(mutant.clone(), Sampling::Censored(20, 500))];
    let r = array(10, None)?;
    let cases = [
        spanned("MUC1_TRUE_WILD_TYPE", &r, &het(&wild)).with_pack(id),
        spanned("MUC1_TRUE_DUPC_CARRIER", &r, &het(&mutant)).with_pack(id),
        Case::new("MUC1_NO_SPANNING_READ_TRUE_DUPC", &r, partial).with_pack(id),
    ];
    let args = ["--tech", "hifi", "--sex", "XX"];
    Run::new("muc1_hifi", &cases, HIFI, &args)?.check()
}
