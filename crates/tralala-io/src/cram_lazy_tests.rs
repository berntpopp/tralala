//! Light fetches against the full `noodles` decode on `samtools`-written `CRAM`s (skipped
//! without `samtools`): attached and detached mates, mates in other slices, unmapped placed
//! mates, clips, indels, skips, padding, reads without stored qualities, `dx` tags, names left
//! out, embedded and no reference, `CRAM` 3.0 and 3.1 codecs, and the `noodles` fallback.

use std::fmt::Write as _;
use std::path::{Path, PathBuf};

use super::*;
use crate::bam::BamRecord;
use crate::test_support::{samtools, samtools_ready};

#[path = "cram_parity_tests.rs"]
mod parity;

type TestResult = Result<(), Box<dyn std::error::Error>>;

const LEN: usize = 30_000;

/// xorshift bases `ACGT`.
fn bases(x: &mut u64, n: usize) -> Vec<u8> {
    (0..n)
        .map(|_| {
            *x ^= *x << 13;
            *x ^= *x >> 7;
            *x ^= *x << 17;
            b"ACGT"[usize::try_from(*x % 4).unwrap_or(0)]
        })
        .collect()
}

/// The read a `CIGAR` (`(op, len)`) takes from `refseq` at 0-based `p0`, one base changed.
fn read_of(refseq: &[u8], p0: usize, cigar: &[(char, usize)], x: &mut u64) -> Vec<u8> {
    let (mut read, mut at) = (Vec::new(), p0);
    for &(op, n) in cigar {
        match op {
            'M' => {
                read.extend_from_slice(&refseq[at..at + n]);
                at += n;
            }
            'I' | 'S' => read.extend(bases(x, n)),
            'D' | 'N' => at += n,
            _ => {}
        }
    }
    if let Some(b) = read.get_mut(7) {
        *b = if *b == b'A' { b'C' } else { b'A' };
    }
    read
}

fn cigar_text(cigar: &[(char, usize)]) -> String {
    cigar.iter().fold(String::new(), |mut s, (op, n)| {
        let _ = write!(s, "{n}{op}");
        s
    })
}

const CIGARS: [&[(char, usize)]; 5] = [
    &[('M', 50)],
    &[
        ('S', 5),
        ('M', 20),
        ('I', 2),
        ('M', 10),
        ('D', 3),
        ('M', 13),
    ],
    &[('H', 3), ('M', 25), ('N', 100), ('M', 25)],
    &[('M', 20), ('P', 1), ('M', 30)],
    &[('M', 45), ('S', 5)],
];

/// One `SAM` line of read `name` (no qualities when it has a `dx` tag in `extra`).
fn line(
    (name, flag): (&str, u16),
    (pos, mpos, tlen): (usize, usize, i64),
    (cigar, seq): (&str, &[u8]),
    extra: &str,
) -> String {
    let (cig, mapq) = if flag & 0x4 != 0 {
        ("*", 0)
    } else {
        (cigar, 60)
    };
    let rnext = if mpos == 0 { "*" } else { "=" };
    let qual = if extra.contains("dx:i") {
        "*".to_owned()
    } else {
        "I".repeat(seq.len())
    };
    let seq = String::from_utf8_lossy(seq);
    format!(
        "{name}\t{flag}\tc1\t{pos}\t{mapq}\t{cig}\t{rnext}\t{mpos}\t{tlen}\t{seq}\t{qual}{extra}"
    )
}

/// The records of template `i` at 1-based `pos`: kinds cycle through attached, far (detached),
/// unmapped mate, `dx:i:-1`, and a secondary plus a supplementary record. Second reads carry
/// `dx:i:1` and no qualities.
fn pair(refseq: &[u8], i: usize, pos: usize, x: &mut u64) -> Vec<(usize, String)> {
    let name = format!("t{i}");
    let (c1, c2) = (CIGARS[i % CIGARS.len()], CIGARS[0]);
    let r1 = read_of(refseq, pos - 1, c1, x);
    let mpos = if i % 5 == 1 { pos + 9_000 } else { pos + 60 };
    let r2 = read_of(refseq, mpos - 1, c2, x);
    let tlen = i64::try_from(mpos + 50 - pos).unwrap_or(0);
    let (t1, t2) = (cigar_text(c1), cigar_text(c2));
    if i % 5 == 2 {
        let at = (pos, pos, 0);
        return vec![
            (pos, line((&name, 0x49), at, (&t1, &r1), "")),
            (pos, line((&name, 0x85), at, ("*", &r2), "")),
        ];
    }
    let extra = if i % 5 == 3 { "\tdx:i:-1" } else { "\tNM:i:1" };
    let mut out = vec![
        (
            pos,
            line((&name, 0x63), (pos, mpos, tlen), (&t1, &r1), extra),
        ),
        (
            mpos,
            line((&name, 0x93), (mpos, pos, -tlen), (&t2, &r2), "\tdx:i:1"),
        ),
    ];
    if i % 5 == 4 {
        let (p, s) = (pos + 200, &refseq[pos + 199..pos + 239]);
        out.push((p, line((&name, 0x141), (p, 0, 0), ("40M", s), "")));
        out.push((p, line((&name, 0x881), (p, 0, 0), ("40M", s), "")));
    }
    out
}

/// The `@SQ` line of a contig with its `M5`: `samtools` adds one, and the reference's local path
/// (`UR`), to a `CRAM` whose header has none.
fn sq_line(name: &str, seq: &[u8]) -> String {
    use md5::{Digest as _, Md5};
    let hex = Md5::digest(seq.to_ascii_uppercase());
    let hex = hex.iter().fold(String::new(), |mut s, b| {
        let _ = write!(s, "{b:02x}");
        s
    });
    format!("@SQ\tSN:{name}\tLN:{}\tM5:{hex}\n", seq.len())
}

/// A one-contig `FASTA` (with a lowercase stretch, an `N` run and an `R`) and its `SAM`.
fn write_inputs(dir: &Path) -> std::io::Result<(PathBuf, PathBuf)> {
    std::fs::create_dir_all(dir)?;
    let mut x = 0x9e37_79b9_u64;
    let mut refseq = bases(&mut x, LEN);
    refseq[2_000..2_100].make_ascii_lowercase();
    refseq[4_000..4_030].fill(b'N');
    refseq[5_000] = b'R';
    let mut recs = Vec::new();
    for (i, pos) in (100..LEN - 9_500).step_by(73).enumerate() {
        recs.extend(pair(&refseq, i, pos, &mut x));
    }
    recs.sort_by_key(|r| r.0);
    let mut sam = format!("@HD\tVN:1.6\tSO:coordinate\n{}", sq_line("c1", &refseq));
    for (_, l) in &recs {
        let _ = writeln!(sam, "{l}");
    }
    for i in 0..6 {
        let s = String::from_utf8_lossy(&bases(&mut x, 30)).into_owned();
        let _ = writeln!(sam, "u{i}\t77\t*\t0\t0\t*\t*\t0\t0\t{s}\t*");
        let _ = writeln!(sam, "u{i}\t141\t*\t0\t0\t*\t*\t0\t0\t{s}\t*");
    }
    let (fa, sam_path) = (dir.join("r.fa"), dir.join("r.sam"));
    std::fs::write(&fa, format!(">c1\n{}\n", String::from_utf8_lossy(&refseq)))?;
    std::fs::write(&sam_path, sam)?;
    Ok((fa, sam_path))
}

/// What a light fetch keeps of a record.
fn light_view(f: &BamRecord) -> BamRecord {
    BamRecord {
        virtual_offset: f.virtual_offset,
        ref_id: f.ref_id,
        pos0: f.pos0,
        mapq: f.mapq,
        flag: f.flag,
        next_ref_id: -1,
        next_pos0: -1,
        tlen: f.tlen,
        qname: f.qname.clone(),
        cigar: f.cigar.clone(),
        seq: f.seq.clone(),
        dx: f.dx,
        ..BamRecord::default()
    }
}

fn check_direct_full(
    cram: &Path,
    fa: &Path,
    light: bool,
) -> Result<Vec<BamRecord>, Box<dyn std::error::Error>> {
    let all = [(0, u64::try_from(LEN)?)];
    let mut full_rdr = CramIndexedReader::open(cram, fa)?;
    let full = full_rdr.fetch_intervals_by_id(0, &all)?;
    let mut noodles_rdr = CramIndexedReader::open(cram, fa)?;
    noodles_rdr.own_codecs = false;
    assert_eq!(full, noodles_rdr.fetch_intervals_by_id(0, &all)?);
    if light {
        assert_eq!(full_rdr.shared.reference.loaded_ids(), Vec::<usize>::new());
    }
    Ok(full)
}

/// Light fetch of the whole contig against the full one: records of a template `whole` keeps
/// are full, the others light, or full (`light` false) where `noodles` decoded the container.
/// Returns how many records not kept whole came back full.
fn compare(cram: &Path, fa: &Path, light: bool) -> Result<usize, Box<dyn std::error::Error>> {
    let whole = |q: &[u8]| q.ends_with(b"0");
    let some = |r: &BamRecord| Some(r.clone());
    let all = [(0, u64::try_from(LEN)?)];
    let refseq: Vec<u8> = (std::fs::read(fa)?.split(|&b| b == b'\n'))
        .skip(1)
        .flatten()
        .copied()
        .collect();
    let full = check_direct_full(cram, fa, light)?;
    let mut full_rdr = CramIndexedReader::open(cram, fa)?;
    let mut rdr = CramIndexedReader::open(cram, fa)?;
    let lite = rdr.fetch_intervals_lite(0, &all, &some, &whole)?;
    assert!(full.len() > 600, "{}", full.len());
    // A full decode carries `NM` even untagged (samtools stores none by default; ws-42 r2): the
    // fixture tags some first reads `NM:i:1`, every other mapped record gets its true edits.
    for f in full.iter().filter(|f| !f.is_unmapped() && f.nm != Some(1)) {
        let q = String::from_utf8_lossy(&f.qname);
        assert_eq!(f.nm, f.reference_edits(&refseq), "{q}");
    }
    assert_eq!(lite.len(), full.len());
    let mut fell_back = 0;
    for (l, f) in lite.iter().zip(&full) {
        let kept = whole(&f.qname);
        let mut want = if kept { f.clone() } else { light_view(f) };
        if light && !kept && l.nm.is_some() {
            // `NM` of a light record comes from its features, not the stored tag.
            let q = String::from_utf8_lossy(&f.qname);
            assert_eq!(l.nm, f.reference_edits(&refseq), "{q}");
            want.nm = l.nm;
        }
        fell_back += usize::from(!kept && l == f);
        if light || *l != *f {
            assert_eq!(*l, want, "{}", String::from_utf8_lossy(&f.qname));
        }
    }
    // A window: the records overlapping it, in the same order.
    let win = [(5_000, 5_400), (12_000, 12_050)];
    let a = full_rdr.fetch_intervals_by_id(0, &win)?;
    let b = rdr.fetch_intervals_lite(0, &win, &some, &|_| true)?;
    assert_eq!(a, b);
    // Light records alone decode against slice spans read from the `FASTA`: no whole contig.
    let mut fresh = CramIndexedReader::open(cram, fa)?;
    let none = fresh.fetch_intervals_lite(0, &all, &some, &|_| false)?;
    assert_eq!(none.len(), full.len());
    let loaded = fresh.shared.reference.loaded_ids();
    assert_eq!(loaded.is_empty(), light, "{loaded:?}");
    Ok(fell_back)
}

/// `samtools view --output-fmt` options of the committed fixtures `v{i}.cram`, and whether the
/// light decode reads every container (bzip2 and arithmetic-coded ones go to `noodles`).
const VARIANTS: [(&str, bool); 8] = [
    ("cram,version=3.0,seqs_per_slice=40", true),
    (
        "cram,version=3.1,seqs_per_slice=40,slices_per_container=3",
        true,
    ),
    ("cram,version=3.0,lossy_names=1,seqs_per_slice=300", true),
    ("cram,version=3.1", true),
    ("cram,version=3.0,embed_ref=1,seqs_per_slice=200", true),
    ("cram,version=3.0,no_ref=1,seqs_per_slice=200", true),
    ("cram,version=3.0,use_bzip2=1,use_rans=0,use_lzma=0", false),
    ("cram,version=3.1,archive", false),
];

fn fixture_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/lazy")
}

/// Rewrites the fixtures: `cargo test -p tralala-io --features cram --lib -- --ignored
/// regenerate_lazy_cram_fixtures` (needs `samtools`; written with samtools 1.22.1).
#[test]
#[ignore = "rewrites the committed fixtures"]
fn regenerate_lazy_cram_fixtures() -> TestResult {
    let dir = fixture_dir();
    let (fa, sam) = write_inputs(&dir)?;
    let (fa_s, sam_s) = (fa.to_str().ok_or("path")?, sam.to_str().ok_or("path")?);
    samtools(&["faidx", fa_s])?;
    for (i, (fmt, _)) in VARIANTS.iter().enumerate() {
        let cram = dir.join(format!("v{i}.cram"));
        let cram_s = cram.to_str().ok_or("path")?;
        let view = [
            "view",
            "-C",
            "--no-PG",
            "-T",
            fa_s,
            "--output-fmt",
            fmt,
            "-o",
            cram_s,
            sam_s,
        ];
        samtools(&view)?;
        parity::strip_local_paths(&cram, &sam)?;
    }
    parity::write_bam(&sam, &dir.join("reads.bam"))?;
    std::fs::remove_file(&sam)?;
    parity::write_multi_fixture(&dir)?;
    Ok(())
}

#[test]
fn light_fetches_equal_the_full_decode_minus_qualities_tags_and_mates() -> TestResult {
    let dir = fixture_dir();
    let fa = dir.join("r.fa");
    for (i, (fmt, light)) in VARIANTS.iter().enumerate() {
        let fell_back = compare(&dir.join(format!("v{i}.cram")), &fa, *light)?;
        assert_eq!(fell_back > 0, !*light, "{fmt}");
    }
    Ok(())
}

#[test]
fn siblings_share_one_crai() -> TestResult {
    let dir = fixture_dir();
    let rdr = CramIndexedReader::open(&dir.join("v0.cram"), &dir.join("r.fa"))?;
    let sib = rdr.siblings().open()?;
    assert!(Arc::ptr_eq(&rdr.shared.index, &sib.shared.index));
    Ok(())
}

fn write_multi_ref_cram(dir: &Path) -> Result<(PathBuf, PathBuf), Box<dyn std::error::Error>> {
    std::fs::create_dir_all(dir)?;
    let mut x = 0x1234_5678_9abc_def0_u64;
    let (r1, r2) = (bases(&mut x, 2_000), bases(&mut x, 2_000));
    let (fa, sam_p, cram_p) = (dir.join("m.fa"), dir.join("m.sam"), dir.join("m.cram"));
    std::fs::write(
        &fa,
        format!(
            ">c1\n{}\n>c2\n{}\n",
            String::from_utf8_lossy(&r1),
            String::from_utf8_lossy(&r2)
        ),
    )?;
    let mut sam =
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:2000\n@SQ\tSN:c2\tLN:2000\n".to_owned();
    for (ci, (cname, rseq)) in [("c1", &r1), ("c2", &r2)].iter().enumerate() {
        for j in 0..8 {
            let pos = 100 + j * 150;
            let seq = read_of(rseq, pos - 1, CIGARS[j % CIGARS.len()], &mut x);
            let cig = cigar_text(CIGARS[j % CIGARS.len()]);
            let _ = writeln!(
                sam,
                "r{ci}_{j}\t0\t{cname}\t{pos}\t60\t{cig}\t*\t0\t0\t{}\t{}",
                String::from_utf8_lossy(&seq),
                "I".repeat(seq.len())
            );
        }
    }
    std::fs::write(&sam_p, sam)?;
    let (fa_s, sam_s, cram_s) = (
        fa.to_str().ok_or("fa")?,
        sam_p.to_str().ok_or("sam")?,
        cram_p.to_str().ok_or("cram")?,
    );
    let fmt = "cram,version=3.1,seqs_per_slice=100,multi_seq_per_slice=1";
    samtools(&["faidx", fa_s])?;
    let args = [
        "view",
        "-C",
        "-T",
        fa_s,
        "--output-fmt",
        fmt,
        "-o",
        cram_s,
        sam_s,
    ];
    samtools(&args)?;
    samtools(&["index", cram_s])?;
    Ok((fa, cram_p))
}

/// Multi-reference `CRAM` 3.1 slice (`ref_id == -2`): `cram_lite` decodes reads from multiple
/// contigs with windowed `FASTA` reads (zero whole-contig loads) and matches `noodles` full decode.
#[test]
fn multi_ref_slice_light_fetch_matches_full_without_whole_contig_load() -> TestResult {
    use std::sync::atomic::{AtomicU64, Ordering};
    static NEXT: AtomicU64 = AtomicU64::new(0);
    struct Cleanup(PathBuf);
    impl Drop for Cleanup {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }
    if !samtools_ready("multi_ref_slice_light_fetch_matches_full_without_whole_contig_load")? {
        return Ok(());
    }
    let id = NEXT.fetch_add(1, Ordering::Relaxed);
    let dir = std::env::temp_dir().join(format!("tralala_multiref_{}_{id}", std::process::id()));
    let _guard = Cleanup(dir.clone());
    let (fa, cram_p) = write_multi_ref_cram(&dir)?;
    let mut full_rdr = CramIndexedReader::open(&cram_p, &fa)?;
    let mut lite_rdr = CramIndexedReader::open(&cram_p, &fa)?;
    let some = |r: &BamRecord| Some(r.clone());
    for rid in 0..2 {
        let full = full_rdr.fetch_intervals_by_id(rid, &[(0, 2_000)])?;
        let lite = lite_rdr.fetch_intervals_lite(rid, &[(0, 2_000)], &some, &|_| false)?;
        assert_eq!(full.len(), 8);
        assert_eq!(lite.len(), full.len());
        for (l, f) in lite.iter().zip(&full) {
            let mut want = light_view(f);
            want.nm = l.nm;
            assert_eq!(*l, want);
        }
    }
    assert_eq!(lite_rdr.shared.reference.loaded_ids(), Vec::<usize>::new());
    Ok(())
}

type AdvRow = (
    &'static str,
    u16,
    u8,
    usize,
    &'static str,
    (&'static str, usize, i64),
    usize,
    &'static str,
);

const ADV_ROWS: &[AdvRow] = &[
    (
        "same_eq",
        0x63,
        0,
        100,
        "80M",
        ("=", 100, 80),
        80,
        "\tHP:i:1\trq:f:0.995",
    ),
    (
        "same_eq",
        0x93,
        0,
        100,
        "80M",
        ("=", 100, -80),
        80,
        "\tHP:i:2\tSA:Z:c2,1,+,50M,60,0;",
    ),
    (
        "contain",
        0x63,
        0,
        300,
        "100M",
        ("=", 320, 100),
        100,
        "\tMM:Z:C+m?,0;\tML:B:C,200",
    ),
    ("contain", 0x93, 0, 320, "40M", ("=", 300, -100), 40, ""),
    ("same_diff", 0x63, 0, 500, "60M", ("=", 500, 100), 60, ""),
    ("same_diff", 0x93, 0, 500, "100M", ("=", 500, -100), 100, ""),
    ("same_long", 0x63, 0, 700, "100M", ("=", 700, 100), 100, ""),
    ("same_long", 0x93, 0, 700, "60M", ("=", 700, -100), 60, ""),
    ("rf_pair", 0x53, 0, 900, "50M", ("=", 960, 110), 50, ""),
    ("rf_pair", 0xa3, 0, 960, "50M", ("=", 900, -110), 50, ""),
    ("map_unmap", 0x49, 0, 1100, "50M", ("=", 1100, 0), 50, ""),
    ("map_unmap", 0x85, 0, 1100, "*", ("=", 1100, 0), 50, ""),
    ("three_seg", 0x63, 0, 1300, "50M", ("=", 1420, 170), 50, ""),
    ("three_seg", 0x861, 0, 1360, "40M", ("=", 1420, 0), 40, ""),
    ("three_seg", 0x93, 0, 1420, "50M", ("=", 1300, -170), 50, ""),
    ("chain3", 0x63, 0, 1500, "40M", ("=", 1540, 120), 40, ""),
    ("chain3", 0x23, 0, 1540, "40M", ("=", 1580, 0), 40, ""),
    ("chain3", 0x93, 0, 1580, "40M", ("=", 1500, -120), 40, ""),
    ("xcontig", 0x61, 0, 1600, "50M", ("c2", 200, 0), 50, ""),
    ("chain3_neg", 0x63, 0, 1700, "40M", ("=", 1740, 120), 40, ""),
    (
        "chain3_neg",
        0x23,
        0,
        1740,
        "40M",
        ("=", 1780, -120),
        40,
        "",
    ),
    (
        "chain3_neg",
        0x93,
        0,
        1780,
        "40M",
        ("=", 1700, -120),
        40,
        "",
    ),
    ("xcontig", 0x91, 1, 200, "50M", ("c1", 1600, 0), 50, ""),
    ("c2_pair", 0x63, 1, 400, "50M", ("=", 480, 130), 50, ""),
    ("c2_pair", 0x93, 1, 480, "50M", ("=", 400, -130), 50, ""),
    ("c2_ovl", 0x63, 1, 600, "100M", ("=", 620, 100), 100, ""),
    ("c2_ovl", 0x93, 1, 620, "60M", ("=", 600, -100), 60, ""),
    ("same_rf", 0x53, 1, 800, "50M", ("=", 800, -80), 50, ""),
    ("same_rf", 0xa3, 1, 800, "80M", ("=", 800, 80), 80, ""),
];

fn write_adv_sam(r1: &[u8], r2: &[u8]) -> String {
    let mut sam = format!(
        "@HD\tVN:1.6\tSO:coordinate\n{}{}",
        sq_line("c1", r1),
        sq_line("c2", r2)
    );
    for &(q, f, rid, p, c, (rnext, pnext, tlen), len, aux) in ADV_ROWS {
        let (rn, seq) = if rid == 0 {
            ("c1", &r1[p - 1..p - 1 + len])
        } else {
            ("c2", &r2[p - 1..p - 1 + len])
        };
        let _ = writeln!(
            sam,
            "{q}\t{f}\t{rn}\t{p}\t{}\t{c}\t{rnext}\t{pnext}\t{tlen}\t{}\t{}{aux}",
            if f & 0x4 == 0 { 60 } else { 0 },
            String::from_utf8_lossy(seq),
            "I".repeat(len)
        );
    }
    sam
}

fn verify_adv_headers(
    hdr_rdr: &mut CramIndexedReader,
    rid: usize,
    full: &[BamRecord],
    tag: &str,
) -> TestResult {
    let hdrs = hdr_rdr.fetch_intervals_headers(rid, &[(0, 3_000)], &|r| Some(r.clone()))?;
    assert_eq!(hdrs.len(), full.len(), "{tag} hdrs rid={rid}");
    let mut hdr_voffs = FxHashSet::default();
    for (h, f) in hdrs.iter().zip(full) {
        assert_eq!(
            (h.ref_id, h.pos0, h.flag, h.mapq, h.tlen, h.reference_end0()),
            (f.ref_id, f.pos0, f.flag, f.mapq, f.tlen, f.reference_end0()),
            "{tag} hdr rid={rid}"
        );
        assert!(hdr_voffs.insert(h.virtual_offset), "{tag} dup hdr voff");
        assert!(h.seq.is_empty() && h.qual.is_empty() && h.qname.is_empty());
    }
    let sub = hdr_rdr.fetch_intervals_headers(rid, &[(0, 500)], &|r| Some(r.virtual_offset))?;
    assert!(sub.iter().all(|v| hdr_voffs.contains(v)), "{tag} voff");
    Ok(())
}

fn verify_adv_cram(cram_p: &Path, fa: &Path, tag: &str) -> TestResult {
    let mut full_rdr = CramIndexedReader::open(cram_p, fa)?;
    let mut noodles_rdr = CramIndexedReader::open(cram_p, fa)?;
    noodles_rdr.own_codecs = false;
    let mut lite_rdr = CramIndexedReader::open(cram_p, fa)?;
    let mut hdr_rdr = CramIndexedReader::open(cram_p, fa)?;
    let some = |r: &BamRecord| Some(r.clone());
    for rid in 0..2 {
        let full = full_rdr.fetch_intervals_by_id(rid, &[(0, 3_000)])?;
        let noodles = noodles_rdr.fetch_intervals_by_id(rid, &[(0, 3_000)])?;
        assert_eq!(full, noodles, "{tag} direct_full rid={rid}");
        let lite = lite_rdr.fetch_intervals_lite(rid, &[(0, 3_000)], &some, &|_| false)?;
        assert_eq!(lite.len(), full.len(), "{tag} rid={rid}");
        for (l, f) in lite.iter().zip(&full) {
            let mut want = light_view(f);
            want.nm = l.nm;
            assert_eq!(
                *l,
                want,
                "{tag} rid={rid} q={}",
                String::from_utf8_lossy(&f.qname)
            );
        }
        verify_adv_headers(&mut hdr_rdr, rid, &full, tag)?;
    }
    for rdr in [&full_rdr, &lite_rdr, &hdr_rdr] {
        let loaded = rdr.shared.reference.loaded_ids();
        assert_eq!(loaded, Vec::<usize>::new(), "{tag}");
    }
    Ok(())
}

struct TempDir(PathBuf);
impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

#[test]
fn adversarial_tlen_multiref_and_tags_parity() -> TestResult {
    use std::sync::atomic::{AtomicU64, Ordering};
    static NEXT: AtomicU64 = AtomicU64::new(0);
    if !samtools_ready("adversarial_tlen_multiref_and_tags_parity")? {
        return Ok(());
    }
    let id = NEXT.fetch_add(1, Ordering::Relaxed);
    let dir = std::env::temp_dir().join(format!("tralala_adv_cram_{}_{id}", std::process::id()));
    let _guard = TempDir(dir.clone());
    std::fs::create_dir_all(&dir)?;
    let mut x = 0xdead_beef_cafe_babe_u64;
    let (r1, r2) = (bases(&mut x, 3_000), bases(&mut x, 3_000));
    let (fa, sam_p) = (dir.join("a.fa"), dir.join("a.sam"));
    let (s1, s2) = (String::from_utf8_lossy(&r1), String::from_utf8_lossy(&r2));
    std::fs::write(&fa, format!(">c1\n{s1}\n>c2\n{s2}\n"))?;
    std::fs::write(&sam_p, write_adv_sam(&r1, &r2))?;
    let (fa_s, sam_s) = (fa.to_str().ok_or("fa")?, sam_p.to_str().ok_or("sam")?);
    samtools(&["faidx", fa_s])?;
    let cases = [
        (
            "m31",
            "cram,version=3.1,seqs_per_slice=100,multi_seq_per_slice=1",
        ),
        (
            "m30_lossy",
            "cram,version=3.0,seqs_per_slice=100,multi_seq_per_slice=1,lossy_names=1",
        ),
        ("s30", "cram,version=3.0,seqs_per_slice=100"),
    ];
    for (tag, fmt) in cases {
        let cram_p = dir.join(format!("{tag}.cram"));
        let cram_s = cram_p.to_str().ok_or("cram")?;
        let args = [
            "view",
            "-C",
            "-T",
            fa_s,
            "--output-fmt",
            fmt,
            "-o",
            cram_s,
            sam_s,
        ];
        samtools(&args)?;
        samtools(&["index", cram_s])?;
        verify_adv_cram(&cram_p, &fa, tag)?;
    }
    Ok(())
}

/// `headers_fallback` assigns the same `header_virtual_offset(offset, k)` as `headers_mapped`
/// (no double-counting when one window falls back and the next skips a slice), and `prepare_jobs`
/// marks only containers shared by `>= 2` jobs as `edge`.
#[test]
fn headers_fallback_voff_parity_and_prepare_jobs_edge_tracking() -> TestResult {
    let dir = fixture_dir();
    let (cram, fa) = (dir.join("v0.cram"), dir.join("r.fa"));
    let iv = [(0, u64::try_from(LEN)?)];
    let mut rdr = CramIndexedReader::open(&cram, &fa)?;
    let offsets = container_offsets(&rdr.shared.index.crai, 0, &iv);
    assert!(offsets.len() >= 2);
    let raws = rdr.read_raw_batch(&[(offsets[0], None)])?;
    let hit = |id: Option<usize>, sp: Option<(u64, u64)>| id == Some(0) && sp.is_some();
    let keep = |r: &BamRecord| Some((r.pos0, r.tlen));
    let mapped = rdr.headers_mapped((offsets[0], &raws[0]), (0, &iv, None), hit, &keep)?;
    let fallback = rdr.headers_fallback(offsets[0], &raws[0], hit, &keep)?;
    assert_eq!(mapped, fallback, "headers_mapped vs headers_fallback voffs");
    // Single-job batch -> no shared containers; two overlapping jobs -> shared edge container.
    rdr.prepare_jobs(&[(0, vec![(0, 500)])]);
    assert!(!rdr.is_edge_container(offsets[0], true));
    let sub_a = rdr.fetch_intervals_by_id(0, &[(0, 500)])?;
    rdr.clear_jobs();
    assert!(rdr.is_edge_container(offsets[0], true));
    let sub_b = rdr.fetch_intervals_by_id(0, &[(0, 500)])?;
    assert_eq!(sub_a, sub_b);
    rdr.prepare_jobs(&[(0, vec![(0, 100)]), (0, vec![(100, 200)])]);
    assert!(rdr.is_edge_container(offsets[0], false));
    rdr.clear_jobs();
    Ok(())
}
