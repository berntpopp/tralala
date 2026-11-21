//! Light fetches against the full `noodles` decode on `samtools`-written `CRAM`s (skipped
//! without `samtools`): attached and detached mates, mates in other slices, unmapped placed
//! mates, clips, indels, skips, padding, reads without stored qualities, `dx` tags, names left
//! out, embedded and no reference, `CRAM` 3.0 and 3.1 codecs, and the `noodles` fallback (2.1).

use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::process::Command;

use super::*;
use crate::bam::{BamRecord, CigarKind};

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
    let mut sam = format!("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:{LEN}\n");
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

fn samtools(args: &[&str]) -> bool {
    Command::new("samtools")
        .args(args)
        .output()
        .is_ok_and(|o| o.status.success())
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
        tlen: 0,
        qname: f.qname.clone(),
        cigar: f.cigar.clone(),
        seq: f.seq.clone(),
        dx: f.dx,
        ..BamRecord::default()
    }
}

/// Edits of mapped `r` against `refseq`: mismatched aligned bases plus inserted and deleted bp.
fn true_edits(r: &BamRecord, refseq: &[u8]) -> u32 {
    let (mut rp, mut qp, mut edits) = (usize::try_from(r.pos0).unwrap_or(0), 0, 0);
    for op in &r.cigar {
        let n = op.len() as usize;
        match op.kind() {
            CigarKind::Match => {
                // A non-`ACGT` reference base (`R`, `N`) decodes as the read's `N`.
                let base = |b: u8| match b.to_ascii_uppercase() {
                    c @ (b'A' | b'C' | b'G' | b'T') => c,
                    _ => b'N',
                };
                let diff = |k: &usize| base(refseq[rp + k]) != r.seq[qp + k];
                edits += (0..n).filter(diff).count();
                (rp, qp) = (rp + n, qp + n);
            }
            CigarKind::Ins => (qp, edits) = (qp + n, edits + n),
            CigarKind::Del => (rp, edits) = (rp + n, edits + n),
            CigarKind::SoftClip => qp += n,
            CigarKind::RefSkip => rp += n,
            _ => {}
        }
    }
    u32::try_from(edits).unwrap_or(u32::MAX)
}

/// Light fetch of the whole contig against the full one: records of a template `whole` keeps
/// are full, the others light, or full (`light` false) where `noodles` decoded the container.
/// Returns how many records not kept whole came back full.
fn compare(cram: &Path, fa: &Path, light: bool) -> Result<usize, Box<dyn std::error::Error>> {
    let whole = |q: &[u8]| q.ends_with(b"0");
    let all = [(0, u64::try_from(LEN)?)];
    let refseq: Vec<u8> = (std::fs::read(fa)?.split(|&b| b == b'\n'))
        .skip(1)
        .flatten()
        .copied()
        .collect();
    let mut full_rdr = CramIndexedReader::open(cram, fa)?;
    let full = full_rdr.fetch_intervals_by_id(0, &all)?;
    let mut rdr = CramIndexedReader::open(cram, fa)?;
    let lite = rdr.fetch_intervals_lite(0, &all, &BamRecord::clone, &whole)?;
    assert!(full.len() > 600, "{}", full.len());
    assert_eq!(lite.len(), full.len());
    let mut fell_back = 0;
    for (l, f) in lite.iter().zip(&full) {
        let kept = whole(&f.qname);
        let mut want = if kept { f.clone() } else { light_view(f) };
        if light && !kept && l.nm.is_some() {
            // `NM` of a light record comes from its features, not the stored tag.
            let q = String::from_utf8_lossy(&f.qname);
            assert_eq!(l.nm, Some(true_edits(f, &refseq)), "{q}");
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
    let b = rdr.fetch_intervals_lite(0, &win, &BamRecord::clone, &|_| true)?;
    assert_eq!(a, b);
    Ok(fell_back)
}

/// `samtools view --output-fmt` options of the committed fixtures `v{i}.cram`, and whether the
/// light decode reads every container (the bzip2 one sends containers to `noodles`).
const VARIANTS: [(&str, bool); 7] = [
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
    assert!(samtools(&["faidx", fa_s]), "samtools faidx");
    for (i, (fmt, _)) in VARIANTS.iter().enumerate() {
        let cram = dir.join(format!("v{i}.cram"));
        let cram_s = cram.to_str().ok_or("path")?;
        let view = [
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
        assert!(samtools(&view) && samtools(&["index", cram_s]), "{fmt}");
    }
    std::fs::remove_file(&sam)?;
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
