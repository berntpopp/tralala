#!/usr/bin/env python3
# mkfa.py: per-slice N-padded FASTA (real contig name, region at true offset, full contig length from BAM @SQ) like edge2/fa
import glob, os, subprocess, sys
OUT = os.path.expanduser("~/development/_data/work/tmp/cdbg/fa")
os.makedirs(OUT, exist_ok=True)
W = 70
def write(src, bam, dst):
    lines = open(src).read().split("\n")
    hdr = lines[0][1:].split()[0]
    if sum(1 for l in lines if l.startswith(">")) != 1: return "multi-contig"
    chrom, rng = hdr.rsplit(":", 1); start, end = map(int, rng.split("-"))
    seq = "".join(lines[1:]).strip()
    assert len(seq) == end - start + 1, (src, len(seq), start, end)
    sq = subprocess.run(["samtools", "view", "-H", bam], capture_output=True, text=True).stdout
    ln = next(int(f[3:]) for l in sq.splitlines() if l.startswith("@SQ") and f"SN:{chrom}\t" in l + "\t" for f in l.split("\t") if f.startswith("LN:"))
    full = "N" * (start - 1) + seq + "N" * (ln - end)
    assert len(full) == ln
    tmp = dst + ".tmp"
    with open(tmp, "w") as f:
        f.write(f">{chrom}\n")
        for i in range(0, ln, W): f.write(full[i:i + W] + "\n")
    os.rename(tmp, dst)
    subprocess.run(["samtools", "faidx", dst], check=True)
    return f"{chrom}:{start}-{end} LN={ln}"
for i, suf in enumerate(["", "2", "3", "4", "5", "6", "7"]):
    for d in sorted(glob.glob(os.path.expanduser(f"~/development/_data/work/tmp/short_slices{suf}/*/"))):
        L = os.path.basename(d.rstrip("/")); dst = f"{OUT}/s{suf}.{L}.fa"
        src = glob.glob(d + "*.region.fa")
        if len(src) != 1: print(f"s{suf}/{L} nofa"); continue
        print(f"s{suf}/{L}", write(src[0], d + "sim.mates.bam", dst), flush=True)
