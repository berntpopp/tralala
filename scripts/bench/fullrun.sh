#!/bin/bash
# usage: fullrun.sh BIN OUT [EXTRA_ARGS...] ; like runall.sh but records md5 of the full VCF body + header
B=$1; OUT=$2; shift 2; EXTRA="$*"; : > $OUT
run() {
  B=$1; d=$2; p=$3; shift 3; L=$(basename $d); fa=~/development/_data/work/tmp/cdbg/fa/$p.$L.fa
  [ -f $fa ] || { echo "$p/$L nofa"; return; }
  o=$(mktemp -d -p ~/development/_data/work/tmp/cdbg)
  $B call -r $d/sim.mates.bam -f $fa -c $d/trgt.bed --catalog-format trgt --sex $(case $L in *_XY*) echo XY;; *) echo XX;; esac) -t 1 -o $o/c.vcf --json $o/c.json --tsv $o/c.tsv "$@" 2>/dev/null
  echo "$p/$L rc=$? vcf=$(md5sum < $o/c.vcf | cut -c1-32) json=$(md5sum < $o/c.json | cut -c1-32) tsv=$(md5sum < $o/c.tsv | cut -c1-32) n=$(grep -vc '^#' $o/c.vcf)"; rm -rf $o
}
export -f run
for s in "1:" "2:2" "3:3" "4:4" "5:5" "6:6" "7:7"; do i=${s%%:*}; suf=${s#*:}; dir=~/development/_data/work/tmp/short_slices$suf; [ $i = 1 ] && dir=~/development/_data/work/tmp/short_slices
  for d in $dir/*/; do echo "$B $d s$suf${EXTRA:+ $EXTRA}"; done; done | xargs -P 12 -L1 bash -c 'run "$@"' _ >> $OUT
sort -o $OUT $OUT
