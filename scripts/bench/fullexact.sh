#!/bin/bash
# usage: fullexact.sh BIN [EXTRA_ARGS...] ; per slice AL-derived units (round(AL/motif_len), motif_len = first truth MOTIFS) vs truth.vcf, then "EXACT n/m"
B=$1; shift; EXTRA="$*"
units() { awk -v ml="$2" '!/^#/{n=split($9,k,":");split($10,v,":");for(i=1;i<=n;i++)if(k[i]=="AL"){m=split(v[i],a,",");s="";for(j=1;j<=m;j++)s=s (j>1?",":"") (a[j]=="."?".":int(a[j]/ml+0.5));print s}; exit}' "$1" | tr ',' '\n' | sort -n | paste -sd,; }
run() {
  B=$1; d=$2; p=$3; shift 3; L=$(basename $d); fa=~/development/_data/work/tmp/cdbg/fa/$p.$L.fa
  [ -f $fa ] || { echo "$p/$L nofa"; return; }
  o=$(mktemp -d -p ~/development/_data/work/tmp/cdbg)
  $B call -r $d/sim.mates.bam -f $fa -c $d/trgt.bed --catalog-format trgt --sex $(case $L in *_XY*) echo XY;; *) echo XX;; esac) -t 1 -o $o/c.vcf "$@" 2>/dev/null
  ml=$(grep -v '^#' $d/truth.vcf | head -1 | grep -o 'MOTIFS=[^;,]*' | cut -d= -f2 | tr -d '\n' | wc -c)
  t=$(units $d/truth.vcf $ml); c=$(units $o/c.vcf $ml)
  echo "$p/$L ml=$ml truth=$t call=${c:-none}$([ -n "$c" ] && [ "$t" = "$c" ] && echo ' EXACT')"; rm -rf $o
}
export -f run units
OUT=$(mktemp -p ~/development/_data/work/tmp/cdbg)
for s in "1:" "2:2" "3:3" "4:4" "5:5" "6:6" "7:7"; do i=${s%%:*}; suf=${s#*:}; dir=~/development/_data/work/tmp/short_slices$suf; [ $i = 1 ] && dir=~/development/_data/work/tmp/short_slices
  for d in $dir/*/; do echo "$B $d s$suf${EXTRA:+ $EXTRA}"; done; done | xargs -P 12 -L1 bash -c 'run "$@"' _ | sort > $OUT
cat $OUT; echo "EXACT $(grep -c ' EXACT$' $OUT)/$(grep -vc ' nofa$' $OUT)"; rm -f $OUT
