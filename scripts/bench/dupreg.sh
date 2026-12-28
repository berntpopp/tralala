#!/bin/bash
# usage: dupreg.sh BIN... ; pack REPCN per c2b_regress_dup slice
FA=~/development/_data/altaf-public/ref/hg38.analysisSet.fa
for d in ~/development/_data/work/tmp/c2b_regress_dup/*/; do n=$(basename $d); [ -f $d/truth.vcf ] || continue
  t=$(grep -v '^#' $d/truth.vcf | head -1 | awk '{n=split($9,k,":");split($10,v,":");for(i=1;i<=n;i++)if(k[i]=="REPCN")print v[i]}')
  rec=""; for v in R28n C2B2; do f=$d/calls.tralala_pack.it4$v.tsv; [ -f $f ] && rec="$rec $v=$(tail -1 $f | cut -f9)"; done
  out=""; for b in "$@"; do p=$($b call -r $d/sim.mates.bam -f $FA -p $d/pack.json --sex XX -t 1 -o /dev/null --tsv /dev/stdout 2>/dev/null | tail -1 | cut -f9); out="$out $(basename $b)=$p"; done
  echo "$n truth=$t |$rec |$out"
done
