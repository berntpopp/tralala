#!/bin/bash
# usage: regress.sh BIN... ; AL/MC/REPCN/FILTER per regression slice vs truth
FA=~/development/_data/altaf-public/ref/hg38.analysisSet.fa
for d in ~/development/_data/work/tmp/regress_slices/*/; do n=$(basename $d); t=$(grep -v '^#' $d/truth.vcf | head -1 | awk '{n=split($9,k,":");split($10,v,":");for(i=1;i<=n;i++)if(k[i]=="AL")print v[i]}')
  for b in "$@"; do o=$($b call -r $d/sim.mates.bam -f $FA -c $d/trgt.bed --catalog-format trgt --sex XX -t 1 -o /dev/stdout 2>/dev/null | grep -v '^#' | awk '{n=split($9,k,":");split($10,v,":");for(i=1;i<=n;i++)if(k[i]=="AL"||k[i]=="MC")printf "%s=%s ",k[i],v[i]; print $7}'); echo "$n truthAL=$t $(basename $b): $o"; done; done
