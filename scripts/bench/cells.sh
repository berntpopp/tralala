#!/bin/bash
# usage: cells.sh BIN TAG ; GLS cells (hg38-*), catalogue arm, sink arms "default" and "--no-irr-sinks"
# prints "<cell> <arm> <locus>=<REPCN> ... cpu=<user s>"; VCFs kept in ~/development/_data/work/tmp/cdbg/ws1c/TAG/
B=$1; TAG=$2; FA=~/development/_data/altaf-public/ref/hg38.analysisSet.fa; O=~/development/_data/work/tmp/cdbg/ws1c/$TAG; mkdir -p $O
for d in ~/development/_data/work/tmp/gls_cells/hg38-*/; do c=$(basename $d); sex=$(echo $c | grep -oE -- '-(XX|XY)-' | tr -d -)
  for arm in default --no-irr-sinks; do a=${arm#--}; x=$([ $arm = default ] || echo $arm)
    /usr/bin/time -f "%U" -o $O/$c.$a.time $B call -r $d/L0.reseq2.bam -f $FA -c $d/catalogs/trgt.bed --catalog-format trgt --sex ${sex:-XX} -t 1 -o $O/$c.$a.vcf $x 2>/dev/null
    echo "$c $arm $(awk '!/^#/{n=split($9,k,":");split($10,v,":");for(i=1;i<=n;i++)if(k[i]=="REPCN")printf "%s=%s ",$3,v[i]}' $O/$c.$a.vcf)cpu=$(tail -1 $O/$c.$a.time)"
  done; done
