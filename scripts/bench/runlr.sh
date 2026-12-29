#!/bin/bash
# usage: runlr.sh BIN [EXTRA_ARGS...] ; every lr_slices1 case with truth.vcf: "<case> truth=<REPCN> call=<REPCN>", then "EXACT x/N"
# call line per case cmd.txt: call -r <bam> -f <hg38.fa> -c trgt.bed --catalog-format trgt --sex S -t 4 (here -t 1)
B=$1; shift; FA=~/development/_data/altaf-public/ref/hg38.analysisSet.fa; n=0; x=0
repcn() { awk '!/^#/{n=split($9,k,":");split($10,v,":");for(i=1;i<=n;i++)if(k[i]=="REPCN")print v[i]; exit}' "$1" | tr '/,' '\n\n' | sort -n | paste -sd/; }
for d in ~/development/_data/work/tmp/lr_slices1/*/; do [ -f $d/truth.vcf ] || continue; c=$(basename $d)
  sex=$(sed -n 's/^sex *= *"\(.*\)"/\1/p' $d/run.toml | head -1); tech=$(sed -n 's/^tech *= *"\(.*\)"/\1/p' $d/run.toml | head -1)
  bam=$(ls $d/*.bam | head -1); fa=$FA
  # a case FASTA is used only if its contigs are real names (hg38.region.fa uses "chr:start-end" names, unusable with genome BAM)
  for f in $d/*.fa; do [ -f $f.fai ] && ! cut -f1 $f.fai | grep -q ':' && fa=$f; done
  o=$(mktemp -d -p ~/development/_data/work/tmp/cdbg)
  $B call -r $bam -f $fa -c $d/trgt.bed --catalog-format trgt --sex ${sex:-XX} ${tech:+--tech $tech} -t 1 -o $o/c.vcf "$@" 2>/dev/null
  t=$(repcn $d/truth.vcf); r=$(repcn $o/c.vcf); rm -rf $o; n=$((n+1)); [ -n "$r" ] && [ "$t" = "$r" ] && x=$((x+1))
  echo "$c truth=$t call=${r:-none}"
done
echo "EXACT $x/$n"
