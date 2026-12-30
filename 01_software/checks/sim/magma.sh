#!/usr/bin/env bash
# 由 GEMMA 实际产生的模拟 P 值交给 MAGMA。逐基因核对编号、样本数与统计量。
set -euo pipefail
base=$(realpath "$1")
read -r n k m lead seed < "$base/data/truth.tsv"
mkdir "$2"
cd "$2"
awk '{print $2,$1,$4}' "$base/gwas/panel.bim" > snp.loc
awk 'BEGIN{print "SNP P"}{print}' "$base/gwas/gemma.p" > magma.p
magma --annotate nonhuman window=0,0 --snp-loc snp.loc --gene-loc "$base/data/gene.loc" --out assigned > annotation.stdout
magma --bfile "$base/gwas/panel" --gene-annot assigned.genes.annot --pval magma.p N="$n" --out gene > magma.stdout
grep -F 'MAGMA v1.10' magma.stdout
awk -v n="$n" 'NR==FNR{want[$1]=$2;next}
     /^#/{next}
     $1=="GENE"{for(i=1;i<=NF;i++)if($i=="P")j=i; if(!j)exit 1; next}
     {if(!($1 in want)||$2!=want[$1]||$7!=n||$j!~/^[0-9.]+([Ee][-+]?[0-9]+)?$/||$j<0||$j>1)exit 1
      delete want[$1];count++}
     END{if(length(want)||!count)exit 1;print "PASS MAGMA",count,"genes",n,"samples"}' "$base/data/gene.loc" gene.genes.out
