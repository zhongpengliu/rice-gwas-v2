#!/usr/bin/env bash
# 软件接口验证。把实测第一名的 ALT 剂量作为额外协变量，移除该列后再拟合其他模拟位点。
set -euo pipefail
base=$(realpath "$1")
read -r n k m truth seed < "$base/data/truth.tsv"
mkdir "$2"
cd "$2"
awk 'NR==1||$2<p {lead=$1;p=$2} END{print lead}' "$base/gwas/gemma.p" > lead.txt
test "$(cat lead.txt)" = "$truth"
awk -v lead="$truth" '$1==lead {for(i=2;i<=NF;i++)print $i}' "$base/format/dosage.tsv" > lead.dosage
test "$(wc -l < lead.dosage)" -eq "$n"
paste "$base/gwas/gemma.cov" lead.dosage > cov.txt
plink --bfile "$base/gwas/panel" --exclude lead.txt --make-bed --keep-allele-order --memory 512 --threads 2 --out conditional > plink.stdout
cmp conditional.fam "$base/gwas/panel.fam"
gemma -bfile conditional -p "$base/gwas/y.txt" -k "$base/gwas/output/K.sXX.txt" -c cov.txt -lmm 1 -miss 0.25 -maf 0.01 -hwe 0 -o conditional > gemma.stdout
awk -v lead="$truth" '$1!=lead{print $1}' "$base/gwas/markers" > expected
awk 'NR==1{for(i=1;i<=NF;i++)if($i=="p_wald")j=i; if(!j)exit 1; next}
    $j!~/^[0-9.]+([Ee][-+]?[0-9]+)?$/ || $j<0 || $j>1 {exit 1}
    {print $2,$j}' output/conditional.assoc.txt > conditional.p
awk '{print $1}' conditional.p | diff expected -
test "$(wc -l < conditional.p)" -eq "$((m-1))"
awk 'NR==1||$2<p {lead=$1;p=$2} END{print "PASS conditional GEMMA",NR,lead,p}' conditional.p
