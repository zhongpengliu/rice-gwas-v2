#!/usr/bin/env bash
# 用同一份模拟输入分别检验两版 PLINK、GEMMA 和 EMMAX。输出参数必须是新目录。
set -euo pipefail
base=$(realpath "$1")
data="$base/data"
panel="$base/format"
read -r n k m lead seed < "$data/truth.tsv"
mkdir "$2"
cd "$2"
test "$OMP_NUM_THREADS:$OPENBLAS_NUM_THREADS:$MKL_NUM_THREADS" = 1:1:1
plink --vcf "$data/demo.vcf" --keep-allele-order --double-id --make-bed --threads 2 --memory 512 --out panel > plink.stdout
for suffix in bed bim fam; do cmp "$panel/demo.$suffix" "panel.$suffix"; done
awk '{print $2}' "$panel/pcs.eigenvec" | diff "$panel/samples" -
awk '{print $2}' "$data/demo.pheno" | diff "$panel/samples" -
awk '{print $3}' "$data/demo.pheno" > y.txt
awk '{print 1,$3,$4,$5}' "$panel/pcs.eigenvec" > gemma.cov
awk '{print $1,$2,1,$3,$4,$5}' "$panel/pcs.eigenvec" > emmax.cov
# GEMMA 计算标准化亲缘矩阵时给出非缺失的占位表型，拟合时另给模拟 y。
cp panel.bed gk.bed
cp panel.bim gk.bim
awk '{print $1,$2,$3,$4,$5,1}' panel.fam > gk.fam
gemma -bfile gk -gk 2 -miss 0.25 -maf 0.01 -hwe 0 -o K > kin.stdout
gemma -bfile panel -p y.txt -k output/K.sXX.txt -c gemma.cov -lmm 1 -miss 0.25 -maf 0.01 -hwe 0 -o demo > gemma.stdout
emmax-kin-intel64 -v -d 10 -o K.kin "$panel/demo12" > emmax-kin.stdout 2>&1
emmax-intel64 -v -d 10 -t "$panel/demo12" -p "$data/demo.pheno" -k K.kin -o demo > emmax.stdout 2>&1
emmax-intel64 -v -d 10 -t "$panel/demo12" -p "$data/demo.pheno" -c emmax.cov -k K.kin -o adjusted > emmax-cov.stdout 2>&1
for mat in K.kin output/K.sXX.txt; do
    awk -v n="$n" 'NF!=n || tolower($0)~/nan|inf/ {exit 1} END{if(NR!=n)exit 1}' "$mat"
done
awk '{print $2}' panel.bim > markers
awk 'NR==1{for(i=1;i<=NF;i++) if($i=="p_wald") j=i; if(!j)exit 1; next} {print $2,$j}' output/demo.assoc.txt > gemma.p
awk '{print $1,$NF}' demo.ps > emmax.p
awk '{print $1,$NF}' adjusted.ps > emmax-cov.p
for table in gemma.p emmax.p emmax-cov.p; do
    awk '{print $1}' "$table" | diff markers -
    awk -v m="$m" -v lead="$lead" '$2!~/^[0-9.]+([Ee][-+]?[0-9]+)?$/ || $2<0 || $2>1 {exit 1}
         NR==1 || $2<best{best=$2;sn=$1} END{print FILENAME, NR, sn, best; if(NR!=m || sn!=lead) exit 1}' "$table"
done
echo "PASS PLINK cross-version, GEMMA Wald, EMMAX plain + covariates"
