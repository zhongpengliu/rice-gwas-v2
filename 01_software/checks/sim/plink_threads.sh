#!/usr/bin/env bash
# 在指定的 PLINK 环境内，用模拟批次和新目录检查 1、2 线程 PCA。允许特征向量整体反号。
set -euo pipefail
base=$(realpath "$1")
read -r n k m lead seed < "$base/data/truth.tsv"
mkdir "$2"
cd "$2"
test "$OMP_NUM_THREADS:$OPENBLAS_NUM_THREADS:$MKL_NUM_THREADS" = 1:1:1
plink --version
for threads in 1 2; do
    /usr/bin/time -f "threads=$threads wall_s=%e cpu=%P peak_rss_KiB=%M" \
        plink --bfile "$base/format/demo" --memory 512 --keep-allele-order --seed "$seed" \
        --threads "$threads" --pca 3 --out "pc$threads" > "pc$threads.stdout"
    awk '{print $2}' "pc$threads.eigenvec" | diff "$base/format/samples" -
done
awk 'NR==FNR {a[NR]=$1;next} {d=$1-a[FNR];if(d*d>1e-12)exit 1} END{if(FNR!=3)exit 1}' pc1.eigenval pc2.eigenval
awk -v n="$n" '
  NF!=5 || tolower($0)~/nan|inf/ {exit 1}
  NR==FNR {for(j=3;j<=5;j++)a[NR,j]=$j;next}
  {for(j=3;j<=5;j++){pos[j]+=($j-a[FNR,j])^2;neg[j]+=($j+a[FNR,j])^2}}
  END {if(FNR!=n)exit 1;for(j=3;j<=5;j++){d=sqrt(pos[j]<neg[j]?pos[j]:neg[j]);print "PC",j-2,"L2 error",d;if(d>1e-5)exit 1}}
' pc1.eigenvec pc2.eigenvec
echo "PASS PLINK 1 vs 2 threads, N=$n"
