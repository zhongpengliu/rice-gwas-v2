#!/usr/bin/env bash
# 参数 1 是当前模拟批次，参数 2 是新目录。检查 ADMIXTURE 和 LD 统计、原生 SVG。
set -euo pipefail
base=$(realpath "$1")
read -r n k m lead seed < "$base/data/truth.tsv"
mkdir "$2"
cd "$2"
for ext in bed bim fam vcf.gz; do cp "$base/format/demo.$ext" .; done
admixture -j2 -s "$seed" demo.bed "$k" > admixture.stdout
awk -v n="$n" -v k="$k" '
  NF!=k || tolower($0)~/nan|inf/ {exit 1}
  {s=0;for(i=1;i<=k;i++){if($i<0 || $i>1)exit 1;s+=$i};if((s-1)^2>1e-8)exit 1}
  END{if(NR!=n)exit 1}' "demo.$k.Q"
awk -v m="$m" -v k="$k" '
  NF!=k || tolower($0)~/nan|inf/ {exit 1}
  {for(i=1;i<=k;i++) if ($i<0 || $i>1)exit 1}
  END{if(NR!=m)exit 1}' "demo.$k.P"
echo "ADMIXTURE N=$n M=$m K=$k"
PopLDdecay -InVCF demo.vcf.gz -MaxDist 100 -OutStat decay
gzip -dc decay.stat.gz | awk 'NR>1 {if($1<=0 || $2<0 || $2>1 || tolower($0)~/nan|inf/)exit 1;n++} END{if(!n)exit 1;print "LD bins",n}'
LDBlockShow -InVCF demo.vcf.gz -Region 1:10000-180000 -BlockType 2 -OutPut local > svg.log 2>&1
cat svg.log
if grep -Eqi 'unable to|non-conforming|error/|exception|not found|can.t find|no such file|failed' svg.log; then
    echo "LD 绘图日志有错误，请检查字体和转换程序" >&2
    exit 1
fi
test -s local.svg
test -s local.site.gz
test -s local.TriangleV.gz
cmp demo.vcf.gz "$base/format/demo.vcf.gz"
echo 'PASS ADMIXTURE, PopLDdecay, LDBlockShow | SVG and input unchanged'
