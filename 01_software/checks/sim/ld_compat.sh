#!/usr/bin/env bash
# 参数是已完成格式及双格式导出的模拟目录、新目录。比较旧式开关与分步执行的结果。
set -euo pipefail
base=$(realpath "$1")
mkdir "$2"
cd "$2"
cp "$base/format/demo.vcf.gz" .
LDBlockShow -InVCF demo.vcf.gz -Region 1:10000-180000 -BlockType 2 -OutPut local -OutPng -OutPdf > plot.log 2>&1
cat plot.log
cmp demo.vcf.gz "$base/format/demo.vcf.gz"
for source in site TriangleV blocks; do
    gzip -dc "local.$source.gz" > "$source.txt"
    gzip -dc "$base/ld/local.$source.gz" | cmp "$source.txt" -
done
cmp local.png "$base/export/first/local.png"
tools=$(realpath "$CONDA_PREFIX/../analysis/bin")
"$tools/pdfinfo" local.pdf | grep -E '^Pages: +1$'
"$tools/pdftoppm" -singlefile -png -r 96 local.pdf check
cmp check.png "$base/export/readback.png"
echo 'PASS LD old switches, numerical tables, PNG pixels and PDF readback'
