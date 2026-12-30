#!/usr/bin/env bash
# 从单个模拟面板制造错误副本。新版 EMMAX 入口必须拒绝，不能留下伪成功文件。
set -euo pipefail
base=$(realpath "$1")
mkdir "$2"
cd "$2"
for suffix in tfam tped; do cp "$base/format/demo12.$suffix" "p.$suffix"; done
cp "$base/data/demo.pheno" y
cp "$base/gwas/emmax.cov" cov
cp "$base/gwas/K.kin" kin
reject() {
    local reason=$1 code=0
    shift
    "$@" >"$reason.log" 2>&1 || code=$?
    test "$code" = 2
    test ! -e forbidden.ps
    test ! -e forbidden.log
    test ! -e forbidden.kin
    echo "PASS $reason exit=$code $(head -1 "$reason.log")"
}
reject empty emmax-intel64
reject empty_kin emmax-kin-intel64
reject no_file emmax-kin-intel64 -o forbidden.kin absent
reject missing_key emmax-intel64 -t p -o forbidden -p y
reject existing emmax-kin-intel64 -o kin p
cmp kin "$base/gwas/K.kin"
tac y > rev
reject wrong_order emmax-intel64 -t p -o forbidden -p rev -k kin
tac cov > rev_cov
reject wrong_cov emmax-intel64 -t p -o forbidden -p y -c rev_cov -k kin
head -n -1 kin > short
reject truncated emmax-intel64 -t p -o forbidden -p y -k short
awk 'NR==1 {$1="NaN"} {print}' kin > nan
reject nonfinite emmax-intel64 -t p -o forbidden -p y -k nan
awk 'NR==1 {a=$0} NR==2 {$0=a} {print}' p.tfam > dup.tfam
cp p.tped dup.tped
reject duplicate emmax-kin-intel64 -o forbidden.kin dup
cp p.tfam lost.tfam
cut -d' ' -f1-5 p.tped > lost.tped
reject bad_columns emmax-kin-intel64 -o forbidden.kin lost
# 模拟中使用数字型易混 ID 时，交换两者也必须被识别。
awk 'NR==FNR{key[$2]=$0; next} $2=="009"{print key["9"];next} $2=="9"{print key["009"];next} {print}' y y > swapped
if ! cmp -s swapped y; then
    reject exact_text emmax-intel64 -t p -o forbidden -p swapped -k kin
fi
echo "PASS EMMAX argument checks"
