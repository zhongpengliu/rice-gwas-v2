#!/usr/bin/env bash
# 在 01_software 下对单个 Pixi 环境做启动检查。无研究输入，只打印软件信息。
set -euo pipefail
env_name=$1
test "$CONDA_PREFIX" = "$PWD/.pixi/envs/$env_name"
test "$OMP_NUM_THREADS:$OPENBLAS_NUM_THREADS:$MKL_NUM_THREADS:$BLIS_NUM_THREADS:$NUMEXPR_NUM_THREADS" = 1:1:1:1:1
case "$env_name" in
  genotype) programs="bcftools bgzip tabix plink admixture PopLDdecay LDBlockShow ShowLDSVG perl" ;;
  gwas) programs="plink gemma magma bpea emmax-kin-intel64 emmax-intel64" ;;
  annotation) programs="snpEff java bcftools bgzip tabix" ;;
  *) echo "未知环境 $env_name" >&2; exit 2 ;;
esac
for tool in $programs; do
    if [[ $(command -v "$tool") != "$CONDA_PREFIX/bin/$tool" || $(realpath "$CONDA_PREFIX/bin/$tool") != "$CONDA_PREFIX/"* ]]; then
        echo "工具未由当前环境提供 $tool" >&2
        exit 1
    fi
done

case "$env_name" in
  genotype)
    plink --version | grep -F 'v1.90b4.6 '
    bcftools --version | grep -Fx 'bcftools 1.19'
    bgzip --version | grep -F '(htslib) 1.19'
    tabix --version | grep -F '(htslib) 1.19'
    admixture --help 2>&1 | grep -F 'ADMIXTURE Version 1.3.0'
    for tool in PopLDdecay LDBlockShow; do
        # 这两款软件的 -h 打印帮助后返回 1，只接受已知帮助文本和退出码。
        status=0
        info=$("$tool" -h 2>&1) || status=$?
        test "$status" = 1
        grep -F 'More Help document' <<<"$info"
    done
    perl -MSVG -e 'print "Perl SVG loaded\n"'
    for program in convert inkscape rsvg-convert; do
        if command -v "$program" >/dev/null; then echo "genotype 混入绘图程序 $program" >&2; exit 1; fi
    done
    ;;
  gwas)
    test "$OMP_NUM_THREADS:$OPENBLAS_NUM_THREADS:$MKL_NUM_THREADS" = 1:1:1
    plink --version | grep -F 'v1.90b7.2 '
    gemma -h 2>&1 | grep -F 'GEMMA 0.98.5'
    bpea --version | grep -Fx 'bpea 0.1.0'
    magma --version 2>&1 | grep -F 'MAGMA version: v1.10 '
    # 只测试新的参数入口和加载器。有效输入的数值核对另行执行。
    d="$CONDA_PREFIX/libexec/emmax"
    for tool in emmax-kin-intel64 emmax-intel64; do
        test -x "$d/$tool"
        "$d/lib/ld-linux-x86-64.so.2" --library-path "$d/lib" --list "$d/$tool" |
            awk -v lib="$d/lib/" '$2=="=>" {if (index($3,lib)!=1) exit 1; n++} END{if(!n)exit 1}'
        "$tool" --help
        status=0
        usage=$("$tool" 2>&1) || status=$?
        test "$status" = 2
        grep -F "缺少参数" <<<"$usage"
        echo "$tool PASS usage and loader"
    done
    ;;
  annotation)
    java -version 2>&1 | grep -F '21.0.2'
    snpEff -version 2>&1 | grep -E '5\.2a.*2023-10-24'
    bcftools --version | grep -Fx 'bcftools 1.19'
    ;;
esac
echo "PASS $env_name 软件入口与依赖"
