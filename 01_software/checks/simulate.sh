#!/usr/bin/env bash
# 01 软件功能验收。只生成模拟数据，每次选择一组，输出目录必须是新路径。
# 例：bash checks/simulate.sh A /tmp/rice_demo_A
set -euo pipefail
if [[ $# != 2 || ! $1 =~ ^(A|B|limits)$ ]]; then
    echo "用法：bash checks/simulate.sh A|B|limits 新的输出目录" >&2
    exit 2
fi
mkdir -- "$2"
out=$(cd -- "$2" && pwd -P)
cd "$(dirname "$0")/.."
# 共享安装时按 .pixi 的真实位置读取对应锁，避免在新项目下重装。
installed=$(cd .pixi && pwd -P)
installed=${installed%/.pixi}
for file in pixi.toml pixi.lock.in pixi.lock; do
    cmp -s "$file" "$installed/$file" || { echo "01 与共享安装的 $file 不一致" >&2; exit 1; }
done
cd "$installed"
pixi=(bash "$PWD/run_env.sh")

if [[ $1 == limits ]]; then
    "${pixi[@]}" analysis python -I -B checks/sim/bpea.py "$out/bpea"
    # 以下均为非研究输入。包含故意损坏的微型副本和预期失败的规则。
    "${pixi[@]}" analysis python -I -B checks/sim/faults.py
    "${pixi[@]}" analysis python -I -B checks/sim/index_boundary.py "$out/index"
    "${pixi[@]}" workflow bash checks/sim/workflow.sh "$out/workflow"
    "${pixi[@]}" annotation bash checks/sim/annotation.sh "$out/annotation"
    "${pixi[@]}" rmvp Rscript --vanilla checks/sim/lme4.R "$out/lme4_rmvp"
    "${pixi[@]}" gapit Rscript --vanilla checks/sim/lme4.R "$out/lme4_gapit"
    "${pixi[@]}" remmax python -I -B checks/sim/remmax.py "$out/remmax_regular" --case regular
    "${pixi[@]}" remmax python -I -B checks/sim/remmax.py "$out/remmax_boundary" --case boundary
    echo "PASS 01 limits $out"
    exit 0
fi

# A 和 B 是预设的独立测试用例。B 将样本倒序，并分别保留 009 和 9。
if [[ $1 == A ]]; then
    args=(--samples 96 --chromosomes 2 --per-chrom 120 --lead-chrom 1 --seed 491)
else
    args=(--samples 83 --chromosomes 3 --per-chrom 64 --lead-chrom 3 --seed 827 --reverse)
fi
"${pixi[@]}" analysis python -I -B checks/sim/make_case.py "$out/data" "${args[@]}"

# 从模拟 VCF 对照不同格式的分型和绘图结果。
"${pixi[@]}" genotype bash checks/sim/genotype.sh "$out/data" "$out/format"
"${pixi[@]}" genotype bash checks/sim/ld.sh "$out" "$out/ld"
"${pixi[@]}" analysis python -I -B checks/sim/render_ld.py "$out/ld" "$out/export"
"${pixi[@]}" genotype bash checks/sim/ld_compat.sh "$out" "$out/compat"

# 计算已知信号，检查错误输入、条件分析、不同模型和线程设置。
"${pixi[@]}" gwas bash checks/sim/gwas.sh "$out" "$out/gwas"
"${pixi[@]}" gwas bash checks/sim/emmax_invalid.sh "$out" "$out/emmax_invalid"
"${pixi[@]}" gwas bash checks/sim/conditional.sh "$out" "$out/conditional"
"${pixi[@]}" gwas bash checks/sim/magma.sh "$out" "$out/magma"
"${pixi[@]}" analysis python -I -B checks/sim/gemma_control.py "$out" "$out/gemma_control"
"${pixi[@]}" analysis python -I -B checks/sim/analysis.py "$out" "$out/analysis"
"${pixi[@]}" rmvp Rscript --vanilla checks/sim/rmvp.R "$out" "$out/rmvp"
"${pixi[@]}" mrmlm Rscript --vanilla checks/sim/mrmlm.R "$out" "$out/mrmlm"
"${pixi[@]}" gapit Rscript --vanilla checks/sim/gapit.R "$out" "$out/gapit"
"${pixi[@]}" analysis python -I -B checks/sim/compare_models.py "$out"
"${pixi[@]}" genotype bash checks/sim/plink_threads.sh "$out" "$out/threads_genotype"
"${pixi[@]}" gwas bash checks/sim/plink_threads.sh "$out" "$out/threads_gwas"
echo "PASS 01 simulation $1 $out"
