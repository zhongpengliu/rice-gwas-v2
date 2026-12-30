#!/usr/bin/env bash
# 单一模拟规则。显式本地执行器，无集群提交。检查一个故意失败的规则能否返回非零。
set -euo pipefail
# 直接调用 snakemake 时，保护当前进程及其启动的 Python 子进程。
export PYTHONDONTWRITEBYTECODE=1
mkdir "$1"
cd "$1"
printf '009\n9\nA\n' > input.tsv
cat > Snakefile <<'SMK'
rule mirror:
    input: "input.tsv"
    output: "result.tsv"
    shell: "cat {input:q} > {output:q}"
rule negative:
    output: "failed.tsv"
    shell: "exit 17"
SMK
snakemake --cores 1 --executor local --scheduler greedy result.tsv --quiet
cmp input.tsv result.tsv
if snakemake --cores 1 --executor local --scheduler greedy failed.tsv --quiet > negative.log 2>&1; then
    echo "失败规则被看作成功" >&2
    exit 1
fi
test ! -e failed.tsv
grep -F 'Error in rule negative:' negative.log
grep -E '^[[:space:]]+exit 17$' negative.log
grep -F 'WorkflowError:' negative.log
python -s -B -c 'from importlib.metadata import version; print("cluster-generic",version("snakemake-executor-plugin-cluster-generic"))'
echo "PASS workflow | local rule and expected failure"
