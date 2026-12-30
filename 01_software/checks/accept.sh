#!/usr/bin/env bash
# 只检查当前发行包的 01。需要先完成离线安装。失败时返回非零退出码。
# 基础验收检查 10 个环境和实际安装记录，完整验收另读文件内容及动态库。
set -eu
cd "$(dirname "$0")/.."
# 共享安装时按 .pixi 的真实位置读取对应锁，避免在新项目下重装。
installed=$(cd .pixi && pwd -P)
installed=${installed%/.pixi}
for file in pixi.toml pixi.lock.in pixi.lock; do
    cmp -s "$file" "$installed/$file" || { echo "01 与共享安装的 $file 不一致" >&2; exit 1; }
done
cd "$installed"
test -s pixi.lock && test -x .pixi/envs/analysis/bin/python || {
    echo "请先在本目录完成 01 的离线安装" >&2
    exit 1
}
case "${1:-}" in
    basic)
        for env in workflow analysis genotype gwas rmvp mrmlm gapit remmax annotation ricepilaf; do
            bash run_env.sh "$env" check
        done
        bash run_env.sh analysis python -I -B checks/verify_lock.py
        ;;
    full)
        bash run_env.sh analysis python -I -B checks/check_integrity.py
        ;;
    *) echo "用法：bash checks/accept.sh basic 或 bash checks/accept.sh full" >&2; exit 2 ;;
esac
echo "PASS 01 $1"
