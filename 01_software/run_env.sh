#!/usr/bin/env bash
# 内部调用格式为 bash run_env.sh 环境名 命令 参数。只启动指定工具，沿用工作目录和退出码。
set -eu
root=$(cd "$(dirname "$0")" && pwd -P)
# Pixi 0.82 的 --clean-env 可能丢失与父进程同值的设置。先清除继承项，再由 pixi.toml 统一赋值。
unset OMP_NUM_THREADS OPENBLAS_NUM_THREADS MKL_NUM_THREADS BLIS_NUM_THREADS NUMEXPR_NUM_THREADS
unset PYTHONNOUSERSITE PYTHONDONTWRITEBYTECODE MPL_IGNORE_SYSTEM_FONTS R_LIBS R_LIBS_SITE R_LIBS_USER
exec "$root/bin/pixi" run --manifest-path "$root/pixi.toml" --as-is --offline --no-config --clean-env -e "$@"
