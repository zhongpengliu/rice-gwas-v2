#!/usr/bin/env bash
# 在 recipes/compiler 的 Pixi 中编译镜像内原版 LDBlockShow 源码，保持原 -O2。
# 输出放入单独目录。成功后检查动态库和版本，不自动安装。
set -eu
cd "$(dirname "$0")"
mkdir "compiled-LDBlockShow"
x86_64-conda-linux-gnu-g++ -O2 -std=c++11 \
    -I"$PWD/compiler/.pixi/envs/default/include" -L"$PWD/compiler/.pixi/envs/default/lib" \
    inputs/LDBlockShow-1.40/src/LDBlockShow.cpp \
    -lz -lm -o compiled-LDBlockShow/LDBlockShow
patchelf --set-rpath '$ORIGIN/../lib' compiled-LDBlockShow/LDBlockShow
patchelf --print-needed compiled-LDBlockShow/LDBlockShow
