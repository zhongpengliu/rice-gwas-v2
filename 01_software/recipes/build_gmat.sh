#!/usr/bin/env bash
# Python 3.9 的 pybuild 环境从 PyPI 原始源码制作离线 wheel。
# 确认 PLINK 读取和 REMMA 两个扩展都进入同一个 wheel。
set -eu
cd "$(dirname "$0")"
mkdir compiled-gmat
tar -xzf sources/gmat-2020.4.9.tar.gz -C compiled-gmat
cd compiled-gmat/gmat-2020.4.9
python setup.py bdist_wheel --dist-dir ..
python -m zipfile -l ../*.whl | grep -E '^_c.*so '
