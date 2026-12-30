#!/usr/bin/env bash
# 每次只安装指定的一个源码包到独立目录，屏幕末尾应出现 * DONE。
# 在 rbuild 环境运行。bigmemory 需要已编好的 Rcpp、BH，abess 需要 Rcpp。
set -eu
cd "$(dirname "$0")"
case "$1" in
    Rcpp)      source_file=Rcpp_1.1.2.tar.gz; jobs=4 ;;
    BH)        source_file=BH_1.90.0-1.tar.gz; jobs=1 ;;
    ncvreg)    source_file=ncvreg_3.16.0.tar.gz; jobs=2 ;;
    coin)      source_file=coin_1.4-6.tar.gz; jobs=2 ;;
    bigmemory) source_file=bigmemory_4.6.6.tar.gz; jobs=4 ;;
    abess)     source_file=abess_0.4.10.tar.gz; jobs=4 ;;
    *) echo "请选择 Rcpp、BH、ncvreg、coin、bigmemory 或 abess" >&2; exit 2 ;;
esac
test -s "sources/$source_file"
# R 的启动脚本固定执行 sh。优先使用本包的 R、编译器和命令，仅以系统 /bin 提供 POSIX sh。
test -x /bin/sh
test -x "$PWD/rbuild/.pixi/envs/default/bin/R"
export PATH="$PWD/rbuild/.pixi/envs/default/bin:/bin"
export R_LIBS_USER="$PWD/compiled-Rcpp:$PWD/compiled-BH"
if [[ "$1" == bigmemory || "$1" == abess ]]; then
    Rscript --vanilla -e 'stopifnot(as.character(packageVersion("Rcpp"))=="1.1.2")'
fi
if [[ "$1" == bigmemory ]]; then
    Rscript --vanilla -e 'stopifnot(as.character(packageVersion("BH"))=="1.90.0.1")'
fi
mkdir "compiled-$1"
MAKEFLAGS="-j$jobs" R CMD INSTALL --no-multiarch -l "$PWD/compiled-$1" "sources/$source_file"
