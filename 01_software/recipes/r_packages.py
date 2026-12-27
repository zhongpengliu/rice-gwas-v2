"""一个参数指定需要封装的 R 包。源文件、目标 R 和导入依赖在本文件写明。"""
from pathlib import Path
import sys
from package import ROOT, TOOLS, build, copy, rpath

packages = {
    "Rcpp": ("1.1.2", "libstdcxx libgcc"),
    "BH": ("1.90.0-1", ""),
    "ncvreg": ("3.16.0", "libgcc"),
    "coin": ("1.4-6", "r-survival r-libcoin r-matrixstats r-modeltools r-mvtnorm r-multcomp"),
    "bigmemory": ("4.6.6", "r-bigmemory.sri r-rcpp r-uuid r-bh libstdcxx"),
    "abess": ("0.4.10", "r-rcpp r-rcppeigen r-mass r-matrix libstdcxx libgomp"),
    "mrMLM": ("5.1.1", "r-lars r-rcpp r-foreach r-ncvreg r-coin r-sampling r-data.table "
                        "r-doparallel r-sbl r-bedmatrix r-bigmemory r-gaston r-abess r-rcppeigen r-bh"),
    "EMMREML": ("3.1", "r-matrix"),
    "GAPIT": ("4.1.0", "r-ape r-bigmemory r-emmreml r-genetics r-gplots r-htmltools r-magrittr "
                       "r-lme4 r-mass bioconductor-multtest r-plotly r-rcpparmadillo r-scatterplot3d r-snowfall"),
}
name = sys.argv[1]
version, depends = packages[name]
env = "gapit" if name in ("EMMREML", "GAPIT") else "mrmlm"
target_r = "4.4.3" if env == "gapit" else "4.3.3"
# 使用本人的 Linux 原包。GAPIT 和 EMMREML 均是全 R 实现。
old = ROOT / "inputs/rlibs"
sources = {
    "mrMLM": old / "mrMLM",
    "EMMREML": old / "EMMREML",
    "GAPIT": old / "GAPIT",
}


def stage(prefix):
    src = sources.get(name, ROOT / f"compiled-{name}" / name)
    description = (src / "DESCRIPTION").read_text().splitlines()
    if f"Package: {name}" not in description or f"Version: {version}" not in description:
        raise ValueError(src)
    dst = prefix / "lib/R/library" / name
    copy(src, dst)
    for so in (dst / "libs").glob("*.so"):
        rpath(so, "$ORIGIN/../../../lib:$ORIGIN/../../../..")


build(env, "r-" + name.lower(), version.replace("-", "_"),
      ["r-base ==" + target_r] + depends.split(), stage)
