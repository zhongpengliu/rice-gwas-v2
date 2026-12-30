"""只加载当前 Pixi 环境的模块，检查编译扩展与安装位置。无需研究数据。"""
from importlib import import_module
from pathlib import Path
import sys
import os
import warnings
import shutil
import subprocess

env = sys.argv[1]
prefix = (Path(".pixi/envs") / env).resolve(strict=True)
if prefix != Path(sys.prefix).resolve():
    raise SystemExit(f"使用的 Python 不属于 {env}")
if not sys.dont_write_bytecode or os.environ.get("PYTHONDONTWRITEBYTECODE") != "1":
    raise SystemExit("当前 Python 需使用 -B，Pixi 子进程需继承 PYTHONDONTWRITEBYTECODE=1")
if not sys.flags.isolated or sys.flags.optimize:
    raise SystemExit("请使用 Python -I 且不启用优化")
for variable in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    if os.environ.get(variable) != "1":
        raise ValueError(f"{variable} 应为 1")
# 不给子解释器传 -B，直接验证 Pixi 的禁写设置能够向下一层传递。
subprocess.run([sys.executable, "-s", "-c", "import sys; sys.exit(not sys.dont_write_bytecode)"], check=True)
if env == "analysis":
    if os.environ.get("MPL_IGNORE_SYSTEM_FONTS") != "1":
        raise ValueError("Matplotlib 必须关闭系统字体扫描")
    for tool in ("rsvg-convert","pdfinfo","pdftoppm","pdftotext","fc-match"):
        if shutil.which(tool) != str(prefix/"bin"/tool):
            raise ValueError(f"程序来源不符 {tool}")
    subprocess.run(["rsvg-convert","--version"], check=True)
    subprocess.run(["pdfinfo","-v"], check=True)
modules = {
    "workflow": "snakemake snakemake_executor_plugin_cluster_generic yaml",
    "analysis": "numpy pandas scipy pysam yaml matplotlib PIL openpyxl susieinf",
    "remmax": "numpy pandas scipy pandas_plink _cread_plink_bed _cremma_epi_eff_cpu gmat.process_plink.read_plink_bed",
    "ricepilaf": "pandas scipy gffutils regex dash flask yaml networkx plotly",
}
if env == "ricepilaf":
    warnings.filterwarnings("error", message="pkg_resources is deprecated.*")
    sys.path.insert(0, str(prefix / "share/ricepilaf"))
    modules[env] += " callbacks.summary.util callbacks.lift_over.util callbacks.coexpression.util"
for name in modules[env].split():
    module = import_module(name)
    if not Path(module.__file__).resolve().is_relative_to(prefix):
        raise RuntimeError(f"{name} 来自其他环境 {module.__file__}")
print("PASS", env, sys.version.split()[0], modules[env])
