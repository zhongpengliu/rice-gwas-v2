"""仅供计算节点内的测试使用。对临时模拟项目执行原生 Snakemake，不嵌套提交 Slurm。"""
from pathlib import Path
import os
import subprocess
import sys

BASE = Path(__file__).resolve().parents[1]


def run_snakemake(project, *args):
    # -B 只对当前解释器生效。显式传给 workflow，并让其子进程继承禁写设置。
    tools = Path(sys.prefix).parent / "workflow/bin"
    cmd = [tools/"python", "-B", tools/"snakemake", *args]
    env = {**os.environ, "PYTHONDONTWRITEBYTECODE": "1"}
    return subprocess.run(cmd, cwd=project.parent, env=env, capture_output=True, text=True)


def launch(project, *targets, cores=4):
    cmd = [*targets, "--snakefile", BASE/"Snakefile", "--configfile", project,
           "--workflow-profile", "none", "--executor", "local", "--cores", str(cores),
           "--keep-incomplete", "--scheduler", "greedy", "--set-threads",
           f"qc_calls={cores}", f"qc_samples={cores}", f"qc_sites={cores}"]
    return run_snakemake(project, *cmd)
