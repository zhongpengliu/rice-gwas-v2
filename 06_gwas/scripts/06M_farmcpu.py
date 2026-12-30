"""06M 按配置从 03E 构建底表或复用 05I。FarmCPU 不传外部 K。完成后核对 summary.tsv。"""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1]), str(HERE)]
from common.association import stage
from rmvp_models import run


if __name__ == "__main__":
    run(stage("06M"), "FarmCPU")
