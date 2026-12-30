"""06K 使用 05I 已验收的完整面板底表和 VanRaden K，运行 rMVP MLM。完成后核对 summary.tsv。"""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1]), str(HERE)]
from common.association import stage
from rmvp_models import run


if __name__ == "__main__":
    run(stage("06K"), "MLM")
