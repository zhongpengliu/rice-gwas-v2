"""06L BN + 截距。独立判断有效材料，不加 PC。读取 06A、05J，完成后查看 summary.tsv。"""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1]),str(HERE)]
from common.association import stage
from emmax_scan import run


if __name__ == "__main__":
    run(stage("06L"), with_pc=False)
