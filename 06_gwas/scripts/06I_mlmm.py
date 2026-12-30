"""06I MLMM。读取 06A 设计和 05C 亲缘，dense 另用 05F，完成后查看 markers.tsv 和 summary.tsv。"""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1]),str(HERE)]
from common.association import stage
from multilocus import run


if __name__=="__main__":
    run(stage("06I"),"MLMM")
