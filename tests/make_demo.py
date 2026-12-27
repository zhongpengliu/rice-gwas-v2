"""仅生成独立、微型、无真实样本的测试输入。输出已存在时停止，不执行任何模块。"""
import argparse
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from tests.fixtures import example

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("--samples",type=int,default=83)
    p.add_argument("--chromosomes",type=int,default=3)
    p.add_argument("--markers",type=int,default=120,help="每条染色体的模拟 SNP 数")
    p.add_argument("--seed",type=int,default=312)
    args=p.parse_args()
    if args.samples<10 or args.chromosomes<1 or args.markers<2:
        p.error("演示至少 10 个样本、1 条染色体、每条 2 个标记")
    args.root.mkdir()
    example(args.root,n=args.samples,k=args.chromosomes,m=args.markers,seed=args.seed)
    print(args.root.resolve())
