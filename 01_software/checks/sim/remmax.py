"""以 512 个标记构造 130816 对，保留 v4.9.1 的十万对抽样、P 阈值和收敛检查。"""
import argparse
import csv
import json
from importlib.metadata import version
from pathlib import Path
import subprocess
import sys
import numpy as np
import _cread_plink_bed
import _cremma_epi_eff_cpu
from gmat.process_plink.read_plink_bed import Bed

assert sys.version_info[:3] == (3, 9, 23)
assert version("gmat") == "2020.4.9" and np.__version__ == "2.0.2"
for module in (_cread_plink_bed, _cremma_epi_eff_cpu):
    assert Path(module.__file__).is_relative_to(sys.prefix)
base = Path(__file__).resolve().parent
src = base / "kernels"
parser = argparse.ArgumentParser()
parser.add_argument("out", type=Path)
parser.add_argument("--case", choices=["regular","boundary"], default="regular")
args = parser.parse_args()
gwas = base.parents[1] / ".pixi/envs/gwas"
plink = (gwas/"bin/plink").resolve(strict=True)
if not plink.is_relative_to(gwas):
    raise ValueError("PLINK 不属于本项目的 gwas 环境")
out = args.out.resolve()
out.mkdir()
print("REMMAX output", out, flush=True)

# 固定模拟亲缘结构和已知互作。不给正式分析替换筛选阈值或随机抽样规模。
rng = np.random.default_rng(2026)
n, m = 192, 512
ids = [f"P{i:03d}" for i in range(n)]
x = rng.choice([-1, 1], (n,m))
family = rng.choice([-1, 1], (32,m)).repeat(6, axis=0)
x = np.where(rng.random((n,m))<0.60, family, x)
if args.case == "regular":
    # 同一模拟家系中保留一组相同基因型、独立残差的重复，改善方差分量可辨识性。
    x[1::6] = x[::6]
y = x @ rng.normal(size=m)/np.sqrt(m) + 1.7*x[:,5]*x[:,351] + rng.normal(size=n)
with (out / "test.vcf").open("x") as f:
    print("##fileformat=VCFv4.2", file=f)
    print('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">', file=f)
    print("#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT",*ids,sep="\t",file=f)
    for j in range(m):
        gt = ["0/0" if a==-1 else "1/1" for a in x[:,j]]
        print(1+j//256, 1000*(j%256+1), f"m{j}", "A", "G", 60, "PASS", ".", "GT", *gt, sep="\t", file=f)
with (out / "traits.tsv").open("x") as f:
    print("Taxa","Signal",sep="\t",file=f)
    for i in reversed(range(n)):
        print(ids[i], y[i], sep="\t", file=f)
subprocess.run([plink, "--vcf","test.vcf","--double-id","--make-bed","--memory","512","--threads","2",
                "--keep-allele-order","--out","panel"], cwd=out, check=True, stdout=subprocess.DEVNULL)
readback = Bed(str(out / "panel")).read()
assert np.array_equal(readback, 1-x), "GMAT PLINK dosage or order mismatch"
py = [sys.executable,"-s","-B"]
subprocess.run([*py,src/"prep_remmax_pheno.py","panel.fam","traits.tsv","Signal","pheno","--keep","keep"],
               cwd=out,check=True)
assert [line.split()[1] for line in (out/"pheno").read_text().splitlines()] == ids
scan = [*py,src/"run_remmax_epiAA.py","panel","pheno","epiAA","1e-5","2026",
        "--keep","keep","--plink",plink,"--threads","2"]
with (out/"scan.log").open("x") as log:
    run = subprocess.run(scan, cwd=out,stdout=log,stderr=subprocess.STDOUT)
if run.returncode != 0:
    print((out/"scan.log").read_text()[-1800:])
    run.check_returncode()
assert (out/"epiAA.bim").read_bytes() == (out/"panel.bim").read_bytes()
assert np.isfinite(np.loadtxt(out/"epiAA.var.txt")).all()
standard = [*py,src/"standardize_remmax.py","--annotated","epiAA.anno","--bim-30k","panel.bim","--pheno","pheno"]
# 检验真实日志和一个单独构造的不收敛日志。后者不允许输出任何肯定或否定显著结论。
(out/"negative.log").write_text("INFO:root:Variances not converged.\n")
for label in ("scan","negative"):
    subprocess.run([*standard,"--fit-log",label+".log","--out-tsv",label+".tsv",
                    "--out-audit",label+".json"], cwd=out,check=True)
    audit = json.loads((out/(label+".json")).read_text())
    with (out/(label+".tsv")).open() as f:
        rows = list(csv.DictReader(f,delimiter="\t"))
    print(label, audit["variance_fit"], audit["M_pairs"], len(rows))
    assert audit["M_pairs"] == m*(m-1)//2 and audit["n_observed"]==n
    assert rows and {rows[0]["SNP1"],rows[0]["SNP2"]}=={"m5","m351"}
    if label=="negative" or args.case=="boundary":
        assert audit["variance_fit"]=="NOT_CONVERGED"
        assert all(r[k]=="NA" for r in rows for k in ("SIG_BONF","SIG_BH_FDR","EXPLORATORY_1E8"))
    else:
        assert audit["variance_fit"]=="CONVERGED", audit["variance_fit"]
        print("Top interaction", rows[0]["SNP1"],rows[0]["SNP2"], rows[0]["P"])
print("PASS remmax", args.case, "| two native extensions, sample order, exact pairs, convergence audit")
