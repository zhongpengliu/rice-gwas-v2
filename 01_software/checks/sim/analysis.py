"""软件验收。参数 1 为模拟批次，参数 2 为新目录。只读模拟 K、PC、剂量、表型和拟合结果。"""
from pathlib import Path
import os
import sys

import numpy as np
import pandas as pd
import pysam
from scipy.stats import t
import susieinf
sys.path.insert(0, str(Path(__file__).resolve().parent))
from kernels.matched_ld import build_model, gemma_null
from kernels.variance_profile import fit_profile

base, out = map(Path, sys.argv[1:])
out.mkdir()
fmt, gwas = base/"format", base/"gwas"
n, k, m, lead, seed = (base/"data/truth.tsv").read_text().split()
n, m = int(n), int(m)
pheno = pd.read_csv(base/"data/demo.pheno", sep="\t", header=None, dtype={0:str,1:str})
ids = pheno[1].tolist()
assert len(set(ids)) == n and ids == pheno[0].tolist()
y = pheno[2].to_numpy()
with pysam.VariantFile(str(fmt/"demo.vcf.gz")) as vcf:
    assert list(vcf.header.samples) == ids
    variants = list(vcf.fetch())
    names = [v.id for v in variants]
    x = np.array([[sum(v.samples[s]["GT"]) for s in ids] for v in variants], dtype=float).T
assert len(set(names)) == m and x.shape == (n,m)
pcs = pd.read_csv(fmt/"pcs.eigenvec", sep=r"\s+", header=None, dtype={1:str})
cov = np.loadtxt(gwas/"gemma.cov")
assert pcs[1].tolist() == ids and np.allclose(cov[:,1:],pcs.iloc[:,2:])
assert np.array_equal(y, np.loadtxt(gwas/"y.txt"))
kin = np.loadtxt(gwas/"output/K.sXX.txt")
z = (x - x.mean(axis=0))/x.std(axis=0)
np.testing.assert_allclose(kin, z @ z.T / m, atol=2e-8, rtol=1e-7)
for mat in (kin, np.loadtxt(gwas/"K.kin")):
    assert mat.shape == (n,n) and np.isfinite(mat).all() and np.allclose(mat,mat.T)
# 按每列输出的效应和标准误独立复算双侧 P。PLINK 12 编码下，EMMAX 的效应对应第二个等位基因。
def verify_stats(beta, se, p, df):
    assert np.isfinite([beta,se,p]).all() and np.all(se>0) and np.all((p>0)&(p<=1))
    error = np.max(abs(np.log10(2*t.sf(abs(beta/se),df))-np.log10(p)))
    assert error < 0.0002, error
    return error

gem = pd.read_table(gwas/"output/demo.assoc.txt")
assert gem.rs.tolist() == names and gem.allele1.tolist() == [v.alts[0] for v in variants]
assert gem.allele0.tolist() == [v.ref for v in variants] and (gem.n_miss == 0).all()
np.testing.assert_allclose(gem.af,x.mean(0)/2,atol=0.00051)
index = names.index(lead)
assert gem.beta.iloc[index] > 0 and gem.p_wald.idxmin() == index
print("GEMMA",m,"max log10 P error",verify_stats(gem.beta,gem.se,gem.p_wald,n-cov.shape[1]-1))
for model, df in [("demo", n-2), ("adjusted",n-cov.shape[1]-1)]:
    tab = pd.read_table(gwas/(model+".ps"),sep=r"\s+",header=None)
    assert tab[0].tolist()==names and tab[1][index]<0 and tab[3].idxmin()==index
    print("EMMAX",model,"max log10 P error",verify_stats(tab[1],tab[2],tab[3],df),
          "ALT effect",-tab[1][index])
print("PASS allele direction, genotype order, kinship and three sets of P values")
# 窗口根据每个模拟批次植入的信号定位。相同的零模型参数用于 LD 与表型的变换。
target = variants[index]
with pysam.VariantFile(str(fmt/(target.chrom+".bcf"))) as bcf:
    rows = list(bcf.fetch(target.chrom,max(0,target.pos-25001),target.pos+25000))
    assert list(bcf.header.samples) == ids
window = [i for i,v in enumerate(variants) if v.chrom == target.chrom and abs(v.pos-target.pos)<=25000]
assert [row.id for row in rows] == [names[i] for i in window]
vg,ve = gemma_null(gwas/"output/demo.log.txt")
model = build_model(kin, cov, y, vg/ve, 1.)
g, score, keep = model.scores(z[:,window])
assert keep.all() and np.allclose(np.diag(g.T @ g / n),1)
table = pd.DataFrame({"SNP":[r.id for r in rows]})
for effects in (1,5):
    fit = fit_profile(susieinf.susie, score, g.T @ g / n,n,effects,1.)
    p = 1-np.prod(1-fit["PIP"], axis=1)
    print("SuSiE-inf profile",effects,fit["converged"],rows[p.argmax()].id,p.max())
    assert fit["converged"] and np.isfinite(p).all() and np.all((p>=0)&(p<=1))
    assert rows[p.argmax()].id == lead
    table[f"L{effects}"] = p
# 只有 0 和 1 的列可能被自动识别为整数。按约定回读，不更改拟合值或容差。
controls = pd.DataFrame({"ID": ["009","9","A"], "probability": [0., 0.137, 1.]})
with pd.ExcelWriter(out/"signal.xlsx",engine="openpyxl") as writer:
    table.to_excel(writer, sheet_name="PIP", index=False)
    controls.to_excel(writer, sheet_name="control", index=False)
check = pd.read_excel(out/"signal.xlsx",sheet_name="PIP",dtype={"SNP":str,"L1":float,"L5":float})
control = pd.read_excel(out/"signal.xlsx",sheet_name="control",dtype={"ID":str,"probability":float})
pd.testing.assert_frame_equal(table,check,atol=1e-14,rtol=1e-10)
pd.testing.assert_frame_equal(controls,control,check_exact=True)
os.environ["MPLCONFIGDIR"] = str((out/"fonts").resolve())
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image
from matplotlib import font_manager
fonts = [Path(f.fname).resolve() for f in font_manager.fontManager.ttflist]
assert fonts and all(f.is_relative_to(Path(sys.prefix).resolve()) for f in fonts)
print("PASS Matplotlib fonts from Pixi", len(fonts))
plt.plot([v.pos for v in rows],table.L5,"o")
plt.xlabel("Position (bp)")
plt.ylabel("PIP")
plt.title(lead)
plt.savefig(out/"signal.pdf")
plt.savefig(out/"signal.png")
with Image.open(out/"signal.png") as image:
    image.verify()
assert (out/"signal.pdf").read_bytes().startswith(b"%PDF-")
print("PASS matched SuSiE-inf, PIP and workbook roundtrip, PNG and PDF",lead)
