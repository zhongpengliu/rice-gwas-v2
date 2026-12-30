"""仅核查模拟工具结果，输出到标准输出。运行参数为一个模拟批次目录。"""
from collections import Counter
from pathlib import Path
import csv
import math
import sys

root = Path(sys.argv[1])
n, k, m, lead, seed = (root/"data/truth.tsv").read_text().split()
n, k, m = int(n), int(k), int(m)
ids = (root/"format/samples").read_text().splitlines()
markers = (root/"gwas/markers").read_text().splitlines()
assert len(ids) == len(set(ids)) == n and len(set(markers)) == len(markers) == m
assert ids == (root/"rmvp/mvp.geno.ind").read_text().splitlines()


def records(name, sep="\t"):
    with (root/name).open() as stream:
        return list(csv.DictReader(stream, delimiter=sep))


truth = {r[1]: float(r[2]) for r in (s.split() for s in (root/"data/demo.pheno").read_text().splitlines())}
for name in ("rmvp/pheno.tsv", "gapit/pheno.tsv", "mrmlm/traits.tsv"):
    rows = records(name)
    assert len(rows) == n and {r["Taxa"] for r in rows} == set(ids)
    for r in rows:
        if name != "mrmlm/traits.tsv" and r["Taxa"] == ids[-1]:
            assert r["Signal"] == "NA"
        else:
            assert math.isclose(truth[r["Taxa"]], float(r["Signal"]), rel_tol=1e-12)
with (root/"format/dosage.tsv").open() as source, (root/"rmvp/imputed.tsv").open() as output:
    total = 0
    for i, (s, r) in enumerate(zip(source,output,strict=True)):
        marker, *original = s.split()
        values = r.split()
        assert marker == markers[i] and len(values) == n
        if i == 0:
            original[0] = Counter(original[1:]).most_common(1)[0][0]
        assert values == original, marker
        total += n
    assert total == n*m
print("PASS ID, phenotype and dosage",n,m,total,"cells; one masked in rMVP")
print("Model\tN\tSNPs\tLead\tP\tALT_effect")
def check(name, rows, p, effect, used, sign=1):
    assert len(rows) == m and {r["SNP"] for r in rows} == set(markers)
    assert all(0 <= float(r[p]) <= 1 and math.isfinite(float(r[effect])) for r in rows)
    top = min(rows,key=lambda r: float(r[p]))
    beta = sign*float(top[effect])
    assert top["SNP"] == lead and beta > 0
    print(name,used,m,lead,top[p],f"{beta:.8g}",sep="\t")


gem = records("gwas/output/demo.assoc.txt")
for row in gem:
    row["SNP"] = row["rs"]
check("GEMMA",gem,"p_wald","beta",n)
for label, file in [("EMMAX","demo"),("EMMAX+PC","adjusted")]:
    rows = [dict(zip(("SNP","beta","se","P"),s.split(),strict=True))
            for s in (root/f"gwas/{file}.ps").read_text().splitlines()]
    check(label,rows,"P","beta",n,-1)
for method in ("MLM","FarmCPU"):
    rows = records(f"rmvp/Signal.{method}.csv",",")
    check("rMVP "+method,rows,"Signal."+method,"Effect",n-1)
blink = records("gapit/blink/BLINK.Kansas.Signal.csv",",")
assert all(int(r["nobs"])==n-1 for r in blink)
check("BLINK",blink,"P.value","effect",n-1)
check("MLMM",records("gapit/mlmm/mlmm.tsv"),"pval","effect",n-1)
tests = records("mrmlm/intermediate.csv",",")
hits = records("mrmlm/final_results.csv",",")
assert len(tests)==m and [r["SNP"] for r in tests]==markers
assert all(r["Variance_Fit"]=="CONVERGED" and r["Status"]=="OK" for r in tests)
best = max(hits,key=lambda r: float(r["LOD"]))
assert best["SNP"] == lead and float(best["Effect"])>0
print("BLUPmrMLM",n,m,lead,"LOD="+best["LOD"],best["Effect"],sep="\t")

# 仅在本模拟设计下核对第二个植入位点和含主信号的基因。与真实批次无关。
where = markers.index(lead)//(m//k)
second = markers[((where+1)%k)*(m//k)+45]
conditional = [s.split() for s in (root/"conditional/conditional.p").read_text().splitlines()]
assert [r[0] for r in conditional]==[r for r in markers if r!=lead]
assert min(conditional,key=lambda x:float(x[1]))[0]==second
genes = [s.split() for s in (root/"magma/gene.genes.out").read_text().splitlines()
         if not s.startswith(("#","GENE")) and s.strip()]
assert len(genes)==k*2 and all(int(r[6])==n for r in genes)
gene = min(genes,key=lambda r:float(r[-1]))
assert int(gene[1])==where+1 and int(gene[2])<=int(gem[markers.index(lead)]["ps"])<=int(gene[3])
print("PASS conditional",second,"MAGMA",gene[0])
