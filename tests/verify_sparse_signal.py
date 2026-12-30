"""只用 01 的已知互作模拟构造器。对照原版 GMAT 及 06O 的收敛、未收敛两条路径。"""
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from verify_sparse import aa, execute, records


def compare(case, work):
    panel = work/"simulation"
    # 此探针同时验证 GMAT 的有效剂量是 BIM A2，并注入已知的 m5 与 m351 组合。
    # M2 的 .pixi 链接到已验收的 01。用安装目录配套的探针核对该目录内的 PLINK。
    probe = Path(sys.prefix).resolve().parents[2]/"checks/sim/remmax.py"
    execute("remmax", ["python","-I","-B",probe,panel,
                       "--case",case], work, work/"reference.log")
    source = json.loads((panel/"scan.json").read_text())
    original = {(s["SNP1"],s["SNP2"]):s for s in records(panel/"scan.tsv")}
    ids = [line.split()[1] for line in (panel/"panel.fam").read_text().splitlines()]
    values = {r["Taxa"]:float(r["Signal"]) for r in records(panel/"traits.tsv")}
    sites = []
    for line in (panel/"panel.bim").read_text().splitlines():
        c,key,_,bp,alt,ref = line.split()
        sites.append((c,key,int(bp),ref,alt))
    design = SimpleNamespace(out=work/"06O",sparse=panel/"panel",sites=sites,m=len(sites),
                             ids=ids,n=len(ids),y={"Signal":np.array([values[k] for k in ids])},
                             rules={"min_observed":30,"alpha":.05})
    summary,hub,rows,logs,fits,imputed = aa.scan((design,"Signal"))
    assert summary[5]==source["M_pairs"] and imputed[7]==imputed[-2]==imputed[-3]==0
    assert summary[12]==source["variance_fit"]
    scan_log = logs["log_Signal"].read_text()
    if case=="boundary":
        assert original and not rows and summary[7:12]==["NA"]*5 and hub[1:-1]==["NA"]*5
        assert summary[-1]==fits[-1][-1]=="NOT_CONVERGED"
        assert "Randomly select" not in scan_log
        print("PASS boundary",summary[5],"possible pairs, skipped before screening, no P or BH")
        return
    assert summary[7]==source["n_approx_screened_pairs"] and "Randomly select" in scan_log
    assert summary[8]==source["n_exact_lt_pcut_pairs"]==len(original)
    table = [dict(zip(aa.PAIR_COLUMNS.split(),r,strict=True)) for r in rows]
    assert len(table)==summary[7] and {table[0]["SNP1"],table[0]["SNP2"]}=={"m5","m351"}
    for row in table:
        assert row["Effect_Allele1"]==row["REF1"] and row["Effect_Allele2"]==row["REF2"]
        if row["Pass_Pcut"]=="Yes":
            old = original.pop((row["SNP1"],row["SNP2"]))
            for field in ("EFF","CHI","P"):
                np.testing.assert_allclose(row[field],float(old[field]),rtol=1e-7,atol=0)
    assert not original
    assert summary[-1]=="OK" and summary[10]==source["n_sig_bonf"]>0
    assert table[0]["SIG_BONF"]==table[0]["SIG_BH_FDR"]=="Yes"
    print("PASS",case,summary[-1],summary[5],"pairs, lead P",table[0]["P"],"strict hits",summary[10])


if __name__=="__main__":
    for case in ("regular","boundary"):
        with TemporaryDirectory() as tmp:
            compare(case,Path(tmp))
