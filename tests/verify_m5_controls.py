"""核对同面板 sXX 开关和祖源回退。只读已交付的模拟结果。"""
from pathlib import Path
from itertools import combinations
import sys

import numpy as np
BASE=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(BASE),str(BASE/"tests"),str(BASE/"07_post_gwas/scripts")]
from common.files import records
from common.settings import load_yaml
from materials import groups,frequencies
from verify_m5 import load_panel,read


def compare_sxx(study,source,alternate,audit):
    for file in ("summary.tsv","hits.tsv"):
        first=study/("06D_"+source)/"discovery"/file
        second=study/("06D_"+alternate)/"discovery"/file
        assert first.read_bytes()==second.read_bytes()
        assert (second.parent.parent/"sxx_check"/file).is_file()
    q=study/("07B_"+source)
    other=study/("07B_"+alternate)
    for file in ("regions.tsv","hit_qc.tsv.gz","windows.tsv"):
        first=read(q/file)
        second=read(other/file)
        for x,y in zip(first,second,strict=True):
            if file=="regions.tsv":
                assert "06D.sxx_check" not in x.pop("Robustness_Steps")
                assert "06D.sxx_check" in y.pop("Robustness_Steps")
            assert x==y
    for file in ("tier_robustness.tsv","leave_one_model_out.tsv"):
        first=study/("07H_"+audit)/file
        second=study/("07H_"+alternate)/file
        assert first.read_bytes()==second.read_bytes()
    print("PASS sXX off/on, same discovery, leads, regions, windows, 07H grade and omission rows")


def ancestry(project):
    cfg=load_yaml(project)
    root=Path(cfg["data_root"])
    assert root==project.parent and (root/"truth.npy").is_file()
    study=root/"studies"/cfg["study"]
    panel=root/"panels"/cfg["panel"]
    def folder(step):
        parent=panel if step.startswith(("03","05")) else study
        return parent/(step+"_"+cfg["runs"].get(step,cfg["run"]))
    tags={r["Sample_ID"]:r for r in records(folder("05D")/"ancestry.tsv")}
    gt,samples=load_panel(folder("03E"),folder("06A"))
    ids=[r["Sample_ID"] for r in samples]
    # 只在内存中构造一份没有亚种标签的元数据。无需重新分析任何上游。
    empty={s:{"Subspecies":"NA"} for s in reversed(ids)}
    source,labels=groups(ids,empty,tags)
    assert source=="Ancestry" and len(set(labels)-{None})>=3
    regions=[r for r in records(folder("07B")/"regions.tsv") if r["Evidence_Tier"] in ("Tier 1","Tier 2")]
    pairs,calls=frequencies(regions,gt,source,labels,20)
    expect={}
    for r in regions:
        g=gt[r["Rep_SNP"]]
        by={}
        for k,sid in enumerate(ids):
            name=tags[sid]["Ancestry"]
            if name.startswith("Q") and np.isfinite(g[k]):
                by.setdefault(name,[]).append(g[k])
        for a,b in combinations(sorted(name for name,row in by.items() if len(row)>=20),2):
            expect[r["Trait_ID"],r["Region_ID"],a,b]=(np.average(by[a])/2,np.average(by[b])/2)
    assert pairs and len(pairs)==len(expect)
    for r in pairs:
        assert (r["Freq_A"],r["Freq_B"])==expect.pop((r["Trait_ID"],r["Region_ID"],r["Group_A"],r["Group_B"]))
    assert not expect
    print("PASS 05D fallback on simulated 05D and 03E, labels",sorted(set(labels)-{None}),"pairs",len(pairs))
    compare_sxx(study,cfg["run"],"controlSxx",cfg["runs"]["07H"])


if __name__=="__main__":
    ancestry(Path(sys.argv[1]).resolve())
