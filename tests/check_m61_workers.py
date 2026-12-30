"""使用既有小型模拟的副本，逐步比对原交付与新并行结果。不会提交后续目标。"""
from importlib import import_module
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import gzip
import shutil
import sys

BASE=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(BASE),str(BASE/"07_post_gwas/scripts"),str(BASE/"06_gwas/scripts")]
from common.association import Study
from common.files import receive
from common.plan import Plan
from common.post import post_sections
from common.settings import load_yaml
from common.study_workers import ordered


def test(path):
    cfg=load_yaml(Path(path))
    src=Path(cfg["data_root"])
    if not __debug__ or not cfg["post_gwas"]["delivery"]["simulation"] or not (src/"truth.npy").is_file():
        raise ValueError("仅接受已归档的小型模拟")
    with TemporaryDirectory() as tmp:
        root=shutil.copytree(src,Path(tmp)/"data",symlinks=True,ignore=shutil.ignore_patterns("logs","07I_*"))
        plan=Plan(dict(data_root=str(root),**{k:cfg[k] for k in ("reference","study","panel","run","runs")}))
        for s,mod in [("07A","magma"),("07C","finemap"),("07E","prioritize"),("07I","delivery")]:
            _,plan.qc=post_sections(cfg["post_gwas"],cfg["gwas"],[s],ancestry=cfg["population_structure"]["ancestry"]["enabled"])
            module=import_module(s+"_"+mod)
            def execute(n):
                args=SimpleNamespace(settings=plan.qc[s],root=root,study=cfg["study"],run=f"check{n}",jobs=n,
                    reserved=None,sources={a:plan.folder(p)/"inputs.tsv" for p,a in plan.parents(s).items()})
                task=Study(s,args)
                module.run(task)
                assert (task.out/"inputs.tsv").is_file()
                files=receive(root,task.out,cfg["study"])
                def data(p):
                    return gzip.decompress(p.read_bytes()) if p.name.endswith(".tsv.gz") else p.read_bytes()
                items={p.relative_to(task.out):data(p) for p in files.values()
                       if task.out in p.parents and p.name.endswith((".tsv",".tsv.gz",".png",".html"))}
                return items,task.original,task.verified
            seq,old,verified=execute(1)
            par,new,verified_new=execute(12)
            assert seq and seq.keys()==par.keys()
            assert old==new and verified==verified_new, s
            for k in seq: assert seq[k]==par[k],k
            print("PASS",s,"matched business tables/plots",len(seq),"tracked files",len(old),flush=True)
        def fail(x):
            if x==1: raise ValueError("intentional child error")
        try:
            ordered(SimpleNamespace(out=root,original={},verified={},jobs=2),fail,[0,1])
        except ValueError as err:
            assert "intentional child error" in str(err)
        else: raise AssertionError("未传递子进程错误")
        print("PASS worker error propagation")


if __name__=="__main__":
    test(sys.argv[1])
