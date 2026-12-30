"""07I 的临时故障输入。只在带真值的模拟副本上检查发布阻断，不改任何已交付文件。
在集群的 Pixi analysis 环境执行，参数为该模拟项目配置。使用后自动释放临时副本。
"""
from importlib import import_module
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch
import shutil
import sys

BASE=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(BASE),str(BASE/"07_post_gwas/scripts"),str(BASE/"06_gwas/scripts")]
from common.association import Study
from common.files import records,save
from common.plan import Plan
from common.post import post_sections
from common.settings import load_yaml
I=import_module("07I_delivery")


def task_for(cfg,root,run):
    plan=Plan(dict(data_root=str(root),**{k:cfg[k] for k in ("study","panel","reference","run","runs")}))
    _,plan.qc=post_sections(cfg["post_gwas"],cfg["gwas"],["07I"],
                          ancestry=cfg["population_structure"]["ancestry"]["enabled"])
    sources={name:plan.folder(s)/"inputs.tsv" for s,name in plan.parents("07I").items()}
    return Study("07I",SimpleNamespace(settings=plan.qc["07I"],root=root,study=cfg["study"],
                                 run=run,reserved=None,jobs=1,sources=sources))


def fault(task,step,alias,mutate,reason):
    """先验证真实模拟表。仅对下游读者注入一份错误副本，隔离内容校验与摘要校验。"""
    original=task.read
    altered=task.out/"injected.tsv"
    if mutate is not None:
        source=original(step,alias)
        values=list(records(source))
        if not values:
            raise ValueError(f"此用例需要有记录的 {step}/{alias}")
        fields=list(values[0])
        mutate(values)
        save(altered,fields,([r[k] for k in fields] for r in values))
    def read(s,k,*args):
        if (s,k)==(step,alias):
            return altered
        return original(s,k,*args)
    with patch.object(task,"read",read):
        try:
            I.run(task)
        except ValueError as err:
            if reason not in str(err):
                raise
            print("BLOCKED",task.out.name,reason)
        else:
            raise AssertionError("错误输入被放行 "+task.out.name)
    assert not (task.out/"inputs.tsv").exists()


def check(path):
    cfg=load_yaml(Path(path))
    origin=Path(cfg["data_root"])
    if not __debug__ or not cfg["post_gwas"]["delivery"]["simulation"] or not (origin/"truth.npy").is_file():
        raise ValueError("只接受小型模拟项目")
    with TemporaryDirectory() as tmp:
        root=shutil.copytree(origin,Path(tmp)/"fixture",symlinks=True,ignore=shutil.ignore_patterns("07I_*","logs"))
        def remove_exploration(rows):
            rows.remove(next(r for r in rows if r["Layer"]=="EXPLORATORY"))
        cases=[
            ("otherBatch","07H","consensus_table",None,"07H 引用另一份"),
            ("lostHit","07B","supplementary",lambda a:a.pop(),"命中键不一致"),
            ("dupeHit","07B","supplementary",lambda a:a.append(a[0]),"重复的交接编号"),
            ("badLimit","07B","supplementary",lambda a:a[0].update(Comparable_N="88"),"Comparable_N"),
            ("lost06N","07B","comparison",remove_exploration,"探索模型"),
            ("wrongVote","07H","leave",lambda a:a[0].update(Model="06N"),"移除清单"),
            ("wrongRep","07H","tier",lambda a:a[0].update(Rep_SNP="other"),"原等级"),
            ("wrongWindow","07D","window_qc",lambda a:a[0].update(End="0"),"窗口与原区间"),
            ("lostGene","07G","corrected",lambda a:a.pop(),"候选键"),
            ("wrongN","07G","corrected",lambda a:a[0].update(M_Batch="999"),"来源或内容"),
            ("wrongTrait","07G","coverage",lambda a:a[0].update(Trait_ID="notInPlan"),"计划性状"),
            ("missingDepth","07F","depth",lambda a:a.pop(),"缺少深度"),
            ("leadOutside","06C","leads",lambda a:a[0].update(Lead="alien"),"主峰与主检验")]
        for name,s,alias,mutation,reason in cases:
            fault(task_for(cfg,root,name),s,alias,mutation,reason)
        # 在一份隔离的发布过程中改变已生成页面。标签正确但数值错误也必须拒绝。
        task=task_for(cfg,root,"wrongPage")
        real=I.webpage
        def edited(d,notes):
            real(d,notes)
            page=d.out/"index.html"
            doc=page.read_text()
            altered=doc.replace("<td>","<td>wrong-",1)
            assert altered!=doc
            page.write_text(altered)
        with patch.object(I,"webpage",edited):
            try:
                I.run(task)
            except ValueError as err:
                assert "网页与原交付不同" in str(err),str(err)
                print("BLOCKED",task.out.name,"网页值错配")
            else:
                raise AssertionError("网页错值仍发布")
        assert not (task.out/"inputs.tsv").exists()
        print("PASS",len(cases)+1,"file-level rejection cases")


if __name__=="__main__":
    check(sys.argv[1])
