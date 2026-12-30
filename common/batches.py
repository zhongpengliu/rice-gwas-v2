"""07G 专用的只读批次检查。沿已登记的交接表读取历史计划，不按当前批号推测旧来源。"""
from .candidate_tables import index,read_gz
from .annotations import functional_mode
from .files import location,manifest,required_file,records,content,unique
from .settings import embedded
from .post import post_parents
from .interfaces import model_parents

DIRECT={"06A":"design_table","07E":"candidate_table","07F":"haplotype_table"}


class Batch:
    """每个来源单独建立，任何一步在同一来源内只能有唯一交付。"""
    def __init__(self,root,study,spec,tracker=None):
        self.label=spec["batch_id"]
        self.root,self.study=root,study
        self.paths,self.tables,self.rules={},{},{}
        self.tracker=tracker
        for step in DIRECT:
            path=location(root,"studies",study,step,spec[step])/"inputs.tsv"
            self.attach(step,path)
        for step in ("07F","07E","07D","07C","07B","07A"):
            for parent,alias in post_parents(step,self.rules[step]).items():
                self.attach(parent,self.get(step,alias))
        for step in sorted((k for k in self.tables if k.startswith("06")),reverse=True):
            for parent,alias in model_parents(step,self.rules[step]).items():
                self.attach(parent,self.get(step,alias))
        for step,alias,parent in (("03E","calls_table","03A"),("03E","decision_table","03C"),
                                  ("02D","genotype_table","02B"),("03A","panel_table","02B"),
                                  ("02B","reference_table","02A"),("02E","reference_table","02A")):
            self.attach(parent,self.get(step,alias))
        for step in ("05A","05B","05C","05D","05F","05G","05H","05I","05J"):
            if step in self.paths:
                self.attach("03E",self.get(step,"export_table"))
        if self.get("07F","trait_export_table")!=self.get("06A","phenotype_table"):
            raise ValueError("04D 性状来源不符")
        self.read_plan()
        self.candidates=index(records(self.get("07E","top","top_candidates.tsv")))
        selected=index(r for r in read_gz(self.get("07E","all_genes","all_genes.tsv.gz"))
                       if r["Selected"]=="1")
        if self.candidates!=selected:
            raise ValueError("07E 入选表与全部基因的入选标记不符")
        self.tests=index(records(self.get("07F","contrasts","haplotype_contrasts.tsv")))
        if self.candidates.keys()!=self.tests.keys():
            raise ValueError("07E 入选名单与 07F 主检验必须逐条相符，包括不可估计项")
        rp=self.rules["07D"]["ricepilaf"]
        status={r["Resource"]:r["Status"] for r in records(self.get("02E","compatibility","compatibility.tsv"))}
        self.mode="4D" if functional_mode(status,rp)=="COMPATIBLE_4D" else "3D"
        for k,row in self.candidates.items():
            if k[0] not in self.covered or row["Selected"]!="1" or row["Mode"]!=self.mode or row["Is_TE"]!="NO":
                raise ValueError("候选与性状、入选状态或评分维度不符 "+str(k))
            test=self.tests[k]
            p,why=test["QK_Net_Contrast_P"],test["Haplotype_Test_Status"]
            if not why or (why=="OK")!=(p!="NA") or p!="NA" and not 0<float(p)<=1:
                raise ValueError("主检验 P 与状态不符 "+str(k))

    def attach(self,step,path):
        if step in self.paths:
            if path!=self.paths[step]:
                raise ValueError(f"{self.label} 实际引用的 {step} 不一致")
            return
        folder=path.parent
        owner=folder.parent.name
        study_step=step.startswith(("04","06","07")) or step=="02D"
        area="studies" if study_step else "references" if step in ("02A","02E") else "panels"
        if ((study_step and owner!=self.study) or path.name!="inputs.tsv" or
                folder!=location(self.root,area,owner,step,folder.name[4:])):
            raise ValueError(f"{self.label} 交接路径不符 {step} {path}")
        if not path.is_file():
            raise ValueError(f"{self.label} 来源未交付 {path}")
        self.paths[step]=path
        self.tables[step]=manifest(folder,owner)
        if self.tracker:
            self.tracker.track(path)
            self.tracker.verified[path]=content(path)
        if step.startswith(("06","07")):
            self.rules[step]=embedded(self.get(step,"report","report.md"))

    def get(self,step,alias,filename=None):
        row=self.tables[step][alias]
        path=required_file(self.root,row["Path"])
        if filename and path!=self.paths[step].parent/filename:
            raise ValueError("批次表文件名不符 "+str(path))
        if path.stat().st_size!=int(row["Bytes"]) or content(path)!=row["Content_ID"]:
            raise ValueError("跨批文件与原始交付不符 "+str(path))
        if self.tracker:
            self.tracker.track(path)
            self.tracker.verified[path]=row["Content_ID"]
        return path

    def read_plan(self):
        rules=self.rules["06A"]
        status=unique(records(self.get("04D","status","trait_status.tsv")),"Trait_ID")
        plan=unique(records(self.get("06A","plan","plan.tsv")),"Trait_ID")
        self.family={name for name,r in status.items() if r["Role"]==rules["role"]}
        if not self.family or plan.keys()!=status.keys() or any(
                r["Role"]!=status[t]["Role"] or int(r["Family_N"])!=len(self.family) for t,r in plan.items()):
            raise ValueError("06A 与 04D 的计划全集或分母不符")
        self.covered={t for t,r in plan.items() if r["Use"]=="RUN"}
        self.held={t for t,r in plan.items() if r["Use"]=="HOLD"}
        self.selected=self.covered|self.held
        if (self.selected!=(set(rules["traits"]) or self.family) or not self.selected<=self.family or
                not self.covered):
            raise ValueError("06A 本批性状选择与计划不符")
        if set(unique(records(self.get("07A","summary","summary.tsv")),"Trait_ID"))!=self.covered:
            raise ValueError("07A 性状覆盖与 06A 不符")

    def definition(self):
        # 只允许研究分片和交付编号不同。保留模型设置、BPEA、筛选和评分规则。
        rules={s:dict(x) for s,x in self.rules.items()}
        rules["06A"].pop("traits")
        dependencies={s:p for s,p in self.paths.items() if s.startswith(("02","03","04","05"))}
        return rules,dependencies,self.family,self.mode


def read_batches(root,study,specs,tracker=None):
    batches=[]
    used=set()
    for spec in sorted(specs,key=lambda r:r["batch_id"]):
        b=Batch(root,study,spec,tracker)
        if batches and b.definition()!=batches[0].definition():
            raise ValueError("批次的面板、计划、模型、BPEA 分支、评分维度或单倍型规则不一致")
        if b.selected & used:
            raise ValueError("跨批重复性状 "+str(sorted(b.selected & used)))
        used.update(b.selected)
        batches.append(b)
    return batches


def batch_sources(batches):
    return {f"batch_{b.label}_{s}":b.paths[s] for b in batches for s in DIRECT}
