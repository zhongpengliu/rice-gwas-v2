"""从 06A 的实际设计载入面板。07 不猜测最新批次，不回写上游。"""
from decimal import Decimal
import csv
import gzip
import math
from pathlib import Path

from common.files import records, unique, receive
from common.population import fam_ids
from common.settings import embedded
from study_data import Design, marker_rows

KEY = "Trait_ID Model Variant_ID CHR POS REF ALT N Beta SE P Status".split()


class Panel(Design):
    def __init__(self,task):
        super().__init__(task)
        self.task = task
        if task.read("06A","export_table") != task.sources["export_table"]:
            raise ValueError("03E 与 06A 的面板不同")
        for name in ("bed","bim","fam"):
            if task.read("03E",name) != task.read("06A",name):
                raise ValueError("03E 和 06A 的 PLINK 文件不一致")
        self.main = self.summary("06B")
        self.limits = {c:int(r["Length"]) for c,r in self.chr.items()}
        self.names = {c:r["VCF_Chrom"] for c,r in self.chr.items()}
        if len(set(self.names.values()))!=len(self.names):
            raise ValueError("06A 染色体名称不唯一")
        for t,r in self.main.items():
            if r["Status"] in ("OK","NO_VALID_TEST"):
                test,valid,bad,filtered = (int(r[k]) for k in ("Tested","Valid","Invalid","Filtered"))
                if (min(test,valid,bad,filtered)<0 or test+filtered!=self.m or valid+bad!=test
                        or (valid>0)!=(r["Status"]=="OK")):
                    raise ValueError("06B 检验计数不闭合 "+t)
        for t in self.traits:
            plan = self.plan[t]
            alpha = self.rules["alpha"]
            if (not math.isclose(float(plan["Trait_Threshold"]),alpha/self.m,rel_tol=1e-12)
                    or not math.isclose(float(plan["Study_Threshold"]),alpha/self.m/int(plan["Family_N"]),rel_tol=1e-12)):
                raise ValueError("06A 阈值与原始分母不符 "+t)

    def summary(self,step,branch=""):
        prefix = branch+"_" if branch else ""
        table = self.task.read(step,prefix+"summary",str(Path(branch)/"summary.tsv"))
        rows = unique(records(table),"Trait_ID")
        if list(rows)!=self.traits:
            raise ValueError(step+" 的性状与 06A 不一致")
        for t,r in rows.items():
            if r["N"]!=self.plan[t]["N"]:
                raise ValueError(step+" 与 06A 的有效样本数不一致 "+t)
        return rows

    def subpanel(self,source,code):
        """按交接表核对 05F/05G 的来源、材料顺序和全部变异键，每份面板只读一次。"""
        if not hasattr(self,"_subpanels"):
            self._subpanels = {}
        if code in self._subpanels:
            previous,keys = self._subpanels[code]
            if previous!=source:
                raise ValueError(f"{code} 面板批次不一致")
            return keys
        folder = source.parent
        if (source.name!="inputs.tsv" or not folder.name.startswith(code+"_")
                or folder.parent!=self.task.sources["export_table"].parent.parent):
            raise ValueError(f"{code} 面板来源错误")
        items = receive(self.task.root,folder,folder.parent.name)
        for file in items.values():
            self.task.track(file)
        if items["export_table"]!=self.task.sources["export_table"] or fam_ids(items["fam"])!=self.ids:
            raise ValueError(f"{code} 与 06A 的 03E 来源或材料不同")
        keys = {m[1] for m in marker_rows(items["bim"])}
        if not keys or sum(m[1] in keys for m in marker_rows(self.bim))!=len(keys):
            raise ValueError(f"{code} 面板为空或与 03E 的位点身份不同")
        self._subpanels[code] = source,keys
        return keys

    def sparse_keys(self,step):
        return self.subpanel(self.task.read(step,"sparse_table"),"05G")

    def hd_keys(self,step):
        """full 时不引入 05F。dense 时核对实际键，不能只核对 H。"""
        mode = embedded(self.task.read(step,"report","report.md"))["markers"]
        if mode not in ("full","dense") or (mode=="dense")!=("hd_table" in self.task.tables[step]):
            raise ValueError(f"{step} 面板模式与交接来源不符")
        if getattr(self,"_mode",mode)!=mode:
            raise ValueError("BLINK 与 MLMM 面板模式不一致")
        self._mode = mode
        if mode=="dense":
            return self.subpanel(self.task.read(step,"hd_table"),"05F")
        return None

    def stats(self,step,trait,branch=""):
        name = str(Path(branch)/"traits"/trait/"statistics.tsv.gz")
        alias = (branch+"_" if branch else "")+"stats_"+trait
        return self.task.read(step,alias,name)

    def verified_rows(self,step,trait,summary,branch=""):
        """完整面板输出按 03E 顺序流式读取。未入剪枝面板和无效值保留各自原因。"""
        n = self.plan[trait]["N"]
        valid = total = 0
        path = self.stats(step,trait,branch)
        for marker,row in zip(marker_rows(self.bim),read_stats(path),strict=True):
            chrom,key,pos,ref,alt = marker
            if (row["Trait_ID"],row["N"],row["CHR"],row["Variant_ID"],row["POS"],row["REF"],row["ALT"]) != (
                    trait,n,chrom,key,str(pos),ref,alt):
                raise ValueError(f"{step} 样本、变异身份或顺序不一致 {trait} {key}")
            if row["Status"]=="OK":
                valid+=1
                if not (0<probability(row["P"])<=1 and math.isfinite(float(row["Beta"]))):
                    raise ValueError(f"{step} 有效位点缺少有限统计值 {key}")
            total+=1
            yield marker,row
        if total!=self.m or valid!=int(summary["Valid"]):
            raise ValueError(f"{step} 有效位点或总数与交付不符 {trait}")

    def gemma(self,trait):
        for marker,row in self.verified_rows("06B",trait,self.main[trait]):
            if (row["Model"]!="GEMMA" or row["Marker"]!=row["Variant_ID"]
                    or row["Chrom_ID"]!=row["CHR"] or row["Position"]!=row["POS"]):
                raise ValueError("06B 身份映射不符 "+row["Variant_ID"])
            yield marker,row


def read_stats(path):
    with gzip.open(path,"rt",encoding="utf8",newline="") as stream:
        table = csv.DictReader(stream,delimiter="\t",strict=True)
        fields = table.fieldnames or []
        if len(fields)!=len(set(fields)) or not set(KEY)<=set(fields):
            raise ValueError(f"逐位点表头不符合交接规范 {path}")
        for row in table:
            if None in row or None in row.values() or not row["Status"]:
                raise ValueError(f"{path} 第 {table.line_num} 行不完整")
            yield row

def probability(value):
    # 06I 可能用科学计数法保存了小于浮点下限的实测 P。
    p = float(value)
    return Decimal(value) if p==0 else p
