"""04 的参数、按需读取的交接文件和 R 入口。统计规则在各步脚本中。"""
import json
import math
from pathlib import Path
import subprocess
import sys

import yaml

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from common.files import arguments, content, finish, fresh, location, manifest, records, unique
from common.paths import relative_name, required_file
from common.settings import check_fields, positive

STEPS = {"04A":"values", "04B":"columns", "04C":"multi_environment", "04D":"export"}
ROLES = ("PRIMARY","SENSITIVITY","REVIEW_ONLY")


def number(x):
    return type(x) in (int,float) and math.isfinite(x)


def rate(x):
    return number(x) and 0 <= x <= 1


def sections(cfg, through):
    """只校验当前步骤及上游需要的参数。两处共享的参数只在 YAML 填一次。"""
    if type(cfg) is not dict or set(cfg) - set(STEPS.values()):
        raise ValueError("请检查 phenotype_qc 的四个参数分区")
    specs = {
        "values": dict(plan=lambda v:v is None or relative_name(v),
            zero_policy=lambda v:v in ("keep","missing","review"),
            invalid_value=lambda v:v=="mask", imputation=lambda v:v=="none"),
        "columns": dict(use_groups=lambda v:type(v) is bool, max_missing=rate, min_samples=positive,
            min_unique=positive, outlier_mad_z=lambda v:number(v) and v>0,
            review_group_r2=rate, review_group_missing_gap=rate,
            min_serial_run=lambda v:positive(v) and v>=3),
        "multi_environment": dict(min_environments=lambda v:positive(v) and v>=2,
            min_coverage=rate, min_repeat_fraction=rate, min_overlap=lambda v:positive(v) and v>=2,
            review_correlation=lambda v:number(v) and -1<=v<=1,
            review_constant_offset=lambda v:rate(v) and v>0, review_h2=rate),
        "export": dict(use_panel=lambda v:type(v) is bool, primary_only=lambda v:v is True,
            export_sensitivity=lambda v:type(v) is bool)
    }
    result = {}
    for step, key in STEPS.items():
        if step > through:
            break
        section = cfg.get(key)
        if type(section) is not dict:
            raise ValueError("请填写 phenotype_qc."+key)
        item = dict(section)
        if step == "04A":
            item.setdefault("plan",None)
        if step == "04B":
            item.setdefault("min_serial_run",5)
            item.setdefault("use_groups",False)
        if step == "04D":
            item.setdefault("use_panel",False)
        check_fields(item,specs[key],"phenotype_qc."+key)
        result[step] = item
    if through >= "04B":
        multi = cfg.get("multi_environment",{})
        if type(multi) is not dict:
            raise ValueError("请检查 multi_environment")
        for k in ("min_overlap","review_constant_offset"):
            if not specs["multi_environment"][k](multi.get(k)):
                raise ValueError("请填写 multi_environment."+k)
            result["04B"][k] = multi[k]
    if through >= "04C":
        result["04C"]["min_samples"] = result["04B"]["min_samples"]
    return result


def stage(step):
    parser = arguments("表型质量控制 "+step, "study")
    parser.add_argument("--sources", type=json.loads, required=True)
    parser.add_argument("--settings", type=json.loads, required=True)
    parser.add_argument("--jobs", type=int, default=1)
    if step == "04C":
        parser.add_argument("--model", type=Path, required=True)
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("需要正整数核数")
    return Stage(step,args)


class Stage:
    def __init__(self,step,args):
        self.root, self.study, self.cfg = args.root,args.study,args.settings
        self.jobs = args.jobs
        self.model = getattr(args,"model",None)
        self.out = fresh(location(self.root,"studies",self.study,step,args.run),args.reserved)
        self.links = {}
        self.hashes = {}
        for name, filename in args.sources.items():
            path = required_file(self.root, str(Path(filename).relative_to(self.root)))
            self.links[name] = path
            self.hashes[path] = content(path)

    def read(self, link, key, filename):
        """验证本步实读的文件。02D 和 03E 只需小表，不遍历全基因组。"""
        folder = self.links[link].parent
        step = {"clean_table":"04A","quality_table":"04B","estimate_table":"04C",
                "phenotype_table":"02C","match_table":"02D","export_table":"03E"}[link]
        category = "panels" if step == "03E" else "studies"
        owner = folder.parent.name if step == "03E" else self.study
        if folder != location(self.root,category,owner,step,folder.name[4:]) or self.links[link].name!="inputs.tsv":
            raise ValueError(f"交接来源不符 {folder}")
        row = manifest(folder,owner)[key]
        path = required_file(self.root,row["Path"])
        if filename is not None and path != folder/filename:
            raise ValueError(f"登记的 {key} 路径错误 {path}")
        if str(path.stat().st_size)!=row["Bytes"] or content(path)!=row["Content_ID"]:
            raise ValueError(f"交接内容已变化 {path}")
        self.hashes[path] = row["Content_ID"]
        return path

    def save(self, notes, **outputs):
        for path, previous in self.hashes.items():
            if content(path) != previous:
                raise ValueError(f"运行中输入已变动 {path}")
        settings = yaml.safe_dump(self.cfg,sort_keys=False,allow_unicode=True)
        report = notes+"\n\n## 实际配置\n\n~~~yaml\n"+settings+"~~~"
        finish(self.root,self.out,self.study,report,dict(self.links,report=self.out/"report.md",**outputs))


def estimate(task):
    """R 读取核对过的测量表和诊断。失败时不会签发 04C 交接表。"""
    clean = task.read("clean_table","clean","clean.tsv")
    plan = task.read("clean_table","plan","trait_plan.tsv")
    columns = task.read("quality_table","columns","columns.tsv")
    review = task.read("quality_table","review","review.tsv")
    if task.read("quality_table","clean_table",None) != task.links["clean_table"]:
        raise ValueError("04B 引用的 04A 与本次指定的批次不一致")
    sw = Path(sys.prefix).resolve().parents[2]
    command = ["bash", sw/"run_env.sh", "rmvp",
               "Rscript","--vanilla",task.model,clean,plan,columns,review,task.out,str(task.jobs)]
    subprocess.run(command+[f"{key}={value}" for key,value in task.cfg.items()],check=True)
    models = task.out/"models.tsv"
    rows = unique(records(models),"Trait_ID")
    if not rows or set(rows)!={r["Trait_ID"] for r in records(plan)}:
        raise ValueError("04C 模型与性状设计表不一致")
    problems = [r for r in rows.values() if r["Fit"]=="FIT_FAILED"]
    if problems:
        print(f"有 {len(problems)} 项模型拟合失败，已隔离。请核对 models.tsv 中的 Reason。")
    counts = "，".join(f"{role} {sum(r['Role']==role for r in rows.values())}" for role in ROLES)
    task.save(f"共 {len(rows)} 项分析设计。{counts}。拟合失败 {len(problems)} 项。逐项理由见 models.tsv，原列见 sources.tsv。"
              "\n\n估计值不填补无观测的材料。BLUE 附模型标准误，BLUP 的 H² 仅为品系均值近似。",
              estimates=task.out/"estimates.tsv",models=models,sources=task.out/"sources.tsv")


if __name__ == "__main__":
    estimate(stage("04C"))
