"""06 配置和批次交接。Snakemake 构图不导入数值库、不读取分型。"""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import json
import math
import multiprocessing

import yaml

from .files import arguments, content, finish, fresh, location, manifest
from .paths import required_file
from .plan import role_for
from .post import post_parents, POST, check_fusion
from .interfaces import model_parents,validate_interfaces
from .settings import check_fields, identifier, integer, positive

# Pixi --clean-env 会移除外部线程设置。06 的每个模型固定一核，按性状或染色体并行。
MODEL_CPU = ["/usr/bin/env","OPENBLAS_NUM_THREADS=1","OMP_NUM_THREADS=1","MKL_NUM_THREADS=1"]

REMMAX_DEFAULTS = dict(imputation="frequency", seed=2026, max_iter=500)

STEPS = {'06A': 'design', '06B': 'scan', '06C': 'report', '06D': 'emmax', '06E': 'conditional', '06F': 'loco', '06G': 'groups', '06H': 'blink', '06I': 'mlmm', '06J': 'pcs', '06K': 'rmvp_mlm', '06L': 'emmax_k', '06M': 'farmcpu', '06N': 'blupmrmlm', '06O': 'remmax', '06P': 'bpea'}


def association_sections(config,steps):
    """模块按开关选择，单步忽略自身开关。预检不会把未声明的依赖加入运行列表。"""
    if not isinstance(config,dict):
        raise ValueError("请填写 project.yaml 中的 gwas")
    dependencies = validate_interfaces(config)
    def num(x):
        return type(x) in (float,int) and math.isfinite(x)
    def traits(x):
        return type(x) is list and all(identifier(t) for t in x) and len(set(x))==len(x)
    def counts(v):
        return type(v) is list and v and all(integer(x) for x in v) and len(set(v))==len(v)
    spec = {
        "06A": dict(role=lambda x:x in ("PRIMARY","SENSITIVITY"),traits=traits,pcs=integer,
                    min_observed=positive,alpha=lambda x:num(x) and 0<x<1),
        "06B": dict(max_missing=lambda x:num(x) and 0<=x<1,min_maf=lambda x:num(x) and 0<=x<=.5),
        "06C": dict(flank_bp=integer,merge_gap_bp=integer),
        "06D": dict(sxx_check=lambda x:type(x) is bool),
        "06E": dict(window_bp=positive),
        "06F": {},
        "06G": dict(pcs=integer,min_samples=positive),
        "06H": {},
        "06I": dict(max_steps=lambda v:integer(v) and v>=3),
        "06J": dict(counts=counts),
        "06K": {}, "06L": {}, "06N": {},
        "06O": dict(imputation=lambda x:x in ("frequency", "mode"),
                    seed=lambda x:integer(x) and x<2**32,
                    max_iter=lambda x:integer(x) and x in (200, 500, 1000, 2000)),
        "06M": dict(genotype_source=lambda x:x in ("panel","rmvp_shared")),
        "06P": dict(source_model=lambda x:x in ("rmvp_mlm","gemma"),p1=lambda x:num(x) and 0<x<=1)
    }
    requested = {step for step in steps if len(steps)==1 or step in ("06A","06B","06C")
                 or config.get(STEPS[step],{}).get("enabled",False)}
    required = set(requested)
    for step in reversed(STEPS):
        if step in required:
            required.update(p for p in dependencies[step] if p.startswith("06"))
    need_scan = "06B" in required
    required.add("06B")  # 只为 06A 固定共同过滤标准，不创建扫描任务
    defaults = {"06O":REMMAX_DEFAULTS, "06D":{"sxx_check":False},"06M":{"genotype_source":"panel"},
                "06P":{"source_model":"rmvp_mlm","p1":.00001}}
    selected = {}
    for step,section in STEPS.items():
        if step not in required:
            continue
        part = {**defaults.get(step,{}), **config.get(section,{})}
        if step not in ("06A","06B","06C"):
            part.pop("enabled",None)
        check_fields(part,spec[step],"gwas."+section)
        if step in ("06H","06I"):
            shared = config.get("multilocus",{})
            seed = shared.get("seed",2026)
            if not positive(seed) or seed>=2**31:
                raise ValueError("请指定有效的多位点随机种子")
            part.update(markers=shared.get("markers","dense"),seed=seed)
        selected[step] = part
    selected["06A"]["scan"] = selected["06B"]
    if not need_scan:
        del selected["06B"]
    return selected


def stage(step):
    parser = arguments("研究交接 "+step,"study")
    parser.add_argument("--sources",type=json.loads,required=True)
    parser.add_argument("--settings",type=json.loads,required=True)
    parser.add_argument("--jobs",type=int,default=1)
    return Study(step,parser.parse_args())


class Study:
    def __init__(self,step,args):
        self.root,self.study,self.cfg,self.jobs = args.root,args.study,args.settings,args.jobs
        check_fusion(step, self.cfg)
        self.out = fresh(location(args.root,"studies",args.study,step,args.run),args.reserved)
        self.sources,self.tables,self.original,self.verified = {},{},{},{}
        self.parents = post_parents(step,self.cfg) if step in POST else model_parents(step,self.cfg)
        if args.jobs<1 or set(args.sources)!=set(self.parents.values()):
            raise ValueError("任务核数或交接来源错误 "+step)
        for code,alias in self.parents.items():
            path = Path(args.sources[alias])
            folder = path.parent
            role = role_for(code)
            owner = self.study if role=="study" else folder.parent.name
            category = {"reference":"references","study":"studies","panel":"panels"}[role]
            if path.name!="inputs.tsv" or folder!=location(self.root,category,owner,code,folder.name[4:]):
                raise ValueError(f"来源或版本不符 {path}")
            self.track(path)
            self.verified[path] = content(path)
            self.sources[alias] = path
            self.tables[code] = manifest(folder,owner)
            if step in POST:
                for row in self.tables[code].values():
                    if row["Path"].endswith("/inputs.tsv"):
                        upstream = self.read(code,row["Name"])
                        if upstream.name!="inputs.tsv":
                            raise ValueError("无效上游交接路径")
        if "06A" in self.tables:
            export = self.read("06A","export_table")
            for code in ("05A","05C","05F","05G","05H","05I","05J"):
                if code in self.tables and self.read(code,"export_table")!=export:
                    raise ValueError(f"{code} 与 06A 属于不同的 03E 批次")
        # 不能混用同名面板的不同批次或另一份 06A 计划。
        for code,table in self.tables.items():
            for alias,path in self.sources.items():
                if alias in table and self.read(code,alias)!=path:
                    raise ValueError(f"{code} 引用的 {alias} 与所选批次不同")

    def track(self,path):
        st = path.stat()
        value = (st.st_dev,st.st_ino,st.st_size,st.st_mtime_ns)
        if self.original.setdefault(path,value)!=value:
            raise ValueError(f"运行时输入发生变动 {path}")

    def read(self,step,key,name=None):
        item = self.tables[step][key]
        path = required_file(self.root,item["Path"])
        if name:
            folder = self.sources[self.parents[step]].parent
            if path!=folder/name:
                raise ValueError(f"{step} 文件登记位置不符 {path}")
        self.track(path)
        if path not in self.verified:
            self.verified[path] = content(path)
        if self.verified[path]!=item["Content_ID"] or str(path.stat().st_size)!=item["Bytes"]:
            raise ValueError(f"交接内容有变化 {path}")
        return path

    def save(self,notes,**files):
        for path in self.original:
            self.track(path)
        config = yaml.safe_dump(self.cfg,sort_keys=False,allow_unicode=True)
        report = notes+"\n\n## 实际配置\n\n~~~yaml\n"+config+"~~~"
        finish(self.root,self.out,self.study,report,
               dict(self.sources,report=self.out/"report.md",**files),verified=self.verified)


def per_trait(function,items,threads):
    """单个 Slurm 作业内按性状分配核，每个模型用一核。子进程失败时不交付汇总。"""
    workers = min(threads,len(items))
    if workers<2:
        return [function(item) for item in items]
    with ProcessPoolExecutor(workers,mp_context=multiprocessing.get_context("spawn")) as pool:
        return list(pool.map(function,items))
