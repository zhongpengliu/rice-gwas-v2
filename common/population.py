"""05 共用的参数和面板交接。项目入口只解析本次所选的参数，不导入分析软件。"""
import json
import math
from pathlib import Path
import subprocess
import sys

import yaml

from .files import RELEASE, arguments, content, finish, fresh, location, manifest, records, unique
from .inputs import sample_id
from .paths import required_file
from .settings import check_fields, positive

SECTIONS = {"05A":"pruning", "05B":"pca", "05C":"kinship", "05D":"ancestry", "05E":"ld_decay",
            "05F":"hd_panel","05G":"sparse_panel","05H":"meff","05I":"rmvp_shared","05J":"emmax_shared"}

# 参数缺省时也可从旧版项目显式选择单步。
DEFAULTS = {
    "05F": dict(window=100,step=50,r2=.30),
    "05G": dict(window=100,step=50,r2=.10,max_snps=30000,seed=2026),
    "05H": dict(window=50,step=10,r2=.50),
    "05I": {}, "05J": {}
}


def fraction(v):
    return type(v) in (int,float) and math.isfinite(v) and 0 < v <= 1


def seeds(values):
    return (type(values) is list and len(values)>0 and all(positive(i) and i<2**31 for i in values)
            and len(set(values))==len(values))


def population_sections(config, steps):
    """enabled 只选择整模块的可选分支。单独要求某步时按用户指定执行。"""
    if type(config) is not dict or set(config)-set(SECTIONS.values()):
        raise ValueError("请检查 project.yaml 中的 population_structure")
    keys = list(steps)
    if len(keys)==1 and keys[0] in ("05B","05D"):
        keys.insert(0,"05A")
    spec = {
        "05A": dict(window=lambda x:positive(x) and x>=2, step=positive, r2=fraction),
        "05B": dict(components=positive),
        "05C": dict(method=lambda x:x=="standardized",markers=lambda x:x=="full"),
        "05D": dict(k_min=positive, k_max=positive, cv=lambda x:positive(x) and x>=2,
                    seeds=seeds, min_ancestry=fraction),
        "05E": dict(max_distance_kb=positive,bin_kb=positive,by_group=lambda x:type(x) is bool,
                    reference_r2=fraction,min_maf=lambda x:fraction(x) and x<=.5,
                    max_het=fraction,max_missing=fraction)
    }
    for name in ("05F","05G","05H"):
        spec[name] = dict(spec["05A"])
    spec["05G"].update(max_snps=lambda n: positive(n) and n<=30000,
                       seed=lambda n: positive(n) and n<2**31)
    spec["05I"], spec["05J"] = {}, {}
    result = {}
    for step in keys:
        section = SECTIONS[step]
        raw = config.get(section,{})
        if type(raw) is not dict:
            raise ValueError(f"population_structure.{section} 需要参数表")
        cfg = {**DEFAULTS.get(step, {}), **raw}
        if step in ("05D","05E") or step in DEFAULTS:
            enabled = cfg.pop("enabled",False)
            if type(enabled) is not bool:
                raise ValueError(f"{section}.enabled 只能是 true 或 false")
            if len(steps)>1 and not enabled:
                continue
        if step=="05E":
            cfg.setdefault("reference_r2",0.20)
            cfg.setdefault("min_maf",0.005)
            cfg.setdefault("max_het",0.88)
            cfg.setdefault("max_missing",0.25)
        check_fields(cfg,spec[step],"population_structure."+section)
        if "window" in cfg and cfg["step"]>cfg["window"]:
            raise ValueError("剪枝步长不能超过窗口")
        if step=="05D" and cfg["k_min"]>cfg["k_max"]:
            raise ValueError("k_min 不能大于 k_max")
        if step=="05E" and cfg["bin_kb"]>cfg["max_distance_kb"]:
            raise ValueError("bin_kb 不能大于 max_distance_kb")
        result[step] = cfg
    return result


def fam_ids(path):
    ids = []
    with path.open(encoding="utf8") as f:
        for i,line in enumerate(f,1):
            row = line.split()
            if len(row)!=6 or row[0]!=row[1] or row[2:]!=["0","0","0","-9"]:
                raise ValueError(f"FAM 第 {i} 行与 03E 约定不符")
            ids.append(sample_id(row[1]))
    if not ids or len(set(ids))!=len(ids):
        raise ValueError("FAM 编号为空或重复")
    return ids


def run_tool(env, command, cwd, log):
    """由 01 已安装的 Pixi 环境调用工具。保留软件退出码和原始日志。"""
    software = Path(sys.prefix).resolve().parents[2]
    cmd = ["bash", software/"run_env.sh", env, *map(str, command)]
    with log.open("x") as stream:
        job = subprocess.run(cmd,cwd=cwd,stdout=stream,stderr=subprocess.STDOUT)
    if job.returncode:
        detail = log.read_text(errors="replace")[-800:]
        raise RuntimeError(f"{command[0]} 退出码 {job.returncode}\n{detail}")


def stage(name):
    parser = arguments("05 群体结构与亲缘关系 "+name, "panel")
    parser.add_argument("--sources", type=json.loads, required=True)
    parser.add_argument("--settings", type=json.loads, required=True)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    if args.jobs<1:
        parser.error("需要正整数核数")
    return Panel(name,args)


class Panel:
    """各步都以 03E 的 FAM 和 format_check.tsv 为准，05B、05D 同时检查 05A。"""
    def __init__(self,step,args):
        self.root,self.owner,self.cfg,self.jobs = args.root,args.panel,args.settings,args.jobs
        self.out = fresh(location(args.root,"panels",args.panel,step,args.run),args.reserved)
        self.links,self.tables,self.original = {},{},{}
        self.aliases = {}
        sources = {"export_table":"03E"}
        if step in ("05B","05D"):
            sources["prune_table"] = "05A"
        if sources.keys()!=args.sources.keys():
            raise ValueError("面板交接来源不完整")
        for key,code in sources.items():
            path = Path(args.sources[key])
            folder = location(self.root,"panels",self.owner,code,path.parent.name[4:])
            if path!=folder/"inputs.tsv":
                raise ValueError(f"交接批次错误 {path}")
            self.links[key] = path
            self.track(path)
            self.tables[code] = manifest(folder,self.owner)
        if "05A" in self.tables and self.read("05A","export_table")!=self.links["export_table"]:
            raise ValueError("05A 所使用的 03E 批次与当前面板不一致")
        self.ids = fam_ids(self.read("03E","fam","panel.fam"))
        self.n = len(self.ids)
        check = list(records(self.read("03E","checks","format_check.tsv")))
        self.chroms = unique((r for r in check if r["Type"]=="CHROM"),"Chrom_ID")
        samples = [r for r in check if r["Type"]=="SAMPLE"]
        self.m = sum(int(r["SNPs"]) for r in self.chroms.values())
        if (not self.m or len(samples)+len(self.chroms)!=len(check)
                or [r["Name"] for r in samples]!=self.ids
                or any(r["Format_Status"]!="PASS" or int(r["SNPs"])!=self.m for r in samples)
                or any(int(r["Dose_Errors"]) or r["Format_Status"]!=("PASS" if int(r["SNPs"]) else "NO_SITES")
                       for r in self.chroms.values())):
            raise ValueError("03E 分型核对未通过，或与 FAM 不一致")
        self.groups = [""]*self.n
        # 取 03E 已登记的 03C 保留行，亚群沿用 02B，允许没有已知标签。
        if "decisions" in self.tables["03E"]:
            kept = [r for r in records(self.read("03E","decisions")) if r["Decision"]=="KEEP"]
            if [r["Sample_ID"] for r in kept]!=self.ids:
                raise ValueError("03E 的保留名单与 FAM 不一致")
            self.groups = [r["Subspecies"] if r["Subspecies"]!="UNKNOWN" else "" for r in kept]

    def track(self,path):
        stat = path.stat()
        self.original[path] = (stat.st_dev,stat.st_ino,stat.st_size,stat.st_mtime_ns)

    def read(self,code,key,name=None):
        row = self.tables[code][key]
        path = required_file(self.root,row["Path"])
        if name and path!=self.out.parent/(code+"_"+row["Run"])/name:
            raise ValueError(f"{code} 文件登记路径错误 {path}")
        self.track(path)
        if str(path.stat().st_size)!=row["Bytes"] or content(path)!=row["Content_ID"]:
            raise ValueError(f"面板内容与交接记录不符 {path}")
        return path

    def prefix(self,pruned=False):
        code,stem = ("05A","pruned") if pruned else ("03E","panel")
        bed = self.read(code,"bed",stem+".bed")
        self.read(code,"bim",stem+".bim")
        if pruned and fam_ids(self.read(code,"fam","pruned.fam"))!=self.ids:
            raise ValueError("剪枝后的样本发生改变")
        m = self.m
        if pruned:
            counts = unique(records(self.read("05A","pruning","pruning.tsv")),"Chrom_ID")
            if list(counts)!=list(self.chroms) or any(int(r["Input"])!=int(self.chroms[c]["SNPs"])
                                                     for c,r in counts.items()):
                raise ValueError("05A 的染色体统计与 03E 不一致")
            m = sum(int(r["Kept"]) for r in counts.values())
        with bed.open("rb") as f:
            if not m or f.read(3)!=b"\x6c\x1b\x01" or bed.stat().st_size!=3+m*((self.n+3)//4):
                raise ValueError(f"BED 位点数或存储方向错误 {bed}")
        return bed.with_suffix(""),m

    def plink(self,prefix,opts,directory,label,env='gwas'):
        # 染色体按 03E 数字映射读取，避免 PLINK 把常染色体当成人类性染色体。
        command = ["plink","--bfile",prefix,"--allow-no-sex","--keep-allele-order",
                   "--chr-set",max(map(int,self.chroms)),"no-x","no-y","no-xy","no-mt",
                   "--threads",self.jobs,"--memory",max(1024,512+self.m//2000),*opts,"--out",label]
        run_tool(env,command,directory,directory/(label+".stdout"))

    def plot_name(self,label):
        # 缺少字库或标签过长时，只在图上使用简短编号，报告保留对照。
        if len(label)>18 or (not label.isascii() and not cjk_font()):
            return self.aliases.setdefault(label,"Group_"+str(sorted(set(self.groups)).index(label)+1))
        return label

    def save(self,notes,**files):
        if self.aliases:
            notes += "\n\n图例对照\n\n"+"\n".join(f"- {v}　{k}" for k,v in self.aliases.items())
        for path,old in self.original.items():
            now = path.stat()
            if (now.st_dev,now.st_ino,now.st_size,now.st_mtime_ns)!=old:
                raise ValueError(f"运行期间输入已变动 {path}")
        settings = yaml.safe_dump(self.cfg,sort_keys=False,allow_unicode=True)
        report = notes+"\n\n## 实际配置\n\n~~~yaml\n"+settings+"~~~"
        finish(self.root,self.out,self.owner,report,dict(self.links,report=self.out/"report.md",**files))


def figure(title,subtitle,width=10.5,height=7.4):
    """使用 01 的 Matplotlib 离线制图。表格保存全精度数据。"""
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    plt.rcParams.update({"font.family":"DejaVu Sans","text.parse_math":False,"pdf.fonttype":42,
        "axes.spines.top":False,"axes.spines.right":False,"font.size":9,
        "axes.edgecolor":"#ADBDBA","axes.labelcolor":"#203D39","text.color":"#183F35",
        "xtick.color":"#496560","ytick.color":"#496560","axes.axisbelow":True})
    fig = plt.figure(figsize=(width,height))
    fig.text(.065,.935,title,fontsize=17,weight="bold")
    fig.text(.065,.895,subtitle,fontsize=10,color="#526966")
    return fig


def cjk_font():
    from matplotlib.font_manager import fontManager
    return next((f.fname for f in fontManager.ttflist if Path(f.fname).name in (
        "NotoSansCJK-Regular.ttc","SourceHanSansSC-Regular.otf","simhei.ttf","wqy-zenhei.ttc")),None)


def save_figure(fig,path):
    from matplotlib import pyplot as plt
    from matplotlib.font_manager import FontProperties
    from matplotlib.text import Text
    # 图例会丢弃字体族的备用项。对中文标签显式绑定已有 CJK 字体文件。
    labels = [t for t in fig.findobj(Text) if any(ord(ch)>255 for ch in t.get_text())]
    if labels:
        cjk = cjk_font()
        for label in labels:
            label.set_fontproperties(FontProperties(fname=cjk,size=label.get_fontsize()))
        plt.rcParams["pdf.fonttype"] = 3
    fig.savefig(path,format="pdf",metadata={"Creator":f"rice_gwas v{RELEASE}","CreationDate":None})
    plt.close(fig)
