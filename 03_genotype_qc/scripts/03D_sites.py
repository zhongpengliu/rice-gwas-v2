"""03D 在 03C 保留材料中重算 03A 的全部 SNP。按染色体并行，每次只取一块 GT。
单步运行  snakemake qc_sites
先看 chromosomes.tsv、sensitivity.tsv 和 report.md。keep_sites.tsv.gz 是交付名单。
"""
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory
import csv
import gzip
import shutil
import subprocess
import sys
import json

import numpy as np
import pysam
import yaml

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE),str(HERE.parent.parent)]
from importlib import import_module
calls = import_module("03A_calls")
samples = import_module("03B_samples")
select_samples = import_module("03C_select")
embedded = select_samples.embedded
previous = select_samples.previous
source_files = select_samples.source_files
import policy
from common.files import arguments, fresh, finish, location, receive, records, save, unique, valid
from common.paths import required_file

DEFAULT = policy.DEFAULT
KEY = "Chrom_ID VCF_Chrom POS REF ALT Variant_ID".split()
STATS = "Missing_N Hom_REF Het_N Hom_ALT Missing MAF Heterozygosity Min_Hom Max_Group_Missing Status Reason".split()
FAIL = ("NO_CALLS","MISSING","GROUP_MISSING","LOW_MAF","FEW_HOM","HIGH_HET")


validate = policy.site_rules


def panel_inputs(root,panel,version):
    """03D、03E 都从指定的 03C 找回全部 03A。只沿已登记的批次读取。"""
    c = location(root,"panels",panel,"03C",version)
    table = required_file(c,"inputs.tsv")
    original = calls.source_identity([table])
    data = receive(root,c,panel)
    b_run = previous(root,panel,"03B",data["sample_table"])
    b, initial = source_files(root,panel,b_run)
    original.update(initial)
    expected = {k:b[k] for k in ("sample_table","sample_qc","review","pairs","calls_table")}
    expected.update(source_report=b["report"],decisions=c/"decisions.tsv",keep=c/"keep.txt",report=c/"report.md")
    if "evidence" in data:
        if c.parent not in data["evidence"].parents:
            raise ValueError("人工证据未绑定当前面板")
        expected["evidence"] = data["evidence"]
    if data!=expected:
        raise ValueError("03C 交接路径或面板不符")
    original.update(calls.source_identity(data.values()))
    a_run = previous(root,panel,"03A",b["calls_table"])
    cfg = embedded(b["report"])
    # 复用 03B 的 03A 接口检查（包含 BCF/CSI 内容核对），不重复运行样本评估。
    meta,active,skipped,initial,_ = samples.inputs(root,panel,a_run,cfg)
    original.update(initial)
    qc = unique(records(b["sample_qc"]),"Sample_ID")
    decisions = unique(records(data["decisions"]),"Sample_ID")
    ids = [r["Sample_ID"] for r in meta]
    if list(decisions)!=ids or list(qc)!=ids:
        raise ValueError("03C 材料与源面板不符")
    keep = []
    for m in meta:
        i = m["Sample_ID"]
        r = decisions[i]
        if (r["VCF_Order"]!=m["VCF_Order"] or r["Subspecies"]!=m["Subspecies"] or
                r["QC_Recommendation"]!=qc[i]["Recommendation"] or r["QC_Reason"]!=qc[i]["Reason"] or
                r["Decision"] not in ("KEEP","HOLD","EXCLUDE") or not r["Decision_Reason"]):
            raise ValueError(f"03C 样本状态或信息不符 {i}")
        if r["Decision"]=="KEEP":
            if r["QC_Recommendation"]=="HOLD":
                raise ValueError(f"质量暂缓样本不能保留 {i}")
            keep.append(i)
    if not keep or data["keep"].read_text(encoding="utf8").splitlines()!=keep:
        raise ValueError("03C 名单为空、错序或与决策不符")
    chroms = unique(records(b["chromosomes"]),"VCF_Chrom")
    def order(record):
        return int(chroms[record[1]]["Chrom_ID"])
    source = dict(decision_table=table,decisions=data["decisions"],keep=data["keep"],calls_table=b["calls_table"])
    return dict(ids=ids, keep=keep, rows=[decisions[i] for i in keep], chroms=chroms,
                active=sorted(active,key=order), skipped=skipped, original=original, source=source,
                profile=cfg, a_run=a_run,b_run=b_run,c_run=version)


def subgroups(rows,minimum):
    all_groups = defaultdict(list)
    for j,r in enumerate(rows):
        all_groups[r["Subspecies"]].append(j)
    active = {g:v for g,v in all_groups.items() if g and len(v)>=minimum}
    skipped = {g:len(v) for g,v in all_groups.items() if g not in active}
    return active,skipped


def gt_matrix(cells,n):
    """BCFtools 输出每格恰好 3 字节的二倍体 GT。相位不影响剂量，缺失仍为 -1。"""
    raw = b"".join(cells)
    x = np.frombuffer(raw,dtype="u1").reshape(len(cells),n,3)
    left,right = x[:,:,0],x[:,:,2]
    ok = ((x[:,:,1]==47)|(x[:,:,1]==124)) & (
        ((left==46)&(right==46)) | (((left==48)|(left==49))&((right==48)|(right==49))))
    if not np.all(ok):
        raise ValueError("出现部分缺失、非法等位基因或非二倍体 GT")
    return np.where(left==46,-1,left.astype(np.int16)+right-96).astype(np.int8)


def blocks(path,ids,targets=None):
    """查询全部样本，先验表头，再按原始下标取列。非零退出不可被管道吞掉。"""
    with pysam.VariantFile(str(path)) as reader:
        if list(reader.header.samples)!=ids:
            raise ValueError(f"样本顺序不一致 {path}")
    n = len(ids)
    limit = max(1,min(4096,1_000_000//n))
    cmd = [calls.BCFTOOLS,"query","-f",r"%CHROM\t%POS\t%REF\t%ALT\t%ID\t[%GT]\n",path]
    if targets is not None:
        cmd[2:2] = ["-T",targets]
    with subprocess.Popen(cmd,stdout=subprocess.PIPE) as proc:
        tags,cells = [],[]
        for line in proc.stdout:
            meta,cell = line.rstrip(b"\n").rsplit(b"\t",1)
            if len(cell)!=3*n:
                raise ValueError(f"GT 宽度错误 {meta[:120]}")
            chrom,pos,ref,alt,marker = meta.decode().split("\t")
            tags.append((chrom,int(pos),ref,alt,marker))
            cells.append(cell)
            if len(tags)==limit:
                yield tags,gt_matrix(cells,n)
                tags,cells = [],[]
        if tags:
            yield tags,gt_matrix(cells,n)
        if proc.wait():
            raise ValueError(f"BCFtools 读取失败，退出码 {proc.returncode}，文件 {path}")


def statistics(gt,groups):
    total = gt.shape[1]
    missing = (gt<0).sum(axis=1)
    het = (gt==1).sum(axis=1)
    alt = (gt==2).sum(axis=1)
    called = total-missing
    ref = called-het-alt
    minor = 2*np.minimum(ref,alt)+het
    by_group = {key:(gt[:,indices]<0).sum(axis=1) for key,indices in groups.items()}
    return dict(total=total,missing=missing,ref=ref,het=het,alt=alt,called=called,minor=minor,
                by_group=by_group,group_sizes={k:len(v) for k,v in groups.items()})


def failures(st,cfg):
    """一位点可能有多项原因。以整数计数比较边界，所有过滤线均包含等号。"""
    has = st["called"]>0
    group_fail = np.zeros(len(has),dtype=bool)
    if cfg["max_group_missing"] is not None:
        for g,miss in st["by_group"].items():
            group_fail |= samples.above(miss,st["group_sizes"][g],cfg["max_group_missing"])
    return (~has,samples.above(st["missing"],st["total"],cfg["max_missing"]),group_fail,
            has & ~samples.at_least(st["minor"],2*st["called"],cfg["min_maf"]),
            np.minimum(st["ref"],st["alt"])<cfg["min_homozygotes"],
            has & samples.above(st["het"],st["called"],cfg["max_heterozygosity"]))


def variants(cfg):
    return [(k,v) for k,values in cfg["sensitivity"].items() for v in values]


def site_key(key,chrom,pos,ref,alt):
    if len(ref)!=1 or len(alt)!=1 or ref.upper() not in "ACGT" or alt.upper() not in "ACGT" or ref.upper()==alt.upper():
        raise ValueError(f"不符合双等位 SNP 接口 {chrom}:{pos}")
    return [key,chrom,str(pos),ref,alt,f"{key}:{pos}:{ref}:{alt}"]


def chromosome(task):
    (path,name,length,expected),key,ids,columns,groups,cfg,temp = task
    history = Counter()
    alternative = Counter()
    prev = 0
    # 写各自的压缩分片。只在所有染色体正常完成后按参考编号合并。
    with gzip.open(temp/(key+".sites"),"xt",compresslevel=3,encoding="utf8",newline="") as f, \
         gzip.open(temp/(key+".keep"),"xt",compresslevel=3,encoding="utf8",newline="") as q:
        all_sites = csv.writer(f,delimiter="\t",lineterminator="\n")
        kept = csv.writer(q,delimiter="\t",lineterminator="\n")
        for tags,gt in blocks(path,ids):
            history["Source_Called"]+=int((gt>=0).sum())
            st = statistics(gt[:,columns],groups)
            checks = failures(st,cfg)
            passed = ~np.logical_or.reduce(checks)
            history["SNPs"]+=len(tags)
            history["Kept"]+=int(passed.sum())
            for label,fail in zip(FAIL,checks,strict=True):
                history[label]+=int(fail.sum())
            for field,threshold in variants(cfg):
                flags = failures(st,{**cfg,field:threshold})
                alternative[field,threshold]+=int((~np.logical_or.reduce(flags)).sum())
            for j,(contig,pos,ref,alt,_) in enumerate(tags):
                if contig!=name or not prev<pos<=length:
                    raise ValueError(f"03A 序列或坐标异常 {contig}:{pos}")
                prev = pos
                tag = site_key(key,name,pos,ref,alt)
                calls_n = int(st["called"][j])
                ref_n,het,alt_n,miss,minor = (int(st[k][j]) for k in ("ref","het","alt","missing","minor"))
                gm = [int(v[j]) for v in st["by_group"].values()]
                maximum = max((m/n for m,n in zip(gm,st["group_sizes"].values(),strict=True)),default=None)
                why = ",".join(k for k,v in zip(FAIL,checks,strict=True) if v[j])
                all_sites.writerow([*tag,miss,ref_n,het,alt_n,samples.ratio(miss,len(columns)),
                                    samples.ratio(minor,2*calls_n),samples.ratio(het,calls_n),
                                    min(ref_n,alt_n),"NA" if maximum is None else f"{maximum:.10g}",
                                    "KEEP" if passed[j] else "DROP",why,*gm])
                if passed[j]:
                    kept.writerow(tag)
    if history["SNPs"]!=expected["SNPs"] or history["Source_Called"]!=expected["Called"]:
        raise ValueError(f"03A 与 03D 的位点数或初始分型数不一致 {name}")
    print(f"{name} 检查 {history['SNPs']:,}，保留 {history['Kept']:,}",flush=True)
    return history,alternative


def merge(path,header,parts):
    # 标准多成员 gzip，首个成员只含一行表头，其余每个成员对应一条序列。
    with gzip.open(path,"xt",encoding="utf8",newline="") as f:
        csv.writer(f,delimiter="\t",lineterminator="\n").writerow(header)
    with path.open("ab") as dst:
        for part in parts:
            with part.open("rb") as src:
                shutil.copyfileobj(src,dst,1024*1024)


def run(root,panel_id,run,source,config=DEFAULT,jobs=1, reserved=None):
    if jobs<1:
        raise ValueError("并行染色体数必须为正整数")
    cfg = validate(policy.parameters(config, "03D"))
    target = location(root,"panels",panel_id,"03D",run)
    if reserved is None and target.exists():
        raise FileExistsError(f"输出已经存在，请使用新编号 {target}")
    print(f"检查 03C_{source} 与源分型交接",flush=True)
    panel = panel_inputs(root,panel_id,source)
    ids = panel["ids"]
    cols = [int(r["VCF_Order"])-1 for r in panel["rows"]]
    groups,small = subgroups(panel["rows"],cfg["min_group_samples"])
    if len(cols)<2*cfg["min_homozygotes"]:
        raise ValueError("保留材料总数不足以满足两种纯合型的最低数量，请复核位点参数")
    out = fresh(target, reserved)
    active = panel["active"]
    print(f"03D 并行上限 {jobs}，可并行染色体 {min(jobs, len(active))}", flush=True)
    keys = [panel["chroms"][r[1]]["Chrom_ID"] for r in active]
    with TemporaryDirectory(dir=out) as tmp:
        tmp = Path(tmp)
        tasks = [(r,k,ids,cols,groups,cfg,tmp) for r,k in zip(active,keys,strict=True)]
        with ProcessPoolExecutor(max_workers=min(jobs,len(tasks))) as pool:
            results = list(pool.map(chromosome,tasks))
        merge(out/"sites.tsv.gz",KEY+STATS+["Missing_N:"+k for k in groups],
              (tmp/(k+".sites") for k in keys))
        merge(out/"keep_sites.tsv.gz",KEY,(tmp/(k+".keep") for k in keys))

    rows = []
    total,alternatives = Counter(),Counter()
    for key,entry,(counts,change) in zip(keys,active,results,strict=True):
        total.update(counts)
        alternatives.update(change)
        rows.append([key,entry[1],counts["SNPs"],counts["Kept"],counts["SNPs"]-counts["Kept"],
                     *[counts[label] for label in FAIL]])
    save(out/"chromosomes.tsv",["Chrom_ID","VCF_Chrom","SNPs","Kept","Dropped",*FAIL],rows)
    effects = []
    for field,v in variants(cfg):
        effects.append([field,"OFF" if v is None else v,alternatives[field,v],
                        alternatives[field,v]-total["Kept"],
                        *[a[field,v] for _,a in results]])
    save(out/"sensitivity.tsv",["Parameter","Value","Kept","Delta",*["Kept_"+k for k in keys]],effects)
    if not total["Kept"]:
        raise ValueError("没有合格 SNP。保留本次统计和敏感性表，未发布交接清单")
    if calls.source_identity(panel["original"])!=panel["original"]:
        raise ValueError("位点统计期间输入发生变化")
    evaluated = "、".join(f"{k} {len(v)}" for k,v in groups.items()) or "无，亚群缺失率不可评价"
    ungrouped = "、".join(f"{k or '未登记'} {n}" for k,n in small.items()) or "无"
    notes = (f"使用 03C_{source} 中 {len(cols):,} 份材料，回到 03A_{panel['a_run']} 的全部 "
             f"{total['SNPs']:,} 个 SNP。保留 {total['Kept']:,}，过滤 {total['SNPs']-total['Kept']:,}。\n\n"
             f"可评价组　{evaluated}。仅参加总体统计　{ungrouped}。\n\n"
             f"源批无有效 SNP 或非目标的序列　{panel['skipped'] or '无'}。\n\n"
             "每个 SNP 记录所有过滤原因，原因数允许重叠。各组缺失数见 Missing_N:组名。"
             "缺失不计入 MAF 和杂合率分母，NA 表示没有分母。各敏感性行只改变一项，OFF 关闭该项。"
             "未做 HWE 筛选、LD 剪枝或填补。\n\n"
             "| 参考编号 | 序列 | 输入 | 保留 | 过滤 |\n|---|---|---:|---:|---:|\n")
    notes += "".join("| "+" | ".join(str(x) for x in r[:5])+" |\n" for r in rows)
    notes += "\n## 实际配置\n\n~~~yaml\n"+yaml.safe_dump(cfg,sort_keys=False)+"~~~"
    files = dict(panel["source"],sites=out/"sites.tsv.gz",keep_sites=out/"keep_sites.tsv.gz",
                 chromosomes=out/"chromosomes.tsv",sensitivity=out/"sensitivity.tsv",report=out/"report.md")
    finish(root,out,panel_id,notes,files)


if __name__=="__main__":
    parser = arguments(__doc__,"panel_id")
    parser.add_argument("--from",dest="source",type=valid,required=True,help="03C 的运行编号")
    parser.add_argument("--jobs",type=int,default=1,help="同时处理的染色体数")
    parser.add_argument("--settings", dest="config", type=json.loads, default=policy.DEFAULT, help="Snakemake 传入本步参数")
    try:
        run(**vars(parser.parse_args()))
    except (OSError,ValueError,KeyError,TypeError,EOFError,csv.Error,yaml.YAMLError) as exc:
        sys.exit(f"03D 停止，{exc}")
